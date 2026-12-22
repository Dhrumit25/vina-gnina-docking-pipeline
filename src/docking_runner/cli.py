"""Command-line interface: run / analyse / demo / doctor.

Single-ligand and batch docking are equally first-class:

  # one ligand -> one protein
  docking-runner run --engine vina --receptor protein.pdbqt \\
      --ligand ligand.pdbqt --center 10 12 14 --size 22 22 22

  # many ligands -> batch with ranking and resume
  docking-runner run --engine vina --receptor protein.pdbqt \\
      --ligand-dir ligands/ --center 10 12 14 --size 22 22 22
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from . import __version__
from .analysis import cluster_poses, residue_contacts
from .demo import write_demo_inputs
from .engines import CNN_SCORING_CHOICES, DockingOptions, check_engine
from .parsing import PoseScore
from .pdbqt import centroid, extent, parse_atoms, parse_poses
from .runner import JobResult, collect_ligands, load_manifest, ranked, run_batch, write_reports


def _add_box_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--center", nargs=3, type=float, metavar=("X", "Y", "Z"),
                        help="docking box centre in angstrom")
    parser.add_argument("--size", nargs=3, type=float, metavar=("X", "Y", "Z"),
                        help="docking box size in angstrom (e.g. 22 22 22)")
    parser.add_argument("--autobox", action="store_true",
                        help="compute box from receptor extent + padding "
                             "(blind docking; read the warning)")
    parser.add_argument("--autobox-padding", type=float, default=8.0,
                        help="padding added around receptor for --autobox (default 8)")
    parser.add_argument("--autobox-ligand", type=Path, default=None,
                        help="GNINA only: box around a reference ligand pose")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="docking-runner",
        description="Run AutoDock Vina / GNINA docking from prepared PDBQT files: "
                    "single ligand or batch, resume, collect scores, rank ligands, "
                    "summarise post-docking contacts.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser(
        "run",
        help="dock one ligand (--ligand) or many (--ligand-dir / --manifest)",
        description="Dock a single ligand PDBQT against one protein, or a whole "
                    "batch from a folder / prep manifest. Both are equally supported.",
    )
    run.add_argument("--engine", choices=["vina", "gnina"], default="vina")
    run.add_argument("--receptor", type=Path, help="receptor PDBQT (protein)")
    run.add_argument("--ligand", type=Path, action="append", default=[],
                     help="one ligand PDBQT; repeat for a few ligands")
    run.add_argument("--ligand-dir", type=Path,
                     help="folder of ligand PDBQT files for batch docking")
    run.add_argument("--ligand-pattern", default="*.pdbqt",
                     help="glob inside --ligand-dir (default *.pdbqt)")
    run.add_argument("--manifest", type=Path,
                     help="protein-ligand-prep-pipeline manifest.json "
                          "(receptor, ligands and box are read from it)")
    _add_box_args(run)
    run.add_argument("--executable", help="path to vina/gnina binary if not on PATH")
    run.add_argument("--exhaustiveness", type=int, default=8,
                     help="search exhaustiveness (default 8; higher = slower, "
                          "more thorough)")
    run.add_argument("--num-modes", type=int, default=9,
                     help="poses to keep per ligand (default 9)")
    run.add_argument("--seed", type=int, default=None,
                     help="random seed for reproducibility")
    run.add_argument("--cpu", type=int, default=None, help="CPU cores to use")
    run.add_argument("--cnn-scoring", choices=CNN_SCORING_CHOICES, default=None,
                     help="GNINA only: none/rescore/refinement/all. CNN scores "
                          "complement, not replace, the Vina-style affinity.")
    run.add_argument("--extra-args", nargs=argparse.REMAINDER, default=None,
                     help="extra engine arguments after -- (advanced)")
    run.add_argument("--output-dir", type=Path, default=Path("results/docking"))
    run.add_argument("--force", action="store_true",
                     help="rerun even if a job already completed (default: resume/skip)")
    run.add_argument("--dry-run", action="store_true",
                     help="print the engine commands without running them")
    run.add_argument("--timeout", type=float, default=None,
                     help="per-ligand timeout in seconds")
    run.add_argument("--contact-cutoff", type=float, default=4.0,
                     help="residue contact cutoff in angstrom (default 4.0)")
    run.add_argument("--cluster-threshold", type=float, default=2.0,
                     help="pose RMSD clustering threshold in angstrom (default 2.0)")

    analyse = sub.add_parser(
        "analyse", aliases=["analyze"],
        help="post-docking analysis of a previous run folder",
    )
    analyse.add_argument("--results-dir", type=Path, required=True,
                         help="folder produced by `docking-runner run`")
    analyse.add_argument("--receptor", type=Path, default=None,
                         help="receptor PDBQT for contact analysis "
                              "(default: read from results.json)")
    analyse.add_argument("--contact-cutoff", type=float, default=4.0)
    analyse.add_argument("--cluster-threshold", type=float, default=2.0)

    demo = sub.add_parser(
        "demo", help="offline demo with a clearly labelled FAKE engine (simulated scores)"
    )
    demo.add_argument("--output-dir", type=Path, default=Path("results/demo"))

    doctor = sub.add_parser(
        "doctor", aliases=["check"],
        help="check whether vina/gnina are installed (never fails hard)",
    )
    doctor.add_argument("--vina-path", default=None)
    doctor.add_argument("--gnina-path", default=None)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        return _run(args)
    if args.command in {"analyse", "analyze"}:
        return _analyse(args)
    if args.command == "demo":
        return _demo(args)
    if args.command in {"doctor", "check"}:
        return _doctor(args)
    return 2


def _resolve_inputs(args) -> tuple[Path, list[Path], tuple | None, tuple | None]:
    receptor, ligands = args.receptor, list(args.ligand)
    center = tuple(args.center) if args.center else None
    size = tuple(args.size) if args.size else None
    if args.manifest:
        m_receptor, m_ligands, m_center, m_size = load_manifest(args.manifest)
        receptor = receptor or m_receptor
        if not ligands and not args.ligand_dir:
            ligands = m_ligands
        center = center or m_center
        size = size or m_size
        print(f"Manifest: receptor={receptor}, {len(m_ligands)} ligand(s), "
              f"box centre={center}, size={size}")
    ligands = collect_ligands(ligands, args.ligand_dir, args.ligand_pattern)
    if receptor is None:
        raise SystemExit("error: --receptor is required (or use --manifest)")
    if not ligands:
        raise SystemExit(
            "error: give one ligand with --ligand, many with --ligand-dir, "
            "or a prep --manifest"
        )
    return receptor, ligands, center, size


def _run(args) -> int:
    receptor, ligands, center, size = _resolve_inputs(args)
    if args.autobox and (center is None or size is None):
        atoms = parse_atoms(receptor)
        if not atoms:
            raise SystemExit(f"error: could not parse receptor atoms from {receptor}")
        center = centroid(atoms)
        ext = extent(atoms)
        size = tuple(round(e + args.autobox_padding, 2) for e in ext)
        print("WARNING --autobox: box covers the whole receptor "
              f"(centre={tuple(round(c,2) for c in center)}, size={size}). "
              "This is blind docking: slower and less reliable than a box "
              "around a known binding pocket. Prefer --center/--size from a "
              "co-crystallised ligand or known pocket.")
    if args.autobox_ligand and args.engine != "gnina":
        raise SystemExit("error: --autobox-ligand is GNINA-only; "
                         "for Vina use --center/--size or --autobox")
    if (center is None or size is None) and not (
        args.autobox_ligand and args.engine == "gnina"
    ):
        raise SystemExit(
                "error: docking box required. Give --center X Y Z --size X Y Z "
                "(from your prep manifest / known pocket), or --autobox, "
                "or GNINA --autobox-ligand. A wrong box gives meaningless poses."
            )
    extra = args.extra_args
    if extra and extra[0] == "--":
        extra = extra[1:]
    options = DockingOptions(
        engine=args.engine, receptor=receptor, center=center, size=size,
        autobox_ligand=args.autobox_ligand, executable=args.executable,
        exhaustiveness=args.exhaustiveness, num_modes=args.num_modes,
        seed=args.seed, cpu=args.cpu, cnn_scoring=args.cnn_scoring,
        extra_args=extra or None,
    )
    mode = "single-ligand" if len(ligands) == 1 else f"batch ({len(ligands)} ligands)"
    print(f"Docking mode: {mode}; engine={args.engine}; receptor={receptor}")
    results = run_batch(
        options, ligands, args.output_dir,
        resume=not args.force, dry_run=args.dry_run, timeout=args.timeout,
        contact_cutoff=args.contact_cutoff, cluster_threshold=args.cluster_threshold,
    )
    if args.dry_run:
        print("Dry run only: nothing was docked.")
        return 0
    order = ranked(results)
    print(f"\nReports: {args.output_dir}/results.csv, summary.md, results.json")
    if order:
        print(f"Best: {order[0].ligand} at {order[0].best.affinity} kcal/mol "
              "(score is not proof of binding - inspect the pose)")
    failed = [r for r in results if r.status == "failed"]
    return 1 if failed and not order else 0


def _analyse(args) -> int:
    results_dir: Path = args.results_dir
    results_json = results_dir / "results.json"
    if not results_json.exists():
        raise SystemExit(f"error: {results_json} not found; run docking first")
    data = json.loads(results_json.read_text(encoding="utf-8"))
    receptor = args.receptor or Path(data["receptor"])
    receptor_atoms = parse_atoms(receptor) if receptor.exists() else []
    if not receptor_atoms:
        print(f"warning: receptor atoms not available from {receptor}; "
              "contact analysis will be empty")
    jobs: list[JobResult] = []
    contact_rows: list[dict] = []
    for entry in data.get("jobs", []):
        job = JobResult(
            ligand=entry["ligand"], ligand_path=entry.get("ligand_path", ""),
            engine=entry.get("engine", data.get("engine", "")),
            status=entry.get("status", ""), job_dir=entry.get("job_dir", ""),
            heavy_atoms=entry.get("heavy_atoms") or None,
            pose_file=entry.get("pose_file", ""),
        )
        job.scores = [
            PoseScore(
                mode=s["mode"], affinity=s.get("affinity_kcal_mol"),
                rmsd_lb=s.get("rmsd_lb"), rmsd_ub=s.get("rmsd_ub"),
                cnn_score=s.get("cnn_score"), cnn_affinity=s.get("cnn_affinity"),
                cnn_vs=s.get("cnn_vs"),
            )
            for s in entry.get("scores", [])
        ]
        pose_file = Path(job.pose_file)
        if pose_file.exists() and pose_file.suffix == ".pdbqt":
            poses = parse_poses(pose_file)
            if poses:
                job.clusters = cluster_poses(poses, args.cluster_threshold)
                best = job.best
                best_pose = next(
                    (p for p in poses if best and p.index == best.mode), poses[0]
                )
                Path(job.job_dir, "best_pose.pdbqt").write_text(
                    "\n".join(best_pose.raw_lines) + "\n", encoding="utf-8"
                )
                if receptor_atoms:
                    job.contacts = residue_contacts(
                        receptor_atoms, best_pose, args.contact_cutoff
                    )
                    for contact in job.contacts:
                        contact_rows.append({"ligand": job.ligand, **contact})
        jobs.append(job)
    options = DockingOptions(
        engine=data.get("engine", "vina"), receptor=receptor,
        center=tuple(data["box_center"]) if data.get("box_center") else None,
        size=tuple(data["box_size"]) if data.get("box_size") else None,
        exhaustiveness=data.get("exhaustiveness", 8),
        num_modes=data.get("num_modes", 9), seed=data.get("seed"),
        cnn_scoring=data.get("cnn_scoring"),
    )
    write_reports(jobs, results_dir, options)
    with open(results_dir / "contacts.csv", "w", newline="", encoding="utf-8") as fh:
        fields = ["ligand", "residue", "resname", "chain", "resseq", "min_distance",
                  "closest_receptor_atom", "closest_ligand_atom",
                  "atom_pairs_within_cutoff"]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(contact_rows)
    order = ranked(jobs)
    print(f"Analysed {len(jobs)} job(s); ranked {len(order)}.")
    print(f"Updated: {results_dir}/results.csv, summary.md, contacts.csv, "
          "score_distribution.svg")
    print("Reminder: contacts are distance-based only, not full interaction "
          "typing. Use PLIP/ProLIF for hydrogen bonds and pi-stacking.")
    return 0


def _demo(args) -> int:
    output_dir: Path = args.output_dir
    receptor, ligands, program = write_demo_inputs(output_dir)
    print("=" * 68)
    print("OFFLINE DEMO - FAKE ENGINE, SIMULATED SCORES")
    print("This shows the workflow only. Scores are invented from ligand")
    print("names and are NOT docking results. Install Vina/GNINA for real runs.")
    print("=" * 68)
    options = DockingOptions(
        engine="vina", receptor=receptor, center=(0.0, 0.0, 0.0),
        size=(22.0, 22.0, 22.0), executable=str(program),
        exhaustiveness=8, num_modes=3, seed=42,
    )
    results = run_batch(options, ligands, output_dir)
    order = ranked(results)
    print(f"\nDemo reports: {output_dir}/results.csv, summary.md, results.json")
    if order:
        print("Simulated ranking: " + ", ".join(
            f"{r.ligand} ({r.best.affinity})" for r in order))
    return 0 if order else 1


def _doctor(args) -> int:
    print(f"docking-runner {__version__} on Python {sys.version.split()[0]}")
    for engine, path in (("vina", args.vina_path), ("gnina", args.gnina_path)):
        status = check_engine(engine, path)
        if status.found:
            print(f"[ok] {engine}: {status.path}"
                  + (f" - {status.version}" if status.version else ""))
        else:
            print(f"[missing] {engine}: not found. {status.note}")
    print("Missing engines do not break the tool: `docking-runner demo` works "
          "offline, and you only need the engine you actually run.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
