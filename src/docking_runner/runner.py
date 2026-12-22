"""Batch docking execution, resume, failure isolation and reporting."""

from __future__ import annotations

import csv
import json
import shlex
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path

from .analysis import (
    cluster_poses,
    histogram_svg,
    ligand_efficiency,
    residue_contacts,
    score_distribution,
)
from .engines import DockingOptions, build_command
from .parsing import PoseScore, best_score, parse_gnina_log, parse_pose_file_scores, parse_vina_log
from .pdbqt import heavy_atom_count, parse_atoms, parse_poses

RESULT_FIELDS = [
    "rank", "ligand", "engine", "status", "best_mode", "affinity_kcal_mol",
    "cnn_score", "cnn_affinity", "cnn_vs", "heavy_atoms", "ligand_efficiency",
    "pose_count", "pose_clusters", "contact_residues", "best_pose", "job_dir",
]


@dataclass
class JobResult:
    ligand: str
    ligand_path: str
    engine: str
    status: str  # completed | failed | skipped_completed | dry_run
    job_dir: str
    command: list[str] = field(default_factory=list)
    scores: list[PoseScore] = field(default_factory=list)
    heavy_atoms: int | None = None
    error: str = ""
    elapsed_seconds: float | None = None
    pose_file: str = ""
    clusters: list[dict] = field(default_factory=list)
    contacts: list[dict] = field(default_factory=list)

    @property
    def best(self) -> PoseScore | None:
        return best_score(self.scores)

    def row(self, rank: int | None = None) -> dict:
        best = self.best
        return {
            "rank": rank if rank is not None else "",
            "ligand": self.ligand,
            "engine": self.engine,
            "status": self.status,
            "best_mode": best.mode if best else "",
            "affinity_kcal_mol": best.affinity if best else "",
            "cnn_score": best.cnn_score if best and best.cnn_score is not None else "",
            "cnn_affinity": best.cnn_affinity if best and best.cnn_affinity is not None else "",
            "cnn_vs": best.cnn_vs if best and best.cnn_vs is not None else "",
            "heavy_atoms": self.heavy_atoms if self.heavy_atoms is not None else "",
            "ligand_efficiency": ligand_efficiency(
                best.affinity if best else None, self.heavy_atoms
            ) or "",
            "pose_count": len(self.scores),
            "pose_clusters": len(self.clusters),
            "contact_residues": len(self.contacts),
            "best_pose": str(Path(self.job_dir) / "best_pose.pdbqt") if best else "",
            "job_dir": self.job_dir,
        }

    def as_dict(self) -> dict:
        data = self.row()
        data.update(
            {
                "ligand_path": self.ligand_path,
                "command": self.command,
                "error": self.error,
                "elapsed_seconds": self.elapsed_seconds,
                "pose_file": self.pose_file,
                "scores": [s.as_dict() for s in self.scores],
                "clusters": self.clusters,
                "contacts": self.contacts,
            }
        )
        return data


def load_manifest(manifest_path: Path) -> tuple[Path, list[Path], tuple | None, tuple | None]:
    """Read a protein-ligand-prep-pipeline manifest.json.

    Returns (receptor_pdbqt, ligand_pdbqts, box_center, box_size).
    Paths in the manifest may be relative to the manifest location or to
    the folder the prep run was launched from; both are tried.
    """
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    protein = data.get("protein") or {}
    receptor_raw = (protein.get("outputs") or {}).get("receptor_pdbqt")
    if not receptor_raw:
        raise ValueError("Manifest has no protein.outputs.receptor_pdbqt")
    receptor = _resolve(manifest_path, receptor_raw)
    ligands: list[Path] = []
    for entry in data.get("ligands") or []:
        raw = (entry.get("outputs") or {}).get("pdbqt")
        if raw:
            ligands.append(_resolve(manifest_path, raw))
    if not ligands:
        raise ValueError("Manifest lists no ligand PDBQT files")
    center = tuple(protein["box_center"]) if protein.get("box_center") else None
    size = tuple(protein["box_size"]) if protein.get("box_size") else None
    return receptor, ligands, center, size


def _resolve(manifest_path: Path, raw: str) -> Path:
    candidate = Path(raw)
    if candidate.is_absolute() or candidate.exists():
        return candidate
    for base in (manifest_path.parent, manifest_path.parent.parent, Path.cwd()):
        joined = base / candidate
        if joined.exists():
            return joined
        # manifest paths often start with results/... from the prep run root
        parts = candidate.parts
        for i in range(1, len(parts)):
            trimmed = base.joinpath(*parts[i:])
            if trimmed.exists():
                return trimmed
    return candidate


def collect_ligands(
    ligand_files: list[Path], ligand_dir: Path | None, pattern: str = "*.pdbqt"
) -> list[Path]:
    ligands = list(ligand_files)
    if ligand_dir is not None:
        ligands += sorted(ligand_dir.glob(pattern))
    seen: set[str] = set()
    unique: list[Path] = []
    for lig in ligands:
        key = str(lig.resolve()) if lig.exists() else str(lig)
        if key not in seen:
            seen.add(key)
            unique.append(lig)
    return unique


def run_batch(
    options: DockingOptions,
    ligands: list[Path],
    output_dir: Path,
    *,
    resume: bool = True,
    dry_run: bool = False,
    timeout: float | None = None,
    contact_cutoff: float = 4.0,
    cluster_threshold: float = 2.0,
) -> list[JobResult]:
    output_dir.mkdir(parents=True, exist_ok=True)
    receptor_atoms = []
    if options.receptor.exists():
        try:
            receptor_atoms = parse_atoms(options.receptor)
        except OSError:
            receptor_atoms = []
    results: list[JobResult] = []
    for ligand in ligands:
        result = _run_one(
            options, ligand, output_dir,
            resume=resume, dry_run=dry_run, timeout=timeout,
            receptor_atoms=receptor_atoms,
            contact_cutoff=contact_cutoff, cluster_threshold=cluster_threshold,
        )
        results.append(result)
        print(f"[{result.status}] {result.ligand}"
              + (f"  best affinity {result.best.affinity} kcal/mol" if result.best else "")
              + (f"  ({result.error})" if result.error else ""))
    if not dry_run:
        write_reports(results, output_dir, options)
    return results


def _run_one(options, ligand, output_dir, *, resume, dry_run, timeout,
             receptor_atoms, contact_cutoff, cluster_threshold) -> JobResult:
    name = ligand.stem
    job_dir = output_dir / "jobs" / name
    job_dir.mkdir(parents=True, exist_ok=True)
    pose_ext = ".pdbqt" if options.engine == "vina" else ".sdf.gz"
    pose_file = job_dir / f"poses{pose_ext}"
    result = JobResult(
        ligand=name, ligand_path=str(ligand), engine=options.engine,
        status="failed", job_dir=str(job_dir), pose_file=str(pose_file),
    )
    try:
        result.heavy_atoms = heavy_atom_count(ligand)
    except OSError:
        result.heavy_atoms = None
    try:
        command = build_command(options, ligand, pose_file)
    except ValueError as exc:
        result.error = str(exc)
        _write_status(result)
        return result
    result.command = command
    (job_dir / "command.json").write_text(
        json.dumps({"command": command, "shell": shlex.join(command)}, indent=2),
        encoding="utf-8",
    )
    if dry_run:
        result.status = "dry_run"
        print(shlex.join(command))
        _write_status(result)
        return result
    if resume and _is_completed(job_dir, pose_file):
        result.status = "skipped_completed"
        _collect_scores(result, options, pose_file, job_dir,
                        receptor_atoms, contact_cutoff, cluster_threshold)
        _write_status(result)
        return result
    if not ligand.exists():
        result.error = f"ligand file not found: {ligand}"
        _write_status(result)
        return result
    start = time.monotonic()
    try:
        proc = subprocess.run(
            command, capture_output=True, text=True, timeout=timeout, check=False
        )
        log_text = (proc.stdout or "") + (proc.stderr or "")
        returncode = proc.returncode
    except FileNotFoundError:
        result.error = (
            f"engine executable not found: {options.program!r}. "
            "Install it separately or pass --executable. Run `docking-runner doctor`."
        )
        _write_status(result)
        return result
    except subprocess.TimeoutExpired as exc:
        log_text = ((exc.stdout or b"").decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or ""))
        result.error = f"timed out after {timeout} seconds"
        (job_dir / "log.txt").write_text(log_text, encoding="utf-8")
        result.elapsed_seconds = round(time.monotonic() - start, 2)
        _write_status(result)
        return result
    result.elapsed_seconds = round(time.monotonic() - start, 2)
    (job_dir / "log.txt").write_text(log_text, encoding="utf-8")
    if returncode != 0:
        result.error = f"engine exited with code {returncode}; see log.txt"
        _write_status(result)
        return result
    if not pose_file.exists():
        # GNINA may write .pdbqt instead of .sdf.gz depending on version
        alt = job_dir / "poses.pdbqt"
        if alt.exists():
            pose_file = alt
            result.pose_file = str(alt)
        else:
            result.error = "engine finished but produced no pose file; see log.txt"
            _write_status(result)
            return result
    _collect_scores(result, options, pose_file, job_dir,
                    receptor_atoms, contact_cutoff, cluster_threshold, log_text)
    if result.best is None:
        result.error = "no scores could be parsed from log/pose file; see log.txt"
        _write_status(result)
        return result
    result.status = "completed"
    _write_status(result)
    return result


def _is_completed(job_dir: Path, pose_file: Path) -> bool:
    status_file = job_dir / "status.json"
    if not status_file.exists() or not pose_file.exists():
        return False
    try:
        data = json.loads(status_file.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    return data.get("status") in {"completed", "skipped_completed"}


def _collect_scores(result, options, pose_file, job_dir, receptor_atoms,
                    contact_cutoff, cluster_threshold, log_text: str = "") -> None:
    if not log_text:
        log_file = job_dir / "log.txt"
        if log_file.exists():
            log_text = log_file.read_text(encoding="utf-8", errors="replace")
    scores: list[PoseScore] = []
    if pose_file.exists():
        try:
            scores = parse_pose_file_scores(pose_file)
        except OSError:
            scores = []
    if not any(s.affinity is not None for s in scores) and log_text:
        scores = (
            parse_vina_log(log_text) if options.engine == "vina"
            else parse_gnina_log(log_text)
        )
    result.scores = scores
    # Post-docking: best pose extraction, clustering, contacts (PDBQT poses)
    if pose_file.exists() and pose_file.suffix == ".pdbqt":
        try:
            poses = parse_poses(pose_file)
        except OSError:
            poses = []
        if poses:
            result.clusters = cluster_poses(poses, cluster_threshold)
            best = result.best
            best_pose = None
            if best is not None:
                best_pose = next((p for p in poses if p.index == best.mode), poses[0])
            else:
                best_pose = poses[0]
            (job_dir / "best_pose.pdbqt").write_text(
                "\n".join(best_pose.raw_lines) + "\n", encoding="utf-8"
            )
            if receptor_atoms:
                result.contacts = residue_contacts(
                    receptor_atoms, best_pose, contact_cutoff
                )


def _write_status(result: JobResult) -> None:
    Path(result.job_dir, "status.json").write_text(
        json.dumps(result.as_dict(), indent=2), encoding="utf-8"
    )


def ranked(results: list[JobResult]) -> list[JobResult]:
    done = [r for r in results if r.best is not None]
    return sorted(done, key=lambda r: (r.best.affinity, -(r.best.cnn_vs or 0.0)))


def write_reports(results: list[JobResult], output_dir: Path, options: DockingOptions) -> None:
    order = ranked(results)
    rank_of = {id(r): i + 1 for i, r in enumerate(order)}
    rows = [r.row(rank_of.get(id(r))) for r in order]
    rows += [r.row() for r in results if id(r) not in rank_of]
    with open(output_dir / "results.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=RESULT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    failed = [r for r in results if r.status == "failed"]
    with open(output_dir / "failed_jobs.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["ligand", "ligand_path", "error", "job_dir"])
        for r in failed:
            writer.writerow([r.ligand, r.ligand_path, r.error, r.job_dir])
    affinities = [r.best.affinity for r in order]
    distribution = score_distribution(affinities)
    (output_dir / "results.json").write_text(
        json.dumps(
            {
                "engine": options.engine,
                "receptor": str(options.receptor),
                "box_center": options.center,
                "box_size": options.size,
                "autobox_ligand": str(options.autobox_ligand) if options.autobox_ligand else None,
                "exhaustiveness": options.exhaustiveness,
                "num_modes": options.num_modes,
                "seed": options.seed,
                "cnn_scoring": options.cnn_scoring,
                "score_distribution": distribution,
                "jobs": [r.as_dict() for r in results],
                "warnings": [
                    "Docking score is not proof of binding. Inspect poses visually.",
                    "Contacts are distance-based residue contacts, not full "
                    "interaction typing (use PLIP/ProLIF for that).",
                    "Protonation, tautomer, stereochemistry and box placement "
                    "can change results.",
                ],
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    if distribution:
        (output_dir / "score_distribution.svg").write_text(
            histogram_svg(distribution), encoding="utf-8"
        )
    (output_dir / "summary.md").write_text(
        _summary_markdown(results, order, distribution, options), encoding="utf-8"
    )


def _summary_markdown(results, order, distribution, options) -> str:
    lines = [
        "# Docking summary",
        "",
        f"- Engine: **{options.engine}**",
        f"- Receptor: `{options.receptor}`",
        f"- Box centre: {options.center}  size: {options.size}",
        f"- Ligands: {len(results)}  completed/ranked: {len(order)}  "
        f"failed: {sum(1 for r in results if r.status == 'failed')}",
        "",
        "## Ranked ligands (best affinity first)",
        "",
        "| rank | ligand | affinity (kcal/mol) | CNN_VS | ligand efficiency | poses | clusters | contact residues |",
        "|---:|---|---:|---:|---:|---:|---:|---:|",
    ]
    for i, r in enumerate(order, 1):
        row = r.row(i)
        lines.append(
            f"| {i} | {r.ligand} | {row['affinity_kcal_mol']} | {row['cnn_vs']} | "
            f"{row['ligand_efficiency']} | {row['pose_count']} | {row['pose_clusters']} | "
            f"{row['contact_residues']} |"
        )
    if distribution:
        lines += ["", "## Score distribution", "",
                  "| bin start | bin end | ligands |", "|---:|---:|---:|"]
        for d in distribution:
            lines.append(f"| {d['bin_start']} | {d['bin_end']} | {d['count']} |")
        lines += ["", "![Score distribution](score_distribution.svg)"]
    failed = [r for r in results if r.status == "failed"]
    if failed:
        lines += ["", "## Failed jobs", ""]
        for r in failed:
            lines.append(f"- **{r.ligand}**: {r.error}")
    lines += [
        "",
        "## Read this before trusting the ranking",
        "",
        "- A docking score is **not proof of binding**. Open the best poses "
        "in a molecular viewer and check the pocket and interactions.",
        "- Contact residues are distance-based only, not full interaction "
        "typing. Use PLIP or ProLIF for hydrogen bonds / pi-stacking.",
        "- Protonation, tautomer, stereochemistry and box placement can "
        "change the ranking completely.",
        "",
    ]
    return "\n".join(lines)
