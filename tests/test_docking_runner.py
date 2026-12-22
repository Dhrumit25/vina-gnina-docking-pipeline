"""Tests for vina-gnina-docking-pipeline (offline; fake engine for execution)."""

import json
from pathlib import Path

from docking_runner.analysis import cluster_poses, ligand_efficiency, residue_contacts
from docking_runner.cli import main
from docking_runner.demo import write_demo_inputs
from docking_runner.engines import DockingOptions, build_command, check_engine
from docking_runner.parsing import (
    best_score,
    parse_gnina_log,
    parse_pose_file_scores,
    parse_vina_log,
)
from docking_runner.pdbqt import parse_atoms, parse_poses
from docking_runner.runner import load_manifest, ranked, run_batch

VINA_LOG = """
mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1       -7.1      0.000      0.000
   2       -6.8      1.204      2.315
"""

GNINA_LOG = """
mode |  affinity  |    rmsd    |  CNNscore  | CNNaffinity
     | (kcal/mol) |    l.b.    |            |
-----+------------+------------+------------+------------
   1      -7.10      0.000       0.8123       6.543
   2      -6.80      1.204       0.6543       5.432
"""


def test_parse_vina_log():
    scores = parse_vina_log(VINA_LOG)
    assert len(scores) == 2
    assert scores[0].affinity == -7.1
    assert best_score(scores).mode == 1


def test_parse_gnina_log():
    scores = parse_gnina_log(GNINA_LOG)
    assert len(scores) == 2
    assert scores[0].cnn_score == 0.8123
    assert scores[0].cnn_vs == round(0.8123 * 6.543, 4)


def test_build_commands():
    vina = DockingOptions(engine="vina", receptor=Path("r.pdbqt"),
                          center=(1, 2, 3), size=(22, 22, 22), seed=42)
    cmd = build_command(vina, Path("l.pdbqt"), Path("out.pdbqt"))
    assert cmd[0] == "vina" and "--center_x" in cmd and "--seed" in cmd
    gnina = DockingOptions(engine="gnina", receptor=Path("r.pdbqt"),
                           autobox_ligand=Path("ref.pdbqt"), cnn_scoring="rescore")
    cmd = build_command(gnina, Path("l.pdbqt"), Path("out.sdf.gz"))
    assert "--autobox_ligand" in cmd and "--cnn_scoring" in cmd


def test_doctor_missing_engine_does_not_raise():
    status = check_engine("vina", "definitely-not-a-real-vina-binary-xyz")
    assert status.found is False and status.note


def test_demo_single_and_batch(tmp_path):
    # demo = batch of 3 with fake engine
    assert main(["demo", "--output-dir", str(tmp_path / "demo")]) == 0
    results_csv = (tmp_path / "demo" / "results.csv").read_text()
    assert "demo_ligand_a" in results_csv
    data = json.loads((tmp_path / "demo" / "results.json").read_text())
    assert len(data["jobs"]) == 3
    assert (tmp_path / "demo" / "summary.md").exists()
    assert (tmp_path / "demo" / "score_distribution.svg").exists()
    # single-ligand run is equally easy
    receptor, ligands, program = write_demo_inputs(tmp_path / "single_inputs")
    rc = main([
        "run", "--engine", "vina", "--receptor", str(receptor),
        "--ligand", str(ligands[0]), "--center", "0", "0", "0",
        "--size", "22", "22", "22", "--executable", str(program),
        "--output-dir", str(tmp_path / "single"),
    ])
    assert rc == 0
    rows = (tmp_path / "single" / "results.csv").read_text().strip().splitlines()
    assert len(rows) == 2  # header + one ligand
    job = tmp_path / "single" / "jobs" / ligands[0].stem
    assert (job / "best_pose.pdbqt").exists()
    assert (job / "status.json").exists() and (job / "log.txt").exists()


def test_batch_resume_and_failure_isolation(tmp_path):
    receptor, ligands, program = write_demo_inputs(tmp_path / "inputs")
    options = DockingOptions(
        engine="vina", receptor=receptor, center=(0, 0, 0), size=(22, 22, 22),
        executable=str(program), num_modes=3,
    )
    missing = tmp_path / "inputs" / "missing_ligand.pdbqt"
    results = run_batch(options, ligands + [missing], tmp_path / "out")
    statuses = {r.ligand: r.status for r in results}
    assert statuses["missing_ligand"] == "failed"
    assert sum(1 for s in statuses.values() if s == "completed") == 3
    assert (tmp_path / "out" / "failed_jobs.csv").exists()
    # rerun: completed jobs are skipped (resume), failure retried
    results2 = run_batch(options, ligands, tmp_path / "out")
    assert all(r.status == "skipped_completed" for r in results2)
    assert len(ranked(results2)) == 3


def test_dry_run(tmp_path, capsys):
    receptor, ligands, _program = write_demo_inputs(tmp_path / "inputs")
    rc = main([
        "run", "--engine", "gnina", "--receptor", str(receptor),
        "--ligand-dir", str(ligands[0].parent), "--center", "0", "0", "0",
        "--size", "20", "20", "20", "--dry-run",
        "--output-dir", str(tmp_path / "dry"),
    ])
    assert rc == 0
    assert "gnina" in capsys.readouterr().out


def test_manifest_loading(tmp_path):
    receptor, ligands, program = write_demo_inputs(tmp_path / "prep" / "results")
    manifest = {
        "protein": {
            "outputs": {"receptor_pdbqt": str(receptor)},
            "box_center": [0.0, 0.0, 0.0],
            "box_size": [22.0, 22.0, 22.0],
        },
        "ligands": [{"outputs": {"pdbqt": str(p)}} for p in ligands],
        "docking_ready": True,
    }
    manifest_path = tmp_path / "prep" / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    rec, ligs, center, size = load_manifest(manifest_path)
    assert rec == receptor and len(ligs) == 3
    assert center == (0.0, 0.0, 0.0) and size == (22.0, 22.0, 22.0)
    rc = main([
        "run", "--manifest", str(manifest_path), "--executable", str(program),
        "--output-dir", str(tmp_path / "from_manifest"),
    ])
    assert rc == 0


def test_pose_parsing_clustering_contacts(tmp_path):
    assert main(["demo", "--output-dir", str(tmp_path / "demo")]) == 0
    job = tmp_path / "demo" / "jobs" / "demo_ligand_a"
    scores = parse_pose_file_scores(job / "poses.pdbqt")
    assert len(scores) == 3 and scores[0].affinity is not None
    poses = parse_poses(job / "poses.pdbqt")
    clusters = cluster_poses(poses, threshold=2.0)
    assert sum(c["size"] for c in clusters) == 3
    receptor_atoms = parse_atoms(tmp_path / "demo" / "inputs" / "demo_receptor.pdbqt")
    contacts = residue_contacts(receptor_atoms, poses[0], cutoff=4.0)
    assert contacts and all(c["min_distance"] <= 4.0 for c in contacts)
    assert ligand_efficiency(-7.2, 12) == 0.6


def test_analyse_command(tmp_path):
    assert main(["demo", "--output-dir", str(tmp_path / "demo")]) == 0
    assert main(["analyse", "--results-dir", str(tmp_path / "demo")]) == 0
    contacts = (tmp_path / "demo" / "contacts.csv").read_text()
    assert "residue" in contacts and "demo_ligand" in contacts


def test_doctor_command(capsys):
    assert main(["doctor"]) == 0
    assert "docking-runner" in capsys.readouterr().out
