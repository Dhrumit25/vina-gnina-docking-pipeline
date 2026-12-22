"""Offline demo with a clearly labelled FAKE engine.

The demo exists so a beginner can see the full workflow (batch run,
ranking, reports, analysis) without installing Vina/GNINA first.
Scores produced here are SIMULATED from the ligand name. They are not
docking results and must never be reported as science.
"""

from __future__ import annotations

import os
import stat
from pathlib import Path

FAKE_ENGINE = '''#!/usr/bin/env python3
"""FAKE Vina-like engine for the docking-runner offline demo ONLY.

Writes Vina-style log/pose files with SIMULATED scores derived from the
ligand filename. This is not docking. Do not use for research.
"""
import hashlib
import sys
from pathlib import Path

args = sys.argv[1:]
def opt(name, short=None):
    for key in (name, short):
        if key and key in args:
            return args[args.index(key) + 1]
    return None

ligand = Path(opt("--ligand", "-l"))
out = Path(opt("--out", "-o"))
atoms = [ln for ln in ligand.read_text().splitlines()
         if ln.startswith(("ATOM", "HETATM"))]
seed = int(hashlib.md5(ligand.stem.encode()).hexdigest()[:6], 16)
base = -5.0 - (seed % 400) / 100.0  # simulated affinity -5.00..-8.99
modes = [(base, 0.0), (base + 0.4, 1.2), (base + 0.9, 2.6)]
print("FAKE ENGINE (demo only): simulated scores, not real docking")
print("mode |   affinity | dist from best mode")
print("     | (kcal/mol) | rmsd l.b.| rmsd u.b.")
print("-----+------------+----------+----------")
lines = []
for i, (aff, rmsd) in enumerate(modes, 1):
    print(f"{i:5d} {aff:12.1f} {rmsd:10.3f} {rmsd + 0.5:10.3f}")
    lines.append(f"MODEL {i}")
    lines.append(f"REMARK VINA RESULT: {aff:.1f} {rmsd:.3f} {rmsd + 0.5:.3f}")
    lines.append("REMARK SIMULATED demo pose - not a real docking result")
    for ln in atoms:
        x = float(ln[30:38]) + 0.3 * (i - 1)
        lines.append(ln[:30] + f"{x:8.3f}" + ln[38:])
    lines.append("ENDMDL")
out.write_text("\\n".join(lines) + "\\n")
'''


def _atom(serial, name, resname, chain, resseq, x, y, z, charge, atype):
    return (
        f"ATOM  {serial:5d} {name:^4s} {resname:>3s} {chain}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    {charge:+.3f} {atype:<2s}"
    )


def _receptor_pdbqt() -> str:
    residues = ["ALA", "SER", "PHE", "ASP", "LEU", "TYR"]
    lines = ["REMARK synthetic demo receptor - not a real protein"]
    serial = 1
    for i, res in enumerate(residues):
        cx, cy = -4.0 + 1.6 * i, (1.5 if i % 2 else -1.5)
        for name, dx, dy, dz, charge, atype in [
            ("N", -0.8, 0.4, 0.0, -0.35, "N"),
            ("CA", 0.0, 0.0, 0.0, 0.26, "C"),
            ("C", 0.9, 0.5, 0.2, 0.60, "C"),
            ("O", 1.2, 1.4, -0.3, -0.55, "OA"),
            ("CB", -0.3, -1.2, 0.6, -0.05, "C"),
        ]:
            lines.append(_atom(serial, name, res, "A", i + 1,
                               cx + dx, cy + dy, dz, charge, atype))
            serial += 1
    return "\n".join(lines) + "\n"


def _ligand_pdbqt(n_atoms: int, oxygens: int) -> str:
    lines = ["REMARK synthetic demo ligand", "ROOT"]
    for i in range(n_atoms):
        atype = "OA" if i >= n_atoms - oxygens else ("A" if i % 2 == 0 else "C")
        name = "O" if atype == "OA" else "C"
        x = -2.0 + 0.9 * i
        y = 0.8 if i % 2 else -0.8
        lines.append(_atom(i + 1, f"{name}{i+1}", "UNL", "", 1,
                           x, y, 0.2 * (i % 3), -0.2 if atype == "OA" else 0.1, atype))
    lines += ["ENDROOT", "TORSDOF 2"]
    return "\n".join(lines) + "\n"


DEMO_LIGANDS = {
    "demo_ligand_a": (12, 2),
    "demo_ligand_b": (16, 3),
    "demo_ligand_c": (9, 1),
}


def write_demo_inputs(output_dir: Path) -> tuple[Path, list[Path], Path]:
    """Create receptor, ligands and fake engine. Returns their paths."""
    inputs = output_dir / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    receptor = inputs / "demo_receptor.pdbqt"
    receptor.write_text(_receptor_pdbqt(), encoding="utf-8")
    ligands = []
    for name, (n_atoms, oxygens) in DEMO_LIGANDS.items():
        path = inputs / f"{name}.pdbqt"
        path.write_text(_ligand_pdbqt(n_atoms, oxygens), encoding="utf-8")
        ligands.append(path)
    engine = inputs / "fake_vina.py"
    engine.write_text(FAKE_ENGINE, encoding="utf-8")
    if os.name != "nt":
        engine.chmod(engine.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
        program = engine
    else:  # Windows: tiny batch wrapper
        program = inputs / "fake_vina.bat"
        program.write_text(
            f'@echo off\r\npython "{engine}" %*\r\n', encoding="utf-8"
        )
    return receptor, ligands, program
