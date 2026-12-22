"""Small PDBQT/PDB parsing helpers (standard library only).

PDBQT is PDB-like: ATOM/HETATM records carry coordinates in fixed columns
and an AutoDock atom type as the last field. Pose files from Vina/GNINA
separate poses with MODEL/ENDMDL records.
"""

from __future__ import annotations

import gzip
import math
from dataclasses import dataclass, field
from pathlib import Path

HYDROGEN_TYPES = {"H", "HD", "HS"}


@dataclass
class Atom:
    name: str
    resname: str
    chain: str
    resseq: str
    x: float
    y: float
    z: float
    atom_type: str = ""
    element: str = ""

    @property
    def is_hydrogen(self) -> bool:
        if self.atom_type:
            return self.atom_type.upper() in HYDROGEN_TYPES
        return self.element.upper() == "H" or self.name.strip().startswith("H")

    @property
    def residue_id(self) -> str:
        chain = self.chain or "-"
        return f"{chain}:{self.resname}:{self.resseq}"


@dataclass
class Pose:
    index: int
    atoms: list[Atom] = field(default_factory=list)
    remarks: dict[str, str] = field(default_factory=dict)
    raw_lines: list[str] = field(default_factory=list)

    @property
    def heavy_atoms(self) -> list[Atom]:
        return [a for a in self.atoms if not a.is_hydrogen]


def read_text(path: str | Path) -> str:
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="replace")


def parse_atom_line(line: str) -> Atom | None:
    if not (line.startswith(("ATOM", "HETATM"))):
        return None
    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except (ValueError, IndexError):
        parts = line.split()
        try:
            x, y, z = float(parts[-6]), float(parts[-5]), float(parts[-4])
        except (ValueError, IndexError):
            return None
    parts = line.split()
    atom_type = parts[-1] if parts else ""
    # PDB (not PDBQT) files end with an element symbol instead of a type.
    element = atom_type if len(atom_type) <= 2 and atom_type.isalpha() else ""
    return Atom(
        name=line[12:16].strip() if len(line) > 16 else "",
        resname=line[17:20].strip() if len(line) > 20 else "",
        chain=line[21].strip() if len(line) > 21 else "",
        resseq=line[22:26].strip() if len(line) > 26 else "",
        x=x,
        y=y,
        z=z,
        atom_type=atom_type,
        element=element,
    )


def parse_atoms(path: str | Path) -> list[Atom]:
    """All atoms in a PDB/PDBQT file (first model only if MODEL records)."""
    atoms: list[Atom] = []
    for line in read_text(path).splitlines():
        if line.startswith("ENDMDL") and atoms:
            break
        atom = parse_atom_line(line)
        if atom is not None:
            atoms.append(atom)
    return atoms


def parse_poses(path: str | Path) -> list[Pose]:
    """Split a Vina/GNINA pose PDBQT into poses with their REMARK scores."""
    text = read_text(path)
    poses: list[Pose] = []
    current: Pose | None = None

    def ensure() -> Pose:
        nonlocal current
        if current is None:
            current = Pose(index=len(poses) + 1)
        return current

    for line in text.splitlines():
        if line.startswith("MODEL"):
            current = Pose(index=len(poses) + 1)
            current.raw_lines.append(line)
            continue
        if line.startswith("ENDMDL"):
            if current is not None:
                current.raw_lines.append(line)
                poses.append(current)
                current = None
            continue
        pose = ensure()
        pose.raw_lines.append(line)
        if line.startswith("REMARK"):
            body = line[6:].strip()
            # e.g. "VINA RESULT: -7.1 0.000 0.000" / "minimizedAffinity -7.1"
            if ":" in body:
                key, _, value = body.partition(":")
                pose.remarks[key.strip()] = value.strip()
            else:
                bits = body.split(None, 1)
                if len(bits) == 2:
                    pose.remarks[bits[0]] = bits[1].strip()
        atom = parse_atom_line(line)
        if atom is not None:
            pose.atoms.append(atom)
    if current is not None and current.atoms:
        poses.append(current)
    return [p for p in poses if p.atoms]


def heavy_atom_count(path: str | Path) -> int:
    return sum(1 for a in parse_atoms(path) if not a.is_hydrogen)


def centroid(atoms: list[Atom]) -> tuple[float, float, float]:
    n = len(atoms)
    return (
        sum(a.x for a in atoms) / n,
        sum(a.y for a in atoms) / n,
        sum(a.z for a in atoms) / n,
    )


def extent(atoms: list[Atom]) -> tuple[float, float, float]:
    return (
        max(a.x for a in atoms) - min(a.x for a in atoms),
        max(a.y for a in atoms) - min(a.y for a in atoms),
        max(a.z for a in atoms) - min(a.z for a in atoms),
    )


def rmsd(a: list[Atom], b: list[Atom]) -> float | None:
    """Coordinate RMSD in the receptor frame (no superposition).

    Poses from one docking run share the receptor frame, so this measures
    how differently the ligand sits. Atom order must match; returns None
    when counts differ. No symmetry correction is applied.
    """
    if len(a) != len(b) or not a:
        return None
    total = sum((p.x - q.x) ** 2 + (p.y - q.y) ** 2 + (p.z - q.z) ** 2 for p, q in zip(a, b))
    return math.sqrt(total / len(a))


def distance(a: Atom, b: Atom) -> float:
    return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)
