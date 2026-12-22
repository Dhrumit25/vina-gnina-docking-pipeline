"""Parse AutoDock Vina and GNINA scores from logs and pose files."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .pdbqt import parse_poses, read_text


@dataclass
class PoseScore:
    mode: int
    affinity: float | None = None  # kcal/mol, lower is better (Vina/GNINA)
    rmsd_lb: float | None = None
    rmsd_ub: float | None = None
    cnn_score: float | None = None  # GNINA CNN pose score, higher is better
    cnn_affinity: float | None = None  # GNINA CNN affinity, higher is better
    cnn_vs: float | None = None  # GNINA CNN_VS = cnn_score * cnn_affinity

    def as_dict(self) -> dict:
        return {
            "mode": self.mode,
            "affinity_kcal_mol": self.affinity,
            "rmsd_lb": self.rmsd_lb,
            "rmsd_ub": self.rmsd_ub,
            "cnn_score": self.cnn_score,
            "cnn_affinity": self.cnn_affinity,
            "cnn_vs": self.cnn_vs,
        }


# Vina log table row:  "   1       -7.1      0.000      0.000"
_VINA_ROW = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$")
# GNINA log table row: "   1      -7.10      0.000     0.8123      6.543"
_GNINA_ROW = re.compile(
    r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
)


def parse_vina_log(text: str) -> list[PoseScore]:
    scores: list[PoseScore] = []
    in_table = False
    for line in text.splitlines():
        if "mode |" in line and "affinity" in line:
            in_table = True
            continue
        if in_table:
            match = _VINA_ROW.match(line)
            if match:
                scores.append(
                    PoseScore(
                        mode=int(match.group(1)),
                        affinity=float(match.group(2)),
                        rmsd_lb=float(match.group(3)),
                        rmsd_ub=float(match.group(4)),
                    )
                )
            elif scores and line.strip() == "":
                break
    return scores


def parse_gnina_log(text: str) -> list[PoseScore]:
    scores: list[PoseScore] = []
    in_table = False
    for line in text.splitlines():
        if "mode" in line and "CNNscore" in line.replace(" ", ""):
            in_table = True
            continue
        if in_table:
            match = _GNINA_ROW.match(line)
            if match:
                cnn_score = float(match.group(4))
                cnn_affinity = float(match.group(5))
                scores.append(
                    PoseScore(
                        mode=int(match.group(1)),
                        affinity=float(match.group(2)),
                        rmsd_lb=float(match.group(3)),
                        cnn_score=cnn_score,
                        cnn_affinity=cnn_affinity,
                        cnn_vs=round(cnn_score * cnn_affinity, 4),
                    )
                )
            elif scores and line.strip() == "":
                break
    return scores


def parse_pose_file_scores(path: str | Path) -> list[PoseScore]:
    """Scores embedded in pose files.

    Vina PDBQT:  REMARK VINA RESULT: <affinity> <rmsd_lb> <rmsd_ub>
    GNINA PDBQT: REMARK minimizedAffinity / CNNscore / CNNaffinity / CNN_VS
    GNINA SDF:   > <minimizedAffinity> etc. properties
    """
    path = Path(path)
    name = path.name.lower()
    if name.endswith((".sdf", ".sdf.gz")):
        return _parse_sdf_scores(read_text(path))
    scores: list[PoseScore] = []
    for pose in parse_poses(path):
        remarks = pose.remarks
        score = PoseScore(mode=pose.index)
        if "VINA RESULT" in remarks:
            bits = remarks["VINA RESULT"].split()
            if bits:
                score.affinity = _to_float(bits[0])
            if len(bits) > 1:
                score.rmsd_lb = _to_float(bits[1])
            if len(bits) > 2:
                score.rmsd_ub = _to_float(bits[2])
        if "minimizedAffinity" in remarks:
            score.affinity = _to_float(remarks["minimizedAffinity"])
        if "CNNscore" in remarks:
            score.cnn_score = _to_float(remarks["CNNscore"])
        if "CNNaffinity" in remarks:
            score.cnn_affinity = _to_float(remarks["CNNaffinity"])
        if "CNN_VS" in remarks:
            score.cnn_vs = _to_float(remarks["CNN_VS"])
        elif score.cnn_score is not None and score.cnn_affinity is not None:
            score.cnn_vs = round(score.cnn_score * score.cnn_affinity, 4)
        scores.append(score)
    return scores


def _parse_sdf_scores(text: str) -> list[PoseScore]:
    scores: list[PoseScore] = []
    for block in text.split("$$$$"):
        if not block.strip():
            continue
        props: dict[str, str] = {}
        lines = block.splitlines()
        for i, line in enumerate(lines):
            match = re.match(r">\s*<([^>]+)>", line.strip())
            if match and i + 1 < len(lines):
                props[match.group(1)] = lines[i + 1].strip()
        score = PoseScore(mode=len(scores) + 1)
        score.affinity = _to_float(props.get("minimizedAffinity", ""))
        score.cnn_score = _to_float(props.get("CNNscore", ""))
        score.cnn_affinity = _to_float(props.get("CNNaffinity", ""))
        score.cnn_vs = _to_float(props.get("CNN_VS", ""))
        if score.cnn_vs is None and score.cnn_score is not None and score.cnn_affinity is not None:
            score.cnn_vs = round(score.cnn_score * score.cnn_affinity, 4)
        scores.append(score)
    return scores


def _to_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def best_score(scores: list[PoseScore]) -> PoseScore | None:
    """Best pose = lowest affinity; ties broken by higher CNN_VS."""
    usable = [s for s in scores if s.affinity is not None]
    if not usable:
        return None
    return min(usable, key=lambda s: (s.affinity, -(s.cnn_vs or 0.0)))
