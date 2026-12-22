"""Build AutoDock Vina / GNINA commands and check installations."""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

CNN_SCORING_CHOICES = ("none", "rescore", "refinement", "all")


@dataclass
class DockingOptions:
    engine: str  # "vina" or "gnina"
    receptor: Path
    center: tuple[float, float, float] | None = None
    size: tuple[float, float, float] | None = None
    autobox_ligand: Path | None = None  # GNINA only
    executable: str | None = None
    exhaustiveness: int = 8
    num_modes: int = 9
    seed: int | None = None
    cpu: int | None = None
    cnn_scoring: str | None = None  # GNINA only
    extra_args: list[str] | None = None

    @property
    def program(self) -> str:
        if self.executable:
            return self.executable
        return "vina" if self.engine == "vina" else "gnina"


def build_command(options: DockingOptions, ligand: Path, out_pose: Path) -> list[str]:
    if options.engine == "vina":
        return _vina_command(options, ligand, out_pose)
    if options.engine == "gnina":
        return _gnina_command(options, ligand, out_pose)
    raise ValueError(f"Unknown engine: {options.engine!r} (expected 'vina' or 'gnina')")


def _box_args(options: DockingOptions) -> list[str]:
    if options.center is None or options.size is None:
        raise ValueError(
            "Docking box centre and size are required "
            "(or use --autobox / --autobox-ligand and read the warnings)."
        )
    cx, cy, cz = options.center
    sx, sy, sz = options.size
    return [
        "--center_x", f"{cx:.3f}",
        "--center_y", f"{cy:.3f}",
        "--center_z", f"{cz:.3f}",
        "--size_x", f"{sx:.3f}",
        "--size_y", f"{sy:.3f}",
        "--size_z", f"{sz:.3f}",
    ]


def _vina_command(options: DockingOptions, ligand: Path, out_pose: Path) -> list[str]:
    cmd = [
        options.program,
        "--receptor", str(options.receptor),
        "--ligand", str(ligand),
        *_box_args(options),
        "--exhaustiveness", str(options.exhaustiveness),
        "--num_modes", str(options.num_modes),
        "--out", str(out_pose),
    ]
    if options.seed is not None:
        cmd += ["--seed", str(options.seed)]
    if options.cpu is not None:
        cmd += ["--cpu", str(options.cpu)]
    if options.extra_args:
        cmd += options.extra_args
    return cmd


def _gnina_command(options: DockingOptions, ligand: Path, out_pose: Path) -> list[str]:
    cmd = [
        options.program,
        "-r", str(options.receptor),
        "-l", str(ligand),
    ]
    if options.autobox_ligand is not None:
        cmd += ["--autobox_ligand", str(options.autobox_ligand)]
        # Keep an explicit box too if centre+size were also given.
        if options.size is not None and options.center is not None:
            cmd += _box_args(options)
    else:
        cmd += _box_args(options)
    cmd += [
        "--exhaustiveness", str(options.exhaustiveness),
        "--num_modes", str(options.num_modes),
        "-o", str(out_pose),
    ]
    if options.seed is not None:
        cmd += ["--seed", str(options.seed)]
    if options.cpu is not None:
        cmd += ["--cpu", str(options.cpu)]
    if options.cnn_scoring is not None:
        if options.cnn_scoring not in CNN_SCORING_CHOICES:
            raise ValueError(
                f"--cnn-scoring must be one of {CNN_SCORING_CHOICES}, "
                f"got {options.cnn_scoring!r}"
            )
        cmd += ["--cnn_scoring", options.cnn_scoring]
    if options.extra_args:
        cmd += options.extra_args
    return cmd


@dataclass
class EngineStatus:
    engine: str
    program: str
    found: bool
    path: str | None = None
    version: str | None = None
    note: str = ""

    def as_dict(self) -> dict:
        return {
            "engine": self.engine,
            "program": self.program,
            "found": self.found,
            "path": self.path,
            "version": self.version,
            "note": self.note,
        }


def check_engine(engine: str, executable: str | None = None) -> EngineStatus:
    program = executable or ("vina" if engine == "vina" else "gnina")
    path = shutil.which(program) if "/" not in program else (
        program if Path(program).exists() else None
    )
    if not path:
        hint = (
            "Install AutoDock Vina separately and make sure `vina` is on PATH, "
            "or pass --executable /path/to/vina."
            if engine == "vina"
            else "Install GNINA separately (Linux/GPU builds are common) and make "
            "sure `gnina` is on PATH, or pass --executable /path/to/gnina."
        )
        return EngineStatus(engine=engine, program=program, found=False, note=hint)
    version = None
    for flag in ("--version", "--help"):
        try:
            proc = subprocess.run(
                [path, flag], capture_output=True, text=True, timeout=20, check=False
            )
            text = (proc.stdout or proc.stderr or "").strip().splitlines()
            if text:
                version = text[0].strip()
                break
        except (OSError, subprocess.TimeoutExpired):
            continue
    return EngineStatus(
        engine=engine, program=program, found=True, path=path, version=version
    )
