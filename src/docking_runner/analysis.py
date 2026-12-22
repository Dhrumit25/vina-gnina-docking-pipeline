"""Basic post-docking analysis: clustering, contacts, ligand efficiency.

This is deliberately simple and transparent:
- Pose clustering uses coordinate RMSD in the receptor frame, greedy
  leader clustering, no symmetry correction.
- Contacts are distance-based residue contacts only. They are NOT full
  interaction typing (hydrogen bonds, pi-stacking, halogen bonds...).
  For that, use PLIP or ProLIF on the best pose (see beginner guide).
"""

from __future__ import annotations

from collections import defaultdict

from .pdbqt import Atom, Pose, distance, rmsd


def ligand_efficiency(affinity: float | None, heavy_atoms: int | None) -> float | None:
    """LE = -affinity / heavy atoms. Higher is more efficient per atom."""
    if affinity is None or not heavy_atoms:
        return None
    return round(-affinity / heavy_atoms, 4)


def cluster_poses(poses: list[Pose], threshold: float = 2.0) -> list[dict]:
    """Greedy leader clustering of poses by heavy-atom RMSD (angstrom)."""
    clusters: list[dict] = []
    for pose in poses:
        placed = False
        for cluster in clusters:
            leader: Pose = cluster["_leader"]
            value = rmsd(pose.heavy_atoms, leader.heavy_atoms)
            if value is not None and value <= threshold:
                cluster["pose_modes"].append(pose.index)
                placed = True
                break
        if not placed:
            clusters.append(
                {
                    "cluster": len(clusters) + 1,
                    "leader_mode": pose.index,
                    "pose_modes": [pose.index],
                    "_leader": pose,
                }
            )
    for cluster in clusters:
        cluster.pop("_leader", None)
        cluster["size"] = len(cluster["pose_modes"])
    return clusters


def residue_contacts(
    receptor_atoms: list[Atom],
    pose: Pose,
    cutoff: float = 4.0,
) -> list[dict]:
    """Receptor residues with any heavy atom within `cutoff` of the pose."""
    ligand_atoms = pose.heavy_atoms
    best: dict[str, dict] = {}
    pair_counts: dict[str, int] = defaultdict(int)
    for rec in receptor_atoms:
        if rec.is_hydrogen:
            continue
        for lig in ligand_atoms:
            # cheap bounding check before sqrt
            if abs(rec.x - lig.x) > cutoff or abs(rec.y - lig.y) > cutoff:
                continue
            if abs(rec.z - lig.z) > cutoff:
                continue
            d = distance(rec, lig)
            if d <= cutoff:
                pair_counts[rec.residue_id] += 1
                current = best.get(rec.residue_id)
                if current is None or d < current["min_distance"]:
                    best[rec.residue_id] = {
                        "residue": rec.residue_id,
                        "resname": rec.resname,
                        "chain": rec.chain or "-",
                        "resseq": rec.resseq,
                        "min_distance": round(d, 2),
                        "closest_receptor_atom": rec.name,
                        "closest_ligand_atom": lig.name or lig.atom_type,
                    }
    contacts = []
    for residue_id, info in best.items():
        info = dict(info)
        info["atom_pairs_within_cutoff"] = pair_counts[residue_id]
        contacts.append(info)
    contacts.sort(key=lambda c: c["min_distance"])
    return contacts


def score_distribution(affinities: list[float], bins: int = 8) -> list[dict]:
    """Histogram bins for best affinities (for table + SVG plot)."""
    if not affinities:
        return []
    lo, hi = min(affinities), max(affinities)
    if lo == hi:
        return [{"bin_start": lo, "bin_end": hi, "count": len(affinities)}]
    width = (hi - lo) / bins
    out = []
    for i in range(bins):
        start = lo + i * width
        end = start + width
        count = sum(
            1 for a in affinities if start <= a < end or (i == bins - 1 and a == hi)
        )
        out.append(
            {"bin_start": round(start, 2), "bin_end": round(end, 2), "count": count}
        )
    return out


def histogram_svg(distribution: list[dict], title: str = "Best affinity distribution") -> str:
    width, height = 640, 320
    margin_l, margin_b, margin_t = 50, 55, 40
    plot_w = width - margin_l - 20
    plot_h = height - margin_b - margin_t
    max_count = max((d["count"] for d in distribution), default=1) or 1
    bar_w = plot_w / max(len(distribution), 1)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="{width/2}" y="24" text-anchor="middle" font-size="16" '
        f'font-weight="bold" fill="#1a1a2e">{title}</text>',
    ]
    for i, d in enumerate(distribution):
        bar_h = plot_h * d["count"] / max_count
        x = margin_l + i * bar_w + 2
        y = margin_t + plot_h - bar_h
        parts.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w-4:.1f}" height="{bar_h:.1f}" '
            f'fill="#2e6fdb"/>'
        )
        parts.append(
            f'<text x="{x + (bar_w-4)/2:.1f}" y="{y-4:.1f}" text-anchor="middle" '
            f'font-size="11" fill="#1a1a2e">{d["count"]}</text>'
        )
        label = f'{d["bin_start"]:.1f}'
        parts.append(
            f'<text x="{x + (bar_w-4)/2:.1f}" y="{margin_t + plot_h + 16}" '
            f'text-anchor="middle" font-size="10" fill="#444">{label}</text>'
        )
    parts.append(
        f'<line x1="{margin_l}" y1="{margin_t + plot_h}" x2="{margin_l + plot_w}" '
        f'y2="{margin_t + plot_h}" stroke="#888"/>'
    )
    parts.append(
        f'<text x="{margin_l + plot_w/2}" y="{height - 8}" text-anchor="middle" '
        f'font-size="12" fill="#444">best affinity (kcal/mol, lower is better)</text>'
    )
    parts.append(
        f'<text x="16" y="{margin_t + plot_h/2}" text-anchor="middle" font-size="12" '
        f'fill="#444" transform="rotate(-90 16 {margin_t + plot_h/2})">ligands</text>'
    )
    parts.append("</svg>")
    return "\n".join(parts)
