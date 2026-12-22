# Changelog

## v0.1.0 — First public release (2026-12-22)

Run AutoDock Vina (default) and GNINA docking from prepared PDBQT
files: single-ligand or batch docking for both engines, GNINA CNN
scoring/rescoring, resume failed jobs, collect scores, rank ligands
and summarise post-docking interactions.

### Features

- Single-ligand docking (`--ligand`) and batch docking
  (`--ligand-dir`, repeated `--ligand`, or prep `--manifest`) are
  equally supported for both Vina and GNINA.
- Vina is the default engine; GNINA is optional with
  `--cnn-scoring none|rescore|refinement|all`.
- Docking box via `--center`/`--size`, prep manifest, `--autobox`
  (blind docking, with warning) or GNINA `--autobox-ligand`.
- Per-ligand job folders: exact command, log, poses, best pose,
  status JSON. Resume skips completed jobs; failures are isolated
  and reported in `failed_jobs.csv`.
- Score parsing from Vina/GNINA logs and pose files (PDBQT REMARKs,
  GNINA SDF properties), ranked `results.csv`/`results.json`/
  `summary.md`, score-distribution SVG.
- Basic post-docking analysis: pose count, best-pose extraction,
  RMSD pose clustering, ligand efficiency, distance-based residue
  contacts (not full PLIP/ProLIF interaction typing).
- `doctor`/`check` engine detection, `--dry-run`, per-ligand
  `--timeout`, `--seed`, `--cpu`, `--exhaustiveness`, `--num-modes`.
- Offline `demo` with a clearly labelled fake engine and simulated
  scores for learning the workflow.
- Beginner guide, workflow/demo visuals, MIT licence, citation file.
- No third-party Python runtime dependencies.

### Demo command

```bash
docking-runner demo --output-dir results/demo
```

### Limitations

- Docking scores are not proof of binding; inspect poses visually.
- Contacts are distance-based only; use PLIP/ProLIF for interaction
  typing (optional integration planned).
- Pose clustering has no symmetry correction.
- Vina/GNINA must be installed separately.
