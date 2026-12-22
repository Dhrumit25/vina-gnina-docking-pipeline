# vina-gnina-docking-pipeline

**AutoDock Vina batch docking and GNINA CNN docking for single-ligand docking or virtual screening with PDBQT files**

[![CI](https://github.com/Dhrumit25/vina-gnina-docking-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Dhrumit25/vina-gnina-docking-pipeline/actions/workflows/ci.yml)

Run AutoDock Vina (default) and GNINA docking from prepared PDBQT files: single-ligand docking, batch docking for virtual screening, GNINA CNN scoring/rescoring, resume failed jobs, rank docking scores and summarise post-docking analysis.

![Workflow: prepared PDBQT inputs, Vina/GNINA docking single or batch, ranked results with post-docking analysis](docs/assets/workflow.svg)

This is the docking step that follows
[protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline)
(which prepares the protein and ligand PDBQT files). It runs the docking
engine for you, keeps every log, and turns scattered output files into one
ranked table you can actually read.

The installed command is simply `docking-runner`. **Version 0.1.0** — see [CHANGELOG.md](CHANGELOG.md).

## Who is this for? Common use cases

- Students who want one simple command for **single-ligand docking** with AutoDock Vina or GNINA.
- Researchers running **AutoDock Vina batch docking** or GNINA virtual screening over many prepared PDBQT ligands.
- Projects that need to resume failed docking jobs instead of restarting a whole screen.
- Anyone who wants ranked docking scores, best poses and basic post-docking analysis in one results table.

Need prepared PDBQT files first? Use the companion
[protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline).
For a complete project example using host scRNA-seq and pathogen docking, see
[tb-scrna-docking-pipeline](https://github.com/Dhrumit25/tb-scrna-docking-pipeline).


## What it does

- **One ligand → one protein**, with one simple command
- **Many ligands → batch docking** from a folder or a prep manifest,
  with ranking and resume (completed jobs are skipped on rerun)
- Engines: **AutoDock Vina (default)** and **GNINA** (optional, including CNN scoring/rescoring). Single-ligand and batch modes work with both engines.
- Per-ligand folders with command, log, poses, best pose and status
- One ranked `results.csv` / `results.json` / `summary.md`
- Basic post-docking analysis: pose count, best-pose extraction,
  RMSD pose clustering, ligand efficiency, distance-based residue
  contacts, score-distribution plot
- Failure isolation: one bad ligand does not kill the batch
- `--dry-run` to preview engine commands, `--timeout` per ligand
- `doctor` command to check Vina/GNINA installation
- No third-party Python dependencies (standard library only)

## Start here (beginners)

New to GitHub/Python/docking? Read the
**[beginner guide](docs/beginner_guide.md)** — it explains every step,
including installing Vina/GNINA separately.

Quick version:

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\Activate.ps1
python -m pip install -e .
docking-runner doctor            # check vina / gnina
docking-runner demo --output-dir results/demo
```

> The demo uses a clearly labelled **fake engine with simulated scores**
> so you can see the workflow offline. Demo scores are not docking
> results and must never be reported as science.

![Terminal output of the offline demo with a fake engine and simulated scores, labelled as workflow proof only.](docs/assets/demo-terminal.svg)

*Actual demo output. The fake engine invents scores from ligand names —
this proves the workflow runs, nothing more.*

![Ranked demo results table with simulated affinities: demo_ligand_c −8.1, demo_ligand_b −5.9, demo_ligand_a −5.4 kcal/mol.](docs/assets/demo-outputs.svg)

*The demo `results.csv` as a table. Simulated scores — never report
these as docking results.*

## Example 1 — single ligand (one ligand, one protein)

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --output-dir results/single
```

GNINA is the same shape:

```bash
docking-runner run --engine gnina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --cnn-scoring rescore \
  --output-dir results/single_gnina
```

## Example 2 — batch docking (many ligands, ranked)

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand-dir ligands/ \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --seed 42 \
  --output-dir results/batch
```

Rerunning the same command **resumes**: finished ligands are skipped,
failed ones are retried. Use `--force` to redo everything.

## Example 3 — straight from the prep pipeline manifest

```bash
docking-runner run --engine vina \
  --manifest results/prep/manifest.json \
  --output-dir results/from_manifest
```

Receptor, ligands and box centre/size are read from the
protein-ligand-prep-pipeline manifest. You can still override any of
them with `--receptor`, `--ligand`, `--center`, `--size`.

## Post-docking analysis

Analysis runs automatically after docking. To redo it with different
cutoffs on an existing run:

```bash
docking-runner analyse --results-dir results/batch \
  --contact-cutoff 4.0 --cluster-threshold 2.0
```

This updates `results.csv`, `summary.md`, `contacts.csv` and
`score_distribution.svg`, and re-extracts `best_pose.pdbqt` per ligand.

## Outputs

```text
results/batch/
  results.csv            ranked table (best affinity first)
  results.json           full machine-readable results + warnings
  summary.md             human-readable summary
  score_distribution.svg histogram of best affinities
  failed_jobs.csv        ligands that failed, with reasons
  contacts.csv           residue contacts (after analyse)
  jobs/<ligand>/
    command.json         exact engine command used
    log.txt              engine stdout/stderr
    poses.pdbqt          all poses (GNINA: poses.sdf.gz)
    best_pose.pdbqt      best pose only
    status.json          status, scores, clusters, contacts
```

## The docking box matters

`--center` and `--size` define where the ligand is allowed to dock.
Use the centre of a known binding pocket (for example from a
co-crystallised ligand) and a size around 20–25 Å per side.
`--autobox` (whole receptor) and GNINA `--autobox-ligand` exist, but
blind docking is slower and less reliable — the tool warns you when
you use them.

## Scientific warnings — read before trusting a ranking

- **A docking score is not proof of binding.** Open best poses in a
  molecular viewer (PyMOL, ChimeraX) and check the pocket and
  interactions yourself.
- Affinity (kcal/mol, lower is better) is a scoring-function estimate,
  not a measured binding energy. GNINA CNN scores complement it; they
  do not replace pose inspection.
- Contact residues here are **distance-based only** — not full
  interaction typing. For hydrogen bonds, π-stacking and hydrophobic
  interaction fingerprints, use **PLIP** or **ProLIF** on the best pose
  (planned as optional integration; see beginner guide).
- Pose clustering uses coordinate RMSD in the receptor frame without
  symmetry correction.
- Protonation, tautomer, stereochemistry, retained waters/cofactors
  and box placement can change the ranking completely. Preparation
  decisions are recorded by protein-ligand-prep-pipeline — check them.
- Set `--seed` and report exhaustiveness when you publish methods.

## FAQ

### How do I dock many ligands with AutoDock Vina?

Put prepared ligand PDBQT files in one folder and run `docking-runner run --engine vina --receptor protein.pdbqt --ligand-dir ligands/ --center X Y Z --size 22 22 22`. Results are ranked in `results.csv`, and rerunning resumes completed jobs.

### How do I dock one ligand?

Use `--ligand ligand.pdbqt` instead of `--ligand-dir`. Single-ligand and batch modes work with both Vina and GNINA.

### AutoDock Vina vs GNINA: which should I use?

Start with Vina: it is lighter and easier to run on a laptop CPU. Use GNINA when you specifically want CNN scoring or CNN rescoring and your hardware/setup supports it. Neither score proves binding; inspect the best poses.

### Does this repository prepare proteins and ligands?

No. This repository runs docking and post-docking analysis from prepared PDBQT files. Use [protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline) to convert SMILES to PDBQT and prepare receptor PDBQT files first.

### What post-docking analysis is included?

Ranked docking scores, best-pose extraction, pose clustering, ligand efficiency, score-distribution plot and distance-based residue contacts. For full interaction typing such as hydrogen bonds and π-stacking, use PLIP or ProLIF on the best pose.


## Installing Vina / GNINA

They are separate programs, not Python packages of this repo:

- **AutoDock Vina**: https://github.com/ccsb-scripps/AutoDock-Vina
  (also `conda install -c conda-forge vina`)
- **GNINA**: https://github.com/gnina/gnina (Linux builds; GPU optional
  but much faster for CNN scoring)

Run `docking-runner doctor` to check, or pass
`--executable /path/to/vina` if the binary is not on your PATH.

## Licence

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Dhrumitsinh Parmar.
