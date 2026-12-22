# Beginner guide — vina-gnina-docking-pipeline

**Run AutoDock Vina (default) and GNINA docking from prepared PDBQT files: single-ligand or batch docking for both engines, GNINA CNN scoring/rescoring, resume failed jobs, collect scores, rank ligands and summarise post-docking interactions.**

This guide assumes you are new to GitHub, Python and docking. Follow it
top to bottom. The installed command is simply `docking-runner`.

## What is docking, in one paragraph?

You have a protein (the lock) and a small molecule / ligand (a possible
key). Docking software tries many positions and orientations of the
ligand inside a chosen region of the protein (the **docking box**) and
scores each pose. A more negative affinity score *suggests* a better
fit. It does **not** prove the molecule binds — that needs visual
inspection and, ultimately, experiments.

Before docking, protein and ligand must be **prepared** (cleaned,
protonated, converted to PDBQT). That is the job of the companion
repository
[protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline).
This repository starts where that one ends.

## Step 1 — Download this repository

On the GitHub page: green **Code** button → **Download ZIP** → unzip it.
You should get a folder named `vina-gnina-docking-pipeline`.

(If you use git: `git clone https://github.com/Dhrumit25/vina-gnina-docking-pipeline.git`)

## Step 2 — Install Python

Install Python 3.10 or newer from https://www.python.org/downloads/
(on Windows, tick **"Add python.exe to PATH"** during installation).

Check it worked — open a terminal (Windows: PowerShell; Mac/Linux:
Terminal) and type:

```bash
python --version
```

## Step 3 — Install this tool

Open a terminal **inside the unzipped folder**, then:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
```

Windows PowerShell activation is different:

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

If PowerShell blocks activation, run
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once, then retry.

## Step 4 — Install a docking engine (Vina and/or GNINA)

Vina and GNINA are separate programs. You only need the one you run.
**Vina is the default** and the easiest to start with.

- **AutoDock Vina** — download from
  https://github.com/ccsb-scripps/AutoDock-Vina/releases, or with conda:
  `conda install -c conda-forge vina`. Put the `vina` binary somewhere
  on your PATH, or remember its full path for `--executable`.
- **GNINA** — download from https://github.com/gnina/gnina/releases.
  GNINA builds are mainly for Linux; a GPU makes its CNN scoring much
  faster but is not required to try it.

Check what the tool can find:

```bash
docking-runner doctor
```

`[missing]` is not an error — it just tells you that engine is not
installed yet. The demo below works with no engine at all.

## Step 5 — Run the offline demo first

```bash
docking-runner demo --output-dir results/demo
```

This uses a clearly labelled **fake engine with simulated scores** and
three synthetic ligands, so you can see the whole workflow safely.
Open `results/demo/summary.md` and `results/demo/results.csv`.
**Demo scores are invented — never report them as results.**

## Step 6 — Dock ONE ligand against ONE protein (start here)

You need: `protein.pdbqt`, `ligand.pdbqt`, and a docking box
(centre + size, in angstrom). If you prepared files with
protein-ligand-prep-pipeline, the box suggestion is in its report /
manifest.

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --output-dir results/single
```

What happens:

- Vina docks the ligand inside the box and keeps the best poses.
- `results/single/results.csv` gets one row with the best affinity.
- `results/single/jobs/ligand/best_pose.pdbqt` is the best pose —
  open it together with the protein in PyMOL or ChimeraX and **look
  at it**. Is it inside the pocket you intended?

GNINA single-ligand docking is identical except `--engine gnina`.
Add `--cnn-scoring rescore` if you want GNINA's CNN to rescore poses:

```bash
docking-runner run --engine gnina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --cnn-scoring rescore \
  --output-dir results/single_gnina
```

### What do the scores mean?

- **affinity (kcal/mol)** — Vina/GNINA scoring-function estimate.
  More negative = predicted better fit. Rough guide only: around −6 is
  weak-ish, −8 to −10 looks interesting, below −10 deserves suspicion
  and careful pose inspection (very large ligands score well easily).
- **CNNscore / CNNaffinity / CNN_VS** (GNINA only) — a neural network's
  pose-quality and affinity estimates; higher is better. Use them
  alongside affinity, not instead of looking at the pose.
- **ligand efficiency** — affinity per heavy atom; helps compare a
  small ligand fairly against a big one.

## Step 7 — Batch docking: many ligands, one protein

Put all ligand PDBQT files in one folder, then:

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand-dir ligands/ \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --seed 42 \
  --output-dir results/batch
```

- Ligands are docked one by one; each gets its own folder under
  `results/batch/jobs/`.
- `results/batch/results.csv` ranks all ligands best-first.
- If one ligand fails, the batch continues; failures land in
  `failed_jobs.csv` with the reason.
- **Resume:** run the same command again and finished ligands are
  skipped automatically. Add `--force` only if you want to redo all.
- Batch works with GNINA too: `--engine gnina` (add
  `--cnn-scoring rescore` if wanted). GNINA batch runs are slower,
  especially CNN scoring without a GPU.

### Even easier: use the prep manifest

If protein-ligand-prep-pipeline prepared your files, its
`manifest.json` already knows the receptor, ligands and box:

```bash
docking-runner run --engine vina \
  --manifest results/prep/manifest.json \
  --output-dir results/from_manifest
```

## Step 8 — Post-docking analysis

Basic analysis already ran during docking (pose clusters, contact
residues, ligand efficiency, score plot). To redo it with different
cutoffs:

```bash
docking-runner analyse --results-dir results/batch \
  --contact-cutoff 4.0 --cluster-threshold 2.0
```

Outputs: updated `results.csv` / `summary.md`, `contacts.csv`
(residues within the cutoff of each best pose) and
`score_distribution.svg`.

Important honesty note: contacts here are **distance-based only**.
They tell you *which residues are near the ligand*, not whether each
contact is a hydrogen bond, π-stacking or hydrophobic interaction.
For real interaction typing use **PLIP**
(https://github.com/pharmai/plip) or **ProLIF**
(https://github.com/chemosim-lab/ProLIF) on `best_pose.pdbqt` +
receptor. Optional PLIP/ProLIF integration is planned future work.

## Choosing the docking box

- Best: centre on a known binding pocket, e.g. the position of a
  co-crystallised ligand in the original PDB structure.
- Size: about 20–25 Å per side is a common starting point. Too small
  excludes valid poses; too large wastes search and finds junk pockets.
- `--autobox` docks against the whole protein (blind docking). It
  works, but is slower and less reliable — the tool warns you.
- GNINA `--autobox-ligand reference.pdbqt` boxes around a reference
  ligand pose.

## Useful options

| Option | Meaning |
|---|---|
| `--engine vina\|gnina` | docking engine (default vina) |
| `--ligand file.pdbqt` | one ligand (repeat for a few) |
| `--ligand-dir folder/` | batch: every `*.pdbqt` in folder |
| `--manifest manifest.json` | receptor+ligands+box from prep pipeline |
| `--center X Y Z` / `--size X Y Z` | docking box |
| `--exhaustiveness 8` | search effort; higher = slower, more thorough (try 16–32 for final runs) |
| `--num-modes 9` | poses kept per ligand |
| `--seed 42` | reproducible random seed |
| `--cpu 4` | CPU cores |
| `--cnn-scoring rescore` | GNINA CNN rescoring (none/rescore/refinement/all) |
| `--executable /path/to/vina` | engine binary not on PATH |
| `--dry-run` | print commands, dock nothing |
| `--timeout 600` | give up on a ligand after N seconds |
| `--force` | redo completed jobs instead of resuming |

Preview a batch before running it:

```bash
docking-runner run --engine vina --receptor protein.pdbqt \
  --ligand-dir ligands/ --center 10 12 14 --size 22 22 22 --dry-run
```

## Troubleshooting

- **`engine executable not found`** — install Vina/GNINA (Step 4),
  check with `docking-runner doctor`, or pass `--executable`.
- **`docking box required`** — add `--center`/`--size`, use a prep
  manifest, or consciously choose `--autobox`.
- **All scores look terrible / poses outside the pocket** — check the
  box centre first; then check preparation (protonation, missing
  hydrogens, removed cofactors/waters) in the prep reports.
- **A ligand failed but others worked** — read
  `jobs/<ligand>/log.txt`; usually a malformed PDBQT or wrong atom types.
- **GNINA is very slow** — CNN scoring on CPU is slow. Use
  `--cnn-scoring none` for a first pass, fewer ligands, or a GPU machine.
- **`docking-runner: command not found`** — activate the venv
  (Step 3) or use `python -m docking_runner.cli ...` as a fallback.

## Glossary

- **Receptor** — the protein, prepared as PDBQT.
- **Ligand** — the small molecule being docked, prepared as PDBQT.
- **Pose** — one predicted position/orientation of the ligand.
- **Affinity** — predicted binding score in kcal/mol (lower = better).
- **Exhaustiveness** — how hard the engine searches; more = slower.
- **Resume** — rerunning skips already-finished ligands.
- **Contact residue** — protein residue near the ligand pose
  (distance-based; not full interaction typing).

## Final warnings

A docking score is **not proof of binding**. Always inspect poses
visually, sanity-check interactions against known biology, and treat
docking as a hypothesis generator for MD simulation or experiments —
not as the conclusion.
