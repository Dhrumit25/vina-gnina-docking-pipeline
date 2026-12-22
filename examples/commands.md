# Example commands

Single ligand first, then batch. Both work with Vina (default) and GNINA.

## 1. Single ligand → one protein (Vina)

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --output-dir results/single
```

## 2. Single ligand → one protein (GNINA + CNN rescoring)

```bash
docking-runner run --engine gnina \
  --receptor protein.pdbqt \
  --ligand ligand.pdbqt \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --cnn-scoring rescore \
  --output-dir results/single_gnina
```

## 3. Batch: folder of ligands (Vina)

```bash
docking-runner run --engine vina \
  --receptor protein.pdbqt \
  --ligand-dir ligands/ \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --seed 42 \
  --output-dir results/batch
```

Rerun the same command to resume (completed ligands are skipped).

## 4. Batch: folder of ligands (GNINA)

```bash
docking-runner run --engine gnina \
  --receptor protein.pdbqt \
  --ligand-dir ligands/ \
  --center 10.0 12.0 14.0 \
  --size 22 22 22 \
  --cnn-scoring rescore \
  --output-dir results/batch_gnina
```

## 5. From protein-ligand-prep-pipeline manifest

```bash
docking-runner run --engine vina \
  --manifest results/prep/manifest.json \
  --output-dir results/from_manifest
```

## 6. Preview without docking, check engines, analyse afterwards

```bash
docking-runner doctor
docking-runner run --engine vina --receptor protein.pdbqt \
  --ligand-dir ligands/ --center 10 12 14 --size 22 22 22 --dry-run
docking-runner analyse --results-dir results/batch
docking-runner demo --output-dir results/demo   # offline, simulated scores
```
