# Assessing the Extrapolation Capability of Template-free Retrosynthesis Models

This repository contains the code and data to reproduce all results in the paper: Assessing the Extrapolation Capability of Template-free Retrosynthesis Models

## Contents

- [Environment](#environment)
- [Data](#data)
- [Quick start](#quick-start)
- [Models](#models)
- [Full Pipeline](#full-pipeline)

---

## Environment

```bash
conda create -n localmapper python=3.9
conda activate localmapper
pip install pandas rdkit localmapper torch tqdm
```
**Note:** LocalMapper requires NumPy 1.x. Use the `localmapper` conda environment for all scripts.

---

## Data

Raw reactions are from the **Lowe USPTO dataset** (Daniel Lowe, PhD thesis, University of Cambridge, 2012), atom-mapped with [LocalMapper](https://github.com/snu-micc/LocalMapper).

Download the raw data files from figshare: **https://doi.org/10.6084/m9.figshare.30843134**

Two dataset scales are studied:

| Scale | Train | Valid | Test |
|-------|------:|------:|-----:|
| 50k   | 39,982 | 5,016 | 5,018 |
| 480k  | 383,784 | 46,519 | 48,730 |

Splits are sorted by reaction template frequency (descending).

---

## Quick start
Dataset-specific and model-specific evaluations can be executed using the `evaluate.ipynb` notebook. 
You can also use it to quickly check the results reported in the paper after downloading the data.

---

## Models

| Key | Model | Repository |
|-----|-------|-----------|
| MT  | Molecular Transformer | [pschwllr/MolecularTransformer](https://github.com/pschwllr/MolecularTransformer) |
| MG  | MEGAN | [molecule-one/megan](https://github.com/molecule-one/megan) |
| GR  | GraphRetro | [vsomnath/graphretro](https://github.com/vsomnath/graphretro) |
| CF  | Chemformer | [MolecularAI/Chemformer](https://github.com/MolecularAI/Chemformer) |

Round-trip forward predictions use [LocalTransform](https://github.com/kaist-amsg/LocalTransform).


---
## Full Pipeline

All scripts must be run from the **project root** directory. 

*Note: The examples below use scale `50k` and model `MT`. You can change these to `480k` and other models (`MG`, `GR`, `CF`) as needed.*
---

### Step 0. Dataset Split 
Only needed if you want to regenerate splits from the raw `data_{SCALE}.txt`.

```bash
python datasplit.py --scale 50k
```

---

### Step 1. Preprocess Predictions
Reads raw model outputs from `prediction_{SCALE}/`, runs [LocalMapper](https://github.com/snu-micc/LocalMapper) to extract reaction templates, and writes `analysis_{SCALE}/{MODEL}.txt`.

```bash
python preprocessing.py --scale 50k --model MT
```
*(Tip: You can run multiple models sequentially, e.g., `for m in MT MG GR CF; do python preprocessing.py --scale 50k --model $m; done`)*

---

### Step 2. Extract Round-Trip Inputs
Selects OOD predictions from Step 1 to use as LocalTransform inputs. Outputs to `dataset_{SCALE}/round_trip_{SCALE}/`.

```bash
# To generate inputs without mapping:
python extract_round_trip.py --scale 50k

# To also generate the atom-mapped version (_with_mapping.txt) via LocalMapper:
python extract_round_trip.py --scale 50k --with-mapping
```

---

### Step 3 — Run LocalTransform (forward prediction)
Feed `{MODEL}_ROUND_with_mapping.txt` to [LocalTransform](https://github.com/kaist-amsg/LocalTransform) to predict the forward reaction product.
Save the outputs to:
* **50k**: `prediction_50k/round_trip_LT_50k/LocalTransform_mix_MT.txt`
* **480k**: `prediction_480k/round_trip_LT/LocalTransform_mix_MT.txt`

---

### Step 4 — Build Round-Trip Results
Combines LocalTransform predictions with the original reactant–product pairs. Outputs `analysis_{SCALE}/round_trip_{SCALE}/{MODEL}_ROUND.txt`.

```bash
python round_trip_preprocessing.py --scale 50k --model MT
```

---

### Step 5 — Evaluate
Computes all three metrics (Exact-match accuracy, Template distribution, Round-trip accuracy) and prints results to stdout. Template distribution files are also saved to `analysis_{SCALE}/`.

```bash
python evaluate.py --scale 50k --model MT

```
**Note: Dataset-specific and model-specific evaluations can also be executed using the `evaluate.ipynb` notebook.**

**Metrics reported:**

1. **Exact-match accuracy** (Top-1 to Top-10)
2. **Template distribution** (categorizing predictions)
3. **Round-trip accuracy** (using LocalTransform)
---


