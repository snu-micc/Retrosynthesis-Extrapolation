# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Evaluates the **extrapolating capability of template-free retrosynthesis models** on out-of-distribution (OOD) reaction templates. Two dataset scales: **50k** and **480k** reactions from Lowe USPTO. All processing is done in Jupyter notebooks.

## Full Workflow

```
dataset_*/          prediction_*/
    │                    │
    └──── preprocessing.ipynb ────→ analysis_*/MT.txt, CF.txt, MG.txt, GR.txt
    │
    └──── round_trip_preprocessing.ipynb ──→ analysis_*/round_trip_*/{MODEL}_ROUND.txt
                                                       │
                                         analysis_*/result_*.ipynb
                                         (exact-match acc, template dist, round-trip acc)
```

## Running Notebooks

```bash
jupyter notebook   # or: jupyter lab
```

Each notebook runs cell-by-cell from top to bottom. Only the **Configuration** cell needs to be changed per run.

## Key Notebooks

### `preprocessing.ipynb` (project root)
Converts raw model predictions → `analysis_{SCALE}/{MODEL}.txt`.

**Config cell variables:**
- `SCALE = "50k"` or `"480k"`
- `MODEL = "MT"` | `"MG"` | `"GR"` | `"CF"`

Derives all file paths from these two variables. Runs LocalMapper in batched GPU mode (`CHUNK_SIZE=64`) with SMILES pre-validation to avoid DGL NoneType errors.

### `round_trip_preprocessing.ipynb` (project root)
Combines LocalTransform forward predictions + retro prediction pairs → `analysis_{SCALE}/round_trip_{SCALE}/{MODEL}_ROUND.txt`.

**Config cell variables:** `SCALE`, `MODEL` (same as above).

Input paths computed automatically:
- `prediction_{SCALE}/round_trip_LT_{SCALE}/LocalTransform_mix_{MODEL}.txt` (50k)
- `prediction_{SCALE}/round_trip_LT/LocalTransform_mix_{MODEL}.txt` (480k)

### `analysis_50k/result_50k.ipynb` and `analysis_480k/result_480k.ipynb`
No configuration needed. Reads files relative to the notebook location (`MT.txt`, `round_trip_50k/MT_ROUND.txt`, `../dataset_50k/splitdata_without_mapping/train.txt`, etc.).

Computes three metrics:
1. Exact-match accuracy (Top-1 to Top-10)
2. Template distribution (ID / test / OOD / Invalid)
3. Round-trip accuracy

### `dataset_*/datasplit_*.ipynb`
Regenerates train/valid/test splits from `data_*.txt`.

## Data Format

### Input `dataset_*/data_*.txt`
CSV: `reaction_with_mapping, reaction, reaction_template`

### Input `dataset_*/test_*.txt`
CSV, no header: `product, reactants` — the test set ground truth.

### Input `prediction_50k/`
| File | Format |
|------|--------|
| `MT_output.txt` | Space-separated SMILES, one prediction per line, 10 lines per sample |
| `MG_output.txt` | Block format: header line + numbered prediction lines, blank line between samples |
| `GR_output.txt` | CSV: `'atom_mapped_reactants', prediction` — groups of 10 per sample |
| `CF_output.pickle` | Pandas DataFrame: `original_smiles, prediction_0..9, log_likelihood_0..9` |

For 480k, CF uses `CF_output.txt` (same columns as pickle, but CSV format).

### Output `analysis_*/{MODEL}.txt`
CSV with header: `product, reactants, prediction, prediction_success, template`
- `prediction_success`: `true` / `false` / `nopred`
- `template`: SMARTS string or `NoTemplate`
- 10 rows per test molecule

### Output `analysis_*/round_trip_*/{MODEL}_ROUND.txt`
CSV with header: `product, prediction, round_trip_prediction, round_trip_prediction_success`

## Dataset Split Indices

| Scale | train/valid | valid/test |
|-------|-------------|------------|
| 50k   | 39,982      | 44,998     |
| 480k  | 383,784     | 430,303    |

Lines sorted by template frequency (descending), then lexicographically by template.

## Model Abbreviations

| Key | Model |
|-----|-------|
| MT  | Molecular Transformer |
| CF  | Chemformer |
| GR  | Graph Retrosynthesis (RetroXpert) |
| MG  | MEGAN |
| LR  | LocalRetro (baseline) |

## LocalMapper Notes

- Requires NumPy 1.x — use the `localmapper` conda environment, not base
- Kernel must be set to `anaconda3/envs/localmapper` in Jupyter
- `CHUNK_SIZE=64` avoids CUDA OOM; SMILES are pre-validated with `is_valid_smiles()` before batching to prevent DGL `NoneType` batch errors
- On GPU: roughly 15–40 min for 50k, several hours for 480k

## Key Dependencies

```bash
pip install pandas rdkit localmapper torch tqdm
```
