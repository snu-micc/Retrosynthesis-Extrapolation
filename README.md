# Assessing the Extrapolation Capability of Template-free Retrosynthesis Models

This repository provides the code and data to reproduce all results in the paper
*"Assessing the Extrapolation Capability of Template-free Retrosynthesis Models"*.

---

## Repository layout

```
.
├── dataset_50k/                      # 50k dataset
│   ├── data_50k.txt                  # raw reaction data (reaction_with_mapping, reaction, reaction_template)
│   ├── datasplit_50k.ipynb           # splits data_50k.txt into train/valid/test
│   ├── test_50k.txt                  # test set used as ground-truth (product, reactants)
│   ├── splitdata_with_mapping/       # train.txt / valid.txt / test.txt (with atom mapping)
│   ├── splitdata_without_mapping/    # train.txt / valid.txt / test.txt (without atom mapping)
│   └── round_trip_50k/               # reactant inputs prepared for LocalTransform forward prediction
│       ├── MT_ROUND_without_mapping.txt  
│       ├── MT_ROUND_with_mapping.txt     
│       └── … (CF, GR, MG)
│
├── dataset_480k/                     # 480k dataset (same structure as 50k)
│
├── prediction_50k/                   # raw model output for 50k test set
│   ├── MT_output.txt                
│   ├── MG_output.txt                
│   ├── GR_output.txt                 
│   ├── CF_output.pickle             
│   └── round_trip_LT_50k/            
│       ├── LocalTransform_mix_MT.txt
│       └── … (CF, GR, MG)
│
├── prediction_480k/                  # raw model output for 480k test set (same structure)
│   ├── MT_output.txt
│   ├── MG_output.txt
│   ├── GR_output.txt
│   ├── CF_output.txt                 
│   └── round_trip_LT/
│       └── LocalTransform_mix_{MT,CF,GR,MG}.txt
│
├── preprocessing.ipynb               # Step 1 → produces analysis_*/MT.txt, CF.txt, MG.txt, GR.txt
├── round_trip_preprocessing.ipynb    # Step 2 → produces analysis_*/round_trip_*/{MODEL}_ROUND.txt
│
├── analysis_50k/                     # analysis outputs for 50k
│   ├── MT.txt / CF.txt / GR.txt / MG.txt / LR.txt   # preprocessed prediction files
│   ├── template_distribution_*.txt   # cumulative top-k template label counts
│   ├── result_50k.ipynb              # Step 3: exact-match acc + template dist + round-trip acc
│   └── round_trip_50k/
│       ├── MT_ROUND.txt / CF_ROUND.txt / GR_ROUND.txt / MG_ROUND.txt
│
└── analysis_480k/                    # analysis outputs for 480k (same structure)
```

---

## Reproducibility

### Environment

```bash
conda create -n retro python=3.9
conda activate retro
pip install pandas rdkit localmapper torch tqdm
```

> **Note:** `localmapper` requires NumPy 1.x. If you have NumPy 2.x installed,
> use a dedicated conda environment: `conda install numpy=1`.

---

### Data source

Raw reactions come from the **Lowe USPTO dataset** (Daniel Lowe, *PhD thesis*, University of Cambridge, 2012).
Atom mapping was added with [LocalMapper](https://github.com/kaist-amsg/LocalMapper).

The two scales studied are:
- **50k** — 5,018 test reactions (train cut 39,982 / valid cut 44,998 by template frequency)
- **480k** — 48,730 test reactions (train cut 383,784 / valid cut 430,303)

To regenerate the train/valid/test split from raw data, run `datasplit_50k.ipynb` or
`datasplit_480k.ipynb` inside the corresponding `dataset_*/` folder.

---

### Model inference

Obtain the raw model predictions by running inference with each model.
The commands below reproduce `prediction_*/` from the test sets.

| Model | Key | Repository |
|-------|-----|-----------|
| Molecular Transformer | MT | [pschwllr/MolecularTransformer](https://github.com/pschwllr/MolecularTransformer) | 
| MEGAN | MG | [molecule-one/megan](https://github.com/molecule-one/megan) |
| Graph Retrosynthesis | GR | [uta-smile/RetroXpert](https://github.com/uta-smile/RetroXpert) | 
| Chemformer | CF | [MolecularAI/Chemformer](https://github.com/MolecularAI/Chemformer) |
| LocalRetro | LR | [kaist-amsg/LocalRetro](https://github.com/kaist-amsg/LocalRetro) | 


**Round-trip forward prediction with LocalTransform:**

After obtaining retrosynthesis predictions, the predicted reactants(with OOD template) for each
test molecule are fed to [LocalTransform](https://github.com/kaist-amsg/LocalTransform)
as forward reaction inputs. The output is saved to
`prediction_*/round_trip_LT*/LocalTransform_mix_{MODEL}.txt`.

---

### Step 1 — Preprocess predictions → `analysis_*/MODEL.txt`

Open `preprocessing.ipynb` at the project root and set the two variables at the top of the
**Configuration** cell:

```python
SCALE = "50k"   # "50k" or "480k"
MODEL = "MT"    # "MT" | "MG" | "GR" | "CF"
```

Run all cells. The output is saved to `analysis_{SCALE}/{MODEL}.txt`.

Repeat for every `MODEL` × `SCALE` combination (8 runs total).

**What this notebook does:**
- Reads the raw model output from `prediction_{SCALE}/` and the ground-truth from `dataset_{SCALE}/test_{SCALE}.txt`
- Normalises predictions to canonical SMILES, pads to exactly 10 predictions per sample
- Runs [LocalMapper](https://github.com/kaist-amsg/LocalMapper) on each `prediction >> product` pair to extract a reaction template
- Writes `product, reactants, prediction, prediction_success, template` to `analysis_{SCALE}/{MODEL}.txt`

---

### Step 2 — Preprocess round-trip data → `analysis_*/round_trip_*/{MODEL}_ROUND.txt`

Open `round_trip_preprocessing.ipynb` and set:

```python
SCALE = "50k"   # "50k" or "480k"
MODEL = "GR"    # "GR" | "MT" | "MG" | "CF"
```

Run all cells. The output is saved to `analysis_{SCALE}/round_trip_{SCALE}/{MODEL}_ROUND.txt`.

Repeat for all 8 `MODEL` × `SCALE` combinations.

**Inputs used:**
- `prediction_{SCALE}/round_trip_LT*/LocalTransform_mix_{MODEL}.txt` — LocalTransform forward predictions
- `dataset_{SCALE}/round_trip_{SCALE}/{MODEL}_ROUND_without_mapping.txt` — (prediction, product) pairs

**Output columns:** `product, prediction, round_trip_prediction, round_trip_prediction_success`

---

### Step 3 — Run analysis

Open `analysis_50k/result_50k.ipynb` (or `analysis_480k/result_480k.ipynb`) and run all cells.
The notebook is self-contained and requires no configuration changes.

Three metrics are computed:

1. **Exact-match accuracy (Top-1 to Top-10)** — whether the correct reactants appear among
   the top-k predictions.

2. **Template distribution** — each prediction's extracted template is labelled:
   - `ID` — template seen in the training split
   - `test` — template seen only in the test/validation split
   - `OOD` — template not seen in any split
   - `Invalid` — prediction fails atom-balance check (atom counts in prediction ≥ product)

   Cumulative counts are also saved to `template_distribution_{MODEL}.txt`.

3. **Round-trip accuracy** — fraction of predictions whose forward reaction
   (run through LocalTransform) reproduces the original product molecule.

---

## Output file formats

### `analysis_*/{MODEL}.txt`

CSV with header. One row per prediction rank per test molecule (10 rows per molecule).

| Column | Type | Description |
|--------|------|-------------|
| `product` | SMILES | Target product molecule |
| `reactants` | SMILES | Ground-truth reactants |
| `prediction` | SMILES | Model prediction (`Nopred` if absent) |
| `prediction_success` | `true`/`false`/`nopred` | Whether prediction matches ground-truth |
| `template` | SMARTS | Extracted reaction template (`NoTemplate` if unavailable) |

Example:
```
product,reactants,prediction,prediction_success,template
COC(=O)c1cc2cc(OCc3ccccc3)ccc2n1S(=O)(=O)c1ccc(Cl)c(Cl)c1,COC(=O)c1cc2cc(OCc3ccccc3)ccc2[nH]1.O=S(=O)(Cl)c1ccc(Cl)c(Cl)c1,COC(=O)c1cc2cc(OCc3ccccc3)ccc2[nH]1.O=S(=O)(Cl)c1ccc(Cl)c(Cl)c1,true,[n:1].Cl-[S:2]>>[n:1]-[S:2]
COC(=O)c1cc2cc(OCc3ccccc3)ccc2n1S(=O)(=O)c1ccc(Cl)c(Cl)c1,COC(=O)c1cc2cc(OCc3ccccc3)ccc2[nH]1.O=S(=O)(Cl)c1ccc(Cl)c(Cl)c1,COC(=O)c1cc2cc(OCc3ccccc3)ccc2n1S(=O)(=O)c1ccc(Cl)c(Cl)c1.O,nopred,NoTemplate
```

### `analysis_*/round_trip_*/{MODEL}_ROUND.txt`

CSV with header. One row per prediction rank per test molecule.

| Column | Type | Description |
|--------|------|-------------|
| `product` | SMILES | Original target product |
| `prediction` | SMILES | Retrosynthesis prediction |
| `round_trip_prediction` | SMILES | Forward-reaction product predicted by LocalTransform |
| `round_trip_prediction_success` | `true`/`false` | Whether round-trip reproduces the product |

### `analysis_*/template_distribution_{MODEL}.txt`

Plain text. Cumulative label counts at each Top-k rank.

```
Top-1 :
  ID: 4182
  Invalid: 36558
  OOD: 1060
  test: 22
  Total: 41822
Top-2 :
  ...
```

### `dataset_*/data_*.txt` / `splitdata_*/`

CSV with header. Three columns: `reaction_with_mapping, reaction, reaction_template`.

---

## Dependencies

| Package | Purpose |
|---------|---------|
| `rdkit` | SMILES canonicalisation, atom-balance check |
| `localmapper` | Atom mapping + reaction template extraction |
| `pandas` | Data handling |
| `torch` | LocalMapper GPU acceleration |
| `tqdm` | Progress bars |

Install all at once:

```bash
pip install pandas rdkit localmapper torch tqdm
```
