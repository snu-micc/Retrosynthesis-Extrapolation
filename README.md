# Assessing the Extrapolation Capability of Template-free Retrosynthesis Models

This repository provides the code and data to reproduce all results in the paper
*"Assessing the Extrapolation Capability of Template-free Retrosynthesis Models"*.

---


## Reproducibility

### Environment

```bash
conda create -n retro python=3.9
conda activate retro
pip install pandas rdkit localmapper torch tqdm
```

---

### Data source

Raw reactions come from the **Lowe USPTO dataset** (Daniel Lowe, *PhD thesis*, University of Cambridge, 2012).
Atom mapping was added with [LocalMapper](https://github.com/kaist-amsg/LocalMapper).

The two scales studied are:
- **50k** — 5,018 test reactions (train cut 39,982 / valid cut 44,998 by template frequency)
- **480k** — 48,730 test reactions (train cut 383,784 / valid cut 430,303)

To regenerate the train/valid/test split from raw data, run `datasplit_50k.ipynb` or
`datasplit_480k.ipynb` inside the corresponding `dataset_*/` folder.

Additionally, the dataset is available at https://doi.org/10.6084/m9.figshare.30843134.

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

### Step 1. Preprocess predictions

Open `preprocessing.ipynb` at the project root and set the two variables at the top of the
**Configuration** cell:

```python
SCALE = "50k"   # "50k" or "480k"
MODEL = "MT"    # "MT" | "MG" | "GR" | "CF"
```

Run all cells. The output is saved to `analysis_{SCALE}/{MODEL}.txt`.

Repeat for every `MODEL` × `SCALE` combination (8 runs total).

- Reads the raw model output from `prediction_{SCALE}/` and the ground-truth from `dataset_{SCALE}/test_{SCALE}.txt`
- Normalizes predictions to canonical SMILES, pads to exactly 10 predictions per sample
- Runs [LocalMapper](https://github.com/kaist-amsg/LocalMapper) on each `prediction >> product` pair to extract a reaction template
- Writes `product, reactants, prediction, prediction_success, template` to `analysis_{SCALE}/{MODEL}.txt`

---

### Step 2. Preprocess round-trip data 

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

### Step 3. Run analysis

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



