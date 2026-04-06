#!/usr/bin/env python3

import argparse
import csv
import pickle
from collections import defaultdict, deque
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from tqdm.auto import tqdm
import torch
from localmapper import localmapper

RDLogger.DisableLog("rdApp.*")

NO_PRED = "Nopred"
NO_TEMPLATE = "NoTemplate"
MAPPER = None


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale",  choices=["50k", "480k"], required=True, help="Dataset scale")
    p.add_argument("--model",  choices=["MT", "MG", "GR", "CF"], required=True, help="Retrosynthesis model")
    p.add_argument("--device", default="cuda", help="cpu or cuda (default: cuda)")
    p.add_argument("--chunk-size", type=int, default=64, help="LocalMapper batch size (default: 64)")
    p.add_argument("--top-k",  type=int, default=10, help="Number of predictions per sample (default: 10)")
    return p.parse_args()


# ── SMILES utilities ──────────────────────────────────────────────────────────

def canonicalize_smiles(smiles: str) -> str:
    smiles = (smiles or "").strip().replace(" ", "")
    if not smiles or smiles.lower() == "nopred":
        return NO_PRED
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(mol, canonical=True)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, canonical=True)


def canonicalize_mapped_smiles(smiles: str) -> str:
    smiles = (smiles or "").strip().strip("'").strip('"')
    if not smiles:
        return ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(mol, canonical=True)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, canonical=True)


def normalize_prediction(pred: str) -> str:
    pred = ("" if pred is None else str(pred)).strip().replace(" ", "")
    if not pred or pred.lower() in {"nan", "none", "nopred"}:
        return NO_PRED
    return pred


def is_valid_smiles(smiles: str) -> bool:
    if not smiles or smiles == NO_PRED:
        return False
    return Chem.MolFromSmiles(smiles) is not None


# ── Test file ─────────────────────────────────────────────────────────────────

def read_test_file(test_path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(test_path, header=None, names=["product", "reactants"])
    df["product"]      = df["product"].astype(str).str.strip()
    df["reactants"]    = df["reactants"].astype(str).str.strip()
    df["product_can"]  = df["product"].map(canonicalize_smiles)
    df["reactants_can"]= df["reactants"].map(canonicalize_smiles)
    df["sample_index"] = range(len(df))
    return df


# ── LocalMapper ───────────────────────────────────────────────────────────────

def get_mapper(device: str = "cpu"):
    global MAPPER
    if MAPPER is None:
        chosen = device
        if chosen == "cuda" and not torch.cuda.is_available():
            print("CUDA not available. Falling back to CPU.")
            chosen = "cpu"
        try:
            MAPPER = localmapper(device=chosen)
        except TypeError:
            MAPPER = localmapper()
        print(f"LocalMapper ready on: {chosen}")
    return MAPPER


# ── Model-specific parsers ────────────────────────────────────────────────────

def build_mt_dataframe(test_path, pred_path, top_k=10) -> pd.DataFrame:
    test_df = read_test_file(test_path)
    preds = [normalize_prediction(l) for l in Path(pred_path).read_text(encoding="utf-8").splitlines()]
    needed = len(test_df) * top_k
    preds = (preds + [NO_PRED] * needed)[:needed]

    rows = []
    for i, row in test_df.iterrows():
        chunk = preds[i * top_k:(i + 1) * top_k]
        for rank, pred in enumerate(chunk, 1):
            rows.append({"sample_index": int(row["sample_index"]), "rank": rank,
                         "product": row["product"], "reactants": row["reactants"], "prediction": pred})
    return pd.DataFrame(rows)


def _parse_mg_header(line: str) -> dict:
    parts = line.strip().split(maxsplit=3)
    if len(parts) != 4:
        raise ValueError(f"Cannot parse MG header: {line}")
    return {"original_sample_id": parts[0], "input_mapped": parts[1],
            "truth_raw": parts[2], "truth_mapped": parts[3]}


def _parse_mg_pred_line(line: str) -> dict:
    parts = line.strip().split(maxsplit=3)
    if len(parts) < 3:
        raise ValueError(f"Cannot parse MG prediction line: {line}")
    return {"rank": int(parts[0]) + 1, "prediction_mapped": parts[1], "prediction": parts[2]}


def build_mg_dataframe(test_path, mg_output_path, top_k=10) -> pd.DataFrame:
    test_df = read_test_file(test_path)
    blocks  = Path(mg_output_path).read_text(encoding="utf-8").strip().split("\n\n")

    parsed_rows = []
    for bi, block in enumerate(blocks):
        lines = [l.strip() for l in block.splitlines() if l.strip()]
        if not lines:
            continue
        header = _parse_mg_header(lines[0])
        preds  = []
        for line in lines[1:]:
            try:
                preds.append(_parse_mg_pred_line(line))
            except Exception:
                continue
        preds = sorted(preds, key=lambda x: x["rank"])[:top_k]
        for pred in preds:
            parsed_rows.append({
                "mg_block_index": bi,
                **header,
                "rank": pred["rank"],
                "prediction": normalize_prediction(pred["prediction"]),
                "prediction_mapped": pred["prediction_mapped"],
                "mg_truth_can": canonicalize_smiles(header["truth_raw"]),
                "mg_input_can": canonicalize_mapped_smiles(header["input_mapped"]),
            })

    mg_df    = pd.DataFrame(parsed_rows)
    block_meta = (mg_df[["mg_block_index", "original_sample_id", "input_mapped",
                          "truth_raw", "truth_mapped", "mg_truth_can", "mg_input_can"]]
                  .drop_duplicates("mg_block_index").sort_values("mg_block_index").reset_index(drop=True))

    used, matches = set(), []
    for _, row in block_meta.iterrows():
        candidates = test_df[(test_df["reactants_can"] == row["mg_truth_can"]) &
                             (~test_df["sample_index"].isin(used))]
        chosen = None
        if len(candidates) == 1:
            chosen = candidates.iloc[0]
        elif len(candidates) > 1:
            prod_cand = candidates[candidates["product_can"] == row["mg_input_can"]]
            chosen = prod_cand.iloc[0] if len(prod_cand) else candidates.iloc[0]
        else:
            prod_only = test_df[(test_df["product_can"] == row["mg_input_can"]) &
                                (~test_df["sample_index"].isin(used))]
            if len(prod_only):
                chosen = prod_only.iloc[0]
        if chosen is None:
            raise ValueError(f"Could not match MG block {row['mg_block_index']} to test.txt")
        used.add(int(chosen["sample_index"]))
        matches.append({"mg_block_index": int(row["mg_block_index"]),
                        "sample_index": int(chosen["sample_index"]),
                        "product": chosen["product"], "reactants": chosen["reactants"]})

    out = mg_df.merge(pd.DataFrame(matches), on="mg_block_index", how="left")

    out_frames = []
    for sample_index, group in out.groupby("sample_index", sort=True):
        group   = group.sort_values("rank").copy()
        base    = group.iloc[0].to_dict()
        existing= set(group["rank"].astype(int))
        missing = [dict(base, rank=r, prediction=NO_PRED, prediction_mapped="")
                   for r in range(1, top_k + 1) if r not in existing]
        if missing:
            group = pd.concat([group, pd.DataFrame(missing)], ignore_index=True)
        out_frames.append(group.sort_values("rank"))
    return pd.concat(out_frames, ignore_index=True)


def build_gr_dataframe(test_path, gr_output_path, top_k=10) -> pd.DataFrame:
    test_df = read_test_file(test_path)
    groups, current_key, current_preds = [], None, []

    with open(gr_output_path, newline="", encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) < 2:
                continue
            mapped_reactants = row[0].strip().strip("'").strip('"')
            prediction       = normalize_prediction(row[1])
            if current_key is None:
                current_key = mapped_reactants
            if mapped_reactants != current_key:
                groups.append({"mapped_reactants": current_key,
                               "reactants_can": canonicalize_mapped_smiles(current_key),
                               "predictions": current_preds[:top_k]})
                current_key, current_preds = mapped_reactants, []
            current_preds.append(prediction)
    if current_key is not None:
        groups.append({"mapped_reactants": current_key,
                       "reactants_can": canonicalize_mapped_smiles(current_key),
                       "predictions": current_preds[:top_k]})

    reactant_to_indices = defaultdict(deque)
    for idx, row in test_df.iterrows():
        reactant_to_indices[row["reactants_can"]].append(idx)

    matched_rows = []
    for group in groups:
        candidates = reactant_to_indices[group["reactants_can"]]
        if not candidates:
            raise ValueError(f"No match in test.txt for: {group['reactants_can']}")
        matched_rows.append(test_df.iloc[candidates.popleft()])

    records = []
    for matched, group in zip(matched_rows, groups):
        preds = (group["predictions"] + [NO_PRED] * top_k)[:top_k]
        for rank, pred in enumerate(preds, 1):
            records.append({"sample_index": int(matched["sample_index"]), "rank": rank,
                            "product": matched["product"], "reactants": matched["reactants"],
                            "prediction": pred})
    return pd.DataFrame(records)


def _load_cf_pickle_compat(path):
    from pandas._libs.internals import BlockPlacement
    import pandas.core.internals.blocks as pd_blocks
    orig = pd_blocks.new_block

    def compat_new_block(values, placement, ndim, refs=None):
        if not isinstance(placement, BlockPlacement):
            placement = BlockPlacement(placement)
        return orig(values, placement=placement, ndim=ndim, refs=refs)

    pd_blocks.new_block = compat_new_block
    try:
        with open(path, "rb") as f:
            return pickle.load(f)
    finally:
        pd_blocks.new_block = orig


def build_cf_dataframe(test_path, cf_pickle_path, top_k=10) -> pd.DataFrame:
    test_df = read_test_file(test_path)
    cf_df   = _load_cf_pickle_compat(cf_pickle_path)
    if len(cf_df) != len(test_df):
        raise ValueError("CF_output.pickle and test.txt must have the same number of samples.")
    rows = []
    for i, row in cf_df.iterrows():
        for k in range(top_k):
            rows.append({"sample_index": int(test_df.at[i, "sample_index"]), "rank": k + 1,
                         "product": test_df.at[i, "product"], "reactants": test_df.at[i, "reactants"],
                         "prediction": normalize_prediction(row.get(f"prediction_{k}", NO_PRED))})
    return pd.DataFrame(rows)


def build_cf_txt_dataframe(test_path, cf_txt_path, top_k=10) -> pd.DataFrame:
    test_df = read_test_file(test_path)
    cf_df   = pd.read_csv(cf_txt_path)
    if "original_smiles" not in cf_df.columns:
        raise ValueError("CF_output.txt must have an 'original_smiles' column.")
    if len(cf_df) != len(test_df):
        raise ValueError("CF_output.txt and test.txt must have the same number of samples.")
    rows = []
    for i, row in cf_df.iterrows():
        for k in range(top_k):
            rows.append({"sample_index": int(test_df.at[i, "sample_index"]), "rank": k + 1,
                         "product": test_df.at[i, "product"], "reactants": test_df.at[i, "reactants"],
                         "prediction": normalize_prediction(row.get(f"prediction_{k}", NO_PRED))})
    return pd.DataFrame(rows)


# ── LocalMapper annotation ────────────────────────────────────────────────────

def annotate_templates_and_success(df: pd.DataFrame, device="cpu", chunk_size=64) -> pd.DataFrame:
    df     = df.copy()
    mapper = get_mapper(device)

    rxn_to_indices = defaultdict(list)
    for idx, row in df.iterrows():
        pred, product = normalize_prediction(row["prediction"]), str(row["product"]).strip()
        if pred != NO_PRED and is_valid_smiles(pred) and is_valid_smiles(product):
            rxn_to_indices[f"{pred}>>{product}"].append(idx)

    unique_rxns     = list(rxn_to_indices)
    rxn_to_template = {rxn: NO_TEMPLATE for rxn in unique_rxns}

    with tqdm(total=len(unique_rxns), desc="LocalMapper", unit="rxn") as pbar:
        for start in range(0, len(unique_rxns), chunk_size):
            chunk = unique_rxns[start:start + chunk_size]
            try:
                results = mapper.get_atom_map(chunk, return_dict=True)
                if not isinstance(results, list):
                    results = [results]
                for rxn, result in zip(chunk, results):
                    if isinstance(result, dict):
                        rxn_to_template[rxn] = result.get("template") or NO_TEMPLATE
            except Exception as e:
                pbar.write(f"Batch failed ({e}). Falling back to individual calls.")
                for rxn in chunk:
                    try:
                        result = mapper.get_atom_map(rxn, return_dict=True)
                        rxn_to_template[rxn] = result.get("template") or NO_TEMPLATE if isinstance(result, dict) else NO_TEMPLATE
                    except Exception:
                        rxn_to_template[rxn] = NO_TEMPLATE
            pbar.update(len(chunk))

    reactants_can_cache, pred_can_cache = {}, {}
    templates, success = [], []

    for _, row in df.iterrows():
        pred     = normalize_prediction(row["prediction"])
        product  = str(row["product"]).strip()
        reactants= str(row["reactants"]).strip()

        if pred == NO_PRED:
            templates.append(NO_TEMPLATE); success.append("nopred"); continue

        template = rxn_to_template.get(f"{pred}>>{product}", NO_TEMPLATE)
        if template == NO_TEMPLATE:
            templates.append(NO_TEMPLATE); success.append("nopred"); continue

        if pred not in pred_can_cache:
            pred_can_cache[pred] = canonicalize_smiles(pred)
        if reactants not in reactants_can_cache:
            reactants_can_cache[reactants] = canonicalize_smiles(reactants)

        templates.append(template)
        success.append("true" if pred_can_cache[pred] == reactants_can_cache[reactants] else "false")

    df["prediction"]         = df["prediction"].map(normalize_prediction)
    df["prediction_success"] = success
    df["template"]           = templates
    return df[["product", "reactants", "prediction", "prediction_success", "template"]]


# ── Entry point ───────────────────────────────────────────────────────────────

def main():
    args = parse_args()
    scale, model = args.scale, args.model

    test_file   = f"dataset_{scale}/test_{scale}.txt"
    pred_dir    = f"prediction_{scale}"
    output_dir  = f"analysis_{scale}"
    output_file = f"{output_dir}/{model}.txt"

    Path(output_dir).mkdir(parents=True, exist_ok=True)

    print(f"Scale: {scale} | Model: {model} | Device: {args.device}")

    if model == "MT":
        base_df = build_mt_dataframe(test_file, f"{pred_dir}/MT_output.txt", args.top_k)
    elif model == "MG":
        base_df = build_mg_dataframe(test_file, f"{pred_dir}/MG_output.txt", args.top_k)
    elif model == "GR":
        base_df = build_gr_dataframe(test_file, f"{pred_dir}/GR_output.txt", args.top_k)
    elif model == "CF":
        if scale == "50k":
            base_df = build_cf_dataframe(test_file, f"{pred_dir}/CF_output.pickle", args.top_k)
        else:
            base_df = build_cf_txt_dataframe(test_file, f"{pred_dir}/CF_output.txt", args.top_k)

    print(f"Base rows: {len(base_df)}")

    out_df = annotate_templates_and_success(base_df, device=args.device, chunk_size=args.chunk_size)
    out_df.to_csv(output_file, index=False)

    print(f"\nSaved: {output_file}")
    print(out_df["prediction_success"].value_counts(dropna=False).to_string())


if __name__ == "__main__":
    main()
