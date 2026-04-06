#!/usr/bin/env python3


import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from tqdm.auto import tqdm
import torch

RDLogger.DisableLog("rdApp.*")

ALL_MODELS = ["MT", "MG", "GR", "CF"]
MAPPER = None


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale",  choices=["50k", "480k"], required=True)
    p.add_argument("--model",  choices=ALL_MODELS, nargs="+", metavar="MODEL")
    p.add_argument("--with-mapping", action="store_true")
    p.add_argument("--device",     default="cuda")
    p.add_argument("--chunk-size", type=int, default=64)
    return p.parse_args()


# ── Template sets ─────────────────────────────────────────────────────────────

def load_template_set(path: str) -> set:
    templates = set()
    with open(path, encoding="utf-8") as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 3:
                templates.add(parts[2].strip())
    return templates


# ── Row selection ─────────────────────────────────────────────────────────────

def select_rows(df: pd.DataFrame, train_templates: set, valid_templates: set) -> pd.DataFrame:

    mask_true = df["prediction_success"] == "true"
    mask_ood  = (
        (df["prediction_success"] == "false") &
        (~df["template"].isin(train_templates)) &
        (~df["template"].isin(valid_templates))
    )
    return df[mask_true | mask_ood].copy()


# ── LocalMapper atom mapping ──────────────────────────────────────────────────

def get_mapper(device: str):
    global MAPPER
    if MAPPER is None:
        from localmapper import localmapper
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


def get_atom_mapped_reactions(rxn_list: list[str], device: str, chunk_size: int) -> list[str]:

    mapper  = get_mapper(device)
    results = [""] * len(rxn_list)

    with tqdm(total=len(rxn_list), desc="LocalMapper (atom mapping)", unit="rxn") as pbar:
        for start in range(0, len(rxn_list), chunk_size):
            chunk = rxn_list[start:start + chunk_size]
            try:
                mapped = mapper.get_atom_map(chunk, return_dict=False)
                if not isinstance(mapped, list):
                    mapped = [mapped]
                for i, m in enumerate(mapped):
                    results[start + i] = m if isinstance(m, str) and m else chunk[i]
            except Exception as e:
                tqdm.write(f"Batch failed ({e}). Falling back to individual calls.")
                for i, rxn in enumerate(chunk):
                    try:
                        m = mapper.get_atom_map(rxn, return_dict=False)
                        results[start + i] = m if isinstance(m, str) and m else rxn
                    except Exception:
                        results[start + i] = rxn
            pbar.update(len(chunk))

    return results


# ── Entry point ───────────────────────────────────────────────────────────────

def process_model(scale: str, model: str, with_mapping: bool, device: str, chunk_size: int):
    analysis_path = f"analysis_{scale}/{model}.txt"
    out_dir       = Path(f"dataset_{scale}/round_trip_{scale}")
    out_dir.mkdir(parents=True, exist_ok=True)

    out_without = out_dir / f"{model}_ROUND_without_mapping.txt"
    out_with    = out_dir / f"{model}_ROUND_with_mapping.txt"

    # Load analysis
    df = pd.read_csv(analysis_path)

    # Load template sets
    train_templates = load_template_set(f"dataset_{scale}/splitdata_without_mapping/train.txt")
    valid_templates = load_template_set(f"dataset_{scale}/splitdata_without_mapping/valid.txt")

    # Select rows
    selected = select_rows(df, train_templates, valid_templates)

    true_cnt  = (selected["prediction_success"] == "true").sum()
    false_cnt = (selected["prediction_success"] == "false").sum()
    print(f"  [{model}] : {len(selected):,}  (true={true_cnt:,}, false(OOD)={false_cnt:,})")

    # Write _without_mapping.txt  (no header, prediction,product)
    selected[["prediction", "product"]].to_csv(out_without, index=False, header=False)
    print(f"  [{model}] : {out_without}")

    # Write _with_mapping.txt  (atom-mapped, one reaction per line)
    if with_mapping:
        rxn_list = (selected["prediction"] + ">>" + selected["product"]).tolist()
        mapped   = get_atom_mapped_reactions(rxn_list, device, chunk_size)
        out_with.write_text("\n".join(mapped) + "\n", encoding="utf-8")
        print(f"  [{model}]: {out_with}")


def main():
    args   = parse_args()
    scale  = args.scale
    models = args.model if args.model else ALL_MODELS

    print(f"Scale: {scale} | Models: {models} | with_mapping: {args.with_mapping}")
    print()

    for model in models:
        process_model(scale, model, args.with_mapping, args.device, args.chunk_size)
        print()


if __name__ == "__main__":
    main()
