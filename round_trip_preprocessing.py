#!/usr/bin/env python3


import argparse
import csv
from pathlib import Path

try:
    from rdkit import Chem
except ImportError:
    Chem = None


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale", choices=["50k", "480k"], required=True, help="Dataset scale")
    p.add_argument("--model", choices=["GR", "MT", "MG", "CF"], required=True, help="Retrosynthesis model")
    return p.parse_args()


# ── Utilities ─────────────────────────────────────────────────────────────────

def canonicalize_smiles(smiles: str) -> str:
    smiles = (smiles or "").strip()
    if not smiles or Chem is None:
        return smiles
    try:
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol, canonical=True) if mol else smiles
    except Exception:
        return smiles


def normalize_text(text) -> str:
    return ("" if text is None else str(text)).strip().strip('"').strip("'")


def normalize_prediction(text) -> str:
    t = normalize_text(text)
    return t if t else "Nopred"


def compute_success(product: str, round_trip_prediction: str) -> str:
    if round_trip_prediction == "Nopred":
        return "false"
    return "true" if canonicalize_smiles(product) == canonicalize_smiles(round_trip_prediction) else "false"


# ── Readers ───────────────────────────────────────────────────────────────────

def read_localtransform_first_predictions(path: str) -> list[str]:
    preds = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = [p.strip() for p in line.split("\t") if p.strip()]
            if not parts:
                continue
            if parts[0].isdigit():
                parts = parts[1:]
            if not parts:
                continue
            candidate = parts[0]
            smiles = candidate.rsplit(",", 1)[0].strip() if "," in candidate else candidate.strip()
            preds.append(normalize_prediction(smiles))
    return preds


def _looks_like_header(row: list) -> bool:
    header_words = {"product", "prediction", "reactants", "round_trip_prediction"}
    return any(normalize_text(x).lower() in header_words for x in row)


def read_base_pairs(path: str, order: str = "prediction_product") -> list[tuple[str, str]]:
    rows = []
    with open(path, "r", encoding="utf-8", newline="") as f:
        sample  = f.read(2048); f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        all_rows= list(csv.reader(f, dialect))

    if not all_rows:
        return rows

    first = all_rows[0]
    if _looks_like_header(first):
        header = [normalize_text(x) for x in first]
        idx    = {name: i for i, name in enumerate(header)}
        for row in all_rows[1:]:
            if not row:
                continue
            product    = normalize_text(row[idx["product"]])    if idx.get("product")    is not None else ""
            prediction = normalize_prediction(row[idx["prediction"]]) if idx.get("prediction") is not None else "Nopred"
            rows.append((product, prediction))
        return rows

    for row in all_rows:
        if not row or len(row) < 2:
            continue
        a, b = normalize_text(row[0]), normalize_text(row[1])
        if order == "prediction_product":
            rows.append((b, normalize_prediction(a)))
        else:
            rows.append((a, normalize_prediction(b)))
    return rows


# ── Entry point ───────────────────────────────────────────────────────────────

def main():
    args  = parse_args()
    scale = args.scale
    model = args.model

    lt_dir = f"round_trip_LT_{scale}" if scale == "50k" else "round_trip_LT"

    lt_file     = f"prediction_{scale}/{lt_dir}/LocalTransform_mix_{model}.txt"
    base_file   = f"dataset_{scale}/round_trip_{scale}/{model}_ROUND_without_mapping.txt"
    output_file = f"analysis_{scale}/round_trip_{scale}/{model}_ROUND.txt"

    Path(output_file).parent.mkdir(parents=True, exist_ok=True)

    print(f"Scale: {scale} | Model: {model}")
    print(f"  LocalTransform : {lt_file}")
    print(f"  Base file      : {base_file}")
    print(f"  Output         : {output_file}")

    round_trip_preds = read_localtransform_first_predictions(lt_file)
    base_rows        = read_base_pairs(base_file, order="prediction_product")

    print(f"Round-trip predictions : {len(round_trip_preds)}")
    print(f"Base rows              : {len(base_rows)}")

    n = min(len(round_trip_preds), len(base_rows))
    if len(round_trip_preds) != len(base_rows):
        print(f"Warning: length mismatch. Using first {n} rows.")

    with open(output_file, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["product", "prediction", "round_trip_prediction", "round_trip_prediction_success"])
        for i in range(n):
            product, prediction = base_rows[i]
            rt_pred  = normalize_prediction(round_trip_preds[i])
            success  = compute_success(product, rt_pred)
            writer.writerow([product, prediction, rt_pred, success])

    print(f"Saved: {output_file}")


if __name__ == "__main__":
    main()
