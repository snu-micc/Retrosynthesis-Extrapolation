#!/usr/bin/env python3
"""
Evaluate retrosynthesis results with the same computation logic used in evaluate.ipynb.

This script computes:
1. Exact-match accuracy
2. Template distribution 
3. Round-trip accuracy 
"""

import argparse
from collections import defaultdict, OrderedDict
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
RDLogger.logger().setLevel(RDLogger.CRITICAL)


ALL_MODELS = ["MT", "CF", "GR", "MG"]
RT_N_VALUES = [1, 2, 3, 5, 10]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale", choices=["50k", "480k"], required=True, help="Dataset scale")
    p.add_argument(
        "--model",
        choices=ALL_MODELS,
        nargs="+",
        metavar="MODEL",
        help="Models to evaluate (default: all). e.g. --model MT GR CF",
    )
    p.add_argument("--top-k", type=int, default=10)
    return p.parse_args()


# ── Exact-match accuracy ──────────────────────────────────────────────────────

def read_analysis_file(path: str) -> list:
    """
    Return list of per-reaction prediction lists grouped by (product, reactants).
    This matches the logic in evaluate.ipynb.
    """
    grouped = OrderedDict()

    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            line = line.strip()
            if not line:
                continue

            product, reactants, prediction, prediction_success, template = line.split(",", 4)
            reaction_key = (product, reactants)

            if reaction_key not in grouped:
                grouped[reaction_key] = []

            grouped[reaction_key].append((prediction, prediction_success))

    return list(grouped.values())



def top_k_accuracy(samples: list, k: int) -> dict:
    total = len(samples)
    correct = {i: 0 for i in range(1, k + 1)}

    for preds in samples:
        actual = next((p for p, s in preds if s == "true"), None)
        top_preds = [p for p, _ in preds[:k]]

        for i in range(1, k + 1):
            if actual is not None and actual in top_preds[:i]:
                correct[i] += 1

    return {i: correct[i] / total for i in range(1, k + 1)}



def run_exact_match(analysis_dir: str, top_k: int, models: list):
    print("=" * 60)
    print("1. Exact-Match Accuracy")
    print("=" * 60)

    acc_rows = []
    for model in models:
        path = f"{analysis_dir}/{model}.txt"
        if not Path(path).exists():
            print(f"[{model}] file not found, skipping.")
            continue

        samples = read_analysis_file(path)
        accs = top_k_accuracy(samples, top_k)
        row = {"Model": model} | {f"Top-{i}": f"{accs[i]:.4f}" for i in range(1, top_k + 1)}
        acc_rows.append(row)

    if not acc_rows:
        print("No exact-match results available.")
        return pd.DataFrame()

    acc_df = pd.DataFrame(acc_rows).set_index("Model")
    print(acc_df.to_string())
    return acc_df


# ── Template distribution ─────────────────────────────────────────────────────

def get_atom_dict(smi: str) -> dict:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise ValueError
    counts = defaultdict(int)
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] += 1
    return counts



def is_invalid_rxn(product: str, prediction: str) -> bool:
    try:
        pred_dict = get_atom_dict(prediction)
        prod_dict = get_atom_dict(product)
    except ValueError:
        return True
    return any(pred_dict.get(a, 0) < c for a, c in prod_dict.items())



def load_template_set(path: str) -> set:
    templates = set()
    with open(path, encoding="utf-8") as f:
        next(f)  
        for line in f:
            line = line.strip()
            if not line:
                continue
            templates.add(line.split(",")[-1].strip())
    return templates



def run_template_distribution(analysis_dir: str, dataset_dir: str, top_k: int, models: list):
    print("\n" + "=" * 60)
    print("2. Template Distribution")
    print("=" * 60)

    train_templates = load_template_set(f"{dataset_dir}/splitdata_without_mapping/train.txt")
    test_templates = load_template_set(f"{dataset_dir}/splitdata_without_mapping/test.txt")
    valid_templates = load_template_set(f"{dataset_dir}/splitdata_without_mapping/valid.txt")

    for model in models:
        path = f"{analysis_dir}/{model}.txt"
        if not Path(path).exists():
            print(f"[{model}] file not found, skipping.")
            continue


        grouped = OrderedDict()

        with open(path, encoding="utf-8") as f:
            next(f) 
            for line in f:
                line = line.strip()
                if not line:
                    continue

                product, reactants, prediction, prediction_success, template = [
                    p.strip() for p in line.split(",", 4)
                ]
                reaction_key = (product, reactants)

                if is_invalid_rxn(product, prediction):
                    label = "Invalid"
                elif template in train_templates:
                    label = "ID"
                elif template in test_templates or template in valid_templates:
                    label = "test"
                else:
                    label = "OOD"

                if reaction_key not in grouped:
                    grouped[reaction_key] = []

                grouped[reaction_key].append(
                    {
                        "prediction": prediction,
                        "prediction_success": prediction_success,
                        "template": template,
                        "label": label,
                    }
                )

        label_counts = {i: defaultdict(int) for i in range(1, top_k + 1)}
        for reaction_key, preds in grouped.items():
            for rank_idx, pred_info in enumerate(preds[:top_k], start=1):
                label = pred_info["label"]
                label_counts[rank_idx][label] += 1

        all_labels = {lab for rd in label_counts.values() for lab in rd}
        cumulative = {label: 0 for label in all_labels}

        output_path = f"{analysis_dir}/template_distribution_{model}.txt"
        with open(output_path, "w", encoding="utf-8") as f:
            for i in range(1, top_k + 1):
                f.write(f"Top-{i} :\n")
                for label in sorted(all_labels):
                    cumulative[label] += label_counts[i].get(label, 0)
                    f.write(f"  {label}: {cumulative[label]}\n")
                f.write(f"  Total: {sum(cumulative.values())}\n\n")

        cum = {label: 0 for label in all_labels}
        rows = []
        for i in range(1, top_k + 1):
            for label in all_labels:
                cum[label] += label_counts[i].get(label, 0)
            total = sum(cum.values())

            row = {"Top-k": i}
            for label in sorted(all_labels):
                pct = (cum[label] / total * 100) if total > 0 else 0.0
                row[label] = f"{cum[label]} ({pct:.1f}%)"
            rows.append(row)

        print(f"\n[{model}] Template Distribution  (saved → {output_path})")
        print(pd.DataFrame(rows).set_index("Top-k").to_string())

# ── Round-trip accuracy ───────────────────────────────────────────────────────

def normalize_round_trip_file(path: str):
    """In-place: replace legacy 'correct'→'true', 'notcor'→'false'."""
    text = Path(path).read_text(encoding="utf-8")
    Path(path).write_text(
        text.replace("correct", "true").replace("notcor", "false"),
        encoding="utf-8",
    )



def run_round_trip(scale: str, analysis_dir: str, models: list):
    print("\n" + "=" * 60)
    print("3. Round-Trip Accuracy")
    print("=" * 60)

    rt_rows = []
    rt_dir = f"round_trip_{scale}"

    for model in models:
        path = f"{analysis_dir}/{rt_dir}/{model}_ROUND.txt"
        if not Path(path).exists():
            print(f"[{model}] {path} not found, skipping.")
            continue

        normalize_round_trip_file(path)

        data_dict = {}
        with open(path, encoding="utf-8") as f:
            next(f)
            for line in f:
                parts = line.strip().split(",")
                if len(parts) <= 3:
                    continue
                key = parts[0]
                value = "true" if parts[3] == "true" else "false"
                data_dict.setdefault(key, []).append(value)

        row = {"Model": model}
        for n in RT_N_VALUES:
            first_n = [v for vals in data_dict.values() for v in vals[:n]]
            ratio = first_n.count("true") / len(first_n) if first_n else 0.0
            row[f"Top-{n}"] = f"{ratio:.4f}"
        rt_rows.append(row)

    if not rt_rows:
        print("No round-trip results available.")
        return pd.DataFrame()

    rt_df = pd.DataFrame(rt_rows).set_index("Model")
    print(rt_df.to_string())
    return rt_df



def main():
    args = parse_args()
    scale = args.scale
    models = args.model if args.model else ALL_MODELS
    analysis_dir = f"analysis_{scale}"
    dataset_dir = f"dataset_{scale}"

    run_exact_match(analysis_dir, args.top_k, models)
    run_template_distribution(analysis_dir, dataset_dir, args.top_k, models)
    run_round_trip(scale, analysis_dir, models)


if __name__ == "__main__":
    main()
