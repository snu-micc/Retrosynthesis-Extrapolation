#!/usr/bin/env python3


import argparse
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
RDLogger.logger().setLevel(RDLogger.CRITICAL)


ALL_MODELS        = ["MT", "CF", "GR", "MG"]
ROUND_TRIP_MODELS = ["CF", "MG", "MT", "GR"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale",  choices=["50k", "480k"], required=True, help="Dataset scale")
    p.add_argument("--model",  choices=ALL_MODELS, nargs="+",
                   metavar="MODEL",
                   help="Models to evaluate (default: all). e.g. --model MT GR CF")
    p.add_argument("--top-k", type=int, default=10)
    return p.parse_args()



def read_analysis_file(path: str, scale: str) -> dict:
    """Group predictions by product (50k) or reactants (480k)."""
    data = {}
    with open(path, "r", encoding="utf-8") as f:
        next(f)  # skip header
        for line in f:
            line = line.strip()
            if not line:
                continue
            product, reactants, prediction, prediction_success, template = line.split(",", 4)
            if scale == "480k" and prediction == "nopred":
                continue
            key = product if scale == "50k" else reactants
            data.setdefault(key, []).append((prediction, prediction_success))
    return data


def top_k_accuracy(data: dict, k: int) -> dict:
    total = len(data)
    correct = {i: 0 for i in range(1, k + 1)}
    for preds in data.values():
        actual = next((p for p, s in preds if s == "true"), None)
        top_preds = [p for p, _ in preds[:k]]
        for i in range(1, k + 1):
            if actual in top_preds[:i]:
                correct[i] += 1
    return {i: correct[i] / total for i in range(1, k + 1)}


def run_exact_match(scale: str, analysis_dir: str, top_k: int, models: list):
    print("=" * 60)
    print("1. Exact-Match Accuracy")
    print("=" * 60)
    for model in models:
        path = f"{analysis_dir}/{model}.txt"
        if not Path(path).exists():
            print(f"  {model}: file not found, skipping.")
            continue
        data = read_analysis_file(path, scale)
        accs = top_k_accuracy(data, top_k)
        print(f"\n{model}.txt")
        for i in range(1, top_k + 1):
            print(f"  Top-{i:2d}: {accs[i]:.6f}")


# ── Template distribution ─────────────────────────────────────────────────────

def get_atom_dict(smi: str) -> dict:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smi}")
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
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("reaction_with_mapping"):
                continue
            parts = line.split(",")
            templates.add(parts[2].strip())
    return templates


def count_labels_at_each_topk(lines: list, k: int = 10) -> dict:
    label_counts = {i: defaultdict(int) for i in range(1, k + 1)}
    for idx, line in enumerate(lines):
        label = line.split(",")[5].strip()
        rank  = (idx % k) + 1
        label_counts[rank][label] += 1
    return label_counts


def run_template_distribution(scale: str, analysis_dir: str, dataset_dir: str, top_k: int, models: list):
    print("\n" + "=" * 60)
    print("2. Template Distribution")
    print("=" * 60)

    train_templates = load_template_set(f"{dataset_dir}/splitdata_without_mapping/train.txt")
    test_templates  = load_template_set(f"{dataset_dir}/splitdata_without_mapping/test.txt")
    valid_templates = load_template_set(f"{dataset_dir}/splitdata_without_mapping/valid.txt")

    for model in models:
        path = f"{analysis_dir}/{model}.txt"
        if not Path(path).exists():
            print(f"  {model}: file not found, skipping.")
            continue

        labeled_lines = []
        with open(path, "r", encoding="utf-8") as f:
            next(f)
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split(",", 4)
                product, reactants, prediction, prediction_success, template = [p.strip() for p in parts]
                if is_invalid_rxn(product, prediction):
                    label = "Invalid"
                elif template in train_templates:
                    label = "ID"
                elif template in test_templates or template in valid_templates:
                    label = "test"
                else:
                    label = "OOD"
                labeled_lines.append(",".join([product, reactants, prediction, prediction_success, template, label]))

        result     = count_labels_at_each_topk(labeled_lines, k=top_k)
        all_labels = {lab for rd in result.values() for lab in rd}
        cumulative = {label: 0 for label in all_labels}

        output_path = f"{analysis_dir}/template_distribution_{model}.txt"
        with open(output_path, "w", encoding="utf-8") as f:
            for i in range(1, top_k + 1):
                f.write(f"Top-{i} :\n")
                for label in sorted(all_labels):
                    cumulative[label] += result[i].get(label, 0)
                    f.write(f"  {label}: {cumulative[label]}\n")
                f.write(f"  Total: {sum(cumulative.values())}\n\n")

        print(f"  Saved: {output_path}")


def _normalize_round_trip_file(path: str):
    """In-place: replace 'correct'→'true', 'notcor'→'false'."""
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    with open(path, "w", encoding="utf-8") as f:
        for line in lines:
            f.write(line.replace("correct", "true").replace("notcor", "false"))


def run_round_trip(scale: str, analysis_dir: str, top_k: int, models: list):
    print("\n" + "=" * 60)
    print("3. Round-Trip Accuracy")
    print("=" * 60)

    n_values  = [1, 2, 3, 5, 10]
    rt_dir    = f"round_trip_{scale}"
    rt_models = [m for m in models if m in ROUND_TRIP_MODELS]

    for model in rt_models:
        path = f"{analysis_dir}/{rt_dir}/{model}_ROUND.txt"
        if not Path(path).exists():
            print(f"  {model}: file not found, skipping.")
            continue

        _normalize_round_trip_file(path)

        data_dict = {}
        with open(path, "r", encoding="utf-8") as f:
            next(f)
            for line in f:
                parts = line.strip().split(",")
                if len(parts) <= 3:
                    continue
                key   = parts[0]
                value = "true" if parts[3] == "true" else "false"
                data_dict.setdefault(key, []).append(value)

        print(f"\n{model}_ROUND.txt")
        for n in n_values:
            first_n = [v for vals in data_dict.values() for v in vals[:n]]
            ratio   = first_n.count("true") / len(first_n) if first_n else 0.0
            print(f"  Top-{n:2d}: {ratio:.6f}")


def main():
    args         = parse_args()
    scale        = args.scale
    models       = args.model if args.model else ALL_MODELS
    analysis_dir = f"analysis_{scale}"
    dataset_dir  = f"dataset_{scale}"

    run_exact_match(scale, analysis_dir, args.top_k, models)
    run_template_distribution(scale, analysis_dir, dataset_dir, args.top_k, models)
    run_round_trip(scale, analysis_dir, args.top_k, models)


if __name__ == "__main__":
    main()
