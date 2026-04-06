#!/usr/bin/env python3
"""
datasplit.py

Sort data_{SCALE}.txt by reaction template frequency (descending), then
split into train / valid / test sets.

Output files (in dataset_{SCALE}/splitdata_with_mapping/ and _without_mapping/):
  train.txt, valid.txt, test.txt

Run from the project root directory.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path


HEADER = "reaction_with_mapping,reaction,reaction_template\n"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scale", choices=["50k", "480k"], required=True, help="Dataset scale")
    p.add_argument("--train-ratio", type=float, default=0.8, help="Train ratio (default: 0.8)")
    p.add_argument("--valid-ratio", type=float, default=0.1, help="Valid ratio (default: 0.1)")
    return p.parse_args()


def find_boundary(sorted_templates: list[str], target_idx: int) -> int:

    if target_idx >= len(sorted_templates):
        return len(sorted_templates)
    pivot = sorted_templates[target_idx]
    # target_idx가 속한 그룹의 시작까지 후진
    idx = target_idx
    while idx > 0 and sorted_templates[idx - 1] == pivot:
        idx -= 1
    return idx


def write_split(lines: list[str], path: Path, header: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(header)
        f.writelines(lines)
    print(f"  Wrote {len(lines):>7,} rows → {path}")


def main():
    args  = parse_args()
    scale = args.scale

    if args.train_ratio + args.valid_ratio >= 1.0:
        raise ValueError("--train-ratio + --valid-ratio must be less than 1.0")

    data_dir  = Path(f"dataset_{scale}")
    input_file= data_dir / f"data_{scale}.txt"

    if not input_file.exists():
        raise FileNotFoundError(f"Input file not found: {input_file}")

    print(f"Reading {input_file} ...")
    with open(input_file, "r", encoding="utf-8") as f:
        lines = f.readlines()

    total = len(lines)

    # Extract template column (index 2) for sorting
    templates = []
    for line in lines:
        parts = line.strip().split(",")
        templates.append(parts[2].strip() if len(parts) > 2 else "")

    freq = Counter(templates)

    # Sort by (frequency desc, template lexicographic asc)
    paired = sorted(zip(templates, lines), key=lambda x: (-freq[x[0]], x[0]))
    sorted_templates = [t for t, _ in paired]
    sorted_lines     = [l for _, l in paired]

    # Find split boundaries aligned to template group edges
    train_end = find_boundary(sorted_templates, int(total * args.train_ratio))
    valid_end = find_boundary(sorted_templates, int(total * (args.train_ratio + args.valid_ratio)))

    train = sorted_lines[:train_end]
    valid = sorted_lines[train_end:valid_end]
    test  = sorted_lines[valid_end:]

    print(f"Split: train={len(train):,}  valid={len(valid):,}  test={len(test):,}")

    # Write with mapping (full data)
    with_map = data_dir / "splitdata_with_mapping"
    write_split(train, with_map / "train.txt", HEADER)
    write_split(valid, with_map / "valid.txt", HEADER)
    write_split(test,  with_map / "test.txt",  HEADER)

    # Write without mapping (col 1 = unmapped reaction)
    def strip_mapping(line: str) -> str:
        parts = line.strip().split(",", 2)
        if len(parts) < 3:
            return line
        return f"{parts[1]},{parts[2]}\n"

    without_map = data_dir / "splitdata_without_mapping"
    write_split([strip_mapping(l) for l in train], without_map / "train.txt",
                "reaction,reaction_template\n")
    write_split([strip_mapping(l) for l in valid], without_map / "valid.txt",
                "reaction,reaction_template\n")
    write_split([strip_mapping(l) for l in test],  without_map / "test.txt",
                "reaction,reaction_template\n")

    # Write test file (product, reactants) used by preprocessing.py
    def to_product_reactants(line: str) -> str:
        parts = line.strip().split(",", 2)
        if len(parts) < 2:
            return ""
        # reaction field: reactants>>product (unmapped)
        rxn = parts[1]
        if ">>" in rxn:
            reactants, product = rxn.split(">>", 1)
            return f"{product},{reactants}\n"
        return ""

    test_rows = [r for l in test if (r := to_product_reactants(l))]
    test_out  = data_dir / f"test_{scale}.txt"
    with open(test_out, "w", encoding="utf-8") as f:
        f.writelines(test_rows)
    print(f"  Wrote {len(test_rows):>7,} rows → {test_out}")


if __name__ == "__main__":
    main()
