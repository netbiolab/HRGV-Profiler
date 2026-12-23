#!/usr/bin/env python3
"""Validate a completed run of the three included samples."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def check(root):
    expected = {"ERR2045159", "ERR2045158", "ERR2045157"}
    for name in ("hrgv-profiler.log", "logs/commands.jsonl",
                 "05_summary/run_config.json", "05_summary/feature_annotations.tsv",
                 "05_summary/bracken_read_lengths.tsv", "05_summary/table_validation.json"):
        if not (root / name).is_file():
            raise ValueError(f"Missing output: {name}")
    stats = pd.read_csv(root / "05_summary/sample_statistics.tsv", sep="\t", index_col=0)
    if len(stats) != 3 or set(stats.index) != expected:
        raise ValueError("Expected exactly the three example samples")
    if not (stats["count_unit"].eq("read_pairs").all() and stats["total"].eq(10000).all()
            and stats["classified"].add(stats["unclassified"]).eq(stats["total"]).all()):
        raise ValueError("Read-pair counts do not match the example input")
    tables = root / "04_tables"
    for suffix in ("estimated_reads", "length_normalized", "relative_abundance"):
        if not (tables / f"species_{suffix}.tsv").is_file():
            raise ValueError(f"Missing species {suffix} table")
    checked = 0
    for path in sorted(tables.glob("*.tsv")):
        data = pd.read_csv(path, sep="\t", index_col=0)
        if len(data.columns) != 3 or set(data.columns) != expected or data.index.has_duplicates:
            raise ValueError(f"Unexpected dimensions or duplicate features: {path.name}")
        values = data.to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"Invalid abundances: {path.name}")
        if path.stem.endswith("relative_abundance"):
            sums = values.sum(axis=0)
            if not (np.isclose(sums, 1) | np.isclose(sums, 0)).all():
                raise ValueError(f"Relative abundances do not sum to one or zero: {path.name}")
            norm_path = path.with_name(path.name.replace("relative_abundance", "length_normalized"))
            norm = pd.read_csv(norm_path, sep="\t", index_col=0).reindex(index=data.index, columns=data.columns)
            denom = norm.sum(axis=0)
            wanted = norm.div(denom.where(denom != 0, 1), axis=1)
            if not np.allclose(values, wanted.to_numpy(), rtol=1e-6, atol=1e-10):
                raise ValueError(f"Relative abundance differs from normalized abundance: {path.name}")
        checked += 1
    print(f"PASS: 3 samples, 10,000 pairs each; {checked} abundance tables checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Completed example output directory")
    args = parser.parse_args()
    try:
        check(args.output)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"FAIL: {error}\n")
