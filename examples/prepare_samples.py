#!/usr/bin/env python3
"""Write an absolute-path TSV for the three included example samples."""
import csv
from pathlib import Path

root = Path(__file__).resolve().parent
output = root / "samples.tsv"
rows = []
for sample in ("ERR2045159", "ERR2045158", "ERR2045157"):
    paths = [root / "reads" / f"{sample}_{mate}.fastq.gz" for mate in (1, 2)]
    for path in paths:
        if not path.is_file():
            raise SystemExit(f"Missing example FASTQ: {path}")
    rows.append([sample, *map(str, paths)])
with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["sample_id", "read1", "read2"])
    writer.writerows(rows)
print(f"Prepared {output} (3 samples, 10,000 read pairs each)")
