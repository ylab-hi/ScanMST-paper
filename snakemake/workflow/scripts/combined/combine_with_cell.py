#!/usr/bin/env python
"""Concatenate per-sample tables and add a `cell_name` column (file stem)."""
import argparse
import csv
from pathlib import Path

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-i", "--inputs", nargs="+", required=True)
ap.add_argument("-o", "--output", required=True)
a = ap.parse_args()

header = None
with open(a.output, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    for path in a.inputs:
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            if header is None:
                header = reader.fieldnames
                writer.writerow(list(header) + ["cell_name"])
            elif reader.fieldnames != header:
                raise SystemExit(f"header of {path} differs from {a.inputs[0]}")
            for row in reader:
                writer.writerow([row[c] for c in header] + [Path(path).stem])
