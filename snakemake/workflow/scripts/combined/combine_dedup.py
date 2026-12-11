#!/usr/bin/env python
"""Concatenate per-sample tables, keeping the first row seen for each key."""
import argparse
import csv

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-i", "--inputs", nargs="+", required=True, help="per-sample tables, in priority order")
ap.add_argument("--cols", required=True, type=lambda x: [c.strip() for c in x.split(",")],
                help="comma-separated key columns")
ap.add_argument("-o", "--output", required=True)
a = ap.parse_args()

seen = set()
header = None
with open(a.output, "w", newline="") as out:
    writer = None
    for path in a.inputs:
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            if header is None:
                header = reader.fieldnames
                missing = [c for c in a.cols if c not in header]
                if missing:
                    raise SystemExit(f"key column(s) {missing} not in {path}")
                writer = csv.DictWriter(out, fieldnames=header, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            elif reader.fieldnames != header:
                raise SystemExit(f"header of {path} differs from {a.inputs[0]}")
            for row in reader:
                key = "#".join(row[c] for c in a.cols)
                if key not in seen:
                    seen.add(key)
                    writer.writerow(row)
