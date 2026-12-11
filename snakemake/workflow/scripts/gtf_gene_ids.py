#!/usr/bin/env python
"""List the distinct gene_id values of a GTF (one per line, sorted)."""
import re
import sys

pat = re.compile(r'gene_id "([^"]+)"')
ids = set()
with open(sys.argv[1]) as f:
    for line in f:
        if line.startswith("#"):
            continue
        m = pat.search(line)
        if m:
            ids.add(m.group(1))
with open(sys.argv[2], "w") as out:
    out.writelines(g + "\n" for g in sorted(ids))
