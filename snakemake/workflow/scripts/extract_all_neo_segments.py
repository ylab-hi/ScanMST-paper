#!/usr/bin/env python
"""BED6 of all neo segments (gene name NA) of the MSTs in an annotation table."""
import argparse
import csv
import re

NODE_PAT = re.compile(r"\[([^|\]]+)\|([^|\]]+)\|([^|\]]*)\|([^|\]]*)\|([^@|\]]+)@([^|\]]+)\|(\d+)\]")
REGION_RE = re.compile(r"^(.+):(\d+)-(\d+):([+-])$")

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("-i", "--input", required=True, help="transcripts_annotation/<sample>.txt")
ap.add_argument("-o", "--output", required=True, help="output BED")
a = ap.parse_args()

segs = set()
with open(a.input) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        ann = row["annotation"]
        nodes = NODE_PAT.findall(ann)
        if len(nodes) != ann.count("["):
            raise ValueError(f"could not parse all segments of {row['transcript_id']}")
        for tsn, region, gene, *_ in nodes:
            if gene != "NA":
                continue
            m = REGION_RE.match(region)
            if not m:
                raise ValueError(f"bad region {region} in {row['transcript_id']}")
            chrom, start, end, strand = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
            segs.add((chrom, start, end, tsn, strand))

with open(a.output, "w") as out:
    for chrom, start, end, tsn, strand in sorted(segs):
        out.write(f"{chrom}\t{start}\t{end}\t{tsn}\t1000\t{strand}\n")
