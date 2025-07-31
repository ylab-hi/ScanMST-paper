#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import os
import sys
import shutil
import argparse
import tempfile
import re
import subprocess
from collections import defaultdict
from collections import namedtuple
from collections import Counter
from dataclasses import dataclass
from itertools import product
from typing import Optional
from Bio import SeqIO
import csv


def status_message(msg):
    print(msg)
    sys.stdout.flush()


def remove(infile):
    if os.path.isfile(infile):
        os.remove(infile)
    elif os.path.isdir(infile):
        shutil.rmtree(infile)


def run_cmd(cmd, msg=None):
    """ """
    status_message(cmd)
    if "," in msg:
        begin, finish = msg.split(",")
        status_message(begin)
    else:
        finish = msg
    try:
        subprocess.check_output(
            cmd,
            shell=True,
            stderr=subprocess.STDOUT,
        )
    except subprocess.CalledProcessError as err:
        error_msg = "Error happend!: {}\n{}".format(err, err.output)
    else:
        error_msg = ""
    if not error_msg:
        status_message(finish)
        return True
    else:
        status_message(error_msg)
        return False


def info_parser(str_data):
    """Parse TSR=10;JSR=8;length=3944 string."""
    pairs = str_data.split(";")
    result_dict = {}
    for pair in pairs:
        key, value = pair.split("=")
        result_dict[key] = int(value) if value.isdigit() else value
    return result_dict


def transcripts_annotation_parser(
    in_file,
):

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )

    edge_pat = re.compile(r"___\D+\|([^:]+)___")

    selected_trxs = set()
    with open(in_file) as csvfile:
        reader = csv.DictReader(csvfile, delimiter="\t")
        for row in reader:
            trx_id = row["transcript_id"]
            gene_id = row["gene_id"]
            annotation = row["annotation"]
            transcript_group = row["transcript_group"]
            info = row["info"]
            selected_trxs.add(trx_id)
    return selected_trxs

def fasta_io_selected_trxs(in_fasta, out_fasta, selected_trxs):
    with open(in_fasta, "r") as infile, open(out_fasta, "w") as outfile:
        # Parse and process each sequence
        for record in SeqIO.parse(infile, "fasta"):
            trx_id = record.id
            if trx_id in selected_trxs:
                SeqIO.write(record, outfile, "fasta")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Collect consensus sequences of slected transcripts")
    parser.add_argument(
        "-f",
        "--fasta",
        action="store",
        dest="fasta",
        help="ScanNLT output consensus FASTA file",
        required=True,
    )
    parser.add_argument(
        "-a",
        "--anno-text",
        action="store",
        dest="anno_text",
        help="Input annotated text file",
        required=True,
    )
    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output FASTA file",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_fasta = args.fasta
    in_text = args.anno_text
    out_fasta = args.output

    selected_trxs = transcripts_annotation_parser(in_text)

    fasta_io_selected_trxs(in_fasta, out_fasta, selected_trxs)
