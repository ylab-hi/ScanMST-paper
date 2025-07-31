#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =======================================
import re
import os
import argparse
import tempfile
from dataclasses import dataclass
import json
from pathlib import Path
import HTSeq


def real_path(output_prefix) -> str:
    """Obtain real path according to the output_prefix."""
    if output_prefix.startswith("~"):
        real_path = os.path.join(
            os.path.expanduser("~"), output_prefix.replace("~/", "")
        )
    else:
        real_path = os.path.abspath(output_prefix)
    return real_path


@dataclass
class Region:
    """Class to store the information of genomic region."""

    chrom: str
    start: int
    end: int
    strand: str
    trx_id: str

    def __repr__(self) -> str:
        """Get a string representation of an Exon."""
        return (
            f"Region({self.chrom}:{self.start}-{self.end}:{self.strand}--{self.trx_id})"
        )

    def __hash__(self) -> int:
        """Hash an exon."""
        return (
            hash(self.chrom)
            ^ hash(self.start)
            ^ hash(self.end)
            ^ hash(self.strand)
            ^ hash(self.trx_id)
        )

    def to_bed(self) -> str:
        # chr5»■■■130898010»■■130898011»■■trx_id»■■■.»■■-
        return (
            f"{self.chrom}\t{self.start}\t{self.end}\t{self.trx_id}\t.\t{self.strand}"
        )


def isoseq_gtf_parser(in_gtf):
    """Read ScanNLS GTF file, obtain mega-exon regions (chrm, start, end) for NLS transcript."""
    tmp_file = tempfile.NamedTemporaryFile(delete=False)

    # .»■■scannls»transcript»■.»■■.»■■.»■■.»■■.»■■sr "8"; osr "8"; transcript_id "003077"; gene_id "2790";

    # dict of SR and OSR
    sr_dict = {}
    trx_id_to_gene_id = {}
    pat = re.compile(r'(\S+)\s"(\S+)"')
    with open(in_gtf) as in_f, open(tmp_file.name, "w") as out_f:
        for line in in_f:
            if "insertion" not in line and "\ttranscript\t" not in line:
                out_f.write(line)
            elif "\ttranscript\t" in line:
                # sr "8"; osr "8"; transcript_id "003077"; gene_id "2790";
                tmp = line.rstrip().split("\t")
                feature_dict = dict(pat.findall(tmp[8]))
                trx_id = str(feature_dict["transcript_id"])
                gene_id = str(feature_dict["gene_id"])
                sr = int(feature_dict["sr"])
                osr = int(feature_dict["osr"])
                sr_dict[trx_id] = {"SR": sr, "OSR": osr}
                trx_id_to_gene_id[trx_id] = gene_id

    trx_to_segment_id_region_dict = {}
    trx_to_segment_id_gtf_lines_dict = {}
    # transcript id => TSS
    trx_to_tss_dict = {}
    # transcript id => TES
    trx_to_tes_dict = {}

    # trx_id => segment_id => exons
    trx_to_segment_id_exons_dict = {}

    # trx_id => segment_id => category and subcategory
    trx_to_segment_id_category_dict = {}

    # trx_id => segment_id => associated_gene
    trx_to_segment_id_associated_gene_dict = {}

    # trx_id => segment_id => ref_length
    trx_to_segment_id_ref_length_dict = {}

    gtf_file = HTSeq.GFF_Reader(tmp_file)
    for feature in gtf_file:
        strand = feature.iv.strand
        chrom = feature.iv.chrom
        start = feature.iv.start
        end = feature.iv.end
        if feature.type == "exon":
            _exon = feature.iv
            gff_line = feature.get_gff_line()
            trx_id = str(feature.attr["transcript_id"])
            # gene_id = str(int(feature.attr["gene_id"]))

            category = feature.attr.get("category")
            subcategory = feature.attr.get("subcategory")
            associated_gene = feature.attr.get("associated_gene")
            __ref_length = feature.attr.get("ref_length")

            if __ref_length.isdigit():
                ref_length = int(__ref_length)
            else:
                ref_length = 0

            segment_id = feature.attr["segment_id"]

            if trx_id not in trx_to_segment_id_ref_length_dict:
                trx_to_segment_id_ref_length_dict[trx_id] = {segment_id: ref_length}
            else:
                if segment_id not in trx_to_segment_id_ref_length_dict[trx_id]:
                    trx_to_segment_id_ref_length_dict[trx_id].update(
                        {segment_id: ref_length}
                    )

            # mega exon category
            if category and subcategory:
                segment_category = f"{category}\t{subcategory}"
                if trx_id not in trx_to_segment_id_category_dict:
                    trx_to_segment_id_category_dict[trx_id] = {
                        segment_id: segment_category
                    }
                else:
                    if segment_id not in trx_to_segment_id_category_dict[trx_id]:
                        trx_to_segment_id_category_dict[trx_id].update(
                            {segment_id: segment_category}
                        )

            # associated_gene
            if associated_gene:
                if trx_id not in trx_to_segment_id_associated_gene_dict:
                    trx_to_segment_id_associated_gene_dict[trx_id] = {
                        segment_id: associated_gene
                    }
                else:
                    if (
                        segment_id
                        not in trx_to_segment_id_associated_gene_dict[trx_id]
                    ):
                        trx_to_segment_id_associated_gene_dict[trx_id].update(
                            {segment_id: associated_gene}
                        )

            if trx_id not in trx_to_segment_id_region_dict:
                trx_to_segment_id_region_dict[trx_id] = []
                trx_to_segment_id_region_dict[trx_id].append(
                    {segment_id: Region(chrom, start, end, strand, trx_id)}
                )
            else:
                is_segment_found = False
                index_found = None
                for _index, segment in enumerate(
                    trx_to_segment_id_region_dict[trx_id]
                ):
                    if segment_id in segment:
                        is_segment_found = True
                        index_found = _index
                        break

                if is_segment_found:
                    if (
                        start
                        < trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].start
                    ):
                        trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].start = start

                    if (
                        end
                        > trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].end
                    ):
                        trx_to_segment_id_region_dict[trx_id][index_found][
                            segment_id
                        ].end = end

                else:
                    trx_to_segment_id_region_dict[trx_id].append(
                        {segment_id: Region(chrom, start, end, strand, trx_id)}
                    )

            # segment => GTF lines (list)
            if trx_id not in trx_to_segment_id_gtf_lines_dict:
                trx_to_segment_id_gtf_lines_dict[trx_id] = {segment_id: [gff_line]}
            else:
                if segment_id in trx_to_segment_id_gtf_lines_dict[trx_id]:
                    trx_to_segment_id_gtf_lines_dict[trx_id][segment_id].append(
                        gff_line
                    )
                else:
                    trx_to_segment_id_gtf_lines_dict[trx_id].update(
                        {segment_id: [gff_line]}
                    )

            # obtain TSS via the first exon of the transcript
            if trx_id not in trx_to_tss_dict:
                if strand == "+":
                    trx_to_tss_dict[trx_id] = Region(
                        chrom, start - 1, start, strand, trx_id
                    )
                elif strand == "-":
                    trx_to_tss_dict[trx_id] = Region(
                        chrom, end - 1, end, strand, trx_id
                    )

            # obtain TES positions for transcript
            # transcript id => TES
            trx_to_tes_dict = {}
            for trx_id in trx_to_segment_id_region_dict:
                segment_num = len(trx_to_segment_id_region_dict[trx_id])
                # last_segment is a dict of one element
                last_segment = trx_to_segment_id_region_dict[trx_id][
                    segment_num - 1
                ]
                _region = list(last_segment.values())[0]
                if strand == "+":
                    trx_to_tes_dict[trx_id] = Region(
                        _region.chrom,
                        _region.end - 1,
                        _region.end,
                        _region.strand,
                        trx_id,
                    )
                elif strand == "-":
                    trx_to_tes_dict[trx_id] = Region(
                        _region.chrom,
                        _region.start - 1,
                        _region.start,
                        _region.strand,
                        trx_id,
                    )

            # segment => exons (list)
            if trx_id not in trx_to_segment_id_exons_dict:
                trx_to_segment_id_exons_dict[trx_id] = {segment_id: [_exon]}
            else:
                if segment_id in trx_to_segment_id_exons_dict[trx_id]:
                    trx_to_segment_id_exons_dict[trx_id][segment_id].append(_exon)
                else:
                    trx_to_segment_id_exons_dict[trx_id].update(
                        {segment_id: [_exon]}
                    )

    print("isoseq_gtf_parser func is done.")
    return (
        sr_dict,
        trx_id_to_gene_id,
        trx_to_tss_dict,
        trx_to_tes_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_ref_length_dict,
    )


def annotate_segment(
    trx_to_segment_id_associated_gene_dict,
    trx_to_segment_id_category_dict,
    trx_to_segment_id_exons_dict,
    trx_to_segment_id_ref_length_dict,
    trx_id_to_gene_id,
):
    """
    Annotates transcript segment and returns a single dictionary containing associated gene,
    category, and exon number information.

    Args:
        trx_to_segment_id_associated_gene_dict (dict): Dictionary mapping transcript IDs to
            dictionaries of mega exon IDs and associated gene IDs.
        trx_to_segment_id_category_dict (dict): Dictionary mapping transcript IDs to
            dictionaries of mega exon IDs and category strings (e.g., "category\tsubcategory").
        trx_to_segment_id_exons_dict (dict): Dictionary mapping transcript IDs to
            dictionaries of mega exon IDs and exon numbers.

    Returns:
        dict: A dictionary mapping gene IDs to dictionaries of mega exon IDs, where each
            mega exon ID dictionary contains associated gene, category, and exon number.
    """

    gene_id_to_segment_info = {}

    for (
        trx_id,
        associated_gene_dict,
    ) in trx_to_segment_id_associated_gene_dict.items():

        gene_id = trx_id_to_gene_id[trx_id]

        if trx_id not in trx_to_segment_id_category_dict:
            print(f"Warning: trx_id {trx_id} not found in category dictionary.")
            continue  # Skip if category info is missing

        associated_category_dict = trx_to_segment_id_category_dict[trx_id]
        associated_exons_dict = trx_to_segment_id_exons_dict[trx_id]
        ref_length_dict = trx_to_segment_id_ref_length_dict[trx_id]

        if gene_id not in gene_id_to_segment_info:
            gene_id_to_segment_info[gene_id] = {}

        for tg_id, associated_gene in associated_gene_dict.items():
            if tg_id not in associated_category_dict:
                print(
                    f"Warning: segment_id {tg_id} for trx_id {trx_id} not found in category dictionary."
                )
                continue  # skip to next segment.

            category_str = associated_category_dict[tg_id]
            category, subcategory = category_str.split("\t")
            exon_number = len(associated_exons_dict[tg_id])

            segment_length = 0
            for _exon in associated_exons_dict[tg_id]:
                segment_length += _exon.end - _exon.start
            ref_length = ref_length_dict[tg_id]

            unique_id = generate_unique_ids_for_transcript_segment(
                associated_exons_dict[tg_id]
            )

            gene_id_to_segment_info[gene_id][tg_id] = {
                "associated_gene": associated_gene,
                "category": category,
                "subcategory": subcategory,
                "exon_number": exon_number,
                "segment_length": segment_length,
                "ref_length": ref_length,
                "unique_id": unique_id,
            }

    return gene_id_to_segment_info


def generate_unique_ids_for_transcript_segment(exon_list: list) -> str:
    """
    Generates a unique ID in the format:
    chrom:{chrom};strand:{strand};exons:start1-end1,start2-end2,...

    Args:
        genomic_intervals: A list of GenomicInterval objects.
                           Assumes all intervals have the same chrom and strand.

    Returns:
        A unique ID string.
    """

    if not exon_list:
        return "chrom:;strand:;exons:"

    exon_list.sort(key=lambda x: x.start)  # type: ignore
    first_exon = exon_list[0]
    strand = first_exon.strand
    chrom = first_exon.chrom

    exon_ranges = []
    for exon in exon_list:
        exon_ranges.append(f"{exon.start}-{exon.end}")

    exons_string = ",".join(exon_ranges)

    unique_id = f"chrom:{chrom};strand:{strand};exons:{exons_string}"
    return unique_id


def parse_json(input_json, gene_id_to_tg_info):
    """
    Parses a JSON graph file, annotates edges based on segment annotations,

    Args:
        input_json (str): Path to the JSON graph file.
        trx_to_segment_id_annotation_dict (dict): Dictionary mapping transcript IDs to segment annotations.

    Returns:
        dict: A dictionary containing counts for each edge category.
    """
    tg_list = []
    try:
        print(f"Begin to deal with {input_json=}")
        path = Path(input_json)
        # LNCaP_815.json
        gene_id = path.stem.split("_")[1]  # Extract gene_id from filename

        with open(input_json, "r") as f:
            graph_data = json.load(f)

        if gene_id not in gene_id_to_tg_info:
            print(f"Warning: gene_id {gene_id} not found in annotation dictionary.")
            return tg_list  # Return empty counter if trx_id is missing

        annotation_dict = gene_id_to_tg_info[gene_id]

        for node in graph_data["elements"]["nodes"]:
            # TYW node_id => id for barcode version
            tg_id = node["data"]["node_id"]
            associated_gene = annotation_dict[tg_id]["associated_gene"]
            unique_id = annotation_dict[tg_id]["unique_id"]
            category = annotation_dict[tg_id]["category"]
            subcategory = annotation_dict[tg_id]["subcategory"]
            segment_length = annotation_dict[tg_id]["segment_length"]
            ref_length = annotation_dict[tg_id]["ref_length"]
            exon_number = str(annotation_dict[tg_id]["exon_number"])
            tg_list.append(
                {
                    "unique_id": unique_id,
                    "gene_id": gene_id,
                    "tg_id": tg_id,
                    "associated_gene": associated_gene,
                    "category": category,
                    "subcategory": subcategory,
                    "exon_number": exon_number,
                    "segment_length": segment_length,
                    "ref_length": ref_length,
                }
            )
        return tg_list

    except FileNotFoundError:
        print(f"Error: File not found at {input_json}")
        return tg_list
    except (
        json.JSONDecodeError,
        IndexError,
        KeyError,
    ) as e:  # added more error handling.
        print(f"Error processing {input_json}: {e}")
        return tg_list


def process_json_folder(
    folder_path,
    gene_id_to_segment_info,
    output_file="transcript_segment_info.txt",
):
    """
    Processes all JSON files in a folder using the parse_json function and outputs the aggregated counts to a text file.

    Args:
        folder_path (str): Path to the folder containing JSON files.
        trx_to_segment_id_annotation_dict (dict): Dictionary mapping transcript IDs to mega-exon annotations.
        output_file (str): Path to the output text file.
    """
    folder = Path(folder_path)

    if not folder.is_dir():
        print(f"Error: {folder_path} is not a valid directory.")
        return

    with open(output_file, "w") as f:
        f.write(
            "unique_id\tgene_id\ttg_id\texon_number\tcategory\tsubcategory\tassociated_gene\tsegment_length\tref_length\n"
        )  # Write header
        for file_path in folder.glob("*.json"):
            result = parse_json(str(file_path), gene_id_to_segment_info)
            #print(result)
            for item in result:
                f.write(
                    f'{item["unique_id"]}\t{item["gene_id"]}\t{item["tg_id"]}\t{item["exon_number"]}\t{item["category"]}\t{item["subcategory"]}\t{item["associated_gene"]}\t{item["segment_length"]}\t{item["ref_length"]}\n'
                )

    print(f"Transcript segment information written to {output_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract transcript segment information.")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="gtf",
        help="SQANTI annotated GTF file",
        required=True,
    )
    parser.add_argument(
        "-f",
        "--folder",
        action="store",
        dest="folder",
        help="A folder of JSON files",
        required=True,
    )

    parser.add_argument(
        "-o",
        "--output",
        action="store",
        dest="output",
        help="output file for Transcript segments.",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_gtf = args.gtf
    in_folder = args.folder
    out_file = args.output

    (
        sr_dict,
        trx_id_to_gene_id,
        trx_to_tss_dict,
        trx_to_tes_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_ref_length_dict,
    ) = isoseq_gtf_parser(in_gtf)

    gene_id_to_segment_info = annotate_segment(
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_ref_length_dict,
        trx_id_to_gene_id,
    )

    print(f"{gene_id_to_segment_info=}"),
    process_json_folder(
        in_folder,
        gene_id_to_segment_info,
        out_file,
    )
