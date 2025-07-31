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
import csv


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
    trx_id_to_gene_id_dict = {}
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
                trx_id_to_gene_id_dict[trx_id] = gene_id

    trx_to_segment_id_region_dict = {}
    trx_to_segment_id_gtf_lines_dict = {}

    # trx_id => segment_id => exons
    trx_to_segment_id_exons_dict = {}

    # trx_id => segment_id => category and subcategory
    trx_to_segment_id_category_dict = {}

    # trx_id => segment_id => associated_gene
    trx_to_segment_id_associated_gene_dict = {}

    # trx_id => segment_id => overlapped_gene
    trx_to_segment_id_overlapped_gene_dict = {}

    # trx_id => segment_id => associated_transcript length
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
            gene_id = str(feature.attr["gene_id"])

            category = feature.attr.get("category")
            subcategory = feature.attr.get("subcategory")
            associated_gene = feature.attr.get("associated_gene")
            overlapped_gene = feature.attr.get("overlapped_gene")
            ref_length = feature.attr.get("ref_length")

            # TYW
            segment_id = feature.attr["segment_id"]

            # segment category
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
                    if segment_id not in trx_to_segment_id_associated_gene_dict[trx_id]:
                        trx_to_segment_id_associated_gene_dict[trx_id].update(
                            {segment_id: associated_gene}
                        )

                # ref_length of associated transcript
                if trx_id not in trx_to_segment_id_ref_length_dict:
                    trx_to_segment_id_ref_length_dict[trx_id] = {segment_id: ref_length}
                else:
                    if segment_id not in trx_to_segment_id_ref_length_dict[trx_id]:
                        trx_to_segment_id_ref_length_dict[trx_id].update(
                            {segment_id: ref_length}
                        )
            # overlapped_gene
            if overlapped_gene:
                if trx_id not in trx_to_segment_id_overlapped_gene_dict:
                    trx_to_segment_id_overlapped_gene_dict[trx_id] = {
                        segment_id: overlapped_gene
                    }
                else:
                    if segment_id not in trx_to_segment_id_overlapped_gene_dict[trx_id]:
                        trx_to_segment_id_overlapped_gene_dict[trx_id].update(
                            {segment_id: overlapped_gene}
                        )

            # region start-end, strand
            if trx_id not in trx_to_segment_id_region_dict:
                trx_to_segment_id_region_dict[trx_id] = []
                trx_to_segment_id_region_dict[trx_id].append(
                    {segment_id: Region(chrom, start, end, strand, trx_id)}
                )
            else:
                is_segment_found = False
                index_found = None
                for _index, segment_dict in enumerate(
                    trx_to_segment_id_region_dict[trx_id]
                ):
                    if segment_id in segment_dict:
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

            # segment_id => GTF lines (list)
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

            # segment => exons (list)
            if trx_id not in trx_to_segment_id_exons_dict:
                trx_to_segment_id_exons_dict[trx_id] = {segment_id: [_exon]}
            else:
                if segment_id in trx_to_segment_id_exons_dict[trx_id]:
                    trx_to_segment_id_exons_dict[trx_id][segment_id].append(_exon)
                else:
                    trx_to_segment_id_exons_dict[trx_id].update({segment_id: [_exon]})

    return (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_overlapped_gene_dict,
        trx_to_segment_id_ref_length_dict,
        trx_id_to_gene_id_dict,
    )


def obtain_tg_regions(trx_to_segment_id_region_dict, trx_id_to_gene_id_dict):
    """
    Transforms a dictionary mapping transcript IDs to a list of target gene ID and region information
    into a dictionary mapping gene IDs to target gene IDs and their region strings.

    Args:
        trx_to_segment_id_region_dict: A dictionary where:
            - keys are transcript IDs (e.g., "gene1xtranscript1").
            - values are lists of dictionaries, where each dictionary has a single key:
              the target gene ID (tg_id) and a value: a Region object.

    Returns:
        A dictionary where:
            - keys are gene IDs (e.g., "gene1").
            - values are dictionaries, where:
              - keys are target gene IDs (tg_ids).
              - values are formatted region strings (e.g., "chr1:100-200(+)")
    """
    gene_id_to_tg_id_region_dict = {}

    for trx_id, tg_id_list in trx_to_segment_id_region_dict.items():
        gene_id = trx_id_to_gene_id_dict[trx_id]

        if gene_id not in gene_id_to_tg_id_region_dict:
            gene_id_to_tg_id_region_dict[gene_id] = {}

        for tg_id_info in tg_id_list:
            tg_id = list(tg_id_info.keys())[0]
            _region = list(tg_id_info.values())[0]
            gene_id_to_tg_id_region_dict[gene_id][
                tg_id
            ] = f"{_region.chrom}:{_region.start}-{_region.end}({_region.strand})"

    return gene_id_to_tg_id_region_dict


def annotate_segments(
    trx_to_segment_id_associated_gene_dict,
    trx_to_segment_id_category_dict,
    trx_id_to_gene_id_dict,
):
    """
    Annotates mega-exons based on gene association and category.

    Args:
        trx_to_segment_id_associated_gene_dict (dict):
            Dictionary mapping transcript IDs to a dictionary of mega-exon IDs
            and associated genes.
        trx_to_segment_id_category_dict (dict):
            Dictionary mapping transcript IDs to a dictionary of mega-exon IDs
            and categories.

    Returns:
        dict: Dictionary mapping transcript IDs to a dictionary of mega-exon IDs and annotations.
    """
    gene_id_to_tg_id_annotation_dict = {}
    for (
        trx_id,
        associated_gene_dict,
    ) in trx_to_segment_id_associated_gene_dict.items():

        gene_id = trx_id_to_gene_id_dict[trx_id]

        if trx_id not in trx_to_segment_id_category_dict:
            print(f"Warning: trx_id {trx_id} not found in category dictionary.")
            continue  # Skip if category info is missing

        associated_category_dict = trx_to_segment_id_category_dict[trx_id]

        if gene_id not in gene_id_to_tg_id_annotation_dict:
            gene_id_to_tg_id_annotation_dict[gene_id] = {}

        for tg_id, associated_gene in associated_gene_dict.items():
            if tg_id not in associated_category_dict:
                print(
                    f"Warning: tg_id {tg_id} for trx_id {trx_id} not found in category dictionary."
                )
                continue  # skip to next mega exon.

            category_str = associated_category_dict[tg_id]
            category = category_str.split("\t")[0]

            if category in {"antisense", "intergenic", "genic_intron"}:
                if gene_id not in gene_id_to_tg_id_annotation_dict:
                    gene_id_to_tg_id_annotation_dict[gene_id][tg_id] = "Neo"
                else:
                    gene_id_to_tg_id_annotation_dict[gene_id].update({tg_id: "Neo"})
            else:
                if gene_id not in gene_id_to_tg_id_annotation_dict:
                    gene_id_to_tg_id_annotation_dict[gene_id][tg_id] = associated_gene
                else:
                    gene_id_to_tg_id_annotation_dict[gene_id].update(
                        {tg_id: associated_gene}
                    )

    return gene_id_to_tg_id_annotation_dict


def parse_annotation_file(in_anno_txt):
    tg_id_pair_to_link_type_dict = {}

    # ('TSN100', 'chr10:32901389-32958272:-', 'ITGB1', 'ITGB1,LOC42', 'FSM', 'alternative_3end')
    node_pat = re.compile(
        r"\[([^|]+)\|([-+\w:]+)\|([-\w]+)\|([-,\w]+)\|([\s\w]+)@([-\s\w]+)\|\d+]"
    )

    # link type, hop type
    edge_pat = re.compile(r"___(\D+)\|([^:]+)___")

    with open(in_anno_txt) as in_f:
        reader = csv.DictReader(in_f, delimiter="\t")
        for row in reader:
            # trx_id = row["transcript_id"]
            gene_id = row["gene_id"]
            annotation = row["annotation"]
            add_info = row["info"]
            # logger.info(f"{annotation=}")
            # info_dict = info_parser(add_info)

            _link_list = edge_pat.findall(annotation)
            _tg_list = node_pat.findall(annotation)

            # Transcript segment ID list
            tg_list = [x[0] for x in _tg_list]
            # Link info list
            link_list = [f"{x[0]}|{x[1]}" for x in _link_list]

            # logger.info(f"{tg_list=}")
            # logger.info(f"{link_list=}")

            tg_pair_dict = create_node_edge_dict(tg_list, link_list)

            if gene_id not in tg_id_pair_to_link_type_dict:
                tg_id_pair_to_link_type_dict[gene_id] = tg_pair_dict
            else:
                tg_id_pair_to_link_type_dict[gene_id].update(tg_pair_dict)

    return tg_id_pair_to_link_type_dict


def create_node_edge_dict(node_list, edge_list):
    """
    Creates a dictionary with node pairs as keys and edges as values.

    Args:
        node_list: A list of nodes.
        edge_list: A list of edges.

    Returns:
        A dictionary with node pairs as keys and edges as values.
    """
    if len(node_list) - 1 != len(edge_list):
        raise ValueError(
            "The number of edges must be one less than the number of nodes."
        )

    result_dict = {}
    for i in range(len(node_list) - 1):
        key = f"{node_list[i]}-{node_list[i + 1]}"
        result_dict[key] = edge_list[i]

    return result_dict


def determin_tg_pair_category(source_anno, target_anno):
    tg_pair_category = None
    if source_anno == "Neo" and target_anno == "Neo":
        tg_pair_category = "Neo-Neo"
    elif (source_anno == "Neo" and target_anno != "Neo") or (
        source_anno != "Neo" and target_anno == "Neo"
    ):
        tg_pair_category = "Gene-Neo"
    else:
        if source_anno == target_anno:
            tg_pair_category = "Intra-Gene"
        else:
            tg_pair_category = "Inter-Gene"
    return tg_pair_category


def parse_json(
    input_json, gene_id_to_tg_id_annotation_dict, tg_id_pair_to_link_type_dict
):
    """
    Parses a JSON graph file, annotates edges based on mega-exon annotations,
    and categorizes edges into Inter-Gene, Intra-Gene, Gene-NTS, and NTS-NTS.

    Args:
        input_json (str): Path to the JSON graph file.
        trx_to_mega_exon_id_annotation_dict (dict): Dictionary mapping transcript IDs to mega-exon annotations.

    Returns:
        dict: A dictionary containing counts for each edge category.
    """
    tg_pair_list = []

    try:
        print(f"Begin to deal with {input_json=}")
        path = Path(input_json)
        gene_id = path.stem.split("_")[1]  # Extract trx_id from filename

        with open(input_json, "r") as f:
            graph_data = json.load(f)

        # uid => tg_id
        # TYW node_id => id for barcode version
        node_mapping = {
            node["data"]["id"]: node["data"]["node_id"]
            for node in graph_data["elements"]["nodes"]
        }
        # logger.info(f"{node_mapping=}")

        if gene_id not in gene_id_to_tg_id_annotation_dict:
            print(f"Warning: gene_id {gene_id} not found in annotation dictionary.")
            return tg_pair_list

        annotation_dict = gene_id_to_tg_id_annotation_dict[gene_id]
        link_dict = tg_id_pair_to_link_type_dict[gene_id]

        for edge in graph_data["elements"]["edges"]:
            source_id = edge["data"]["source"]
            target_id = edge["data"]["target"]
            # tg_id
            source_node_id = node_mapping[source_id]
            target_node_id = node_mapping[target_id]

            # logger.info(f"{source_node_id=}, {target_node_id=}")

            source_anno = annotation_dict.get(source_node_id, "Unk")
            target_anno = annotation_dict.get(target_node_id, "Unk")
            link_info = link_dict.get(f"{source_node_id}-{target_node_id}", "Unk|Unk")
            link_category, link_subcategory = link_info.split("|")
            tg_pair_category = determin_tg_pair_category(source_anno, target_anno)
            tg_pair_list.append(
                {
                    "gene_id": gene_id,
                    "source_tg_id": source_node_id,
                    "target_tg_id": target_node_id,
                    "source_annotation": source_anno,
                    "target_annotation": target_anno,
                    "link_category": link_category,
                    "link_subcategory": link_subcategory,
                    "tg_pair_category": tg_pair_category,
                }
            )

        print("parse_json func is done.")
        return tg_pair_list

    except FileNotFoundError:
        print(f"Error: File not found at {input_json}")
        return tg_pair_list
    except (
        json.JSONDecodeError,
        IndexError,
        KeyError,
    ) as e:  # added more error handling.
        print(f"Error processing {input_json}: {e}")
        return tg_pair_list


def process_json_folder(
    folder_path,
    gene_id_to_tg_id_annotation_dict,
    gene_id_to_tg_id_region_dict,
    tg_id_pair_to_link_type_dict,
    gene_id_tg_id_to_unique_id_and_category_dict,
    output_file="transcript_segment_pair_info.txt",
):
    """
    Processes all JSON files in a folder using the parse_json function and outputs the aggregated counts to a text file.

    Args:
        folder_path (str): Path to the folder containing JSON files.
        trx_to_mega_exon_id_annotation_dict (dict): Dictionary mapping transcript IDs to mega-exon annotations.
        output_file (str): Path to the output text file.
    """
    folder = Path(folder_path)

    if not folder.is_dir():
        print(f"Error: {folder_path} is not a valid directory.")
        return

    with open(output_file, "w") as f:
        f.write(
            "source_unique_id\ttarget_unique_id\tsource_category\ttarget_category\tgene_id\tsource_tg_id\ttarget_tg_id\tsource_region\ttarget_region\tsource_annotation\ttarget_annotation\tlink_category\tlink_subcategory\ttg_pair_category\n"
        )  # Write header
        for file_path in folder.glob("*.json"):
            result = parse_json(
                str(file_path),
                gene_id_to_tg_id_annotation_dict,
                tg_id_pair_to_link_type_dict,
            )

            for item in result:
                gene_id = item["gene_id"]
                source_tg_id = item["source_tg_id"]
                target_tg_id = item["target_tg_id"]

                source_region = gene_id_to_tg_id_region_dict[gene_id][source_tg_id]
                target_region = gene_id_to_tg_id_region_dict[gene_id][target_tg_id]

                source_tg_info = gene_id_tg_id_to_unique_id_and_category_dict[
                    f"{gene_id}#{source_tg_id}"
                ]
                target_tg_info = gene_id_tg_id_to_unique_id_and_category_dict[
                    f"{gene_id}#{target_tg_id}"
                ]

                source_unique_id = source_tg_info["unique_id"]
                target_unique_id = target_tg_info["unique_id"]

                source_category = source_tg_info["category"]
                target_category = target_tg_info["category"]

                f.write(
                    f'{source_unique_id}\t{target_unique_id}\t{source_category}\t{target_category}\t{gene_id}\t{source_tg_id}\t{target_tg_id}\t{source_region}\t{target_region}\t{item["source_annotation"]}\t{item["target_annotation"]}\t{item["link_category"]}\t{item["link_subcategory"]}\t{item["tg_pair_category"]}\n'
                )

    print(f"Transcript segment pair information written to {output_file}")


def obtain_unique_id_and_category(in_transcript_segment_file):
    """Obtain unique_id and the corresponding category for TGs."""
    category_group = {
        "full-splice_match": "FSM",
        "incomplete-splice_match": "ISM",
        "novel_in_catalog": "NIC",
        "novel_not_in_catalog": "NNC",
        "genic": "Genic genomic",
        "fusion": "fusion",
        "antisense": "antisense",
        "intergenic": "intergenic",
        "genic_intron": "genic_intron",
    }
    gene_id_tg_id_to_unique_id_and_category_dict = {}
    with open(in_transcript_segment_file) as f:
        f.readline()
        for line in f:
            l = line.rstrip("\n").split("\t")
            unique_id = l[0]
            gene_id = l[1]
            tg_id = l[2]
            _category = l[4]
            key = f"{gene_id}#{tg_id}"
            category = category_group.get(_category, "Unk")
            gene_id_tg_id_to_unique_id_and_category_dict[key] = {
                "unique_id": unique_id,
                "category": category,
            }
    return gene_id_tg_id_to_unique_id_and_category_dict


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate adjacent segments file.")
    parser.add_argument(
        "-i",
        "--input",
        action="store",
        dest="gtf",
        help="SQANTI annotated GTF file",
        required=True,
    )

    parser.add_argument(
        "-a",
        "--anno",
        action="store",
        dest="anno",
        help="annotation file",
        required=True,
    )

    parser.add_argument(
        "-t",
        "--transcript",
        action="store",
        dest="transcript",
        help="transcript segment file",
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
        help="output file for adjacent segments",
    )

    parser.add_argument("-v", "--version", action="version", version="%(prog)s 1.0")
    args = parser.parse_args()

    in_gtf = args.gtf
    in_anno = args.anno
    in_transcript_segment_file = args.transcript

    in_folder = args.folder
    out_file = args.output

    (
        sr_dict,
        trx_to_segment_id_region_dict,
        trx_to_segment_id_gtf_lines_dict,
        trx_to_segment_id_exons_dict,
        trx_to_segment_id_category_dict,
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_overlapped_gene_dict,
        trx_to_segment_id_ref_length_dict,
        trx_id_to_gene_id_dict,
    ) = isoseq_gtf_parser(in_gtf)

    tg_id_pair_to_link_type_dict = parse_annotation_file(in_anno)

    gene_id_to_tg_id_region_dict = obtain_tg_regions(trx_to_segment_id_region_dict, trx_id_to_gene_id_dict)

    gene_id_to_tg_id_annotation_dict = annotate_segments(
        trx_to_segment_id_associated_gene_dict,
        trx_to_segment_id_category_dict,
        trx_id_to_gene_id_dict,
    )

    gene_id_tg_id_to_unique_id_and_category_dict = obtain_unique_id_and_category(
        in_transcript_segment_file
    )

    process_json_folder(
        in_folder,
        gene_id_to_tg_id_annotation_dict,
        gene_id_to_tg_id_region_dict,
        tg_id_pair_to_link_type_dict,
        gene_id_tg_id_to_unique_id_and_category_dict,
        out_file,
    )
