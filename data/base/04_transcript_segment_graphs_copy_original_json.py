import argparse
import os
import shutil
import re

def process_json_files(original_folder, filtered_folder, output_folder):
    """
    Processes JSON files from two folders based on cell type and gene ID matching,
    extracting the cell type and gene ID from the filenames.

    Args:
        cyto_folder (str): Path to the folder containing cytological JSON files.
        gene_folder (str): Path to the folder containing gene-related JSON files.
        output_folder (str): Path to the output folder where matching files will be copied.
    """

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    gene_files = {}  # Dictionary to store gene files for quick lookup

    # Load gene files into memory
    for filename in os.listdir(filtered_folder):
        if filename.endswith(".json"):
            match = re.match(r"([^_]+)_([^_]+)\.json", filename)
            if match:
                cell_type = match.group(1)
                gene_id = match.group(2)
                gene_files[f"{cell_type}_{gene_id}"] = os.path.join(filtered_folder, filename)

    for filename in os.listdir(original_folder):
        if filename.endswith("_cy.json"):
            match = re.match(r"([^_]+)_([^_]+)_cy\.json", filename)
            if match:
                cell_type = match.group(1)
                gene_id = match.group(2)
                key = f"{cell_type}_{gene_id}"
                org_filepath = os.path.join(original_folder, filename)

                if key in gene_files:
                    gene_filepath = gene_files[key]
                    gene_filename = os.path.basename(gene_filepath)
                    output_filepath = os.path.join(output_folder, gene_filename)
                    print(f"{org_filepath=}, {output_filepath}")
                    shutil.copy2(org_filepath, output_filepath)
                    print(f"Copied {filename} to {output_folder}")

def main():
    parser = argparse.ArgumentParser(description="Process JSON files based on cell type and gene ID matching (from filenames).")
    parser.add_argument("original_folder", help="Path to the folder containing original JSON files.")
    parser.add_argument("filtered_folder", help="Path to the folder containing filtered JSON files.")
    parser.add_argument("output_folder", help="Path to the output folder.")

    args = parser.parse_args()

    process_json_files(args.original_folder, args.filtered_folder, args.output_folder)

if __name__ == "__main__":
    main()
