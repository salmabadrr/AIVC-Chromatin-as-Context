
"""Convert one ATAC library to EpiAgent input. Run in WSL with bedtools."""
from importlib import import_module
import argparse
from contextlib import ExitStack
import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np


def read_cell_barcodes(rna_h5):
    """Read the retained cell IDs from the matching filtered RNA file."""
    with h5py.File(rna_h5, "r") as rna_file:
        return [barcode.decode() for barcode in rna_file["matrix/barcodes"][:]]


def filter_fragments(fragments_file, cell_barcodes, group_size, work_dir):
    """Keep matching fragments and write them in small groups of cells."""
    barcode_to_group = {}
    for index, barcode in enumerate(cell_barcodes):
        barcode_to_group[barcode] = index // group_size

    # ExitStack closes all group files when filtering finishes.
    group_files = {}
    with ExitStack() as stack:
        outputs = {}
        with gzip.open(fragments_file, "rt") as file:
            for line in file:
                if line.startswith("#"):
                    continue
                columns = line.split("\t")
                barcode = columns[3]

                if barcode in barcode_to_group:
                    group = barcode_to_group[barcode]
                    if group not in outputs:
                        group_files[group] = work_dir / f"group{group}.bed"
                        outputs[group] = stack.enter_context(group_files[group].open("w"))
                    outputs[group].write(line)

    return [group_files[group] for group in sorted(group_files)]


def build_group_matrix(group_file, ccre_file, construct_matrix):
    """Find fragment–cCRE overlaps and let EpiAgent count them."""
    overlap_file = group_file.with_suffix(".intersect.tsv")
    with overlap_file.open("w") as output:
        subprocess.run(
            ["bedtools", "intersect", "-a", str(group_file),
             "-b", str(ccre_file), "-wa", "-wb"],
            stdout=output,
            check=True,
        )
    matrix = construct_matrix(str(overlap_file), str(ccre_file))
    overlap_file.unlink()
    group_file.unlink()
    return matrix


def filter_and_tokenize(counts, accessible_ccres, min_ccres, reference_frequency):

    global_TFIDF = import_module("epiagent.preprocessing").global_TFIDF
    tokenization = import_module("epiagent.tokenization").tokenization

    # quality filtering
    filtered_counts = counts[accessible_ccres >= min_ccres].copy()
    print(f"kept {filtered_counts.n_obs} cells with at least {min_ccres} cCREs")
    #Number of observations is the number of remaining cells

    #calcualte the tdif based on how much ccre is in the cell and redudant in the reference
    weighted = global_TFIDF(filtered_counts, reference_frequency)
    #make it into cell sentences which is the input epiagent takes
    tokenization(weighted)
    return weighted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fragments", type=Path, required=True)
    parser.add_argument("--rna-h5", type=Path, required=True)
    parser.add_argument("--ccre", type=Path, required=True)
    parser.add_argument("--epiagent-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--group-size", type=int, default=300)
    parser.add_argument("--max-cells", type=int, default=None)
    parser.add_argument("--min-ccres", type=int, default=500)
    args = parser.parse_args()
    if args.group_size < 1:
        parser.error("--group-size must be at least 1")

    sys.path.insert(0, str(args.epiagent_dir.resolve()))

