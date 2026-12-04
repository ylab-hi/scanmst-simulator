#!/usr/bin/env python
"""Helper functions."""

# ===============================================
import gzip
import os.path
from itertools import tee
from pathlib import Path

from bx.intervals.intersection import IntervalTree

__all__ = [
    "pairwise",
    "real_path",
    "to_wt_and_mt_fasta",
    "blacklist_bed_to_interval_tree",
    "bed_to_interval_tree",
    "default_vntr_bed",
]

# hg38 VNTR regions from Severus (KolmogorovLab):
# https://raw.githubusercontent.com/KolmogorovLab/Severus/refs/heads/main/vntrs/human_GRCh38_no_alt_analysis_set.trf.bed
DEFAULT_VNTR_BED = (
    Path(__file__).parent / "data" / "human_GRCh38_no_alt_analysis_set.trf.bed.gz"
)


def default_vntr_bed() -> str:
    """Path of the bundled hg38 VNTR BED file."""
    return str(DEFAULT_VNTR_BED)


def pairwise(iterable):
    """The same as itertools.pairwise from python 3.10.

    s -> (s0,s1), (s1,s2), (s2, s3), ...
    """
    a, b = tee(iterable)
    next(b, None)
    return zip(a, b, strict=False)


def real_path(output_prefix) -> str:
    """Obtain real path according to the output_prefix."""
    if output_prefix.startswith("~"):
        real_path = os.path.join(
            os.path.expanduser("~"), output_prefix.replace("~/", "")
        )
    else:
        real_path = os.path.abspath(output_prefix)
    return real_path


def to_wt_and_mt_fasta(input_dict: dict, output_prefix: str):
    """Output WT and MT fasta."""
    output_prefix = real_path(output_prefix)
    with (
        open(f"{output_prefix}.WT.fa", "w") as wt_fa,
        open(f"{output_prefix}.MT.fa", "w") as mt_fa,
    ):
        for trx_id in input_dict:
            _segment_list = input_dict[trx_id]
            mt_seq = ""
            mt_seq_len = []
            for _idx, _segment in enumerate(_segment_list, 1):
                # concatenate the segment MT sequence and the insertion sequence
                if _segment.insertion:
                    __segment_mt_seq = _segment.mt_seq + _segment.insertion
                else:
                    __segment_mt_seq = _segment.mt_seq
                mt_seq += __segment_mt_seq
                mt_seq_len.append(str(len(__segment_mt_seq)))

                wt_seq = _segment.wt_seq
                if wt_seq:
                    wt_fa.write(f">{trx_id}_{_idx}\n{wt_seq}\n")
            mt_seq_len_info = "|".join(mt_seq_len)
            if mt_seq:
                mt_fa.write(f">{trx_id} {mt_seq_len_info}\n{mt_seq}\n")


def bed_to_interval_tree(bed_file):
    """Parse a BED file (plain or gzipped) to interval trees keyed by chromosome.

    Only the first three (tab- or space-separated) columns are used; blank lines
    and '#', 'track' and 'browser' header lines are skipped.
    """
    if bed_file is None:
        return None

    opener = gzip.open if str(bed_file).endswith(".gz") else open
    forest = {}
    with opener(bed_file, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom, start, end = line.split()[:3]
            tree = forest.get(chrom)
            if tree is None:
                tree = IntervalTree()
                forest[chrom] = tree
            tree.add(int(start), int(end), 1)
    return forest


# kept for backward compatibility
blacklist_bed_to_interval_tree = bed_to_interval_tree
