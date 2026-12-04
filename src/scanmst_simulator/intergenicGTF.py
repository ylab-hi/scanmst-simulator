#!/usr/bin/env python
"""Upstream/downstream intergenic regions of genes (pure Python).

Replaces the former bedtools pipeline::

    genes | bedtools sort | bedtools merge | bedtools complement -g genome  -> intergenic gaps
    bedtools closest -D a -id  (nearest gap upstream of each gene, strand-aware)
    bedtools closest -D a -iu  (nearest gap downstream of each gene, strand-aware)

All coordinates are 0-based, half-open (BED/HTSeq convention).
"""
from bisect import bisect_left
from bisect import bisect_right
from collections import defaultdict
from scanmst_simulator import LoggerType
from typing import Dict
from typing import Iterable
from typing import List
from typing import NamedTuple
from typing import Tuple

import HTSeq  # type: ignore
from pyfaidx import Fasta  # type: ignore


class GeneRecord(NamedTuple):
    """A 'gene' feature of the annotation (0-based, half-open)."""

    chrom: str
    start: int
    end: int
    strand: str
    name: str


def chrom_sizes_from_fasta(reference: str) -> Dict[str, int]:
    """Chromosome lengths from the reference FASTA index (.fai is built if missing)."""
    fasta = Fasta(reference)
    try:
        return {name: len(record) for name, record in fasta.items()}
    finally:
        fasta.close()


def merge_intervals(intervals: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge overlapping and book-ended intervals (like `bedtools merge`)."""
    merged: List[List[int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def complement_intervals(
    merged: List[Tuple[int, int]], chrom_length: int
) -> List[Tuple[int, int]]:
    """Gaps of sorted, merged intervals within [0, chrom_length) (like `bedtools complement`)."""
    gaps = []
    pos = 0
    for start, end in merged:
        if start > pos:
            gaps.append((pos, start))
        pos = max(pos, end)
    if pos < chrom_length:
        gaps.append((pos, chrom_length))
    return gaps


def gene_to_intergenic_regions(
    genes: List[GeneRecord],
    chrom_sizes: Dict[str, int],
    logger: LoggerType,
) -> Dict[str, Dict[str, HTSeq.GenomicInterval]]:
    """Nearest intergenic gap on the 5' (upstream) and 3' (downstream) side of each gene.

    Strand-aware like `bedtools closest -D a`: for '-' strand genes, upstream is the
    gap at higher coordinates. When a side has no gap (e.g. a gene touching the
    chromosome end), a zero-length interval at the gene boundary is returned, so no
    sequence can be taken from it. If a gene name occurs more than once, the record
    that sorts last (by chromosome, start) wins, as with the former bedtools output.
    """
    by_chrom: Dict[str, List[GeneRecord]] = defaultdict(list)
    for gene in genes:
        by_chrom[gene.chrom].append(gene)

    missing = sorted(chrom for chrom in by_chrom if chrom not in chrom_sizes)
    if missing:
        logger.warning(
            f"{len(missing)} annotation chromosome(s) not in the reference FASTA "
            f"(e.g. {missing[0]}); their genes get no intergenic regions."
        )

    result: Dict[str, Dict[str, HTSeq.GenomicInterval]] = {}
    for chrom in sorted(by_chrom):
        chrom_genes = sorted(by_chrom[chrom], key=lambda g: (g.start, g.end))
        if chrom in chrom_sizes:
            merged = merge_intervals((g.start, g.end) for g in chrom_genes)
            gaps = complement_intervals(merged, chrom_sizes[chrom])
        else:
            gaps = []
        gap_starts = [s for s, _ in gaps]
        gap_ends = [e for _, e in gaps]

        for gene in chrom_genes:
            # nearest gap ending at/before the gene start, and starting at/after its end
            left_idx = bisect_right(gap_ends, gene.start) - 1
            right_idx = bisect_left(gap_starts, gene.end)
            left = (
                gaps[left_idx] if left_idx >= 0 else (gene.start, gene.start)
            )
            right = (
                gaps[right_idx] if right_idx < len(gaps) else (gene.end, gene.end)
            )
            upstream, downstream = (right, left) if gene.strand == "-" else (left, right)
            result[gene.name] = {
                "upstream": HTSeq.GenomicInterval(chrom, upstream[0], upstream[1], "."),
                "downstream": HTSeq.GenomicInterval(
                    chrom, downstream[0], downstream[1], "."
                ),
            }
    return result
