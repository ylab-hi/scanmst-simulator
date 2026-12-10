#!/usr/bin/env python
"""Upstream/downstream intergenic regions of genes (pure Python).

Replaces the former bedtools pipeline::

    genes | bedtools sort | bedtools merge | bedtools complement -g genome  -> intergenic gaps
    bedtools closest -D a -id  (nearest gap upstream of each gene, strand-aware)
    bedtools closest -D a -iu  (nearest gap downstream of each gene, strand-aware)

All coordinates are 0-based, half-open (BED/HTSeq convention).
"""

import gzip
from bisect import bisect_left
from bisect import bisect_right
from collections import defaultdict
from collections.abc import Iterable
from typing import NamedTuple

import HTSeq  # type: ignore
from pyfaidx import Fasta  # type: ignore

from scanmst_simulator import LoggerType


class GeneRecord(NamedTuple):
    """A 'gene' feature of the annotation (0-based, half-open)."""

    chrom: str
    start: int
    end: int
    strand: str
    name: str


def chrom_sizes_from_fasta(reference: str) -> dict[str, int]:
    """Chromosome lengths from the reference FASTA index (.fai is built if missing)."""
    fasta = Fasta(reference)
    try:
        return {name: len(record) for name, record in fasta.items()}
    finally:
        fasta.close()


def read_bed_intervals(
    bed_files: Iterable[str] | None,
) -> dict[str, list[tuple[int, int]]]:
    """Intervals of BED files (plain or .gz), keyed by chromosome.

    Only the first three columns are used; blank lines and '#', 'track' and
    'browser' header lines are skipped (as in ``helper.bed_to_interval_tree``).
    """
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for bed_file in bed_files or ():
        opener = gzip.open if str(bed_file).endswith(".gz") else open
        with opener(bed_file, "rt") as f:
            for line in f:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                chrom, start, end = line.split()[:3]
                intervals[chrom].append((int(start), int(end)))
    return dict(intervals)


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping and book-ended intervals (like `bedtools merge`)."""
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def complement_intervals(
    merged: list[tuple[int, int]], chrom_length: int
) -> list[tuple[int, int]]:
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
    genes: list[GeneRecord],
    chrom_sizes: dict[str, int],
    logger: LoggerType,
    extra_intervals: dict[str, list[tuple[int, int]]] | None = None,
    buffer: int = 0,
) -> dict[str, dict[str, HTSeq.GenomicInterval]]:
    """Nearest intergenic gap on the 5' (upstream) and 3' (downstream) side of each gene.

    Strand-aware like `bedtools closest -D a`: for '-' strand genes, upstream is the
    gap at higher coordinates. When a side has no gap (e.g. a gene touching the
    chromosome end), a zero-length interval at the gene boundary is returned, so no
    sequence can be taken from it. If a gene name occurs more than once, the record
    that sorts last (by chromosome, start) wins, as with the former bedtools output.

    ``extra_intervals`` (chrom -> [(start, end), ...]) are merged with the gene
    spans before the gaps are computed, so they are avoided like genes. Each
    gene still gets the gap adjacent to it in that union. ``buffer`` bp are then
    trimmed from both ends of every gap, so anything taken from it is at least
    ``buffer`` bp from any gene or extra interval; a gap of at most
    ``2 * buffer`` bp becomes zero-length.
    """
    if buffer < 0:
        raise ValueError(f"buffer must be >= 0, got {buffer}")
    extra_intervals = extra_intervals or {}
    restricted = bool(extra_intervals) or buffer > 0
    usable_before = usable_after = 0
    by_chrom: dict[str, list[GeneRecord]] = defaultdict(list)
    for gene in genes:
        by_chrom[gene.chrom].append(gene)

    missing = sorted(chrom for chrom in by_chrom if chrom not in chrom_sizes)
    if missing:
        logger.warning(
            f"{len(missing)} annotation chromosome(s) not in the reference FASTA "
            f"(e.g. {missing[0]}); their genes get no intergenic regions."
        )

    result: dict[str, dict[str, HTSeq.GenomicInterval]] = {}
    for chrom in sorted(by_chrom):
        chrom_genes = sorted(by_chrom[chrom], key=lambda g: (g.start, g.end))
        if chrom in chrom_sizes:
            spans = [(g.start, g.end) for g in chrom_genes]
            gaps = complement_intervals(merge_intervals(spans), chrom_sizes[chrom])
            if restricted:
                usable_before += _count_downstream(
                    chrom_genes, _adjacent_gaps(chrom_genes, gaps)
                )
                merged = merge_intervals(spans + extra_intervals.get(chrom, []))
                gaps = complement_intervals(merged, chrom_sizes[chrom])
        else:
            gaps = []

        adjacent = _adjacent_gaps(chrom_genes, gaps, buffer)
        usable_after += _count_downstream(chrom_genes, adjacent)
        for gene, (left, right) in zip(chrom_genes, adjacent, strict=True):
            upstream, downstream = (
                (right, left) if gene.strand == "-" else (left, right)
            )
            result[gene.name] = {
                "upstream": HTSeq.GenomicInterval(chrom, upstream[0], upstream[1], "."),
                "downstream": HTSeq.GenomicInterval(
                    chrom, downstream[0], downstream[1], "."
                ),
            }
    if restricted:
        n_extra = sum(len(v) for v in extra_intervals.values())
        logger.info(
            f"Intergenic gaps: {n_extra} extra excluded interval(s), buffer {buffer} bp; "
            f"genes with a non-empty downstream gap: {usable_before} -> {usable_after}"
        )
    return result


def _adjacent_gaps(
    genes: list[GeneRecord], gaps: list[tuple[int, int]], buffer: int = 0
) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """(left, right) gap adjacent to each gene, trimmed by ``buffer`` on both ends.

    Left is the nearest gap ending at/before the gene start, right the nearest
    gap starting at/after its end. A missing or too-short gap is returned as a
    zero-length interval at the gene boundary.
    """
    gap_starts = [s for s, _ in gaps]
    gap_ends = [e for _, e in gaps]
    out = []
    for gene in genes:
        left_idx = bisect_right(gap_ends, gene.start) - 1
        right_idx = bisect_left(gap_starts, gene.end)
        left = gaps[left_idx] if left_idx >= 0 else None
        right = gaps[right_idx] if right_idx < len(gaps) else None
        out.append(
            (
                _trim(left, buffer, gene.start),
                _trim(right, buffer, gene.end),
            )
        )
    return out


def _count_downstream(
    genes: list[GeneRecord], adjacent: list[tuple[tuple[int, int], tuple[int, int]]]
) -> int:
    """Number of genes whose downstream (strand-aware) gap is non-empty."""
    count = 0
    for gene, (left, right) in zip(genes, adjacent, strict=True):
        start, end = left if gene.strand == "-" else right
        count += end > start
    return count


def _trim(gap: tuple[int, int] | None, buffer: int, anchor: int) -> tuple[int, int]:
    """Shrink ``gap`` by ``buffer`` on both ends; zero-length at ``anchor`` if nothing is left."""
    if gap is None or gap[1] - gap[0] <= 2 * buffer:
        return (anchor, anchor)
    return (gap[0] + buffer, gap[1] - buffer)
