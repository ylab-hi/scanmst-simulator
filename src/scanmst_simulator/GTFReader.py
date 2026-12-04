#!/usr/bin/env python
"""GTFFileReader - Reads a GTF file and returns a list of GTFRecords.

GTFFileReader(filename) -> GTFReader object
"""

import operator
from collections import defaultdict

import HTSeq  # type: ignore

from scanmst_simulator import LoggerType

from .intergenicGTF import GeneRecord
from .intergenicGTF import chrom_sizes_from_fasta
from .intergenicGTF import gene_to_intergenic_regions


class GTFReader:
    """GTFReader."""

    def __init__(self, input_gtf: str, reference: str, logger: LoggerType) -> None:
        """Init.

        :param input_gtf: annotation GTF
        :param reference: reference FASTA; its index provides chromosome lengths
                          for the intergenic regions
        """
        self.gtf = input_gtf
        self.reference = reference
        self.logger = logger
        self.gene_records = None
        self.chrom_to_genes = None
        self.gene_to_trx = None
        self.trx_to_exons = None
        self.trx_to_introns = None
        self.gene_to_intergenic = None

    @staticmethod
    def _gtf_parser(in_gtf):
        """Gene => exons in genomicinterval."""
        trx_to_exon = defaultdict(list)
        gene_to_trx = defaultdict(set)
        gtf_file = HTSeq.GFF_Reader(in_gtf)
        gene_positions = []
        gene_positions_dict = {}
        gene_records = []
        available_chroms = set()
        for feature in gtf_file:
            gene_name = feature.attr.get("gene_name") or feature.attr.get("gene")
            if feature.type == "exon":
                trx_id = feature.attr["transcript_id"]
                if trx_id and not trx_id.startswith("unassigned"):
                    trx_to_exon[trx_id].append(feature.iv)
                    gene_to_trx[gene_name].add(trx_id)
            if feature.type == "gene":
                gene_positions.append(
                    {
                        "chrom": feature.iv.chrom,
                        "pos": int(feature.iv.start),
                        "strand": feature.iv.strand,
                        "gene_name": gene_name,
                    }
                )
                gene_positions_dict[gene_name] = (
                    int(feature.iv.start),
                    int(feature.iv.end),
                )
                gene_records.append(
                    GeneRecord(
                        feature.iv.chrom,
                        int(feature.iv.start),
                        int(feature.iv.end),
                        feature.iv.strand,
                        gene_name,
                    )
                )

                available_chroms.add(feature.iv.chrom)
        if "chrM" in available_chroms:
            available_chroms.remove("chrM")
        if "MT" in available_chroms:
            available_chroms.remove("MT")
        # remove chrX and chrY due to the Human Pseudoautosomal Region
        if "chrX" in available_chroms:
            available_chroms.remove("chrX")
        if "chrY" in available_chroms:
            available_chroms.remove("chrY")

        gene_positions.sort(key=operator.itemgetter("chrom"))
        gene_positions.sort(key=operator.itemgetter("pos"))

        # chrom => (gene_name, strand)
        chrom_to_ordered_genes = defaultdict(list)
        for item in gene_positions:
            chrom = item["chrom"]
            gene_name = item["gene_name"]
            strand = item["strand"]
            if chrom in available_chroms and gene_name in gene_to_trx:
                chrom_to_ordered_genes[chrom].append((gene_name, strand))

        sorted_trx_to_exon = {}
        for trx_id in trx_to_exon:
            tmp_exons = trx_to_exon[trx_id]
            tmp_exons.sort(key=lambda x: x.start)
            sorted_trx_to_exon[trx_id] = tmp_exons
        trx_to_exon = None
        return chrom_to_ordered_genes, gene_to_trx, sorted_trx_to_exon, gene_records

    @staticmethod
    def _obtain_trx_to_intron(trx_to_exons):
        """Obtain transcript to introns dictionary."""
        trx_to_introns = defaultdict(list)
        for trx_id in trx_to_exons:
            strand = trx_to_exons[trx_id][0].strand
            chrm = trx_to_exons[trx_id][0].chrom
            tmp_list = []
            for i in trx_to_exons[trx_id]:
                tmp_list.append(i.start)
                tmp_list.append(i.end)
            tmp_list.pop(0)
            tmp_list.pop(-1)
            if len(tmp_list) >= 2:
                for j, k in zip(tmp_list[0::2], tmp_list[1::2], strict=True):
                    trx_to_introns[trx_id].append(
                        HTSeq.GenomicInterval(chrm, j, k, strand)
                    )
        return trx_to_introns

    def parser(self):
        """Parse the annotation GTF file to generate serval useful dictionaries."""
        (
            self.chrom_to_genes,
            self.gene_to_trx,
            self.trx_to_exons,
            self.gene_records,
        ) = GTFReader._gtf_parser(self.gtf)
        self.trx_to_introns = GTFReader._obtain_trx_to_intron(self.trx_to_exons)
        self.gene_to_intergenic = gene_to_intergenic_regions(
            self.gene_records, chrom_sizes_from_fasta(self.reference), self.logger
        )
