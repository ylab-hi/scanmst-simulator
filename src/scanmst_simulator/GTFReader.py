#!/usr/bin/env python
"""Parse an annotation GTF (GENCODE or RefSeq) into the lookups the simulator needs.

Usage::

    reader = GTFReader(gtf, reference_fasta, logger)
    reader.parser()
    reader.chrom_to_genes, reader.gene_to_trx, reader.trx_to_exons,
    reader.trx_to_introns, reader.gene_to_intergenic
"""

import operator
from collections import defaultdict

import HTSeq  # type: ignore

from scanmst_simulator import LoggerType

from .intergenicGTF import GeneRecord
from .intergenicGTF import chrom_sizes_from_fasta
from .intergenicGTF import gene_to_intergenic_regions
from .intergenicGTF import read_bed_intervals

# default minimum distance (bp) between intergenic segments and annotated genes
DEFAULT_INTERGENIC_BUFFER = 2000


class GTFReader:
    """Annotation lookups built from a GTF file (filled in by ``parser()``).

    Attributes:
        chrom_to_genes: chrom -> [(gene_name, strand), ...] ordered by gene start.
            chrX, chrY and chrM are left out, and so are genes without any
            exon-bearing transcript.
        gene_to_trx: gene_name -> set of transcript IDs.
        trx_to_exons: transcript ID -> exons (HTSeq intervals) sorted by start.
        trx_to_introns: transcript ID -> introns between consecutive exons.
        gene_to_intergenic: gene_name -> {"upstream"/"downstream": intergenic gap}.
        gene_records: every "gene" feature, used for the intergenic gaps.
    """

    def __init__(
        self,
        input_gtf: str,
        reference: str,
        logger: LoggerType,
        intergenic_exclude: list[str] | tuple[str, ...] | None = None,
        intergenic_buffer: int = DEFAULT_INTERGENIC_BUFFER,
    ) -> None:
        """Init.

        :param input_gtf: annotation GTF
        :param reference: reference FASTA; its index provides chromosome lengths
                          for the intergenic regions
        :param intergenic_exclude: BED files of extra regions that intergenic
                          gaps must avoid (in addition to the GTF genes)
        :param intergenic_buffer: bp trimmed from both ends of every intergenic gap
        """
        self.gtf = input_gtf
        self.reference = reference
        self.logger = logger
        self.intergenic_exclude = intergenic_exclude
        self.intergenic_buffer = intergenic_buffer
        self.gene_records = None
        self.chrom_to_genes = None
        self.gene_to_trx = None
        self.trx_to_exons = None
        self.trx_to_introns = None
        self.gene_to_intergenic = None

    @staticmethod
    def _gtf_parser(in_gtf):
        """Read genes and exons from the GTF.

        Returns ``(chrom_to_genes, gene_to_trx, trx_to_exons, gene_records)``;
        see the class docstring. The gene name is ``gene_name`` (GENCODE) or,
        if absent, ``gene`` (RefSeq). RefSeq's ``unassigned_transcript_*``
        entries are skipped.
        """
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
        # remove chrX and chrY due to the Human Pseudoautosomal Region (PAR genes
        # appear on both, under the same gene name)
        if "chrX" in available_chroms:
            available_chroms.remove("chrX")
        if "chrY" in available_chroms:
            available_chroms.remove("chrY")

        gene_positions.sort(key=operator.itemgetter("chrom"))
        gene_positions.sort(key=operator.itemgetter("pos"))

        # chrom => [(gene_name, strand)] in position order (the stable sort above
        # orders by start); the intra-chromosomal hoppers pick partner genes by
        # their index in this list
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
        """Derive each transcript's introns as the gaps between consecutive exons.

        Exon boundaries are flattened to ``[s1, e1, s2, e2, ...]``; dropping the
        first start and the last end leaves ``(e1, s2), (e2, s3), ...``. Introns
        get the transcript's strand. Single-exon transcripts get no introns.
        """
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
        """Parse the GTF and fill in all lookups (see the class docstring).

        Chromosome lengths for the intergenic gaps come from the reference FASTA
        index.
        """
        (
            self.chrom_to_genes,
            self.gene_to_trx,
            self.trx_to_exons,
            self.gene_records,
        ) = GTFReader._gtf_parser(self.gtf)
        self.trx_to_introns = GTFReader._obtain_trx_to_intron(self.trx_to_exons)
        self.gene_to_intergenic = gene_to_intergenic_regions(
            self.gene_records,
            chrom_sizes_from_fasta(self.reference),
            self.logger,
            extra_intervals=read_bed_intervals(self.intergenic_exclude),
            buffer=self.intergenic_buffer,
        )
