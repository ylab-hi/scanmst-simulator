"""Tests for GTFReader annotation parsing, filtering, sorting, and intron derivation."""

from pathlib import Path

from scanmst_simulator.GTFReader import GTFReader

from . import FakeLogger


def _write_fasta(path: Path, chrom_sizes: dict[str, int]) -> Path:
    with open(path, "w") as fa:
        for chrom, size in chrom_sizes.items():
            fa.write(f">{chrom}\n")
            seq = "ACGT" * ((size // 4) + 1)
            seq = seq[:size]
            for i in range(0, size, 60):
                fa.write(seq[i : i + 60] + "\n")
    return path


def test_gtfreader_refseq_attributes_and_unassigned_filtering(tmp_path):
    fasta = _write_fasta(tmp_path / "ref.fa", {"chr1": 10000})
    gtf = tmp_path / "refseq.gtf"
    lines = [
        # RefSeq-style 'gene' attribute (no 'gene_name'), plus an unassigned transcript
        'chr1\tRefSeq\tgene\t101\t900\t.\t+\t.\tgene_id "id1"; gene "REF_GENE";',
        'chr1\tRefSeq\texon\t101\t200\t.\t+\t.\tgene_id "id1"; gene "REF_GENE"; transcript_id "NM_001";',
        'chr1\tRefSeq\texon\t401\t500\t.\t+\t.\tgene_id "id1"; gene "REF_GENE"; transcript_id "NM_001";',
        (
            "chr1\tRefSeq\texon\t701\t900\t.\t+\t.\t"
            'gene_id "id1"; gene "REF_GENE"; transcript_id "unassigned_transcript_1";'
        ),
        # Gene whose only exons are unassigned or empty transcript_id -> excluded from chrom_to_genes
        'chr1\tRefSeq\tgene\t1501\t2000\t.\t-\t.\tgene_id "id2"; gene "ONLY_UNASSIGNED";',
        (
            "chr1\tRefSeq\texon\t1501\t1700\t.\t-\t.\t"
            'gene_id "id2"; gene "ONLY_UNASSIGNED"; transcript_id "unassigned_transcript_2";'
        ),
        'chr1\tRefSeq\texon\t1801\t2000\t.\t-\t.\tgene_id "id2"; gene "ONLY_UNASSIGNED"; transcript_id "";',
        # Gene with no exon rows at all -> excluded from chrom_to_genes, kept in intergenic calculation
        'chr1\tGENCODE\tgene\t3001\t3500\t.\t+\t.\tgene_id "id3"; gene_name "PSEUDO_NO_EXONS";',
        # GENCODE-style gene_name
        'chr1\tGENCODE\tgene\t5001\t5800\t.\t-\t.\tgene_id "id4"; gene_name "GENC_GENE";',
        'chr1\tGENCODE\texon\t5001\t5200\t.\t-\t.\tgene_id "id4"; gene_name "GENC_GENE"; transcript_id "ENST_1";',
        'chr1\tGENCODE\texon\t5501\t5800\t.\t-\t.\tgene_id "id4"; gene_name "GENC_GENE"; transcript_id "ENST_1";',
    ]
    gtf.write_text("\n".join(lines) + "\n")

    reader = GTFReader(str(gtf), str(fasta), FakeLogger(), intergenic_buffer=0)
    reader.parser()

    assert reader.chrom_to_genes["chr1"] == [
        ("REF_GENE", "+"),
        ("GENC_GENE", "-"),
    ]
    assert reader.gene_to_trx["REF_GENE"] == {"NM_001"}
    assert "unassigned_transcript_1" not in reader.trx_to_exons
    assert "unassigned_transcript_2" not in reader.trx_to_exons
    assert "" not in reader.trx_to_exons
    # Non-exon-bearing genes still bound neighboring intergenic intervals
    assert set(reader.gene_to_intergenic) == {
        "REF_GENE",
        "ONLY_UNASSIGNED",
        "PSEUDO_NO_EXONS",
        "GENC_GENE",
    }
    # Downstream gap of REF_GENE [100, 900) ends at ONLY_UNASSIGNED [1500, 2000)
    down = reader.gene_to_intergenic["REF_GENE"]["downstream"]
    assert (down.start, down.end) == (900, 1500)


def test_gtfreader_excludes_sex_and_mitochondrial_chromosomes(tmp_path):
    chroms = {
        "chr1": 5000,
        "chr2": 5000,
        "chrX": 5000,
        "chrY": 5000,
        "chrM": 5000,
        "MT": 5000,
    }
    fasta = _write_fasta(tmp_path / "ref.fa", chroms)
    gtf = tmp_path / "chroms.gtf"
    lines = []
    for chrom in chroms:
        gname = f"G_{chrom}"
        attr = f'gene_id "{gname}"; gene_name "{gname}";'
        tattr = attr + f' transcript_id "{gname}.1";'
        lines.append(f"{chrom}\tsim\tgene\t101\t800\t.\t+\t.\t{attr}")
        lines.append(f"{chrom}\tsim\texon\t101\t300\t.\t+\t.\t{tattr}")
        lines.append(f"{chrom}\tsim\texon\t501\t800\t.\t+\t.\t{tattr}")
    gtf.write_text("\n".join(lines) + "\n")

    reader = GTFReader(str(gtf), str(fasta), FakeLogger())
    reader.parser()

    assert set(reader.chrom_to_genes) == {"chr1", "chr2"}
    for excluded in ("chrX", "chrY", "chrM", "MT"):
        assert excluded not in reader.chrom_to_genes


def test_gtfreader_sorts_genes_exons_and_derives_introns(tmp_path):
    fasta = _write_fasta(tmp_path / "ref.fa", {"chr1": 10000})
    gtf = tmp_path / "unsorted.gtf"
    lines = [
        # Written out of coordinate order on chr1: G_LATE (5001..6000), G_EARLY (501..900), G_MID (2001..3000)
        # G_LATE has 4 exons listed in descending genomic order ('-' strand convention)
        'chr1\tsim\tgene\t5001\t6000\t.\t-\t.\tgene_id "G_LATE"; gene_name "G_LATE";',
        'chr1\tsim\texon\t5701\t6000\t.\t-\t.\tgene_id "G_LATE"; gene_name "G_LATE"; transcript_id "T_REV";',
        'chr1\tsim\texon\t5401\t5600\t.\t-\t.\tgene_id "G_LATE"; gene_name "G_LATE"; transcript_id "T_REV";',
        'chr1\tsim\texon\t5201\t5300\t.\t-\t.\tgene_id "G_LATE"; gene_name "G_LATE"; transcript_id "T_REV";',
        'chr1\tsim\texon\t5001\t5100\t.\t-\t.\tgene_id "G_LATE"; gene_name "G_LATE"; transcript_id "T_REV";',
        # G_EARLY has a single-exon transcript (0 introns)
        'chr1\tsim\tgene\t501\t900\t.\t+\t.\tgene_id "G_EARLY"; gene_name "G_EARLY";',
        'chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id "G_EARLY"; gene_name "G_EARLY"; transcript_id "T_SINGLE";',
        # G_MID has both a single-exon isoform and a two-exon isoform (1 intron)
        'chr1\tsim\tgene\t2001\t3000\t.\t+\t.\tgene_id "G_MID"; gene_name "G_MID";',
        'chr1\tsim\texon\t2001\t3000\t.\t+\t.\tgene_id "G_MID"; gene_name "G_MID"; transcript_id "T_MID_1";',
        'chr1\tsim\texon\t2001\t2300\t.\t+\t.\tgene_id "G_MID"; gene_name "G_MID"; transcript_id "T_MID_2";',
        'chr1\tsim\texon\t2701\t3000\t.\t+\t.\tgene_id "G_MID"; gene_name "G_MID"; transcript_id "T_MID_2";',
    ]
    gtf.write_text("\n".join(lines) + "\n")

    reader = GTFReader(str(gtf), str(fasta), FakeLogger())
    reader.parser()

    assert reader.chrom_to_genes["chr1"] == [
        ("G_EARLY", "+"),
        ("G_MID", "+"),
        ("G_LATE", "-"),
    ]
    exons_rev = reader.trx_to_exons["T_REV"]
    assert [(e.start, e.end) for e in exons_rev] == [
        (5000, 5100),
        (5200, 5300),
        (5400, 5600),
        (5700, 6000),
    ]
    introns_rev = reader.trx_to_introns["T_REV"]
    assert [(iv.chrom, iv.start, iv.end, iv.strand) for iv in introns_rev] == [
        ("chr1", 5100, 5200, "-"),
        ("chr1", 5300, 5400, "-"),
        ("chr1", 5600, 5700, "-"),
    ]
    assert reader.trx_to_introns["T_SINGLE"] == []
    assert reader.trx_to_introns["T_MID_1"] == []
    assert [
        (iv.start, iv.end, iv.strand) for iv in reader.trx_to_introns["T_MID_2"]
    ] == [(2300, 2700, "+")]
