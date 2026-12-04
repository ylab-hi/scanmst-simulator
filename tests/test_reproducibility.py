"""--seed must give identical output regardless of Python's string-hash randomization."""

import os
import random
import subprocess
import sys

import pytest


def write_multi_transcript_annotation(tmp_path):
    rng = random.Random(5)
    sizes = {"chr1": 120000, "chr2": 120000, "chr3": 120000}
    fasta = tmp_path / "ref.fa"
    with open(fasta, "w") as fa:
        for chrom, size in sizes.items():
            seq = "".join(rng.choice("ACGT") for _ in range(size))
            fa.write(f">{chrom}\n")
            for i in range(0, size, 60):
                fa.write(seq[i : i + 60] + "\n")
    gtf = tmp_path / "anno.gtf"
    with open(gtf, "w") as out:
        for chrom in sizes:
            pos = 1000
            for g in range(25):
                name = f"{chrom}_G{g}"
                strand = rng.choice("+-")
                exons = [(pos + i * 400, pos + i * 400 + 149) for i in range(6)]
                gene_end = exons[-1][1]
                attr = f'gene_id "{name}"; gene_name "{name}";'
                out.write(
                    f"{chrom}\tsim\tgene\t{pos}\t{gene_end}\t.\t{strand}\t.\t{attr}\n"
                )
                # several transcripts per gene with different exon subsets
                for t, subset in enumerate(
                    [exons, exons[:5], exons[1:], exons[::2] + [exons[-1]]]
                ):
                    tattr = attr + f' transcript_id "{name}.{t}";'
                    for s, e in subset:
                        out.write(
                            f"{chrom}\tsim\texon\t{s}\t{e}\t.\t{strand}\t.\t{tattr}\n"
                        )
                pos = gene_end + 1500
    vntr = tmp_path / "vntr.bed"
    vntr.write_text("chr1\t1\t2\n")
    return gtf, fasta, vntr


@pytest.mark.parametrize(
    "mode",
    [["-c", "single", "--event-type", "ICRL"], ["-c", "multiple", "--hops", "3"]],
)
def test_seed_reproducible_across_hash_seeds(tmp_path, mode):
    gtf, fasta, vntr = write_multi_transcript_annotation(tmp_path)
    outputs = []
    for hash_seed in ("1", "2"):
        workdir = tmp_path / f"run_{mode[1]}_{hash_seed}"
        workdir.mkdir()
        env = dict(os.environ, PYTHONHASHSEED=hash_seed)
        subprocess.run(
            [
                sys.executable,
                "-m",
                "scanmst_simulator",
                "-g",
                str(gtf),
                "-r",
                str(fasta),
                "-o",
                str(workdir / "out"),
                "--vntr",
                str(vntr),
                "-n",
                "15",
                "--seed",
                "7",
                "--min-len",
                "100",
                "--minimum-length",
                "200",
                "--with-microinsertion",
                *mode,
            ],
            check=True,
            cwd=workdir,
            env=env,
            capture_output=True,  # noqa: S603
        )
        outputs.append(
            [(workdir / f"out.{ext}").read_text() for ext in ("gtf", "MT.fa", "WT.fa")]
            + [
                "\n".join(
                    line
                    for line in (workdir / "out.vcf").read_text().splitlines()
                    if not line.startswith("##fileDate")
                )
            ]
        )
    assert outputs[0] == outputs[1]
