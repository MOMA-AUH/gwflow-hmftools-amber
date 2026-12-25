"""Generate two indexed synthetic BAMs with known allele fractions on a toy chr21."""

import subprocess
from pathlib import Path

SITES = range(1000, 101000, 1000)


def make_bam(role, sample, alt_count):
    directory = Path("data", role)
    directory.mkdir()
    bam = directory / "reads.bam"
    sam = directory / "reads.sam"
    with sam.open("w") as out:
        print("@HD\tVN:1.6\tSO:coordinate", file=out)
        print("@SQ\tSN:chr21\tLN:101000", file=out)
        print(f"@RG\tID:one\tSM:{sample}", file=out)
        for site in SITES:
            for read in range(40):
                base = "C" if read < alt_count else "A"
                sequence = "A" * 50 + base + "A" * 49
                print(f"r{site}_{read}\t0\tchr21\t{site - 50}\t60\t100M\t*\t0\t0\t"
                      f"{sequence}\t{'I' * 100}\tRG:Z:one", file=out)
    subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True)
    sam.unlink()
    subprocess.run(["samtools", "index", bam, f"indexes/{role}.bai"], check=True)


if __name__ == "__main__":
    Path("data").mkdir()
    Path("indexes").mkdir()
    Path("data/reference.fa").write_text(">chr21\n" + ("A" * 100 + "\n") * 1010)
    subprocess.run(["samtools", "faidx", "data/reference.fa"], check=True)
    with Path("data/loci.vcf").open("w") as out:
        print("##fileformat=VCFv4.2", file=out)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", file=out)
        for site in SITES:
            print(f"chr21\t{site}\t.\tA\tC\t.\tPASS\t.", file=out)
    make_bam("tumor", "Case-T", 30)
    make_bam("normal", "Case-N", 20)
