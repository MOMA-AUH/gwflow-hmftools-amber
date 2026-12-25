from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AmberReference:
    """Indexed GRCh38 FASTA and candidate heterozygous sites in VCF format."""

    fasta: str | Path
    fai: str | Path
    loci: str | Path
    genome_version: int

    def __post_init__(self):
        if type(self.genome_version) is not int or self.genome_version != 38:
            raise ValueError("AMBER requires genome_version=38")
