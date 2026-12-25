import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import BamSample

from .inputs import AmberReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _command(tumor, normal, loci, cores, heap_mib):
    run = ["micromamba", "run", "-p", _PREFIX]
    # Include the checks in the command so changing them invalidates reuse.
    checks = files(__package__).joinpath("preflight.py").read_text()
    preflight = shlex.join([*run, "python", "-Ic", checks, tumor, normal])
    process = shlex.join([
        *run, "amber", f"-Xmx{heap_mib}m",
        "-tumor", tumor, "-tumor_bam", "tumor.bam",
        "-reference", normal, "-reference_bam", "normal.bam",
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-sequencing_type", "ILLUMINA", "-loci", loci,
        "-threads", str(cores), "-output_dir", "./",
    ])
    return f"{preflight} && {process}"


@task_template
def amber(*, tumor: BamSample, normal: BamSample, reference: AmberReference,
          resources: Mapping, image: str | Path | None = None) -> Task:
    """Calculate B-allele frequencies and segments for paired tumor and normal WGS."""
    if not isinstance(tumor, BamSample) or not isinstance(normal, BamSample):
        raise TypeError("tumor and normal must each be a BamSample")
    if not isinstance(reference, AmberReference):
        raise TypeError("reference must be an AmberReference")
    if tumor.sample_name == normal.sample_name:
        raise ValueError("tumor and normal must have distinct sample names")
    options, heap_mib = job_budget(resources)
    outputs = {
        "b_allele_frequencies": f"{tumor.sample_name}.amber.baf.tsv.gz",
        "tumor_segments": f"{tumor.sample_name}.amber.baf.pcf",
        "quality_control": f"{tumor.sample_name}.amber.qc",
    }
    # AMBER also writes auxiliary files, with longer names than the retained ones.
    for role, filename in (("tumor", f"{tumor.sample_name}.amber.contamination.tsv"),
                           ("normal", f"{normal.sample_name}.amber.homozygousregion.tsv")):
        if len(filename.encode()) > 255:
            raise ValueError(f"{role} filename exceeds 255 bytes: {filename!r}")
    loci = "loci.vcf.gz" if Path(reference.loci).suffix == ".gz" else "loci.vcf"
    staged = {
        "tumor.bam": tumor.bam,
        "tumor.bam.bai": tumor.bai,
        "normal.bam": normal.bam,
        "normal.bam.bai": normal.bai,
        "reference.fa": reference.fasta,
        "reference.fa.fai": reference.fai,
        loci: reference.loci,
    }
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << _command(tumor.sample_name, normal.sample_name, loci, options["cores"], heap_mib)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
