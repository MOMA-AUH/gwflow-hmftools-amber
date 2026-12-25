# gwflow-hmftools-amber

Run [HMFtools AMBER 4.3](https://github.com/hartwigmedical/hmftools/tree/amber-v4.3/amber)
on one matched pair of indexed Illumina whole-genome BAM files. AMBER
measures B-allele frequencies at candidate sites that are heterozygous
in the normal sample.

## Register a Task

Use Python 3.12, gwflow 1.2.1 or later in the 1.x series, and
`gwflow-genomics=0.1.0=py_0`. Supply a coordinate-sorted BAM and a
matching BAI for each sample. Both files can be paths or named upstream
Task outputs. Each read group must have the declared sample name in its
`SM` field. Tumor and normal names must differ. Use a matching GRCh38 FASTA,
FAI, and candidate loci VCF (plain or gzip compressed).

```python
from gwflow import Workflow
from gwflow_hmftools_amber import AmberReference, BamSample, amber

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
analysis = gwf.task(
    amber(
        tumor=BamSample("Case-T", "tumor.bam", "tumor.bam.bai"),
        normal=BamSample("Case-N", "normal.bam", "normal.bam.bai"),
        reference=AmberReference("genome.fa", "genome.fa.fai", "sites.vcf.gz", 38),
        resources={"cores": 2, "memory": "4g", "walltime": "00:30:00"},
        image="/shared/amber.sif",
    ),
    key="example",
)
table = analysis.outputs["b_allele_frequencies"]
```

Set `cores`, `memory`, and `walltime` for the data size. The example budget
is for small inputs. AMBER uses the requested core count and 75% of memory
for its Java heap, rounded down to whole MiB. Slurm users can also set
`queue` and `account`. Development builds require an absolute SIF path.
Omit `image` to use a release build's digest-pinned default.

| Retained output | Example filename |
| --- | --- |
| `b_allele_frequencies` | `Case-T.amber.baf.tsv.gz` |
| `tumor_segments` | `Case-T.amber.baf.pcf` |
| `quality_control` | `Case-T.amber.qc` |

Task completion checks file creation. Inspect the QC report and site
coverage before using the results. A successful AMBER process can produce
a header-only table if there are no informative sites.

## Test a checkout

Use x86-64 Linux, Python 3.12, native Apptainer, and Conda with conda-build.
The [Linux lock](images/runtime/envs/runtime/conda-linux-64.lock) pins
`bioconda::hmftools-amber=4.3=hdfd78af_1`, OpenJDK 17, Samtools 1.25,
Python, and their Conda dependencies by SHA-256. The [image test](images/runtime/Apptainer.def)
checks the packaged AMBER launcher and loads the R dependencies
`dplyr` and `copynumber`.

Until the shared package is published, build it from the pinned source in
a temporary local channel. From the repository root, run the following
commands in a fresh shell with the build tools active.

```bash
scratch=$(mktemp -d)
git clone https://github.com/MOMA-AUH/gwflow-genomics.git "$scratch/genomics"
git -C "$scratch/genomics" checkout --detach 93ab96f2ad51f0f3775777e267810c114d98511f
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
bash "$scratch/genomics/scripts/build-package.sh" "$GWFLOW_LOCAL_CHANNEL/noarch"
conda index "$GWFLOW_LOCAL_CHANNEL"
python scripts/runtime_image.py ci "$scratch/image"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/image/runtime.sif" "$scratch/test" 1.2.1
```

The test generates [synthetic paired inputs](example/prepare.py),
runs the [example Workflow](example/workflow.py), and checks 100 sites
with tumor BAF 0.75 and normal BAF 0.50, the segment, and the QC report. It verifies reuse after
cleanup and a new computation after changing the core count. The example
uses `WORKFLOW_SIF` to supply the absolute image path for local builds.

With gwflow and the pinned shared package installed, run the unit tests with
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
See [the release guide](docs/releasing.md) for publication checks.
