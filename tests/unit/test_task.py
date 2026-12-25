import json
import shlex
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gwflow_genomics
from gwflow import Task, Workflow, task_template

from gwflow_hmftools_amber import AmberReference, BamSample, amber

BUDGET = {"cores": 2, "memory": "8g", "walltime": "01:00:00"}
REF = AmberReference("genome.fa", "genome.fai", "sites.vcf", 38)


def build(tumor="A.01-x_2", normal="Control", resources=BUDGET, image="/test.sif", reference=REF):
    return amber(tumor=BamSample(tumor, "tumor/reads file", "indexes/T"),
                 normal=BamSample(normal, "normal/reads file", "indexes/N"),
                 reference=reference, resources=resources, image=image)


@task_template
def mapping():
    task = Task(inputs=[])
    target = task.target("map", inputs=[], outputs=["reads", "index"])
    target << "touch reads index"
    task.retain("bam", source=target.output("reads"), path="reads")
    task.retain("bai", source=target.output("index"), path="index")
    return task


class AmberTests(unittest.TestCase):
    def test_explicit_inputs_and_retained_paths(self):
        self.assertIs(BamSample, gwflow_genomics.BamSample)
        task = build()
        target = task.targets["process"]
        self.assertEqual(target.stage_as, {
            "tumor.bam": "tumor/reads file", "tumor.bam.bai": "indexes/T",
            "normal.bam": "normal/reads file", "normal.bam.bai": "indexes/N",
            "reference.fa": "genome.fa", "reference.fa.fai": "genome.fai",
            "loci.vcf": "sites.vcf",
        })
        self.assertCountEqual(target.inputs, target.stage_as.values())
        self.assertCountEqual(task.inputs, target.inputs)
        expected = {
            "b_allele_frequencies": "A.01-x_2.amber.baf.tsv.gz",
            "tumor_segments": "A.01-x_2.amber.baf.pcf",
            "quality_control": "A.01-x_2.amber.qc",
        }
        self.assertCountEqual(target.outputs, expected.values())
        self.assertEqual({k: path for k, (_, path) in task.retained.items()}, expected)

    def test_compressed_sites_and_illumina_command(self):
        ref = AmberReference("genome.fa", "genome.fai", Path("panel sites.vcf.gz"), 38)
        target = build(reference=ref).targets["process"]
        self.assertEqual(target.stage_as["loci.vcf.gz"], ref.loci)
        args = shlex.split(target.spec)
        self.assertEqual(args[args.index("amber"):], [
            "amber", "-Xmx6144m", "-tumor", "A.01-x_2", "-tumor_bam", "tumor.bam",
            "-reference", "Control", "-reference_bam", "normal.bam",
            "-ref_genome", "reference.fa", "-ref_genome_version", "38",
            "-sequencing_type", "ILLUMINA", "-loci", "loci.vcf.gz",
            "-threads", "2", "-output_dir", "./",
        ])
        self.assertEqual(target.options, dict(BUDGET, memory="8192m"))
        self.assertEqual(args[args.index("&&") - 2:args.index("&&")], ["A.01-x_2", "Control"])

    def test_reference_and_samples(self):
        for version in (37, "38", 38.0, None):
            with self.subTest(version=version), self.assertRaisesRegex(ValueError, "genome_version"):
                AmberReference("genome.fa", "genome.fai", "sites.vcf", version)
        with self.assertRaisesRegex(ValueError, "distinct"):
            build("Case", "Case")
        with self.assertRaises(TypeError):
            build(reference=None)
        for role, suffix in (("tumor", ".amber.contamination.tsv"), ("normal", ".amber.homozygousregion.tsv")):
            name = "A" * (255 - len(suffix))
            build(**{role: name})
            with self.assertRaisesRegex(ValueError, f"{role}.*255"):
                build(**{role: name + "A"})

    def test_upstream_outputs(self):
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            samples = {}
            for role in ("tumor", "normal"):
                parent = workflow.task(mapping(), key=role)
                samples[role] = BamSample(role, parent.outputs["bam"], parent.outputs["bai"])
            task = amber(**samples, reference=REF, resources=BUDGET, image="/test.sif")
            staged = task.targets["process"].stage_as
            for role, sample in samples.items():
                self.assertIs(staged[f"{role}.bam"], sample.bam)
                self.assertIs(staged[f"{role}.bam.bai"], sample.bai)
            self.assertIn("b_allele_frequencies", workflow.task(task).outputs)

    def test_reject_invalid_budgets(self):
        with self.assertRaises(TypeError):
            build(resources=None)
        for key in BUDGET:
            with self.assertRaisesRegex(ValueError, key):
                build(resources={k: v for k, v in BUDGET.items() if k != key})
        for key, value in [("cores", True), ("cores", 0), ("cores", 2.5), ("memory", "8"),
                           ("memory", "1m"), ("memory", "0.5m"), ("walltime", ""), ("account", None),
                           ("qeue", "test"), ("threads", 2), ("heap", "1g")]:
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, key):
                build(resources={**BUDGET, key: value})

    def test_image_selection(self):
        ref = "oras://ghcr.io/moma-auh/gwflow-hmftools-amber@sha256:" + "a" * 64
        with tempfile.TemporaryDirectory() as work, patch("gwflow_hmftools_amber.task.files", return_value=Path(work)):
            manifest = Path(work, "image-manifest.json")
            Path(work, "preflight.py").write_text("pass")
            manifest.write_text("{}")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image=None)
            manifest.write_text(json.dumps({"runtime": {"registry_ref": ref}}))
            self.assertEqual(str(build(image=None).targets["process"].image), ref)
            self.assertEqual(str(build().targets["process"].image), "/test.sif")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image="relative.sif")
