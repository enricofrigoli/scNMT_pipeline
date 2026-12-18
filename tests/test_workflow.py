"""Exercise Snakemake's real DAG builder without running the aligners."""

import gzip
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml


REPO = Path(__file__).resolve().parents[1]


FIXTURE_READ_LENGTH = 50
# Passed as an override to leave a setting out of the config entirely.
USE_DEFAULT = object()


def write_fastq(path, read_length=FIXTURE_READ_LENGTH):
    """Placeholder reads must be readable: --sjdbOverhang is derived from them."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        handle.write(f"@fixture\n{'A' * read_length}\n+\n{'I' * read_length}\n")


class WorkflowDryRunTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="scnmt-dag-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        for filename in (
            "Snakefile", "defaultconfig.yaml", "workflow_config.py", "multiqc_config.yaml",
        ):
            shutil.copy2(REPO / filename, self.root / filename)
        for directory in ("modules", "envs", "scripts"):
            shutil.copytree(REPO / directory, self.root / directory)
        references = self.root / "references"
        references.mkdir()
        self.reference = {}
        for key, filename in (
            ("genome", "genome.fa"),
            ("genes", "genes.gtf"),
        ):
            path = references / filename
            path.touch()
            self.reference[key] = str(path)
        for modality, specific_sample in (("cDNA", "rna_only"), ("gDNA", "dna_only")):
            layer = self.root / "data" / modality
            fastq = layer / "fastq"
            fastq.mkdir(parents=True)
            rows = [("shared-cell", "same-id"), (specific_sample, "run1")]
            if modality == "gDNA":
                rows.append((specific_sample, "run2"))
            (layer / "metadata.tsv").write_text(
                "Sample Name\tUnique ID / Lane\n"
                + "".join(f"{sample}\t{fqid}\n" for sample, fqid in rows)
            )
            for _, fqid in rows:
                directory = fastq if modality == "cDNA" else fastq / fqid / "fastq"
                directory.mkdir(parents=True, exist_ok=True)
                for read in (1, 2):
                    write_fastq(directory / f"{fqid}_R{read}.fastq.gz")
            (fastq / "qc.csv").write_text("facility sidecar,not sample metadata\n")

    def dry_run(self, modality, pipeline, reference=None, cli=(), **overrides):
        config = {
            "dataset": "fixture",
            "modality": modality,
            "pipeline": pipeline,
            "reference": self.reference if reference is None else reference,
            # Fixture FASTQs hold one read, below the defaultconfig threshold.
            "min_fastq_reads_gDNA": 0,
            # QC plots are on by default; most tests here concern the core DAG.
            "generate_QC_plots": False,
        }
        config.update(overrides)
        config = {key: value for key, value in config.items() if value is not USE_DEFAULT}
        (self.root / "snakeconfig.yaml").write_text(yaml.safe_dump(config))
        completed = subprocess.run(
            [sys.executable, "-m", "snakemake", "-n", "--cores", "2", "--printshellcmds", *cli],
            cwd=self.root, capture_output=True, text=True, timeout=60,
        )
        output = completed.stdout + completed.stderr
        self.assertEqual(completed.returncode, 0, output)
        return output

    def test_all_modality_combinations(self):
        for modality, pipeline in (
            ("cDNA", "star_umite"),
            ("gDNA", "biscuit_methscan"),
            ("both", "star_umite"),
        ):
            with self.subTest(modality=modality, pipeline=pipeline):
                output = self.dry_run(modality, pipeline)
                if modality in ("cDNA", "both"):
                    self.assertIn(f"results/cDNA/fixture.{pipeline}.h5ad", output)
                    self.assertIn("data/cDNA/fastq/same-id_R1.fastq.gz", output)
                    self.assertIn("rna_only", output)
                else:
                    self.assertNotIn("cDNA_", output)
                if modality in ("gDNA", "both"):
                    self.assertIn("results/gDNA/fixture.biscuit_methscan.h5ad", output)
                    self.assertIn("data/gDNA/fastq/same-id/fastq/same-id_R1.fastq.gz", output)
                    self.assertIn("dna_only", output)
                    self.assertIn("gDNA_merge_trimmed_reads", output)
                else:
                    self.assertNotIn("gDNA_", output)
                # Without QC plots, only gDNA's per-cell tables live under qc/:
                # the cell metadata and the H5AD read them.
                self.assertNotIn("multiqc", output)
                self.assertNotIn("cell_stats.png", output)
                self.assertNotIn("results/cDNA/qc/", output)
                if modality in ("gDNA", "both"):
                    self.assertIn("results/gDNA/fixture.gDNA.cell_metadata.tsv", output)
                    self.assertIn(
                        "results/gDNA/qc/tables/fixture.gDNA.per_cell_metrics_mqc.tsv", output
                    )
                # Every declared generated file and log must live below results/,
                # except the shared STAR index, which is generated beside the genome.
                index_dir = Path(self.reference["genome"]).parent / "star_index"
                for line in output.splitlines():
                    if line.startswith(("    output: ", "    log: ")):
                        paths = line.split(": ", 1)[1].split(", ")
                        for path in paths:
                            self.assertTrue(
                                Path(path).is_relative_to(self.root / "results")
                                or Path(path).is_relative_to(index_dir),
                                line,
                            )

    def qc_reference(self):
        """Add a region file so gDNA QC has something to profile."""
        regions = self.root / "references" / "tss.bed"
        regions.write_text("chr1\t100\t101\tregion\t.\t+\n")
        return dict(self.reference, profile_regions={"TSS": str(regions)})

    def test_qc_rules_appear_only_when_the_flag_is_set(self):
        without = self.dry_run("both", "star_umite", reference=self.qc_reference())
        for rule in (
            "cDNA_qc_star_metrics", "cDNA_qc_umiextract_metrics",
            "cDNA_qc_multiqc", "gDNA_qc_plate_heatmap",
            "gDNA_qc_methscan_cell_stats", "gDNA_qc_methscan_profile",
            "gDNA_prepare_methscan_data_GpC", "gDNA_qc_multiqc",
        ):
            with self.subTest(rule=rule, generate_QC_plots=False):
                self.assertNotIn(f"rule {rule}:", without)
        # gDNA per-cell tables are core: the cell metadata and the H5AD need them.
        for rule in (
            "gDNA_qc_conversion_metrics", "gDNA_qc_dupsifter_metrics",
            "gDNA_qc_flagstat_metrics", "gDNA_qc_per_cell_metrics",
        ):
            with self.subTest(rule=rule, generate_QC_plots=False):
                self.assertIn(f"rule {rule}:", without)
        output = self.dry_run(
            "both", "star_umite",
            reference=self.qc_reference(), generate_QC_plots=True,
        )
        for rule in (
            "cDNA_qc_star_metrics", "cDNA_qc_umiextract_metrics",
            "cDNA_qc_umicount_metrics", "cDNA_qc_multiqc",
            "gDNA_qc_conversion_metrics", "gDNA_qc_dupsifter_metrics",
            "gDNA_qc_flagstat_metrics", "gDNA_qc_plate_heatmap",
            "gDNA_prepare_methscan_data_GpC", "gDNA_qc_multiqc",
        ):
            with self.subTest(rule=rule):
                self.assertIn(rule, output)
        for path in (
            "results/cDNA/qc/tables/fixture.cDNA.per_cell_metrics_mqc.tsv",
            "results/gDNA/qc/tables/fixture.gDNA.per_cell_metrics_mqc.tsv",
            "results/gDNA/qc/profiles/TSS_CpG.csv",
            "results/gDNA/qc/profiles/TSS_GpC.csv",
            "results/gDNA/qc/profiles/TSS_profiles.pdf",
            "results/gDNA/qc/cell_stats.png",
            "results/gDNA/qc/plate/plate_qc.png",
        ):
            with self.subTest(path=path):
                self.assertIn(path, output)

    def test_qc_plots_are_on_by_default(self):
        output = self.dry_run(
            "gDNA", "biscuit_methscan",
            reference=self.qc_reference(), generate_QC_plots=USE_DEFAULT,
        )
        for rule in ("gDNA_qc_plate_heatmap", "gDNA_qc_plot_region_profiles", "gDNA_qc_multiqc"):
            with self.subTest(rule=rule):
                self.assertIn(f"rule {rule}:", output)

    def test_gdna_h5ad_carries_the_cell_metadata(self):
        output = self.dry_run("gDNA", "biscuit_methscan")
        results = self.root / "results" / "gDNA"
        self.assertIn("rule gDNA_write_cell_inventory:", output)
        metadata = self.job_block(output, "gDNA_build_cell_metadata")
        for path in (
            "qc/tables/cell_inventory.tsv",
            "qc/tables/fixture.gDNA.per_cell_metrics_mqc.tsv",
            "methscan/compact_data/cell_stats.csv",
            "methscan/filtered_data/cell_stats.csv",
            "fixture.gDNA.cell_metadata.tsv",
        ):
            with self.subTest(path=path):
                self.assertIn(str(results / path), metadata)
        anndata = self.job_block(output, "gDNA_build_meth_anndata")
        self.assertIn(f"--obs {results / 'fixture.gDNA.cell_metadata.tsv'}", anndata)

    def test_qc_profiles_read_unfiltered_methscan_data(self):
        output = self.dry_run(
            "gDNA", "biscuit_methscan",
            reference=self.qc_reference(), generate_QC_plots=True,
        )
        profile_job = output.split("rule gDNA_qc_methscan_profile:", 1)[1]
        profile_job = profile_job.split("\n\n", 1)[0]
        # Filtering would drop exactly the cells these plots exist to reveal.
        self.assertIn("methscan/compact_data", profile_job)
        self.assertNotIn("methscan/filtered_data", profile_job)
        stats_job = output.split("rule gDNA_qc_methscan_cell_stats:", 1)[1]
        stats_job = stats_job.split("\n\n", 1)[0]
        self.assertIn("methscan/compact_data/cell_stats.csv", stats_job)
        self.assertNotIn("methscan/filtered_data", stats_job)

    def test_qc_without_region_files_still_builds(self):
        output = self.dry_run(
            "gDNA", "biscuit_methscan", generate_QC_plots=True,
        )
        self.assertIn("gDNA_qc_multiqc", output)
        self.assertNotIn("_profiles.pdf", output)

    def test_modern_facility_metadata_builds_gdna_and_both_dags(self):
        metadata = self.root / "data" / "gDNA" / "metadata.tsv"
        rows = [("shared-cell", "same-id"), ("dna_only", "run1"), ("dna_only", "run2")]
        metadata.write_text(
            "SAMPLE_NAME\tFASTQ_FILE\tREAD\n"
            + "".join(
                f"{sample}\t{fqid}_R{read}.fastq.gz\t{read}\n"
                for sample, fqid in rows for read in (1, 2)
            )
            + "\tUndetermined_S0_L001_R1_001.fastq.gz\t1\n"
        )
        original = metadata.read_bytes()
        for modality in ("gDNA", "both"):
            with self.subTest(modality=modality):
                output = self.dry_run(modality, "star_umite")
                self.assertIn("results/gDNA/fixture.biscuit_methscan.h5ad", output)
                self.assertIn("gDNA_merge_trimmed_reads", output)
                self.assertIn("data/gDNA/fastq/run2/fastq/run2_R2.fastq.gz", output)
                self.assertNotIn("Undetermined", output)
                if modality == "both":
                    self.assertIn("results/cDNA/fixture.star_umite.h5ad", output)
                self.assertEqual(metadata.read_bytes(), original)

    def methscan_command(self, output, step):
        commands = []
        for line in output.splitlines():
            command = line.removeprefix("Shell command: ").strip()
            if command.startswith(f"methscan {step} "):
                commands.append(shlex.split(command))
        self.assertEqual(len(commands), 1, output)
        return commands[0]

    def test_methscan_commands_follow_configured_defaults(self):
        output = self.dry_run("gDNA", "biscuit_methscan")
        defaults = yaml.safe_load((self.root / "defaultconfig.yaml").read_text())
        directory = self.root / "results" / "gDNA" / "methscan"
        filtered = str(directory / "filtered_data")
        vmrs = str(directory / "fixture_VMRs.bed")
        self.assertEqual(
            self.methscan_command(output, "filter"),
            [
                "methscan", "filter", *shlex.split(defaults["methscan_filter_args"]),
                str(directory / "compact_data"), filtered,
                "2>", str(directory / "methscan_filter.log"),
            ],
        )
        self.assertEqual(
            self.methscan_command(output, "smooth"),
            [
                "methscan", "smooth", *shlex.split(defaults["methscan_smooth_args"]),
                filtered, "2>>", str(directory / "methscan_scan.log"),
            ],
        )
        self.assertEqual(
            self.methscan_command(output, "scan"),
            [
                "methscan", "scan", *shlex.split(defaults["methscan_scan_args"]),
                "--threads", "2", filtered, vmrs,
                "2>>", str(directory / "methscan_scan.log"),
            ],
        )
        self.assertEqual(
            self.methscan_command(output, "matrix"),
            [
                "methscan", "matrix", *shlex.split(defaults["methscan_matrix_args"]),
                "--threads", "2", vmrs, filtered,
                str(directory / "VMR_matrices"), "2>",
                str(directory / "methscan_matrix.log"),
            ],
        )

    def test_methscan_arguments_reach_their_commands_in_both_mode(self):
        arguments = {
            "filter": "--min-sites 250 --min-meth 5 --max-meth 95",
            "smooth": "--bandwidth 750 --use-weights",
            "scan": "--min-cells 3 --stepsize 50",
            "matrix": "--threads 1",
        }
        output = self.dry_run(
            "both", "star_umite",
            **{f"methscan_{step}_args": value for step, value in arguments.items()},
        )
        for step, value in arguments.items():
            with self.subTest(step=step):
                command = self.methscan_command(output, step)
                expected_args = shlex.split(value)
                self.assertTrue(
                    any(
                        command[index:index + len(expected_args)] == expected_args
                        for index in range(len(command))
                    ),
                    command,
                )
        matrix = self.methscan_command(output, "matrix")
        thread_values = [
            matrix[index + 1] for index, token in enumerate(matrix) if token == "--threads"
        ]
        self.assertEqual(thread_values, ["1", "2"])
        self.assertNotIn("10000", self.methscan_command(output, "filter"))
        self.assertIn("cDNA_align_to_ref", output)

    def test_empty_filter_arguments_remove_default_thresholds(self):
        output = self.dry_run("gDNA", "biscuit_methscan", methscan_filter_args="")
        command = self.methscan_command(output, "filter")
        self.assertNotIn("--min-sites", command)
        self.assertNotIn("--min-meth", command)
        self.assertNotIn("--max-meth", command)
        self.assertTrue(command[2].endswith("/methscan/compact_data"))

    def test_filter_cell_list_is_a_dependency_without_extra_positional_arguments(self):
        cell_names = self.root / "selected_cells.txt"
        cell_names.write_text("shared-cell\n", encoding="utf-8")
        directory = self.root / "results" / "gDNA" / "methscan"
        for separator in (" ", "="):
            with self.subTest(separator=separator):
                arguments = f"--cell-names{separator}{cell_names} --keep"
                output = self.dry_run(
                    "gDNA", "biscuit_methscan", methscan_filter_args=arguments
                )
                filter_job = output.split("rule gDNA_filter_methscan_data:", 1)[1]
                input_line = next(
                    line for line in filter_job.splitlines() if line.startswith("    input: ")
                )
                self.assertIn(str(cell_names), input_line)
                self.assertIn(str(directory / "compact_data"), input_line)
                self.assertEqual(
                    self.methscan_command(output, "filter"),
                    ["methscan", "filter", *shlex.split(arguments),
                     str(directory / "compact_data"), str(directory / "filtered_data"),
                     "2>", str(directory / "methscan_filter.log")],
                )

    def test_gdna_only_needs_genome_and_its_own_inputs(self):
        shutil.rmtree(self.root / "data" / "cDNA")
        output = self.dry_run("gDNA", "star_umite", {"genome": self.reference["genome"]})
        self.assertIn("gDNA_align_to_ref", output)
        self.assertNotIn("cDNA_", output)

    def test_cdna_only_does_not_need_gdna_inputs(self):
        shutil.rmtree(self.root / "data" / "gDNA")
        output = self.dry_run("cDNA", "star_umite")
        self.assertIn("cDNA_align_to_ref", output)
        self.assertNotIn("gDNA_", output)

    def test_umicount_strand_mode_reaches_the_gtf_dump(self):
        # umicount refuses a dump parsed under a different --stranded mode, so
        # the mode has to name the dump and be passed to both rules.
        shutil.rmtree(self.root / "data" / "gDNA")
        for mode, arguments in (("no", "--UMI_correct"),
                                ("reverse", "--UMI_correct --stranded reverse")):
            with self.subTest(mode=mode):
                output = self.dry_run("cDNA", "star_umite", umicount_args=arguments)
                dump = f"results/cDNA/reference/umicount_GTF_dump.{mode}.pkl"
                self.assertIn(f"--GTF_dump {self.root / dump} --stranded {mode}", output)
                self.assertIn(f"--GTF_skip_parse {self.root / dump}", output)
                if mode != "no":
                    self.assertIn(f"--stranded {mode} \\\n            --combine_unspliced", output)

    def job_block(self, output, rule):
        blocks = [b.split("\n\n", 1)[0] for b in output.split(f"rule {rule}:\n")[1:]]
        self.assertEqual(len(blocks), 1, output)
        return blocks[0]

    def test_nome_seq_default_reads_hcg_beds(self):
        output = self.dry_run("gDNA", "biscuit_methscan")
        prepare = self.job_block(output, "gDNA_prepare_methscan_data_and_rename_columns")
        self.assertIn("dna_only_HCG.bed", prepare)
        self.assertNotIn("_CG.bed", prepare)
        self.assertNotIn("extract_methylation_CG", output)
        # The first 9 bases of each read copy the random primer.
        pileups = [line for line in output.splitlines() if "biscuit pileup" in line]
        self.assertEqual(len(pileups), 2)
        for line in pileups:
            self.assertIn(" -p -5 9 ", line)

    def test_without_nome_seq_methscan_reads_all_cpg_beds(self):
        output = self.dry_run("gDNA", "biscuit_methscan", nome_seq=False)
        prepare = self.job_block(output, "gDNA_prepare_methscan_data_and_rename_columns")
        self.assertIn("dna_only_CG.bed", prepare)
        self.assertNotIn("_HCG.bed", prepare)
        self.assertIn("rule gDNA_extract_methylation_CG:", output)
        # Nothing else needs the HCG/GCH beds without QC.
        self.assertNotIn("rule gDNA_extract_methylation:", output)
        # The pileup stays in NOMe mode: it provides the context labels and HCH.
        self.assertIn(" -N -w ", output)

    def test_nome_seq_qc_profiles_and_reports_gpc(self):
        output = self.dry_run(
            "gDNA", "biscuit_methscan",
            reference=self.qc_reference(), generate_QC_plots=True,
        )
        self.assertIn("rule gDNA_prepare_methscan_data_GpC:", output)
        self.assertIn("results/gDNA/qc/profiles/TSS_GpC.csv", output)
        self.assertIn("--gpc ", self.job_block(output, "gDNA_qc_plot_region_profiles"))
        self.assertNotIn("--no-gpc", output)
        # GpC methylation comes from the GCH beds, never from BISCUIT's GC average.
        conversion = self.job_block(output, "gDNA_qc_conversion_metrics")
        self.assertIn(" --gch -o ", conversion)
        self.assertIn("dna_only_GCH.bed", conversion)

    def test_without_nome_seq_qc_drops_gpc(self):
        output = self.dry_run(
            "gDNA", "biscuit_methscan", nome_seq=False,
            reference=self.qc_reference(), generate_QC_plots=True,
        )
        self.assertIn("rule gDNA_extract_methylation_CG:", output)
        # No GpC signal without the methyltransferase: GCH beds are never needed.
        for absent in (
            "rule gDNA_extract_methylation:", "rule gDNA_prepare_methscan_data_GpC:",
            "_GCH.bed", "_GpC.csv", "--gpc ",
        ):
            with self.subTest(absent=absent):
                self.assertNotIn(absent, output)
        self.assertIn("results/gDNA/qc/profiles/TSS_CpG.csv", output)
        self.assertIn("results/gDNA/qc/profiles/TSS_profiles.pdf", output)
        self.assertIn("--no-gpc", self.job_block(output, "gDNA_qc_conversion_metrics"))

    def test_cli_modality_overrides_config_file(self):
        output = self.dry_run("cDNA", "star_umite", cli=("--config", "modality=both"))
        self.assertIn("cDNA_align_to_ref", output)
        self.assertIn("gDNA_align_to_ref", output)


if __name__ == "__main__":
    unittest.main()
