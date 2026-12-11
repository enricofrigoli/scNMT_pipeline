"""Per-cell metrics, the gDNA cell metadata table, and the H5AD obs built from it."""

import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pandas as pd


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


build = load_script("build_cell_metadata")


def inventory():
    return pd.DataFrame({
        "SAMPLE_NAME": ["A1_cell", "A2_cell", "A3_cell", "P24_cell", "007"],
        "status": ["processed", "processed", "processed", "below_min_fastq_reads", "processed"],
        "READ_COUNT": [1000, 2000, 3000, 10, 4000],
        "fastq_ids": ["f1", "f2", "f3", "f4", "f5"],
    })


def metrics():
    return pd.DataFrame({
        "sample": ["A1_cell", "A2_cell", "A3_cell", "007"],
        "conversion_rate_pct": [98.5, 97.0, 60.0, 99.0],
        "total_reads": [900, 1900, 2900, 3900],
    })


def prepared_stats():
    return pd.DataFrame({
        "cell_name": ["A1_cell", "A2_cell", "007"],
        "n_obs": [500000, 20, 800000],
        "n_meth": [300000, 10, 500000],
        "global_meth_frac": [0.6, 0.5, 0.62],
    })


def filtered_stats():
    return prepared_stats().iloc[[0, 2]]


class CellMetadataTests(unittest.TestCase):
    def test_every_inventory_cell_keeps_a_row_with_its_status(self):
        table = build.build_cell_metadata(
            inventory(), metrics(), prepared_stats(), filtered_stats()
        )
        self.assertEqual(list(table["SAMPLE_NAME"]), list(inventory()["SAMPLE_NAME"]))
        self.assertEqual(list(table["status"]), [
            "in_matrix", "failed_methscan_filter", "no_methscan_data",
            "below_min_fastq_reads", "in_matrix",
        ])
        never_processed = table.set_index("SAMPLE_NAME").loc["P24_cell"]
        self.assertEqual(never_processed["READ_COUNT"], 10)
        self.assertTrue(pd.isna(never_processed["conversion_rate_pct"]))
        self.assertTrue(pd.isna(never_processed["methscan_n_obs"]))

    def test_counts_stay_whole_numbers_next_to_missing_cells(self):
        table = build.build_cell_metadata(
            inventory(), metrics(), prepared_stats(), filtered_stats()
        )
        for column in ("total_reads", "methscan_n_obs", "methscan_n_meth"):
            with self.subTest(column=column):
                self.assertEqual(str(table[column].dtype), "Int64")

    def test_cells_missing_from_the_inventory_are_rejected(self):
        stale = pd.concat([metrics(), pd.DataFrame({"sample": ["X9_old"]})])
        with self.assertRaisesRegex(ValueError, "X9_old"):
            build.build_cell_metadata(inventory(), stale, prepared_stats(), filtered_stats())
        # A never-processed cell cannot have metrics either.
        unprocessed = pd.concat([metrics(), pd.DataFrame({"sample": ["P24_cell"]})])
        with self.assertRaisesRegex(ValueError, "P24_cell"):
            build.build_cell_metadata(
                inventory(), unprocessed, prepared_stats(), filtered_stats()
            )

    def test_command_line_reads_the_multiqc_table_and_keeps_names_as_text(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inventory().to_csv(root / "inventory.tsv", sep="\t", index=False)
            with (root / "metrics_mqc.tsv").open("w") as handle:
                handle.write("# id: 'gdna_per_cell_metrics'\n# plot_type: 'table'\n")
                metrics().to_csv(handle, sep="\t", index=False)
            prepared_stats().to_csv(root / "prepared.csv", index=False)
            filtered_stats().to_csv(root / "filtered.csv", index=False)
            output = root / "cell_metadata.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPTS / "build_cell_metadata.py"),
                 str(root / "inventory.tsv"), "--metrics", str(root / "metrics_mqc.tsv"),
                 "--prepared-stats", str(root / "prepared.csv"),
                 "--filtered-stats", str(root / "filtered.csv"), "-o", str(output)],
                check=True, capture_output=True, text=True,
            )
            table = pd.read_csv(output, sep="\t", dtype={"SAMPLE_NAME": str})
        self.assertEqual(len(table), 5)
        self.assertIn("007", set(table["SAMPLE_NAME"]))
        self.assertEqual(
            table.set_index("SAMPLE_NAME").loc["007", "status"], "in_matrix"
        )


class PerCellMetricsTests(unittest.TestCase):
    def test_a_column_two_tools_report_is_kept_once(self):
        collect = load_script("collect_per_cell_metrics")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "dupsifter.tsv").write_text(
                "sample\tduplicate_pct\tprimary_reads\nA1\t10.0\t100\n"
            )
            (root / "flagstat.tsv").write_text(
                "sample\tmapped_pct\tprimary_reads\nA1\t90.0\t100\nA2\t80.0\t50\n"
            )
            merged = collect.merge_tables([root / "dupsifter.tsv", root / "flagstat.tsv"])
        self.assertEqual(
            list(merged.columns), ["sample", "duplicate_pct", "primary_reads", "mapped_pct"]
        )
        self.assertEqual(list(merged["sample"]), ["A1", "A2"])


@unittest.skipUnless(importlib.util.find_spec("anndata"), "anndata is not installed")
class AnnDataObsTests(unittest.TestCase):
    def test_metadata_becomes_storable_obs_for_matrix_cells(self):
        import anndata as ad

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pd.DataFrame(
                {"VMR1": [0.1, -0.2], "VMR2": [0.0, 0.3]}, index=["A1_cell", "007"]
            ).to_csv(root / "residuals.csv")
            build.build_cell_metadata(
                inventory(), metrics(), prepared_stats(), filtered_stats()
            ).to_csv(root / "metadata.tsv", sep="\t", index=False)
            output = root / "matrix.h5ad"
            result = subprocess.run(
                [sys.executable, str(SCRIPTS / "summarize_methscan_matrix.py"),
                 str(root / "residuals.csv"), "--obs", str(root / "metadata.tsv"),
                 "-o", str(output)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            adata = ad.read_h5ad(output)
        self.assertEqual(list(adata.obs_names), ["A1_cell", "007"])
        self.assertEqual(list(adata.obs["status"]), ["in_matrix", "in_matrix"])
        self.assertEqual(list(adata.obs["methscan_n_obs"]), [500000, 800000])
        self.assertEqual(str(adata.obs["methscan_n_obs"].dtype), "int64")

    def test_matrix_cells_without_metadata_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pd.DataFrame({"VMR1": [0.1]}, index=["Z9_unknown"]).to_csv(root / "residuals.csv")
            inventory().to_csv(root / "metadata.tsv", sep="\t", index=False)
            result = subprocess.run(
                [sys.executable, str(SCRIPTS / "summarize_methscan_matrix.py"),
                 str(root / "residuals.csv"), "--obs", str(root / "metadata.tsv"),
                 "-o", str(root / "matrix.h5ad")],
                capture_output=True, text=True,
            )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Z9_unknown", result.stderr)


if __name__ == "__main__":
    unittest.main()
