"""Checks for the per-cell UMI extraction QC and its UMI-length check."""

import csv
import gzip
import importlib.util
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/summarize_umiextract.py"
SPEC = importlib.util.spec_from_file_location("summarize_umiextract", SCRIPT)
UMIEXTRACT_QC = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(UMIEXTRACT_QC)

ANCHOR = "ATTGCGCAATG"
LOG_LINE = (
    "2026-12-18 19:24:40 [INFO] {name}: {reads} reads, {umi} with UMI "
    "({pct:.2f}%), {reads} written (0.00% skipped)\n"
)


class UmiextractQcTests(unittest.TestCase):
    def setUp(self):
        temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_directory.cleanup)
        self.root = Path(temporary_directory.name)
        self.rng = random.Random(0)

    def write_fastq(self, name, umi_length, tso_reads, internal_reads):
        """G-free UMIs and cDNA keep the trailing GGG at one offset only."""
        path = self.root / f"{name}_R1.fastq.gz"
        with gzip.open(path, "wt") as handle:
            for index in range(tso_reads + internal_reads):
                if index < tso_reads:
                    umi = "".join(self.rng.choice("ACT") for _ in range(umi_length))
                    sequence = ANCHOR + umi + "GGG" + "ACTTACCATTCA" * 4
                else:
                    sequence = "ACTTACCATTCA" * 5
                handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")
        return path

    def write_log(self, name, reads, umi):
        path = self.root / f"{name}.umiextract.log"
        path.write_text(
            "2026-12-18 19:24:30 [INFO] starting\n"
            + LOG_LINE.format(name=f"{name}_R1.fastq.gz", reads=reads, umi=umi, pct=100 * umi / reads),
            encoding="utf-8",
        )
        return path

    def write_manifest(self, rows):
        path = self.root / "umiextract_inputs.tsv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("sample", "fqid", "log", "read1"))
            writer.writerows(rows)
        return path

    def run_script(self, manifest, umilen):
        output = self.root / "umiextract_metrics.tsv"
        result = subprocess.run(
            [sys.executable, str(SCRIPT), str(manifest), "--umilen", str(umilen),
             "--anchor", ANCHOR, "--trailing", "GGG", "-o", str(output)],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        with output.open(newline="", encoding="utf-8") as handle:
            rows = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
        return rows, result.stderr

    def twelve_nt_batch(self):
        rows = []
        for cell in ("cell_A", "cell_B"):
            fastq = self.write_fastq(cell, 12, tso_reads=300, internal_reads=100)
            rows.append((cell, cell, self.write_log(cell, 400, 290), fastq))
        # A resequenced cell: two FASTQ pairs, summed.
        for fqid in ("cell_C_run1", "cell_C_run2"):
            fastq = self.write_fastq(fqid, 12, tso_reads=150, internal_reads=50)
            rows.append(("cell_C", fqid, self.write_log(fqid, 200, 100), fastq))
        return self.write_manifest(rows)

    def test_wrong_umilen_is_reported_with_the_length_that_fits(self):
        rows, stderr = self.run_script(self.twelve_nt_batch(), umilen=8)

        self.assertEqual(rows["cell_A"]["best_umilen"], "12")
        self.assertLess(float(rows["cell_A"]["trailing_at_umilen_pct"]), 5)
        self.assertEqual(float(rows["cell_A"]["tso_start_pct"]), 75.0)
        self.assertIn("WARNING: most cells fit a 12-nt UMI, not the configured 8 nt", stderr)

    def test_correct_umilen_and_log_totals(self):
        rows, stderr = self.run_script(self.twelve_nt_batch(), umilen=12)

        self.assertNotIn("WARNING", stderr)
        self.assertEqual(float(rows["cell_A"]["trailing_at_umilen_pct"]), 100.0)
        self.assertEqual(int(rows["cell_C"]["umiextract_reads"]), 400)
        self.assertEqual(int(rows["cell_C"]["umiextract_umi_reads"]), 200)
        self.assertEqual(float(rows["cell_C"]["umiextract_umi_pct"]), 50.0)
        self.assertEqual(rows["cell_C"]["best_umilen"], "12")

    def test_cells_with_few_tso_reads_give_no_length(self):
        fastq = self.write_fastq("empty", 12, tso_reads=20, internal_reads=500)
        manifest = self.write_manifest([("empty", "empty", self.write_log("empty", 520, 10), fastq)])

        rows, stderr = self.run_script(manifest, umilen=8)

        self.assertEqual(rows["empty"]["best_umilen"], "")
        self.assertEqual(rows["empty"]["trailing_at_umilen_pct"], "")
        self.assertNotIn("WARNING", stderr)

    def test_log_without_summary_fails(self):
        log = self.root / "broken.umiextract.log"
        log.write_text("2026-12-18 [ERROR] empty input file\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "no umiextract summary"):
            UMIEXTRACT_QC.parse_log(log)


if __name__ == "__main__":
    unittest.main()
