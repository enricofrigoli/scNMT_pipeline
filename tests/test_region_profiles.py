"""Region profile plots with and without the NOMe-seq GpC mark."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/plot_region_profiles.py"


class RegionProfileTests(unittest.TestCase):
    def setUp(self):
        temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_directory.cleanup)
        self.root = Path(temporary_directory.name)

    def write_profile(self, name, value):
        path = self.root / f"{name}.csv"
        path.write_text(
            "position,cell_name,meth_frac\n"
            + "".join(f"{position},cell_A,{value}\n" for position in (-20, 0, 20))
        )
        return path

    def plot(self, *marks):
        output = self.root / "profiles.pdf"
        result = subprocess.run(
            [sys.executable, str(SCRIPT), *marks, "--region", "TSS", "-o", str(output)],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertGreater(output.stat().st_size, 0)

    def test_cpg_and_gpc_profiles_share_a_panel(self):
        self.plot(
            "--cpg", str(self.write_profile("cpg", 0.7)),
            "--gpc", str(self.write_profile("gpc", 0.3)),
        )

    def test_cpg_only_profiles_need_no_gpc_input(self):
        self.plot("--cpg", str(self.write_profile("cpg", 0.7)))


if __name__ == "__main__":
    unittest.main()
