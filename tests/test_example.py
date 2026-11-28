"""Exercise the synthetic example and its ranked output table."""

import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


class ExampleTest(unittest.TestCase):
    def test_ranked_synthetic_output(self):
        root = Path(__file__).resolve().parents[1]
        with TemporaryDirectory() as output:
            subprocess.run([sys.executable, str(root / "neurogene.py"), "--output_dir", output],
                           cwd=output, check=True, timeout=180)
            with (Path(output) / "ranked_genes.csv").open(newline="", encoding="utf-8") as source:
                scores = [float(row["PriorityScore"]) for row in csv.DictReader(source)]
            self.assertTrue(scores)
            self.assertTrue(all(math.isfinite(score) for score in scores))
            self.assertEqual(scores, sorted(scores, reverse=True))
