"""Regression checks against the three ClinVar records linked in the README."""

import csv
import io
import subprocess
import sys
import unittest

import hbb_analyzer as hbb


class HBBTests(unittest.TestCase):
    def test_hbs(self):
        self.assertEqual(hbb.compare_hbb("GTG"), ("c.20A>T", "Glu", "Val", "missense"))

    def test_hbc(self):
        self.assertEqual(hbb.compare_hbb("AAG"), ("c.19G>A", "Glu", "Lys", "missense"))

    def test_synonymous(self):
        self.assertEqual(hbb.compare_hbb("GAA"), ("c.21G>A", "Glu", "Glu", "synonymous"))

    def test_reject_unsupported_inputs(self):
        for value in ("", "GA", "GTGA", "GAG", "AAA", "GAN"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                hbb.compare_hbb(value)

    def test_record_mapping(self):
        actual = [(row[0], row[1]) for row in hbb.load_report()]
        self.assertEqual(actual, [("15333", "GTG"), ("15126", "AAG"), ("933190", "GAA")])

    def test_csv_output(self):
        text = subprocess.check_output([sys.executable, hbb.__file__, "--csv"], text=True)
        rows = list(csv.reader(io.StringIO(text)))
        self.assertEqual(rows[0], list(hbb.COLUMNS))
        self.assertEqual(rows[1:], [list(row) for row in hbb.load_report()])


if __name__ == "__main__":
    unittest.main()
