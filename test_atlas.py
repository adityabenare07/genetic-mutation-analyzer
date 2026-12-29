"""Tests of the HBB annotation audit, including the bundled data and reports."""
import csv
import json
import re
import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree as ET

import atlas
import hbb_analyzer


class LabelTests(unittest.TestCase):
    def test_base_numbering(self):
        for offset, change in enumerate(("c.19G>A", "c.20A>T", "c.21G>A"), 1):
            group, first, last, delta = atlas.parse_dna(change)
            self.assertEqual((group, first, last, delta), ("Substitution", 18+offset, 18+offset, 0))

    def test_deleted_range_is_inclusive(self):
        self.assertEqual(atlas.parse_dna("c.17_18del"), ("Deletion", 17, 18, -2))

    def test_duplication_width(self):
        self.assertEqual(atlas.parse_dna("c.143_146dup")[-1], 4)
        self.assertEqual(atlas.parse_dna("c.129dup")[-1], 1)

    def test_insertion_counts_new_letters_only(self):
        self.assertEqual(atlas.parse_dna("c.436_437insCT")[-1], 2)

    def test_net_length_of_replacement(self):
        self.assertEqual(atlas.parse_dna("c.217_221delinsT")[-1], -4)
        self.assertEqual(atlas.parse_dna("c.10_16delinsTCTGACT")[-1], 0)

    def test_unsupported_coding_labels(self):
        for bad in ("", "c.2T>C", "c.444del", "c.90C>C", "c.85C>R", "c.2+1G>A",
                    "c.18_17del", "c.20_20dup", "c.20_23insT", "c.17_18delAC", "c.17ins"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                atlas.parse_dna(bad)

    def test_unsupported_protein_labels(self):
        for bad in ("p.Glu7Glu", "p.Abc12=", "p.Glu7_Lys6del", "p.Ala148fs", "p.?",
                    "p.Glu7_Lys18Val"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                atlas.parse_protein(bad)

    def test_wrong_protein_coordinate(self):
        row = dict(zip(atlas.FIELDS, ["15333", atlas.TRANSCRIPT, "c.20A>T", "p.Glu6Val"]))
        with self.assertRaisesRegex(ValueError, "disagree"):
            atlas.annotate(row)


class FileTests(unittest.TestCase):
    def verify_invalid(self, contents, message):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "invalid.csv"
            path.write_text(",".join(atlas.FIELDS) + "\n" + contents, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, message):
                atlas.read_records(path)

    def test_duplicates_blocked(self):
        good = "15333,NM_000518.5,c.20A>T,p.Glu7Val\n"
        self.verify_invalid(good + "15333,NM_000518.5,c.19G>A,p.Glu7Lys", "line 3: duplicate")
        self.verify_invalid(good + good.replace("15333,", "999,"), "duplicate")

    def test_empty_and_truncated(self):
        self.verify_invalid("", "no records")
        self.verify_invalid("15333,NM_000518.5,c.20A>T", "line 2: missing")

    def test_transcript_version_matters(self):
        self.verify_invalid("15333,NM_000518.4,c.20A>T,p.Glu7Val", "transcript")

    def test_source_ids_are_numeric(self):
        self.verify_invalid("=1+1,NM_000518.5,c.20A>T,p.Glu7Val", "invalid ClinVar")


class PublishedSampleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = atlas.read_records()
        cls.by_id = {r["variation_id"]: r for r in cls.records}
        cls.stats = atlas.summarize(cls.records)

    def test_three_original_examples_agree(self):
        for vid, _, dna, _, _, effect in hbb_analyzer.load_report():
            r = self.by_id[vid]
            self.assertEqual((r["coding_hgvs"], r["protein_label"].lower()), (dna, effect))
            self.assertEqual(r["protein_position"], 7)

    def test_method_counts(self):
        self.assertEqual(len(self.by_id), 126)
        self.assertEqual(self.stats["dna_types"], {
            "Substitution": 66, "Deletion": 21, "Duplication": 33,
            "Insertion": 3, "Deletion-insertion": 3,
        })
        self.assertEqual(sum(self.stats["protein_labels"].values()), 126)

    def test_third_position_is_not_a_rule(self):
        counts = self.stats["substitutions_by_codon_base"]
        self.assertEqual([counts[k].get("Synonymous", 0) for k in "123"], [3, 0, 25])
        self.assertEqual(sum(sum(row.values()) for row in counts.values()), 66)
        self.assertEqual(counts["3"]["Missense"], 5)

    def test_length_and_stop_labels_can_coexist(self):
        self.assertEqual(self.stats["non_triplet_changes"], 45)
        self.assertEqual(self.stats["review_ids"], ["869297", "869317"])
        for vid, pos in (("869297", 44), ("869317", 140)):
            row = self.by_id[vid]
            self.assertEqual((row["protein_label"], row["protein_position"]), ("Stop gained", pos))
            self.assertEqual(row["net_bases"], 1)
            self.assertIsNone(row["codon_base"])

    def test_link_and_position_integrity(self):
        for row in self.records:
            self.assertEqual(row["clinvar_url"], atlas.CLINVAR + row["variation_id"] + "/")
            if row["codon_base"] is not None:
                self.assertEqual(3*(row["protein_position"]-1)+row["codon_base"], row["coding_start"])

    def test_outputs_reproduce_the_checked_in_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            atlas.build(dest)
            for name in ("summary.json", "HBB_Explorer.html", "hbb_annotated.csv", "hbb_summary.svg"):
                self.assertEqual((dest/name).read_text(encoding="utf-8"),
                                 (atlas.ROOT/name).read_text(encoding="utf-8"))
            with (dest/"hbb_annotated.csv").open(encoding="utf-8", newline="") as source:
                self.assertEqual(len(list(csv.DictReader(source))), len(self.records))
            ET.parse(dest / "hbb_summary.svg")
            html = (dest/"HBB_Explorer.html").read_text(encoding="utf-8")
            payload = re.search(r'<script type="application/json" id="data">(.*?)</script>', html)
            self.assertEqual(json.loads(payload[1]), self.records)


if __name__ == "__main__":
    unittest.main()
