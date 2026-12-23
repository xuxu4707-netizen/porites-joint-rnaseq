import math
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import annotation
import mapping
import reference
import report
import rna
from core import HERE, records, rows, stage, verify, write


class Checks(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)
        self.cfg = rna.settings(HERE / "config/settings.json")

    def test_no_design(self):
        self.assertEqual(
            list(records(HERE / "config/samples.tsv", "sample_id group colony batch")),
            [],
        )
        self.assertEqual(
            list(
                records(
                    HERE / "config/contrasts.tsv", "contrast treatment control design"
                )
            ),
            [],
        )

    def test_overlap(self):
        self.assertEqual(reference.union([(10, 20), (1, 10), (11, 12), (22, 24)]), 23)

    def test_reference_mismatch(self):
        files = {}
        for sp in ("HOST", "SYMB"):
            for suffix, text in [
                (".fa", ">chr1\nACGT\n"),
                (
                    ".gtf",
                    'chr1\t.\texon\t1\t4\t.\t+\t.\tgene_id "a"; transcript_id "t";\n',
                ),
            ]:
                p = self.d / (sp + suffix)
                p.write_text(text)
                files[p.name] = p
        reference.combine(files, self.d)
        self.assertEqual(len(list(rows(self.d / "genes.txt"))), 3)
        p = files["SYMB.gtf"]
        p.write_text(p.read_text().replace("chr1", "bad"))
        with self.assertRaises(ValueError):
            reference.combine(files, self.d)

    def test_stage_integrity(self):
        p = self.d / "stage"

        def good(t):
            (t / "out").write_text("valid")

        def bad(t):
            good(t)
            raise RuntimeError()

        with self.assertRaises(RuntimeError):
            stage(p, {}, bad)
        self.assertFalse(p.exists())
        stage(p, {}, good)
        stage(p, {}, bad)
        with self.assertRaises(ValueError):
            stage(p, {"new": True}, good)
        (p / "out").write_text("tamper")
        with self.assertRaises(ValueError):
            verify(p)

    def test_fragments(self):
        def r(n, sp="HOST", nh=1):
            return ["id", str(n), sp + "_a"] + ["."] * 8 + ["NH:i:" + str(nh)]

        for group, expected in [
            ([r(99), r(147)], "HOST"),
            ([r(99), r(147, "SYMB")], "cross_species"),
            ([r(4)], "unmapped"),
            ([r(99, nh=2)], "multimapped"),
            ([r(99)], "discordant_or_single"),
        ]:
            self.assertEqual(mapping.classify(group), expected)
        with self.assertRaises(ValueError):
            mapping.classify([r(99)[:-1]])

    def test_missing_not_zero(self):
        p = self.d / "fc"
        exp = {"g": ("HOST", 4)}
        data = ["g", "a", 1, 4, "+", 4, 0]
        for entries in ([], [data, data], [data[:-1] + ["NA"]], [data[:-2] + [5, 1]]):
            write(p, "Geneid Chr Start End Strand Length s", entries)
            with self.assertRaises(ValueError):
                mapping.load_fc(p, exp)
        write(p, "Geneid Chr Start End Strand Length s", [data])
        self.assertEqual(mapping.load_fc(p, exp), {"g": 0})

    def test_strand(self):
        def decide(h, s):
            return mapping.choose_strand(
                {1: {"HOST": h, "SYMB": s}, 2: {"HOST": 2000 - h, "SYMB": 2000 - s}},
                self.cfg,
            )

        self.assertEqual(decide(1000, 1000), 0)
        self.assertEqual(decide(5, 5), 2)
        self.assertEqual(decide(1995, 1995), 1)
        for pair in ((1700, 1700), (5, 1995)):
            with self.assertRaises(ValueError):
                decide(*pair)

    def test_real_R_tpm(self):
        write(
            self.d / "input.txt",
            "gene_id species length count",
            [["a", "HOST", 100, 1], ["b", "HOST", 200, 2], ["c", "SYMB", 5, 0]],
        )
        mapping.tpm(self.d, self.d, self.cfg)
        self.assertEqual(
            [r[-1] for r in list(rows(self.d / "expression.txt"))[1:]],
            ["500000", "500000", "NA"],
        )

    def test_pairing(self):
        a, b = self.d / "a", self.d / "b"
        write(
            a,
            "sample_id group colony batch",
            [[str(i), ["A", "B"][i // 2], str(i % 2), ""] for i in range(4)],
        )
        write(b, "contrast treatment control design", [["comp", "A", "B", "paired"]])
        self.assertEqual(report.design(a, b, "comp", self.cfg)[3], "colony+group")
        write(b, "contrast treatment control design", [["comp", "A", "B", "group"]])
        with self.assertRaises(ValueError):
            report.design(a, b, "comp", self.cfg)

    def test_bh_ora(self):
        self.assertEqual(
            annotation.bh([0.01, 0.5, 0.01, 0.8]), [0.02, 2 / 3, 0.02, 0.8]
        )
        groups = {"a": set(range(10)), "b": set(range(10, 20))}
        result = annotation.ora(groups, set(range(20)), groups["a"], self.cfg)
        self.assertAlmostEqual(result[0][5], 1 / math.comb(20, 10))
        self.assertEqual(result[1][5], 1)
        self.assertEqual(annotation.ora(groups, set(range(20)), set(), self.cfg), [])

    def test_bad_de(self):
        p = self.d / "stats"
        for row in [
            ["a", 1, 2, 1, 1, 0.01, 0.02, "Down"],
            ["a", 1, 2, 1, 1, 0.01, "NA", "Up"],
        ]:
            write(p, report.DE, [row])
            with self.assertRaises(ValueError):
                report.validate_de(p, {"a"}, self.cfg)

    def test_incomplete_mate(self):
        (self.d / "Z_R1.fq.gz").touch()
        pairs = mapping.discover(self.d)
        with self.assertRaises(ValueError):
            mapping.fastq_check(pairs["Z"])
