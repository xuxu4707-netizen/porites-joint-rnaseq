import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from annotation import enrich, ora
from core import HERE, readjson, rows, save, stage, write
from mapping import discover
from prepare import gff_to_gtf
from report import design
from rna import check_duplicates


class Audit(unittest.TestCase):
    def test_refseq_placeholders(self):
        import reference

        for sp in ("HOST", "SYMB"):
            (self.d / (sp + ".fa")).write_text(">seq\nACGTACGT\n")
            (self.d / (sp + ".gtf")).write_text(
                "".join(
                    f'seq\t.\texon\t{i}\t{i}\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}";\n'
                    for i, (g, t) in enumerate(
                        [
                            ("a", ""),
                            ("a", ""),
                            ("b", "unknown_transcript_1"),
                            ("c", "unknown_transcript_1"),
                        ],
                        1,
                    )
                )
            )
        reference.combine(reference.source_files(self.d), self.d)
        self.assertEqual(len(list(rows(self.d / "transcripts.txt"))), 9)
        with (self.d / "HOST.gtf").open("a") as h:
            h.write('seq\t.\tCDS\t1\t4\t.\t+\t.\tgene_id "lost";\n')
        with self.assertRaisesRegex(ValueError, "lost"):
            reference.combine(reference.source_files(self.d), self.d)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.cfg = readjson(HERE / "config/settings.json")

    def test_domain_counterexample(self):
        genes = [f"g{i}" for i in range(1100)]
        status = {g: "Up" if i < 40 else "NS" for i, g in enumerate(genes)}
        go = {
            "term": set(genes[:100:2]),
            "other": set(genes[1:100:2]),
            "cc": set(genes[100:]),
        }
        terms = {k: ("CC" if k == "cc" else "BP", k, set()) for k in go}
        old = ora(go, set(genes), set(genes[:40]), self.cfg)
        self.assertLess(old[0][5], 1e-17)
        write(
            self.d / "02.Annotation/KOanno.pathway.txt",
            "gene_id KO pathway name level1 level2",
            [],
        )
        enrich(self.d, "test", status, (go, terms, {}, {}, {}), self.cfg)
        result = list(rows(self.d / "04.GO/test/BP/GO.enrich.Up.txt"))
        self.assertEqual(len(result), 3)
        for r in result[1:]:
            self.assertEqual(float(r[10]), 1)
            self.assertAlmostEqual(float(r[11]), 0.5808, places=4)
            self.assertGreater(float(r[12]), 0.5)

    def test_cds_loss_and_retry(self):
        src = self.d / "raw.gff3"
        dest = self.d / "clean.gtf"
        src.write_text(
            "".join(
                f"x\t.\t{kind}\t1\t20\t.\t+\t.\t{tag}\n"
                for kind, tag in [
                    ("gene", "ID=g"),
                    ("exon", "Parent=g"),
                    ("gene", "ID=h"),
                    ("mRNA", "ID=t;Parent=h"),
                    ("CDS", "Parent=t"),
                ]
            )
        )
        with self.assertRaisesRegex(ValueError, "unrepresented"):
            gff_to_gtf(src, dest)
        self.assertFalse(dest.exists())
        src.write_text(src.read_text().replace("CDS", "exon"))
        gff_to_gtf(src, dest)
        self.assertEqual(len(dest.read_text().splitlines()), 2)

    def test_files(self):
        for f in ("X_1.fq.gz", "X_2.fq.gz", "Y_R1_001.fastq.gz", "Y_R2_001.fastq.gz"):
            (self.d / f).touch()
        self.assertEqual(set(discover(self.d)), {"X", "Y"})
        (self.d / "lost.fq.gz").touch()
        with self.assertRaises(ValueError):
            discover(self.d)

    def test_duplicate(self):
        stage(
            self.d / "packs" / "X",
            {},
            lambda d: save(d / "check.json", {"raw": ["a", "b"]}),
        )
        with self.assertRaisesRegex(ValueError, "duplicate"):
            check_duplicates(self.d, "Y", ["a", "b"])

    def test_incomplete_batch(self):
        write(
            self.d / "meta",
            "sample_id group colony batch",
            [
                [str(i), "A" if i < 2 else "B", "", "" if i == 0 else "B1"]
                for i in range(4)
            ],
        )
        write(
            self.d / "design",
            "contrast treatment control design",
            [["C", "A", "B", "group"]],
        )
        with self.assertRaisesRegex(ValueError, "partially"):
            design(self.d / "meta", self.d / "design", "C", self.cfg)
