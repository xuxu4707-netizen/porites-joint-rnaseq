import gzip
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from openpyxl import load_workbook

from annotation import annotate, enrich
from archive import copy_unit
from core import HERE, budget, readjson, rows, save, stage, verify, write
from mapping import fastq_check
from prepare import emapper, gff_to_gtf
from report import to_xlsx


class Extensions(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)

    def test_verified_copy(self):
        p = stage(
            self.d / "original",
            {"key": "source"},
            lambda f: (f / "test").write_text("ok"),
        )
        dest = self.d / "copy"
        copy_unit(p, dest)
        self.assertEqual(verify(dest), verify(p))
        with self.assertRaises(ValueError):
            copy_unit(p, dest)
        a = readjson(dest / "OK.json")
        a["inputs"]["key"] = "fake"
        save(dest / "OK.json", a)
        with self.assertRaises(ValueError):
            verify(dest)

    def test_unpaired(self):
        pair = {i: self.d / f"r{i}.gz" for i in [1, 2]}
        for i, p in pair.items():
            with gzip.open(p, "wt") as h:
                h.write(f"@different{i}/{i}\nACGT\n+\nIIII\n")
        with self.assertRaises(ValueError):
            fastq_check(pair)

    def test_resources(self):
        cfg = readjson(HERE / "config/settings.json")
        cfg.update(memory_gb=1, min_free_gb=0.001)
        with self.assertRaises(ValueError):
            budget(self.d, cfg)

        cfg.update(memory_gb=8, min_free_gb=1e9)
        with self.assertRaises(ValueError):
            budget(self.d, cfg)

    def test_independent_r(self):
        from core import run

        d = self.d
        src = d / "00.Project_Info"
        expr = d / "03.Host" / "01.Expression"
        write(
            src / "genes.txt",
            "gene_id species length",
            [["HOST_a", "HOST", 100], ["HOST_b", "HOST", 200]],
        )
        write(src / "samples.txt", "sample_id", [["S1"], ["S2"]])
        write(
            expr / "Gene.counts.txt",
            "gene_id S1 S2",
            [["HOST_a", 1, 0], ["HOST_b", 2, 0]],
        )

        def verify_expression():
            run(
                d / "log",
                [
                    "Rscript",
                    "--vanilla",
                    HERE / "verify.R",
                    d / "03.Host",
                    "",
                    10,
                    0.05,
                    d / "audit.txt",
                    10,
                    500,
                ],
            )

        write(
            expr / "Gene.TPM.txt",
            "gene_id S1 S2",
            [["HOST_a", 500000, "NA"], ["HOST_b", 500000, "NA"]],
        )
        verify_expression()
        for invalid in (
            [["HOST_a", 500000, "NA"]],
            [["HOST_a", 500000, "bad"], ["HOST_b", 500000, "NA"]],
        ):
            write(expr / "Gene.TPM.txt", "gene_id S1 S2", invalid)
            with self.assertRaises(RuntimeError):
                verify_expression()
        write(
            expr / "Gene.TPM.txt",
            "gene_id S1 S2",
            [["HOST_a", 100000, "NA"], ["HOST_b", 900000, "NA"]],
        )
        with self.assertRaises(RuntimeError):
            verify_expression()

    def test_gff(self):
        p = self.d / "x.gff3"
        p.write_text(
            "".join(
                f"ctg\tmock\t{k}\t1\t120\t.\t+\t.\t{attrs}\n"
                for k, attrs in [
                    ("gene", "ID=g1"),
                    ("mRNA", "ID=t1;Parent=g1"),
                    ("mRNA", "ID=t2;Parent=g1"),
                    ("exon", "Parent=t1,t2"),
                ]
            )
        )
        gff_to_gtf(p, self.d / "out.gtf")
        self.assertEqual((self.d / "out.gtf").read_text().count('gene_id "g1"'), 2)
        with self.assertRaises(ValueError):
            p.write_text(p.read_text().replace("Parent=t1,t2", "Parent=unknown"))
            gff_to_gtf(p, self.d / "bad.gtf")

    def test_annotation_dedup(self):
        d = self.d
        write(d / "mapping", "query original_id", [["q", "a"]])
        (d / "emapper").write_text(
            "#query\tPreferred_name\tDescription\tGOs\tKEGG_ko\nq\tgene\texample\tGO:1234567\tko:K00001,ko:K00002\n"
        )
        emapper(d / "emapper", d / "mapping", d / "HOST.txt")
        (d / "go-basic.obo").write_text(
            "[Term]\nid: GO:0008150\nname: root\nnamespace: biological_process\n[Term]\nid: GO:1234567\nname: test\nnamespace: biological_process\nis_a: GO:0008150\n"
        )
        write(
            d / "pathways.txt",
            "KO pathway name level1 level2",
            [[k, "map00001", "path", "A", "B"] for k in ("K00001", "K00002")],
        )
        table, db = annotate(d, "HOST", ["HOST_a", "HOST_b"], d)
        self.assertEqual(len(table), 2)
        self.assertEqual(db[3]["ko00001"], {"HOST_a"})
        self.assertEqual(len(table["HOST_b"]), 6)
        enrich(
            d,
            "demo",
            {"HOST_a": "Up", "HOST_b": "NS"},
            db,
            {"min_set": 1, "max_set": 100, "fdr": 0.05},
        )
        self.assertEqual(len(list(rows(d / "05.KEGG/demo/KEGG.enrich.Down.txt"))), 1)
        self.assertEqual(len(list(rows(d / "04.GO/demo/BP/GO.Up.level2.txt"))), 2)

    def test_excel_ids(self):
        p = self.d / "matrix.txt"
        write(p, "gene value formula", [["001", 1.25, "=1+1"]])
        to_xlsx(p, [1])
        book = load_workbook(p.with_suffix(".xlsx"))
        self.assertEqual(book.active["A2"].value, "001")
        self.assertEqual(book.active["C2"].data_type, "s")
        self.assertEqual(book.active["B2"].value, 1.25)
        book.close()
