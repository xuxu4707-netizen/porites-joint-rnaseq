"""Third review regressions. All inputs live in a disposable directory."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rna
from core import rows, save, sha, stage
from prepare import gff_to_gtf


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.d = Path(d.name)
        self.src = self.d / "ref.gff3"
        self.out = self.d / "ref.gtf"

    def make(self, extra):
        features = [
            ("gene", "ID=ok"),
            ("exon", "Parent=ok"),
            ("pseudogene", "ID=p"),
            *extra,
        ]
        self.src.write_text(
            "".join(f"chr\t.\t{k}\t1\t4\t.\t+\t.\t{tags}\n" for k, tags in features)
        )

    def test_opt_in_only_and_record(self):
        self.make([])
        with self.assertRaisesRegex(ValueError, "unrepresented"):
            gff_to_gtf(self.src, self.out)
        self.assertFalse(self.out.exists())
        gff_to_gtf(self.src, self.out, exclude_span_only=True)
        self.assertEqual(len(list(rows(self.out))), 1)
        audit = list(rows(self.d / "ref.gtf.no_exon.txt"))
        self.assertEqual(
            audit[1], ["p", "pseudogene", "chr", "1", "4", "+", "span_only", "excluded"]
        )
        with self.assertRaises(ValueError):
            gff_to_gtf(self.src, self.out, True)

    def test_no_bypass(self):
        for extra in [
            [("mRNA", "ID=t;Parent=p")],
            [("CDS", "Parent=p")],
            [("mRNA", "ID=t;Parent=p"), ("CDS", "Parent=t")],
            [("exon", "ID=e")],
            [("exon", "Parent=")],
            [("exon", "Parent=bad")],
        ]:
            with self.subTest(extra=extra):
                self.make(extra)
                with self.assertRaises(ValueError):
                    gff_to_gtf(self.src, self.out, True)
                self.assertFalse(self.out.exists())

    def test_reentry_does_not_decompress(self):
        pair = {i: self.d / f"{i}.gz" for i in (1, 2)}
        for i, p in pair.items():
            p.write_bytes(str(i).encode())
        raw = [sha(p) for p in pair.values()]
        stage(
            self.d / "packs" / "S",
            {"tools": {}},
            lambda p: save(p / "check.json", {"raw": raw, "decoded": ["x", "y"]}),
        )
        with (
            patch.object(rna, "shared", return_value="test"),
            patch.object(rna, "checkpacks") as check,
            patch.object(
                rna, "decoded_hash", side_effect=AssertionError("redundant decode")
            ),
        ):
            rna.process(self.d, {}, self.d, "S", pair, {})
            check.assert_called_once()
            pair[1].write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "changed raw"):
                rna.process(self.d, {}, self.d, "S", pair, {})

    def test_reject_forged_usable(self):
        for flags in ({"HOST": False, "SYMB": False}, {"HOST": 1, "SYMB": 0}, {}):
            with self.assertRaisesRegex(ValueError, "usable flag mismatch"):
                rna.check_chain(
                    self.d, {}, {"fragments": {"HOST": 7, "SYMB": 0}, "usable": flags}
                )
