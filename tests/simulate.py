"""Isolated generated DNA-like random strings only. Never opens a user FASTQ."""

import gzip
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from core import SPECIES, readjson, require, rows, sha, write


def rc(s):
    return s.translate(str.maketrans("ATCG", "TAGC"))[::-1]


def fixture(d):
    rng = random.Random(8047)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    cfg = readjson(ROOT / "config/settings.json")
    cfg.update(
        threads=2,
        read_length=75,
        min_length=45,
        min_free_gb=0.05,
        reserve_gb=0.25,
        memory_gb=6,
        min_strand_fragments=100,
        min_set=5,
    )
    (d / "settings.json").write_text(json.dumps(cfg))
    ref = d / "ref"
    ann = d / "ann"
    ref.mkdir()
    ann.mkdir()
    tr = {}
    common = dna(600)
    for sp in SPECIES:
        seq, gtf, func = [], [], []
        for j in range(81):
            gid = f"g{j:03d}"
            x = common if j == 80 else dna(600)
            tr[sp + "_" + gid] = x
            seq.append(x[:300] + "GT" + dna(96) + "AG" + x[300:] + dna(300))
            for a, b in ((1, 300), (401, 700)):
                gtf.append(
                    f'chrA\tsim\texon\t{1000 * j + a}\t{1000 * j + b}\t.\t+\t.\tgene_id "{gid}"; transcript_id "t{j}";'
                )
            code = 1 if j < 10 else 2 if j < 20 else 3
            func.append(
                [gid, gid, "synthetic", f"GO:100000{code}", f"K0000{code}", "fixture"]
            )
        (ref / (sp + ".fa")).write_text(">chrA\n" + "\n".join(seq) + "\n")
        (ref / (sp + ".gtf")).write_text("\n".join(gtf) + "\n")
        write(ann / (sp + ".txt"), "original_id name description GO KO source", func)
    write(
        ann / "pathways.txt",
        "KO pathway name level1 level2",
        [
            [f"K0000{i}", f"ko0000{i}", f"Term {i}", "Synthetic", "Test"]
            for i in range(1, 4)
        ],
    )
    (ann / "go-basic.obo").write_text(
        "[Term]\nid: GO:0008150\nname: root\nnamespace: biological_process\n"
        + "".join(
            f"\n[Term]\nid: GO:100000{i}\nname: example {i}\nnamespace: biological_process\nis_a: GO:0008150\n"
            for i in range(1, 4)
        )
    )
    names = [f"S{i}" for i in range(6)]
    write(
        d / "samples.tsv",
        "sample_id group colony batch",
        [[s, "A" if i < 3 else "B", f"animal{i % 3}", ""] for i, s in enumerate(names)],
    )
    write(
        d / "comparisons.tsv",
        "contrast treatment control design",
        [["B_vs_A", "B", "A", "paired"]],
    )
    truth = {}
    base = {g: rng.randint(22, 95) for g in tr}
    for i, s in enumerate(names):
        raw = d / ("first" if i == 0 else "next")
        raw.mkdir(exist_ok=True)
        truth[s] = {}
        with (
            gzip.open(raw / (s + "_R1.fq.gz"), "wt") as a,
            gzip.open(raw / (s + "_R2.fq.gz"), "wt") as b,
        ):

            def emit(name, x):
                for side, h, z in [(1, a, x[:75]), (2, b, rc(x[-75:]))]:
                    h.write(f"@{name}/{side}\n{z}\n+\n{'I' * 75}\n")

            for g, x in tr.items():
                j = int(g[-3:])
                fold = 6 if (j < 10 and i >= 3) or (10 <= j < 20 and i < 3) else 1
                n = max(10, round(base[g] * rng.lognormvariate(0, 0.15) * fold))
                truth[s][g] = 0 if j == 80 else n
                for k in range(n):
                    start = rng.choice(
                        [
                            rng.randint(30, 90),
                            rng.randint(115, 175),
                            rng.randint(325, 395),
                        ]
                    )
                    y = x[start : start + 180]
                    emit(f"{s}_{g}_{k}", y if k % 2 else rc(y))
            for k in range(7):
                emit(s + "_nohit_" + str(k), dna(180))
            # Known low-quality pairs must be removed, all other pairs must survive.
            for k in range(4):
                for side, h in [(1, a), (2, b)]:
                    h.write(f"@{s}_bad_{k}/{side}\n{dna(75)}\n+\n{'!' * 75}\n")
    return truth


def integration():
    with tempfile.TemporaryDirectory(prefix="joint_sim_") as folder:
        d = Path(folder)
        truth = fixture(d)
        w = d / "work"

        def cli(*args, fail=False, reason=b"checksum/file list mismatch"):
            cmd = [
                sys.executable,
                ROOT / "rna.py",
                "--work",
                w,
                "--config",
                d / "settings.json",
                *args,
            ]
            result = subprocess.run(
                cmd, cwd=d, check=False, stderr=subprocess.PIPE if fail else None
            )
            if fail:
                require(
                    reason in result.stderr,
                    "unexpected failure cause",
                )
            if result.returncode and not fail:
                for log in sorted(w.rglob("*.log"), key=lambda p: p.stat().st_mtime)[
                    -3:
                ]:
                    print(log, log.read_text(errors="replace")[-2400:])
            require(
                (result.returncode != 0) == fail, "unexpected status for " + str(args)
            )

        cli("reference", "--source", d / "ref")
        cli("batch", "--raw", d / "first")
        checkpoint = w / "packs/S0/OK.json"
        before = sha(checkpoint)
        cli("batch", "--raw", d / "first")
        require(sha(checkpoint) == before, "reran valid pack")
        cli("merge", "--name", "pilot")
        cli("batch", "--raw", d / "next")
        cli("verify")
        problems = []
        for s, expected in truth.items():
            pack = w / "packs" / s
            measured = {
                g: int(n) for g, sp, l, n, t in list(rows(pack / "expression.txt"))[1:]
            }
            require(measured.keys() == expected.keys(), "gene loss")
            qc = readjson(pack / "mapping.json")
            filter_stats = readjson(pack / "qc.json")
            require(
                filter_stats["raw_pairs"] - filter_stats["clean_pairs"] == 4,
                "unexpected fastp loss",
            )
            require(
                filter_stats["adapter_trimmed_reads"] == 0, "false adapter trimming"
            )
            differences = {
                g: (measured[g], v) for g, v in expected.items() if measured[g] != v
            }
            print(
                "sample audit",
                s,
                readjson(pack / "qc.json"),
                qc,
                differences,
                flush=True,
            )
            if differences or qc["cross_species"] <= 0 or qc["unmapped"] != 7:
                from collections import Counter

                tools = w / "samples" / s
                print(
                    (tools / "clean" / "tools.log").read_text()[-1400:],
                    (pack / "fc_summary.txt").read_text(),
                )
                lines = subprocess.check_output(
                    ["samtools", "view", tools / "align/Aligned.out.bam"], text=True
                )
                print(
                    Counter(
                        (r[0].split("_")[1], r[1], r[2], r[5])
                        for r in (a.split("\t") for a in lines.splitlines())
                        if int(r[1]) & 4 or not int(r[1]) & 2
                    ).most_common(10)
                )
                problems.append(s)
            require(readjson(pack / "check.json")["strand"] == 0, "strand")
        cli(
            "compare",
            "--name",
            "final",
            "--contrast",
            "B_vs_A",
            "--samples",
            d / "samples.tsv",
            "--comparisons",
            d / "comparisons.tsv",
            "--annotation",
            d / "ann",
        )
        cli("verify", "--delivery", "final")
        dest = w / "deliveries/final/tables"
        for species in ("03.Host", "04.Symb_C15"):
            root = dest / species
            calls = list(rows(root / "03.DEG/B_vs_A/All_gene.DESeq2.txt"))[1:]
            require(sum(x[-1] == "Up" for x in calls[:10]) >= 8, "missed up")
            require(sum(x[-1] == "Down" for x in calls[10:20]) >= 8, "missed down")
            for k, db, term in [
                ("04.GO", "GO", "GO:1000001"),
                ("05.KEGG", "KEGG", "ko00001"),
            ]:
                sig = list(
                    rows(
                        root
                        / k
                        / "B_vs_A"
                        / ("BP" if db == "GO" else "")
                        / (db + ".enrich.Up.significant.txt")
                    )
                )
                require(len(sig) > 1 and sig[1][0] == term, "enrichment")
        require(
            all(x.suffix in {".xlsx", ".txt"} for x in dest.rglob("*") if x.is_file()),
            "file format",
        )
        require(not problems, "raw fragment truth mismatch " + str(problems))
        # Inject failed fits only into a disposable R copy after DESeq2 fits real synthetic counts.
        source = (ROOT / "de.R").read_text()
        needle = "conv <- mcols(dds)$betaConv"
        require(source.count(needle) == 1, "injection point")
        for failures in (1, 10):
            injected = d / "sim_de.R"
            injected.write_text(
                source.replace(needle, needle + f"\nconv[seq_len({failures})] <- FALSE")
            )
            result = subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    injected,
                    dest / "03.Host/01.Expression/Gene.counts.txt",
                    dest / "00.Project_Info/samples.txt",
                    "B",
                    "A",
                    "colony+group",
                    "0.05",
                    "1",
                    "10",
                    d / "res.txt",
                    d / "sizes.txt",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if failures == 1:
                require(result.returncode == 0, result.stderr)
                bad = list(rows(d / "res.txt"))[1]
                require(bad[-3:] == ["NA", "NA", "NO_PVALUE"], "bad fit not isolated")
            else:
                require(
                    result.returncode != 0
                    and "Excessive gene fit failures" in result.stderr,
                    "unsafe fit accepted",
                )
        print("Injected single and excessive failed fits: PASS")
        # Mutate only disposable synthetic copies and confirm distinct rejection reasons.
        import shutil

        altered = d / "audit_copy"
        shutil.copytree(dest, altered)
        host = altered / "03.Host"
        deg = host / "03.DEG/B_vs_A"
        for duplicates, reason in (
            (True, "duplicate nonconverged"),
            (False, "excessive nonconverged"),
        ):
            entries = list(rows(deg / "All_gene.DESeq2.txt"))
            subset = entries[1:6]
            write(
                deg / "nonconverged.txt",
                "gene_id",
                [[r[0]] for r in ([subset[0]] * 2 if duplicates else subset)],
            )
            audit = subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    ROOT / "verify.R",
                    host,
                    "B_vs_A",
                    "10",
                    "0.05",
                    d / "invalid.txt",
                    "5",
                    "500",
                    "1",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            require(audit.returncode != 0 and reason in audit.stderr, audit.stderr)
        print("Independent nonconvergence audit: PASS")
        # Only the small packs and the same reference are needed for a new merge.
        (w / "samples").rename(d / "offline_intermediates")
        cfg = readjson(d / "settings.json")
        cfg["strand"] = 0
        (d / "settings.json").write_text(json.dumps(cfg))
        cli("batch", "--raw", d / "first")
        require(not (w / "samples").exists(), "archived sample recomputed")
        cli("merge", "--name", "reassembled", "--ids", *truth.keys())
        for species in ("03.Host", "04.Symb_C15"):
            for name in ("Gene.counts.txt", "Gene.TPM.txt"):
                require(
                    sha(dest / species / "01.Expression" / name)
                    == sha(
                        w
                        / "deliveries/reassembled/tables"
                        / species
                        / "01.Expression"
                        / name
                    ),
                    "changed after reassembly",
                )
        # Compare a fresh one-batch run and three shuffled pairs against 1+5.
        libraries = d / "all"
        libraries.mkdir()
        for path in [*(d / "first").glob("*.gz"), *(d / "next").glob("*.gz")]:
            shutil.copyfile(path, libraries / path.name)
        initial = w
        for label, batches in (
            ("once", [list(truth)]),
            ("pairs", [["S5", "S1"], ["S0", "S4"], ["S3", "S2"]]),
        ):
            w = d / label
            shutil.copytree(initial / "reference", w / "reference")
            for batch in batches:
                cli("batch", "--raw", libraries, "--ids", *batch)
            cli("merge", "--name", "merged", "--plan", d / "samples.tsv")
            for species in ("03.Host", "04.Symb_C15"):
                for filename in ("Gene.counts.txt", "Gene.TPM.txt"):
                    require(
                        sha(dest / species / "01.Expression" / filename)
                        == sha(
                            w
                            / "deliveries/merged/tables"
                            / species
                            / "01.Expression"
                            / filename
                        ),
                        "batch drift",
                    )
        print("One batch, 1+5 and shuffled 2+2+2: identical counts and TPM")
        w = initial
        check = w / "packs/S0/check.json"
        outer = w / "packs/S0/OK.json"
        originals = check.read_bytes(), outer.read_bytes()
        flags = readjson(check)
        flags["usable"]["HOST"] = False
        check.write_text(json.dumps(flags))
        forged = readjson(outer)
        forged["files"]["check.json"] = sha(check)
        outer.write_text(json.dumps(forged))
        cli("verify", fail=True, reason=b"usable flag mismatch")
        check.write_bytes(originals[0])
        outer.write_bytes(originals[1])
        print("Usability flag tamper and outer rehash: PASS")
        (w / "packs/S0/expression.txt").write_text("damaged")
        cli("verify", fail=True)
        outer = w / "packs/S0/OK.json"
        modified = readjson(outer)
        modified["files"]["expression.txt"] = sha(w / "packs/S0/expression.txt")
        outer.write_text(json.dumps(modified))
        cli("verify", fail=True, reason=b"pack/source checksum mismatch")
        print(
            "SIMULATION PASS: 6 libraries x 162 genes match exact synthetic counts, ambiguity, paired DE, ORA, tamper",
            flush=True,
        )


if __name__ == "__main__":
    integration()
