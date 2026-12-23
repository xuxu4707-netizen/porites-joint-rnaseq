"""Only synthetic tests or explicitly supplied paired libraries. No imputation."""

import gzip
import itertools
import math
import re
import subprocess
from collections import Counter
from pathlib import Path

from core import (
    HERE,
    SPECIES,
    budget,
    readjson,
    records,
    require,
    rows,
    run,
    save,
    token,
    write,
)


def discover(raw, ids=None):
    pairs = {}
    for p in sorted(raw.iterdir()):
        match = re.fullmatch(r"(.+?)_(?:R)?([12])(?:_001)?\.f(?:ast)?q\.gz", p.name)
        if (
            not match
            and p.is_file()
            and re.search(r"\.f(?:ast)?q(?:\.gz)?$", p.name, re.IGNORECASE)
        ):
            if ids:
                continue
            raise ValueError("unrecognized FASTQ: " + p.name)
        if not match or not p.is_file():
            continue
        sample, side = token(match[1]), int(match[2])
        if ids and sample not in ids:
            continue
        pair = pairs.setdefault(sample, {})
        require(side not in pair, f"duplicate file for {sample} R{side}")
        pair[side] = p
    return pairs


def fastq_check(pair):
    require(
        set(pair) == {1, 2} and not pair[1].samefile(pair[2]),
        "incomplete or identical paths",
    )
    n = 0
    with gzip.open(pair[1]) as f, gzip.open(pair[2]) as g:
        while True:
            a, b = f.readline(), g.readline()
            if not a and not b:
                break
            ids = []
            for side, h, stream in [(1, a, f), (2, b, g)]:
                seq, plus, quality = [
                    stream.readline().rstrip(b"\r\n") for _ in range(3)
                ]
                require(
                    h.startswith(b"@")
                    and plus.startswith(b"+")
                    and seq
                    and len(seq) == len(quality),
                    f"bad FASTQ record {n + 1}",
                )
                parts = h[1:].split()
                require(parts, "empty FASTQ header")
                name = parts[0]
                if name.endswith((b"/1", b"/2")):
                    require(
                        name.endswith(b"/" + str(side).encode()), "wrong FASTQ mate"
                    )
                    name = name[:-2]
                if len(parts) > 1 and parts[1][:2] in (b"1:", b"2:"):
                    require(parts[1][0] == 48 + side, "wrong FASTQ mate")
                ids.append(name)
            require(ids[0] == ids[1], f"desynchronized at pair {n + 1}")
            n += 1
    require(n, "empty library")
    return n


def clean(pair, out, cfg):
    n = fastq_check(pair)
    run(
        out / "tools.log",
        [
            "fastp",
            "-i",
            pair[1],
            "-I",
            pair[2],
            "-o",
            out / "R1.fq.gz",
            "-O",
            out / "R2.fq.gz",
            # Per-pair overlap trimming remains active. Global k-mer inference
            # miscalled abundant synthetic transcripts as adapters.
            *(
                [
                    "--adapter_sequence",
                    cfg["adapter_r1"],
                    "--adapter_sequence_r2",
                    cfg["adapter_r2"],
                ]
                if cfg["adapter_r1"]
                else []
            ),
            "-q",
            20,
            "-u",
            40,
            "-n",
            5,
            "-l",
            cfg["min_length"],
            "--thread",
            min(cfg["threads"], 16),
            "--json",
            out / "fastp.json",
            "--html",
            "/dev/null",
        ],
    )
    data = readjson(out / "fastp.json")
    before, after = (data["summary"][k + "_filtering"] for k in ("before", "after"))
    nclean = fastq_check({i: out / f"R{i}.fq.gz" for i in (1, 2)})
    require(
        before["total_reads"] == 2 * n and after["total_reads"] == 2 * nclean <= 2 * n,
        "fastp pair totals disagree",
    )
    save(
        out / "qc.json",
        {
            "raw_pairs": n,
            "clean_pairs": nclean,
            **{
                k + "_" + f: d[f]
                for k, d in (("raw", before), ("clean", after))
                for f in ("total_bases", "q20_rate", "q30_rate", "gc_content")
            },
            "adapter_trimmed_reads": data.get("adapter_cutting", {}).get(
                "adapter_trimmed_reads", "NA"
            ),
        },
    )


def classify(group):
    mapped = []
    for r in group:
        flag = int(r[1])
        if flag & 4:
            continue
        sp = r[2].split("_", 1)[0]
        require(sp in SPECIES, "unknown species")
        nh = [int(t[5:]) for t in r[11:] if t.startswith("NH:i:")]
        require(len(nh) == 1 and nh[0] >= 1, "missing NH")
        mapped.append((flag, sp, nh[0], r))
    if not mapped:
        return "unmapped"
    if len({m[1] for m in mapped}) > 1:
        return "cross_species"
    if any(m[2] > 1 or m[0] & 256 for m in mapped):
        return "multimapped"
    if len(mapped) != 2 or any(
        f & (2048 | 512 | 8) or f & 3 != 3 for f, _, _, _ in mapped
    ):
        return "discordant_or_single"
    require({m[0] & 192 for m in mapped} == {64, 128}, "invalid mate flags")
    if mapped[0][0] & 16 == mapped[1][0] & 16 or mapped[0][3][2] != mapped[1][3][2]:
        return "discordant_or_single"
    return mapped[0][1]


def select_bam(bam, filtered, log, expected):
    counts = Counter(
        {
            x: 0
            for x in (
                *SPECIES,
                "cross_species",
                "multimapped",
                "unmapped",
                "discordant_or_single",
            )
        }
    )
    with (
        log.open("ab") as err,
        subprocess.Popen(
            ["samtools", "view", "-h", bam],
            stdout=subprocess.PIPE,
            stderr=err,
            text=True,
        ) as src,
        subprocess.Popen(
            ["samtools", "view", "-b", "-o", filtered, "-"],
            stdin=subprocess.PIPE,
            stderr=err,
            text=True,
        ) as dst,
    ):
        try:

            def stream():
                for line in src.stdout:
                    if line.startswith("@"):
                        dst.stdin.write(line)
                    else:
                        yield line.rstrip("\n").split("\t")

            for _, records_at_name in itertools.groupby(stream(), key=lambda a: a[0]):
                batch = list(records_at_name)
                cat = classify(batch)
                counts[cat] += 1
                if cat in SPECIES:
                    for a in batch:
                        if not int(a[1]) & 4:
                            dst.stdin.write("\t".join(a) + "\n")
            dst.stdin.close()
            require(src.wait() == 0 and dst.wait() == 0, "samtools stream failed")
        except BaseException:
            src.kill()
            dst.kill()
            raise
    require(
        sum(counts.values()) == expected,
        "missing/duplicate fragment names or incomplete BAM",
    )
    require(counts["HOST"] + counts["SYMB"] > 0, "no eligible fragment")
    return dict(counts)


def align_disk(compressed, bases):
    return max(compressed * 6, (bases * 5 + 1) // 2)


def align(cleaned, ref, out, cfg):
    idx = ref / "index"
    size = sum((idx / x).stat().st_size for x in ("Genome", "SA", "SAindex"))
    threads = cfg["threads"]
    mem = cfg["sort_mb_per_thread"]
    budget(
        out,
        cfg,
        size + 2**31,
        align_disk(
            sum(p.stat().st_size for p in cleaned.glob("*.gz")),
            readjson(cleaned / "qc.json")["clean_total_bases"],
        ),
    )
    log = out / "tools.log"
    run(
        log,
        [
            "STAR",
            "--genomeDir",
            idx,
            "--runThreadN",
            threads,
            "--readFilesIn",
            cleaned / "R1.fq.gz",
            cleaned / "R2.fq.gz",
            "--readFilesCommand",
            "zcat",
            "--outFileNamePrefix",
            str(out) + "/",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMunmapped",
            "Within",
            "KeepPairs",
            "--outSAMattributes",
            "NH",
            "HI",
            "AS",
            "nM",
            "--outFilterIntronMotifs",
            "None",
            "--outFilterMultimapNmax",
            10,
            "--outSAMmultNmax",
            -1,
            "--twopassMode",
            "None",
            "--outSAMprimaryFlag",
            "OneBestScore",
        ],
    )
    report = {
        k.strip(): v.strip()
        for line in (out / "Log.final.out").read_text().splitlines()
        if "|" in line
        for k, v in [line.split("|", 1)]
    }
    count = readjson(cleaned / "qc.json")["clean_pairs"]
    require(int(report["Number of input reads"]) == count, "STAR input count mismatch")
    keep = {
        k: v
        for k, v in report.items()
        if k.startswith(("Number of", "Uniquely mapped", "% of"))
    }
    save(out / "star.json", keep)
    budget(
        out,
        cfg,
        (threads + 1) * mem * 2**20 + 256 * 2**20,
        (out / "Aligned.out.bam").stat().st_size * 3.5,
    )
    src, names, filtered = (
        out / "Aligned.out.bam",
        out / "names.bam",
        out / "eligible.bam",
    )
    run(log, ["samtools", "quickcheck", "-v", src])
    run(
        log,
        [
            "samtools",
            "sort",
            "-n",
            "-@",
            max(0, threads - 1),
            "-m",
            str(mem) + "M",
            "-T",
            out / "sorting",
            "-o",
            names,
            src,
        ],
    )
    run(log, ["samtools", "quickcheck", "-v", names])
    qc = select_bam(names, filtered, log, count)
    run(log, ["samtools", "quickcheck", "-v", filtered])
    splice = Counter()
    with (out / "SJ.out.tab").open() as fh:
        for line in fh:
            fields = line.split()
            sp = fields[0].split("_", 1)[0]
            require(sp in SPECIES and len(fields) == 9, "bad splice table")
            splice[sp + "_junctions"] += 1
            if fields[4] in ("1", "2", "3", "4", "5", "6"):
                splice[
                    sp + "_" + ("GT_AG", "GC_AG", "AT_AC")[(int(fields[4]) - 1) // 2]
                ] += 1
            splice[sp + "_annotated"] += int(fields[5])
            splice[sp + "_noncanonical"] += int(fields[4] == "0")
            splice[sp + "_unique_support"] += int(fields[6])
    save(
        out / "splice.json",
        {
            s + "_" + k: splice[s + "_" + k]
            for s in SPECIES
            for k in [
                "GT_AG",
                "GC_AG",
                "AT_AC",
                "junctions",
                "annotated",
                "noncanonical",
                "unique_support",
            ]
        },
    )
    save(out / "mapping.json", qc)
    # Only remove a reproducible sort scratch copy; the full STAR BAM and eligible BAM remain.
    names.unlink()


def genes(ref):
    return {
        g: (sp, int(n))
        for g, sp, raw, seq, strand, n in records(
            ref / "genes.txt", "gene_id species original_id sequence strand length"
        )
    }


def load_fc(p, expected):
    table = rows(p)
    h = next(table)
    require(
        len(h) == 7 and h[:6] == ["Geneid", "Chr", "Start", "End", "Strand", "Length"],
        "featureCounts schema",
    )
    result = {}
    for row in table:
        g = row[0]
        require(
            len(row) == 7 and g in expected and g not in result,
            "unknown/duplicate gene " + g,
        )
        require(
            int(row[5]) == expected[g][1] > 0 and row[6].isdigit(),
            "exon length/count mismatch " + g,
        )
        result[g] = int(row[6])
    require(result.keys() == expected.keys(), "incomplete gene set; no zero filling")
    return result


def count_bam(mapped, ref, out, cfg):
    expected = genes(ref)
    qc = readjson(mapped / "mapping.json")
    tested = {}
    for strand in [0, 1, 2] if cfg["strand"] == "auto" else [cfg["strand"]]:
        p = out / f"fc{strand}.txt"
        run(
            out / "tools.log",
            [
                "featureCounts",
                "-T",
                cfg["threads"],
                "-p",
                "--countReadPairs",
                "-B",
                "-C",
                "-s",
                strand,
                "-t",
                "exon",
                "-g",
                "gene_id",
                "-a",
                ref / "joint.gtf",
                "-o",
                p,
                mapped / "eligible.bam",
            ],
        )
        values = load_fc(p, expected)
        summary = rows(Path(str(p) + ".summary"))
        next(summary)
        metrics = {k: int(v) for k, v in summary}
        require(
            sum(values.values()) == metrics["Assigned"]
            and sum(metrics.values()) == qc["HOST"] + qc["SYMB"],
            "fragment accounting mismatch",
        )
        tested[strand] = {
            sp: sum(v for g, v in values.items() if expected[g][0] == sp)
            for sp in SPECIES
        }
        for sp in SPECIES:
            require(tested[strand][sp] <= qc[sp], "species count overflow")
    s = choose_strand(tested, cfg)
    vals = load_fc(out / f"fc{s}.txt", expected)
    require(sum(vals.values()) > 0, "no assigned genes")
    save(out / "strand.json", {"selected": s, "tested": tested})
    write(
        out / "input.txt",
        "gene_id species length count",
        ([g, *expected[g], vals[g]] for g in expected),
    )


def choose_strand(tested, cfg):
    if cfg["strand"] != "auto":
        return cfg["strand"]
    votes = set()
    for sp in SPECIES:
        a, b = tested[1][sp], tested[2][sp]
        if a + b < cfg["min_strand_fragments"]:
            continue
        ratio = a / (a + b)
        votes.add(
            1
            if ratio >= 0.9
            else 2
            if ratio <= 0.1
            else 0
            if 0.4 <= ratio <= 0.6
            else -1
        )
    require(
        len(votes) == 1 and -1 not in votes,
        f"uncertain strands {tested}; verify library protocol",
    )
    return votes.pop()


def tpm(counted, out, cfg):
    run(
        out / "tools.log",
        [
            "Rscript",
            "--vanilla",
            HERE / "tpm.R",
            counted / "input.txt",
            out / "expression.txt",
        ],
    )
    validate_expr(counted, out)


def validate_expr(counted, out):
    src = list(records(counted / "input.txt", "gene_id species length count"))
    r = list(records(out / "expression.txt", "gene_id species length count TPM"))
    require(
        src and len(src) == len(r) and len({a[0] for a in src}) == len(src),
        "TPM row count",
    )
    total = {
        sp: math.fsum(int(c) / int(n) for g, s, n, c in src if s == sp)
        for sp in SPECIES
    }
    sums = Counter()
    for before, after in zip(src, r):
        require(before == after[:4], "TPM changed source")
        g, s, n, c, v = after
        if not total[s]:
            require(v == "NA", "zero denominator")
        else:
            require(
                math.isclose(
                    float(v),
                    1e6 * int(c) / int(n) / total[s],
                    rel_tol=1e-9,
                    abs_tol=1e-9,
                ),
                g,
            )
            sums[s] += float(v)
    require(
        all(math.isclose(sums[s], 1e6, abs_tol=0.001) for s in SPECIES if total[s]),
        "TPM sum",
    )
    return {s: bool(total[s]) for s in SPECIES}
