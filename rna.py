"""Explicit stages. No command ever searches the home directory or invokes SSH."""

import argparse
import gzip
import hashlib
import inspect
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import mapping
import reference
import report
from core import (
    HERE,
    SPECIES,
    budget,
    code_id,
    fingerprint,
    hashes,
    lock,
    readjson,
    records,
    require,
    rows,
    run,
    save,
    sha,
    stage,
    token,
    verify,
    versions,
    write,
)


def settings(p):
    cfg = readjson(p)
    require(
        cfg.keys() == readjson(HERE / "config/settings.json").keys(),
        "configuration keys",
    )
    for k, v in cfg.items():
        if k == "exclude_span_only":
            require(type(v) == bool, k)
        elif k in ("adapter_r1", "adapter_r2"):
            require(isinstance(v, str) and (not v or re.fullmatch("[ACGT]{8,}", v)), k)
        elif k == "strand":
            require(v == "auto" or (type(v) == int and v in (0, 1, 2)), k)
        elif k in ("abs_log2fc", "fdr", "memory_gb", "reserve_gb", "min_free_gb"):
            require(type(v) in (float, int) and 0 < v < 1e6, k)
        else:
            require(type(v) == int and v > 0, k)
    require(
        cfg["read_length"] >= cfg["min_length"]
        and cfg["min_replicates"] >= 2
        and cfg["sa_index_nbases"] <= 14
        and cfg["fdr"] < 1
        and cfg["max_set"] >= cfg["min_set"],
        "bad thresholds",
    )
    require(
        bool(cfg["adapter_r1"]) == bool(cfg["adapter_r2"]),
        "supply both known adapters or neither",
    )
    return cfg


def small_pack(out, sid, data, fc, bam, pre, ref):
    valid = mapping.validate_expr(fc, data)
    for src in (
        data / "expression.txt",
        pre / "qc.json",
        bam / "mapping.json",
        bam / "star.json",
        bam / "splice.json",
        fc / "strand.json",
        bam / "Log.final.out",
    ):
        shutil.copyfile(src, out / src.name)
    s = readjson(fc / "strand.json")
    shutil.copyfile(
        fc / ("fc" + str(s["selected"]) + ".txt.summary"), out / "fc_summary.txt"
    )
    raw = readjson(pre / "OK.json")["inputs"]["raw"]
    save(
        out / "check.json",
        {
            "sample_id": sid,
            "usable": valid,
            "fragments": s["tested"][str(s["selected"])],
            "strand": s["selected"],
            "raw": raw,
            "decoded": readjson(pre / "OK.json")["inputs"]["decoded"],
        },
    )
    for unit in (pre, bam, fc, data):
        shutil.copyfile(unit / "OK.json", out / (unit.name + ".manifest.json"))


def completed(root):
    parent = root / "packs"
    return (
        sorted(p for p in parent.iterdir() if p.is_dir() and not p.name.startswith("."))
        if parent.exists()
        else []
    )


def check_duplicates(root, sid=None, raw=()):
    seen = dict.fromkeys(raw, sid)
    for p in completed(root):
        info = readjson(p / "check.json")
        meta = readjson(p / "OK.json")
        require(
            meta["files"]["check.json"] == sha(p / "check.json"),
            "pack metadata changed",
        )
        for h in info["raw"] + info.get("decoded", []):
            require(
                seen.setdefault(h, p.name) == p.name,
                "duplicate FASTQ: " + p.name + " and " + str(seen[h]),
            )


def dependency(folder):
    return manifest_id(readjson(folder / "OK.json"))


def manifest_id(meta):
    require(meta["key"] == fingerprint(meta["inputs"]), "input key mismatch")
    return fingerprint(
        [
            meta["key"],
            {
                k: v
                for k, v in meta["files"].items()
                if not k.endswith(
                    (".log", "Log.out", "Log.progress.out", "Log.final.out")
                )
            },
        ]
    )


def check_chain(p, meta, check):
    expected = {sp: check["fragments"][sp] > 0 for sp in SPECIES}
    require(
        check.get("usable") == expected
        and all(type(v) is bool for v in check["usable"].values()),
        "usable flag mismatch",
    )
    prev = None
    prior = None
    for step in ("clean", "align", "counts", "tpm"):
        unit = readjson(p / (step + ".manifest.json"))
        inputs = unit["inputs"]
        require(
            all(inputs[k] == meta[k] for k in ("sample", "shared", "tools")),
            "pack identity mismatch",
        )
        if prev:
            require(inputs[prev] == prior, "broken stage dependency: " + step)
        else:
            require(
                inputs["raw"] == check["raw"] and inputs["decoded"] == check["decoded"],
                "raw mismatch",
            )
        prior = manifest_id(unit)
        prev = step
        names = {
            "clean": ["qc.json"],
            "align": ["mapping.json", "star.json", "splice.json", "Log.final.out"],
            "counts": ["strand.json"],
            "tpm": ["expression.txt"],
        }[step]
        for name in names:
            require(
                unit["files"][name] == sha(p / name),
                "pack/source checksum mismatch: " + name,
            )
        if step == "counts":
            strand = readjson(p / "strand.json")
            require(
                strand["selected"] == check["strand"]
                and strand["tested"][str(check["strand"])] == check["fragments"],
                "strand mismatch",
            )
            require(
                unit["files"][f"fc{check['strand']}.txt.summary"]
                == sha(p / "fc_summary.txt"),
                "count summary mismatch",
            )
    require(prior == meta["tpm"], "invalid TPM provenance")


def decoded_hash(path):
    h = hashlib.sha256()
    with gzip.open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def process(root, cfg, ref, sid, pair, tools):
    dest = root / "samples" / sid
    raw = [sha(pair[i]) for i in (1, 2)]
    require(raw[0] != raw[1], "identical mate files")
    common = {"sample": sid, "shared": shared(ref, cfg), "tools": tools}

    packed = root / "packs" / sid
    if packed.exists():
        stored = readjson(packed / "check.json")
        require(stored["raw"] == raw, "changed raw input")
        require(
            len(stored.get("decoded", [])) == 2,
            "legacy pack without decoded fingerprints",
        )
        require(
            readjson(packed / "OK.json")["inputs"]["tools"] == tools,
            "tool version changed",
        )
        checkpacks(root, ref, cfg, [sid])
        check_duplicates(root, sid, raw + stored["decoded"])
        print("VERIFIED archived pack", sid)
        return

    decoded = [decoded_hash(pair[i]) for i in (1, 2)]
    require(decoded[0] != decoded[1], "identical decompressed mates")
    check_duplicates(root, sid, raw + decoded)

    def checked_clean(tmp):
        mapping.clean(pair, tmp, cfg)
        require([sha(pair[i]) for i in (1, 2)] == raw, "input changed during read")

    budget(root, cfg, extra_disk=sum(p.stat().st_size for p in pair.values()))
    pre = stage(dest / "clean", dict(**common, raw=raw, decoded=decoded), checked_clean)
    bam = stage(
        dest / "align",
        dict(**common, clean=dependency(pre)),
        lambda p: mapping.align(pre, ref, p, cfg),
    )
    budget(root, cfg)
    fc = stage(
        dest / "counts",
        dict(
            **common,
            align=dependency(bam),
            strand=cfg["strand"],
            minimum=cfg["min_strand_fragments"],
        ),
        lambda p: mapping.count_bam(bam, ref, p, cfg),
    )
    data = stage(
        dest / "tpm",
        dict(**common, counts=dependency(fc)),
        lambda p: mapping.tpm(fc, p, cfg),
    )
    stage(
        root / "packs" / sid,
        dict(**common, tpm=dependency(data)),
        lambda p: small_pack(p, sid, data, fc, bam, pre, ref),
    )


def shared(ref, cfg):
    return fingerprint(
        [
            dependency(ref),
            [sha(HERE / x) for x in ("mapping.py", "tpm.R", "core.py")],
            [
                inspect.getsource(fn)
                for fn in (
                    process,
                    small_pack,
                    dependency,
                    manifest_id,
                    decoded_hash,
                    shared,
                )
            ],
            {
                k: cfg[k]
                for k in (
                    "read_length",
                    "min_length",
                    "adapter_r1",
                    "adapter_r2",
                    "sa_sparse",
                )
            },
        ]
    )


def checkpacks(root, ref, cfg, names):
    require(names and len(set(names)) == len(names), "empty/duplicate selection")
    packs = {}
    seen = set()
    policy = set()
    expected = shared(ref, cfg)
    gene_map = mapping.genes(ref)
    for s in names:
        p = root / "packs" / token(s)
        meta = verify(p)["inputs"]
        check = readjson(p / "check.json")
        check_chain(p, meta, check)
        require(
            meta["shared"] == expected and meta["sample"] == check["sample_id"] == s,
            "pack mismatch",
        )
        require(not set(check["raw"]) & seen, "duplicate FASTQ under different IDs")
        seen.update(check["raw"])
        require(cfg["strand"] in ("auto", check["strand"]), "strand mismatch")
        policy.add((check["strand"], fingerprint(meta["tools"])))
        observed = {}
        for g, sp, n, c, x in records(
            p / "expression.txt", "gene_id species length count TPM"
        ):
            require(
                g not in observed and gene_map.get(g) == (sp, int(n)) and c.isdigit(),
                "pack gene mismatch",
            )
            observed[g] = int(c)
        require(observed.keys() == gene_map.keys(), "incomplete pack")
        for sp in SPECIES:
            require(
                sum(v for g, v in observed.items() if gene_map[g][0] == sp)
                == check["fragments"][sp],
                "counts split mismatch",
            )
        packs[s] = p
    require(len(policy) == 1, "inconsistent strand or tool versions across batches")
    return packs


def export(tmp, packs, ref, cfg, ann, contrast, plan, inputs, species):
    output = tmp / "tables"
    info = output / "00.Project_Info"
    write(
        info / "samples.txt",
        "sample_id group colony batch",
        ([s, *(plan[0][s] if plan else ("", "", ""))] for s in packs),
    )
    write(
        info / "parameters.txt",
        "item value",
        ([k, json.dumps(v, ensure_ascii=False)] for k, v in inputs.items()),
    )
    for name in (
        "genes.txt",
        "transcripts.txt",
        "contigs.txt",
        "HOST_no_exon.txt",
        "SYMB_no_exon.txt",
    ):
        shutil.copyfile(ref / name, info / name)
    write(
        info / "reference.txt",
        "item value",
        ([k, json.dumps(v)] for k, v in readjson(ref / "OK.json")["inputs"].items()),
    )
    first = next(iter(packs.values()))
    write(
        info / "tools.txt",
        "program version",
        readjson(first / "OK.json")["inputs"]["tools"].items(),
    )
    for file, folder in [
        ("qc", "01.Data_QC"),
        ("mapping", "02.Joint_Mapping"),
        ("star", "02.Joint_Mapping"),
        ("splice", "02.Joint_Mapping"),
        ("check", "05.Quality_Check"),
        ("strand", "05.Quality_Check"),
    ]:
        ds = {s: readjson(p / (file + ".json")) for s, p in packs.items()}
        keys = sorted(set().union(*(d.keys() for d in ds.values())) - {"sample_id"})
        write(
            output / folder / (file + ".txt"),
            ["sample_id", *keys],
            (
                [s]
                + [
                    "NA"
                    if k not in d
                    else json.dumps(d[k])
                    if not isinstance(d.get(k), str)
                    else d[k]
                    for k in keys
                ]
                for s, d in ds.items()
            ),
        )
    write(
        output / "02.Joint_Mapping" / "featureCounts.txt",
        "sample_id category fragments",
        (
            [s, *r]
            for s, p in packs.items()
            for r in list(rows(p / "fc_summary.txt"))[1:]
        ),
    )
    write(
        output / "02.Joint_Mapping" / "species_assignment.txt",
        "sample_id clean HOST_unique SYMB_unique HOST_fraction SYMB_fraction HOST_assigned SYMB_assigned",
        (assignment(s, p) for s, p in packs.items()),
    )
    gm = mapping.genes(ref)
    for sp, sub in zip(SPECIES, ["03.Host", "04.Symb_C15"]):
        if sp in species:
            budget(tmp, cfg)
            report.matrices(sp, output / sub, packs, gm, ann, contrast, plan, cfg)
            audit = output / "05.Quality_Check" / (sp + "_independent.txt")
            run(
                tmp / "verification.log",
                [
                    "Rscript",
                    "--vanilla",
                    HERE / "verify.R",
                    output / sub,
                    contrast or "",
                    cfg["min_count"],
                    cfg["fdr"],
                    audit,
                    cfg["min_set"],
                    cfg["max_set"],
                    cfg["abs_log2fc"],
                ],
            )
            checks = list(records(audit, "metric value result"))
            require(
                checks and all(r[-1] == "PASS" for r in checks),
                "verification result missing",
            )
    if (output / "analysis.log").exists():
        (output / "analysis.log").rename(tmp / "analysis.log")
    require(
        all(p.suffix in (".txt", ".xlsx") for p in output.rglob("*") if p.is_file()),
        "unexpected artifact",
    )
    write(info / "scope.txt", "scope samples", [[inputs["scope"], len(packs)]])
    write(info / "inventory.txt", "filename SHA256", hashes(output).items())


def assignment(s, p):
    n = readjson(p / "qc.json")["clean_pairs"]
    a = readjson(p / "mapping.json")
    b = readjson(p / "check.json")["fragments"]
    require(
        sum(a.values()) == n and all(b[k] <= a[k] for k in SPECIES), "pack accounting"
    )
    return [
        s,
        n,
        a["HOST"],
        a["SYMB"],
        a["HOST"] / n,
        a["SYMB"] / n,
        b["HOST"],
        b["SYMB"],
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=HERE / "config/settings.json")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("reference").add_argument("--source", type=Path, required=True)
    batch = sub.add_parser("batch")
    batch.add_argument("--raw", type=Path, required=True)
    batch.add_argument("--ids", nargs="+")
    audit = sub.add_parser("verify")
    audit.add_argument("--delivery")
    audit.add_argument("--ids", nargs="+")
    for mode in ("merge", "compare"):
        cmd = sub.add_parser(mode)
        cmd.add_argument("--name", required=True)
        cmd.add_argument("--annotation", type=Path, required=mode == "compare")
        cmd.add_argument("--species", choices=SPECIES + ("both",), default="both")
        if mode == "merge":
            cmd.add_argument("--ids", nargs="+")
            cmd.add_argument("--plan", type=Path)
        else:
            cmd.add_argument("--contrast", required=True)
            cmd.add_argument(
                "--samples", type=Path, default=HERE / "config/samples.tsv"
            )
            cmd.add_argument(
                "--comparisons", type=Path, default=HERE / "config/contrasts.tsv"
            )
    args = parser.parse_args()
    root = args.work.resolve()
    cfg = settings(args.config)
    ref = root / "reference"
    require(
        not any(ch.isspace() for ch in str(root)) or os.name == "nt",
        "use a work path without whitespace",
    )
    with lock(root):
        for p in root.rglob("*.partial-*"):
            if p.is_dir() and p.name.startswith("."):
                size = sum(q.stat().st_size for q in p.rglob("*") if q.is_file())
                print("check incomplete work", p, size, "bytes", file=sys.stderr)
        if args.cmd == "verify" and args.delivery:
            verify(root / "deliveries" / token(args.delivery))
            print("VERIFIED delivery", args.delivery)
            return
        index_policy = {
            "code": sha(HERE / "reference.py"),
            "nbases": cfg["sa_index_nbases"],
            "core": sha(HERE / "core.py"),
            "exclude_span_only": cfg["exclude_span_only"],
            "read_length": cfg["read_length"],
            "sa_sparse": cfg["sa_sparse"],
        }
        if args.cmd == "reference":
            files = reference.source_files(args.source.resolve())
            inputs = {k: sha(p) for k, p in files.items()}

            def make(out):
                reference.index(files, out, cfg)
                require(
                    inputs == {k: sha(p) for k, p in files.items()},
                    "reference changed during build",
                )

            stage(
                ref,
                {"policy": index_policy, "tools": versions(["STAR"]), "source": inputs},
                make,
            )
            return
        rmeta = verify(ref)["inputs"]
        require(
            rmeta["policy"] == index_policy,
            "reference policy/code changed; use new work root",
        )
        if args.cmd == "batch":
            pairs = mapping.discover(args.raw.resolve(), args.ids)
            ids = args.ids or sorted(pairs)
            require(
                ids and len(ids) == len(set(ids)), "no samples or duplicate selection"
            )
            tools = versions(["STAR", "samtools", "fastp", "featureCounts", "Rscript"])
            require(tools["STAR"] == rmeta["tools"]["STAR"], "STAR version mismatch")
            failed = []
            for sid in ids:
                token(sid)
                if sid not in pairs or len(pairs[sid]) != 2:
                    print("SKIP incomplete", sid, file=sys.stderr)
                    failed.append(sid)
                    continue
                try:
                    process(root, cfg, ref, sid, pairs[sid], tools)
                except (
                    ValueError,
                    RuntimeError,
                    OSError,
                    subprocess.SubprocessError,
                    EOFError,
                ) as e:
                    print("FAILED", sid, e, file=sys.stderr)
                    failed.append(sid)
            require(not failed, "review samples: " + ",".join(failed))
            return
        plan = None
        if args.cmd == "compare":
            plan = report.design(args.samples, args.comparisons, args.contrast, cfg)
            names = list(plan[0])
        else:
            names = args.ids or [p.name for p in completed(root)]
            if getattr(args, "plan", None):
                planned = [
                    r[0] for r in records(args.plan, "sample_id group colony batch")
                ]
                require(
                    len(set(planned)) == len(planned) and set(planned) == set(names),
                    "planned sample mismatch",
                )
                names = planned
        check_duplicates(root)
        packs = checkpacks(root, ref, cfg, names)
        if args.cmd == "verify":
            print("VERIFIED reference and packs:", *names)
            return
        species = SPECIES if args.species == "both" else [args.species]
        ann = args.annotation.resolve() if args.annotation else None
        contrast = getattr(args, "contrast", None)

        def sources():
            return {
                "annotation": {
                    f: sha(ann / f)
                    for f in [
                        "go-basic.obo",
                        "pathways.txt",
                        *(s + ".txt" for s in species),
                    ]
                }
                if ann
                else {},
                "packs": {s: sha(p / "OK.json") for s, p in packs.items()},
            }

        import openpyxl
        import scipy

        deps = {"openpyxl": openpyxl.__version__, "scipy": scipy.__version__}
        deps.update(versions(["Rscript"]))
        if plan:
            deps["DESeq2"] = subprocess.check_output(
                [
                    "Rscript",
                    "--vanilla",
                    "-e",
                    'cat(as.character(packageVersion("DESeq2")))',
                ],
                text=True,
            ).strip()
        initial = sources()
        inputs = dict(
            scope="comparison"
            if plan
            else ("planned" if args.plan else "partial_snapshot"),
            config=cfg,
            species=species,
            contrast=contrast,
            design=plan,
            order=names,
            software=deps,
            code=code_id(),
            **initial,
        )

        def build(tmp):
            export(tmp, packs, ref, cfg, ann, contrast, plan, inputs, species)
            require(initial == sources(), "input changed during export")
            for p in packs.values():
                verify(p)

        stage(root / "deliveries" / token(args.name), inputs, build)


if __name__ == "__main__":
    main()
