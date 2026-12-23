"""Offline adapters. No network and no automatic gene guessing."""

import argparse
import uuid
from pathlib import Path
from urllib.parse import unquote

from core import records, require, write
from reference import clean_id, opened


def gff_to_gtf(src, dest):
    """Require explicit gene -> transcript -> exon relations, including multi-parent exons."""
    genes = set()
    transcripts = {}

    def entries():
        with opened(src) as f:
            for line in f:
                if line.startswith("##FASTA"):
                    break
                if not line.strip() or line.startswith("#"):
                    continue
                a = line.rstrip("\n\r").split("\t")
                require(len(a) == 9, "invalid GFF3 row")
                tags = dict(v.split("=", 1) for v in a[8].strip(";").split(";") if v)
                yield a, {k.strip(): v.strip() for k, v in tags.items()}

    for a, d in entries():
        if a[2] in ("gene", "pseudogene"):
            g = clean_id(unquote(d["ID"]))
            require(g not in genes, "duplicate gene " + g)
            genes.add(g)
    parents = {}
    coding = set()
    for a, d in entries():
        if a[2] == "CDS":
            require("Parent" in d, "CDS without parent")
            coding.update(unquote(v) for v in d["Parent"].split(","))
        if (
            a[2] in ("gene", "pseudogene", "CDS", "exon")
            or "ID" not in d
            or "Parent" not in d
        ):
            continue
        tid = clean_id(unquote(d["ID"]))
        ps = tuple(unquote(v) for v in d["Parent"].split(","))
        require(
            tid not in genes and parents.setdefault(tid, ps) == ps,
            "conflicting parent " + tid,
        )

    def resolve(t):
        trail = set()
        while t not in genes:
            require(
                t not in trail and len(parents.get(t, ())) == 1,
                "missing, cyclic or ambiguous parent " + t,
            )
            trail.add(t)
            t = parents[t][0]
        return t

    for t in coding:
        resolve(t)
    n = 0
    seen = set()
    used = set()
    tmp = dest.with_name(dest.name + ".partial-" + uuid.uuid4().hex)
    require(not dest.exists(), "refusing overwrite")
    with tmp.open("x", encoding="utf8") as f:
        for a, d in entries():
            if a[2] != "exon":
                continue
            for raw in d["Parent"].split(","):
                t = unquote(raw)
                if t in genes:
                    t2 = "direct_exon_" + str(n) + "_" + t
                    require(
                        t2 not in transcripts,
                        "direct parent collision",
                    )
                    transcripts[t2] = t
                    t = t2
                if t not in transcripts:
                    transcripts[t] = resolve(t)
                g = transcripts[t]
                seen.add(g)
                used.add(t)
                a[8] = f'gene_id "{g}"; transcript_id "{t}";'
                print(*a, sep="\t", file=f)
                n += 1
        require(n > 0, "no exons")
    missing = genes - seen
    unused = coding - genes - used
    require(
        not missing and not unused,
        f"unrepresented genes={len(missing)} {sorted(missing)[:8]}, transcripts={len(unused)} {sorted(unused)[:8]}; inspect {tmp}",
    )
    tmp.rename(dest)
    print("genes", len(genes), "transcripts", len(transcripts), "exon links", n)


def emapper(src, mapping, dest):
    ids = {}
    for protein, g in records(mapping, "query original_id"):
        require(protein not in ids, "duplicate query")
        ids[protein] = clean_id(g)
    require(
        len(ids) == len(set(ids.values())), "use one representative protein per gene"
    )
    hits = {}
    header = None
    with opened(src) as f:
        for line in f:
            if line.startswith("#query\t"):
                header = line[1:].strip().split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            values = line.rstrip("\r\n").split("\t")
            require(header and len(values) == len(header), "eggNOG header required")
            a = dict(zip(header, values))
            q = a["query"]
            require(q in ids and q not in hits, "unmapped or duplicate protein " + q)
            hits[q] = [
                ids[q],
                a["Preferred_name"],
                a["Description"],
                a["GOs"],
                a["KEGG_ko"].replace("ko:", ""),
                "eggNOG-mapper",
            ]
    require(hits and not dest.exists(), "no entries or output already exists")
    tmp = dest.with_name(dest.name + ".partial-" + uuid.uuid4().hex)
    write(
        tmp,
        "original_id name description GO KO source",
        (["" if v == "-" else v for v in row] for row in hits.values()),
    )
    tmp.rename(dest)
    print("annotated", len(hits), "unmatched representatives", len(ids) - len(hits))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["gff3", "emapper"])
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--mapping", type=Path)
    a = ap.parse_args()
    if a.mode == "gff3":
        gff_to_gtf(a.source, a.dest)
    else:
        require(a.mapping, "--mapping required")
        emapper(a.source, a.mapping, a.dest)
