"""Offline functional joins, GO propagation and exact enrichment on unique genes."""

import re
from collections import defaultdict
from functools import lru_cache

from core import records, require, write


def read_go(p):
    terms, aliases = {}, {}
    block = None

    def finish(b):
        if not b or b.get("is_obsolete") == "true":
            return
        ns = {
            "biological_process": "BP",
            "molecular_function": "MF",
            "cellular_component": "CC",
        }
        tid = b["id"]
        terms[tid] = (ns[b["namespace"]], b["name"], b["parents"], b["is_a"])
        for alt in b["aliases"]:
            aliases[alt] = tid

    with p.open(encoding="utf8") as f:
        for line in f:
            line = line.strip()
            if line.startswith("["):
                finish(block)
                block = (
                    {"parents": set(), "aliases": set(), "is_a": set()}
                    if line == "[Term]"
                    else None
                )
            elif block is not None and ": " in line:
                k, v = line.split(": ", 1)
                if k == "is_a":
                    block["parents"].add(v.split()[0])
                    block["is_a"].add(v.split()[0])
                elif k == "relationship" and v.startswith("part_of "):
                    block["parents"].add(v.split()[1])
                elif k == "alt_id":
                    block["aliases"].add(v)
                else:
                    block[k] = v
        finish(block)
    return terms, aliases


def annotate(root, sp, ids, out):
    # Per-species original gene IDs. Function tables are never merged into the count key.
    genes = set(ids)
    desc = {}
    raw_go, ko = defaultdict(set), defaultdict(set)
    sources = defaultdict(set)
    for raw, name, note, gos, kos, source in records(
        root / (sp + ".txt"), "original_id name description GO KO source"
    ):
        g = sp + "_" + raw
        require(g in genes and source, "unrecognized annotation or missing source " + g)
        require(g not in desc, "duplicate gene in annotation: " + g)
        desc[g] = (name, note)
        sources[g].add(source)
        for val, target in ((gos, raw_go), (kos, ko)):
            if val not in ("", "-", ".", "NA"):
                target[g].update(
                    t.strip()
                    for t in re.split("[;,]", val)
                    if t.strip() not in ("", "-", ".", "NA")
                )
    terms, aliases = read_go(root / "go-basic.obo")
    roots = {"GO:0008150", "GO:0003674", "GO:0005575"}

    @lru_cache(None)
    def ancestors(t):
        require(t in terms, "unknown or obsolete GO term: " + t)
        a = {t}
        for parent in terms[t][2]:
            require(parent in terms, "GO missing parent " + parent)
            if terms[parent][0] == terms[t][0]:
                a.update(ancestors(parent))
        return a

    paths, maps = {}, defaultdict(set)
    for k, p, name, l1, l2 in records(
        root / "pathways.txt", "KO pathway name level1 level2"
    ):
        require(
            re.fullmatch("K[0-9]{5}", k) and re.fullmatch(r"(ko|map)\d{5}", p),
            "bad KO or pathway",
        )
        p = "ko" + p[-5:]
        require(
            paths.setdefault(p, (name, l1, l2)) == (name, l1, l2),
            "inconsistent pathway metadata",
        )
        maps[k].add(p)
    go2, path2, level = defaultdict(set), defaultdict(set), defaultdict(set)
    table, links, direct = {}, set(), set()
    for g in sorted(genes):
        gos, ps = set(), set()
        raw_go[g] = {aliases.get(t, t) for t in raw_go[g]}
        for t in raw_go[g]:
            t = aliases.get(t, t)
            direct.add((g, t))
            gos.update(ancestors(t) - roots)
        for t in gos:
            go2[t].add(g)
            if any(terms[r][0] == terms[t][0] for r in terms[t][3] & roots):
                level[t].add(g)
        for k in ko[g]:
            require(re.fullmatch("K[0-9]{5}", k), "bad KO " + k)
            for p in maps[k]:
                links.add((g, k, p, *paths[p]))
                path2[p].add(g)
                ps.add(p)
        table[g] = (
            *desc.get(g, ("", "")),
            ";".join(sorted(raw_go[g])),
            ";".join(sorted(ko[g])),
            ";".join(sorted(ps)),
            ";".join(sorted(sources[g])),
        )
    ann = out / "02.Annotation"
    write(
        ann / "KEGG_review.txt",
        "pathway name category",
        (
            (k, paths[k][0], "ko05" if k.startswith("ko05") else "overview")
            for k in sorted(paths)
            if k.startswith(("ko05", "ko011", "ko012"))
        ),
    )
    write(ann / "Gene2GO.direct.txt", "gene_id GO", sorted(direct))
    write(
        ann / "Gene2GO.txt",
        "gene_id GO domain term",
        ((g, t, *terms[t][:2]) for t in sorted(go2) for g in sorted(go2[t])),
    )
    write(
        ann / "Gene2KO.txt",
        "gene_id KO",
        ((g, k) for g in sorted(genes) for k in sorted(ko[g])),
    )
    write(
        ann / "Gene2Pathway.txt",
        "gene_id pathway",
        ((g, t) for t in sorted(path2) for g in sorted(path2[t])),
    )
    write(
        ann / "KOanno.pathway.txt",
        "gene_id KO pathway name level1 level2",
        sorted(links),
    )
    write(
        ann / "Gene.annotation.txt",
        "gene_id name description GO KO pathway source",
        ((g, *table[g]) for g in sorted(table)),
    )
    write(
        ann / "coverage.txt",
        "genes with_annotation with_GO with_KO with_pathway",
        [
            [
                len(ids),
                sum(
                    any(v.strip() not in ("", "-", ".", "NA") for v in desc.get(g, ()))
                    or bool(raw_go[g] or ko[g])
                    for g in genes
                ),
                sum(bool(raw_go[g]) for g in ids),
                sum(bool(ko[g]) for g in ids),
                sum(bool(table[g][4]) for g in ids),
            ]
        ],
    )
    return table, (go2, terms, level, path2, paths)


def bh(values):
    result = [1.0] * len(values)
    bound = 1.0
    for rank, i in reversed(
        list(enumerate(sorted(range(len(values)), key=values.__getitem__), 1))
    ):
        require(0 <= values[i] <= 1, "invalid P")
        bound = min(bound, values[i] * len(values) / rank)
        result[i] = bound
    return result


def ora(groups, background, chosen, cfg):
    from scipy.stats import hypergeom

    require(chosen <= background, "outside background")
    M, n = len(background), len(chosen)
    if not n:
        return []
    result = []
    for t in sorted(groups):
        members = groups[t] & background
        k = len(members)
        if cfg["min_set"] <= k <= cfg["max_set"]:
            hits = members & chosen
            p = float(hypergeom.sf(len(hits) - 1, M, k, n))
            result.append((t, len(hits), n, k, M, p, hits))
    adjusted = bh([x[5] for x in result])
    return sorted(
        [(*r, q) for r, q in zip(result, adjusted)], key=lambda a: (a[-1], a[5], a[0])
    )


def enrich(out, contrast, status, db, cfg):
    go, terms, level, path, paths = db
    eligible = {g for g, x in status.items() if x in ("Up", "Down", "NS")}
    pools = [
        ("GO", ns, {k: v for k, v in go.items() if terms[k][0] == ns})
        for ns in ("BP", "MF", "CC")
    ]
    pools.append(("KEGG", "", path))
    for kind, ns, groups in pools:
        dest = out / ("04.GO" if kind == "GO" else "05.KEGG") / contrast / ns
        bg = eligible & set().union(*groups.values())
        write(dest / "Background.txt", "gene_id", ([x] for x in sorted(bg)))
        audit = []
        for label in ("All", "Up", "Down"):
            target = {
                g
                for g in eligible
                if status[g] in (("Up", "Down") if label == "All" else [label])
            }
            chosen = target & bg
            results = ora(groups, bg, chosen, cfg)
            audit.append(
                [
                    label,
                    len(eligible),
                    len(bg),
                    len(target),
                    len(chosen),
                    len(results),
                    sum(r[-1] < cfg["fdr"] for r in results),
                ]
            )
            full = []
            links = []
            for t, x, n, k, M, p, hits, q in results:
                domain, name = terms[t][:2] if kind == "GO" else ("KEGG", paths[t][0])
                full.append(
                    [
                        t,
                        domain,
                        name,
                        x,
                        n,
                        k,
                        M,
                        x / n,
                        k / M,
                        x / k,
                        (x / n) / (k / M),
                        p,
                        q,
                        ";".join(sorted(hits)),
                    ]
                )
                links.extend((t, g, status[g]) for g in sorted(hits))
            header = "term_id domain description hits selected term_background background GeneRatio BgRatio RichFactor FoldEnrichment P FDR gene_ids"
            stem = kind + ".enrich." + label
            write(dest / (stem + ".txt"), header, full)
            write(
                dest / (stem + ".significant.txt"),
                header,
                (r for r in full if r[-2] < cfg["fdr"]),
            )
            write(dest / (stem + ".genes.txt"), "term_id gene_id direction", links)
            if kind == "GO" and label != "All":
                write(
                    dest / ("GO." + label + ".level2.txt"),
                    "GO domain description count gene_ids",
                    (
                        (
                            t,
                            *terms[t][:2],
                            len(level[t] & chosen),
                            ";".join(sorted(level[t] & chosen)),
                        )
                        for t in sorted(level)
                        if t in groups
                        if level[t] & chosen
                    ),
                )
            if kind == "KEGG":
                write(
                    dest / ("KOanno.pathway." + label + ".txt"),
                    "gene_id KO pathway name level1 level2",
                    (
                        r
                        for r in records(
                            out / "02.Annotation" / "KOanno.pathway.txt",
                            "gene_id KO pathway name level1 level2",
                        )
                        if r[0] in chosen
                    ),
                )
        write(
            dest / "audit.txt",
            "set eligible mapped_background DEG mapped_DEG terms_tested significant",
            audit,
        )
