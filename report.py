"""Merge by verified identifiers, never by row position."""

import math
import statistics
from collections import Counter

from annotation import annotate, enrich
from core import HERE, records, require, rows, run, token, write

MODELS = {
    "group": "group",
    "paired": "colony+group",
    "batch": "batch+group",
    "paired_batch": "batch+colony+group",
}
ANN = ["name", "description", "GO", "KO", "pathway", "source"]
DE = [
    "gene_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "status",
]


def design(meta, comparisons, name, cfg):
    selected = {}
    for s, grp, col, batch in records(meta, "sample_id group colony batch"):
        token(s)
        require(s not in selected and grp, "duplicate sample or missing group")
        if col:
            token(col)
        if batch:
            token(batch)
        selected[s] = (token(grp), col, batch)
    pairs = {}
    for cid, t, c, model in records(comparisons, "contrast treatment control design"):
        require(
            token(cid) not in pairs and t != c and model in MODELS, "invalid comparison"
        )
        pairs[cid] = (token(t), token(c), model)
    require(name in pairs, "comparison not specified")
    t, c, model = pairs[name]
    samples = {s: x for s, x in selected.items() if x[0] in (t, c)}
    for grp in (t, c):
        a = [x for x in samples.values() if x[0] == grp]
        require(
            len(a) >= cfg["min_replicates"], "insufficient biological replicates " + grp
        )
        ids = [x[1] for x in a if x[1]]
        require(len(ids) == len(set(ids)), "repeated biological unit within group")
    for k, field in [(1, "colony"), (2, "batch")]:
        require(
            len({bool(x[k]) for x in samples.values()}) == 1,
            "partially missing " + field,
        )
        if field in MODELS[model]:
            for x in samples.values():
                token(x[k])
            require(len({x[k] for x in samples.values()}) > 1, "only one " + field)
    units = [{x[1] for x in samples.values() if x[0] == grp and x[1]} for grp in (t, c)]
    require(
        units[0] == units[1] if "paired" in model else not units[0] & units[1],
        "inconsistent pairing",
    )
    batches = {x[2] for x in samples.values() if x[2]}
    if len(batches) > 1:
        require(
            "batch" in model
            or (
                "paired" in model
                and all(
                    len({x[2] for x in samples.values() if x[1] == u}) == 1
                    for u in units[0]
                )
            ),
            "multiple experimental batches: check blocking/confounding",
        )
    return samples, t, c, MODELS[model]


def validate_de(path, ids, cfg):
    stats = {}
    for r in records(path, " ".join(DE)):
        g = r[0]
        require(g not in stats and g in ids, "unexpected DEG gene")
        status = r[-1]
        require(
            status in ("LOW_COUNT", "NO_PVALUE", "NO_PADJ", "NS", "Up", "Down"),
            "invalid status",
        )
        if r[-2] == "NA":
            require(status not in ("NS", "Up", "Down"), "NA was called significant")
        else:
            q, lfc = float(r[-2]), float(r[2])
            require(
                math.isfinite(lfc) and 0 <= float(r[-3]) <= 1 and 0 <= q <= 1,
                "invalid statistics",
            )
            change = q < cfg["fdr"] and abs(lfc) >= cfg["abs_log2fc"]
            require(
                status == (("Up" if lfc > 0 else "Down") if change else "NS"),
                "DE classification",
            )
        stats[g] = r[1:]
    require(set(stats) == set(ids), "DE missing genes")
    return stats


def to_xlsx(p, numeric=()):
    from openpyxl import Workbook, load_workbook
    from openpyxl.cell import WriteOnlyCell

    wb = Workbook(write_only=True)
    ws = wb.create_sheet("Data")
    ws.freeze_panes = "B2"
    n = 0
    for i, r in enumerate(rows(p)):
        require(len(r) <= 16384 and i < 1048576, "Excel dimensions exceeded")
        cells = []
        for j, v in enumerate(r):
            if i and j in numeric and v not in ("NA", ""):
                cell = WriteOnlyCell(ws, value=float(v))
            else:
                require(len(v) <= 32767, "Excel text limit: " + str(p))
                cell = WriteOnlyCell(ws, value=v)
                cell.data_type = "s"
            cells.append(cell)
        ws.append(cells)
        n += 1
    x = p.with_suffix(".xlsx")
    wb.save(x)
    check = load_workbook(x, read_only=True)
    try:
        require(sum(1 for _ in check.active.values) == n, "Excel roundtrip")
    finally:
        check.close()


def matrices(sp, out, packs, refgenes, ann, contrast, plan, cfg):
    ids = [g for g, (s, _) in refgenes.items() if s == sp]
    samples = list(packs)
    counts, tpms = {}, {}
    for sid, p in packs.items():
        cc, tt = {}, {}
        for g, s, n, v, x in records(
            p / "expression.txt", "gene_id species length count TPM"
        ):
            if s != sp:
                continue
            require(
                g in refgenes
                and refgenes[g] == (s, int(n))
                and g not in cc
                and v.isdigit(),
                "invalid count matrix " + g,
            )
            cc[g], tt[g] = int(v), float(x) if x != "NA" else None
        require(set(cc) == set(ids), "missing genes; zero filling prohibited")
        total = math.fsum(cc[g] / refgenes[g][1] for g in ids)
        if total:
            require(
                all(
                    tt[g] is not None
                    and math.isclose(
                        tt[g],
                        cc[g] * 1e6 / refgenes[g][1] / total,
                        abs_tol=1e-8,
                        rel_tol=1e-8,
                    )
                    for g in ids
                ),
                "TPM recalculation failed",
            )
        else:
            require(not any(v is not None for v in tt.values()), "zero-depth TPM")
            require(not plan, "no usable " + sp + " counts in " + sid)
        counts[sid], tpms[sid] = cc, tt
    expr = out / "01.Expression"
    hdr = ["gene_id"] + samples

    def vals(g):
        return [tpms[s][g] if tpms[s][g] is not None else "NA" for s in samples]

    write(
        expr / "Gene.counts.txt",
        hdr,
        ([g] + [counts[s][g] for s in samples] for g in ids),
    )
    write(expr / "Gene.TPM.txt", hdr, ([g] + vals(g) for g in ids))
    to_xlsx(expr / "Gene.TPM.txt", range(1, len(hdr)))
    for name, d in [("counts", counts), ("TPM", tpms)]:
        rr = rows(expr / ("Gene." + name + ".txt"))
        require(next(rr) == hdr, "matrix header mismatch")
        nrow = 0
        for g, *xs in rr:
            require(
                len(xs) == len(samples)
                and all(
                    (None if v == "NA" else float(v)) == d[s][g]
                    for s, v in zip(samples, xs)
                ),
                "matrix changed",
            )
            nrow += 1
        require(nrow == len(ids), "matrix incomplete")
    write(
        expr / "statistics.txt",
        "sample_id assigned expressed TPM_ge1 TPM_ge10 TPM_sum",
        (
            [
                s,
                sum(counts[s].values()),
                sum(x > 0 for x in counts[s].values()),
                sum(x >= 1 for x in tpms[s].values())
                if sum(counts[s].values())
                else "NA",
                sum(x >= 10 for x in tpms[s].values())
                if sum(counts[s].values())
                else "NA",
                math.fsum(tpms[s].values()) if sum(counts[s].values()) else "NA",
            ]
            for s in samples
        ),
    )

    def corr():
        for i, s in enumerate(samples):
            for t in samples[i + 1 :]:
                r = "NA"
                if sum(counts[s].values()) and sum(counts[t].values()):
                    a, b = ([math.log2(1 + tpms[k][g]) for g in ids] for k in (s, t))
                    if len(set(a)) > 1 and len(set(b)) > 1:
                        r = statistics.correlation(a, b)
                yield s, t, r

    write(
        expr / "sample_correlation.txt",
        "sample1 sample2 pearson_log2_TPM_plus1",
        corr(),
    )
    if ann:
        table, db = annotate(ann, sp, ids, out)
        require(set(table) == set(ids), "annotation changed gene identities")
        write(
            expr / "TPM.annotation.txt",
            hdr + ANN,
            ([g] + vals(g) + list(table[g]) for g in ids),
        )
        to_xlsx(expr / "TPM.annotation.txt", range(1, len(hdr)))
    if not plan:
        return
    meta, t, c, formula = plan
    deg = out / "03.DEG" / contrast
    deg.mkdir(parents=True)
    allp = deg / "All_gene.DESeq2.txt"
    run(
        out.parent / "analysis.log",
        [
            "Rscript",
            "--vanilla",
            HERE / "de.R",
            expr / "Gene.counts.txt",
            out.parent / "00.Project_Info" / "samples.txt",
            t,
            c,
            formula,
            cfg["fdr"],
            cfg["abs_log2fc"],
            cfg["min_count"],
            allp,
            deg / "size_factors.txt",
        ],
    )
    stats = validate_de(allp, ids, cfg)
    status = {g: a[-1] for g, a in stats.items()}
    totals = Counter(status.values())
    chosen = [g for g in ids if status[g] in ("Up", "Down")]
    require(totals["Up"] + totals["Down"] == len(chosen), "DEG total")
    write(
        deg / "DEG.statistics.txt",
        "treatment control all_genes DEG Up Down NS low_count no_p no_padj",
        [
            [
                t,
                c,
                len(ids),
                len(chosen),
                *(
                    totals[x]
                    for x in ("Up", "Down", "NS", "LOW_COUNT", "NO_PVALUE", "NO_PADJ")
                ),
            ]
        ],
    )
    write(
        deg / "DEG.TPM.txt",
        hdr + ["direction"],
        ([g] + vals(g) + [status[g]] for g in chosen),
    )
    to_xlsx(deg / "DEG.TPM.txt", range(1, len(hdr)))

    def detail(g):
        means = [
            statistics.mean(tpms[s][g] for s in samples if meta[s][0] == grp)
            for grp in (t, c)
        ]
        return (
            [g]
            + stats[g]
            + means
            + [counts[s][g] for s in samples]
            + vals(g)
            + list(table[g])
        )

    header = (
        DE
        + ["mean_TPM_" + t, "mean_TPM_" + c]
        + [k + s for k in ("Count_", "TPM_") for s in samples]
        + ANN
    )
    for label in ("annotation", "Up", "Down"):
        p = deg / ("DEG." + label + ".txt")
        write(
            p,
            header,
            (detail(g) for g in chosen if label == "annotation" or status[g] == label),
        )
        to_xlsx(p, [*range(1, 7), *range(8, len(header) - len(ANN))])
    enrich(out, contrast, status, db, cfg)
