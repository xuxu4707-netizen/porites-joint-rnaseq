"""Build a single fixed reference. Input is FASTA plus true exon GTF per species."""

import gzip
import math
import re
from collections import defaultdict

from core import SPECIES, budget, require, run, write


def opened(p):
    return (
        gzip.open(p, "rt", encoding="utf-8-sig")
        if p.suffix == ".gz"
        else p.open(encoding="utf-8-sig")
    )


def union(intervals):
    total = end = 0
    for left, right in sorted(intervals):
        total += max(0, right - max(left - 1, end))
        end = max(end, right)
    return total


def source_files(root):
    files = {}
    for sp in SPECIES:
        for ext in ("fa", "gtf"):
            name = sp + "." + ext
            opts = [
                root / (name + x) for x in ("", ".gz") if (root / (name + x)).is_file()
            ]
            require(
                len(opts) == 1, "supply exactly one " + name + " or " + name + ".gz"
            )
            files[name] = opts[0]
    return files


def clean_id(x):
    require(re.fullmatch(r'[^\s";,\\]+', x) and x not in (".", "NA"), "bad ID " + x)
    return x


def combine(files, out, exclude_span_only=False):
    lengths, genes, trans = {}, {}, {}
    exons = defaultdict(list)
    with (
        (out / "joint.fa").open("w", encoding="utf8") as fa,
        (out / "joint.gtf").open("w", encoding="utf8") as gtf,
    ):
        for sp in SPECIES:
            prefix = sp + "_"
            seq = None
            with opened(files[sp + ".fa"]) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        require(line[1:].strip(), "empty FASTA header")
                        seq = prefix + clean_id(line[1:].split()[0])
                        require(seq not in lengths, "duplicate FASTA " + seq)
                        lengths[seq] = 0
                        print(">" + seq, file=fa)
                    else:
                        require(
                            seq
                            and re.fullmatch("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+", line),
                            "bad FASTA",
                        )
                        lengths[seq] += len(line)
                        print(line.upper(), file=fa)
            require(seq and min(lengths.values()) > 0, "missing/empty sequence")
            before = len(genes)
            declared = set()
            models = set()
            fallback = []
            with opened(files[sp + ".gtf"]) as f:
                for i, line in enumerate(f, 1):
                    if line.startswith("#") or not line.strip():
                        continue
                    a = line.rstrip("\r\n").split("\t")
                    err = f"{sp}.gtf:{i}"
                    require(len(a) == 9, err)
                    a[0] = prefix + a[0]
                    start, end = map(int, a[3:5])
                    require(
                        a[0] in lengths and 0 < start <= end <= lengths[a[0]],
                        err + " coordinate",
                    )
                    if a[2] in ("gene", "pseudogene", "CDS", "transcript"):
                        declared_ids = re.findall(
                            r'(?:^|;)\s*gene_id\s+"([^"]+)"', a[8]
                        )
                        require(
                            len(declared_ids) == 1,
                            err + " missing or duplicate gene_id",
                        )
                        declared.add(prefix + clean_id(declared_ids[0]))
                        if a[2] in ("CDS", "transcript"):
                            models.add(prefix + declared_ids[0])
                    if a[2] != "exon":
                        continue
                    require(a[6] in ("+", "-"), err + " exon strand")

                    def attr(k, a=a, err=err):
                        matches = re.findall(r"(?:^|;)\s*" + k + r'\s+"([^"]+)"', a[8])
                        require(len(matches) == 1, err + " missing/duplicate " + k)
                        return clean_id(matches[0])

                    raw = attr("gene_id")
                    if re.search(r'(?:^|;)\s*transcript_id\s+""', a[8]):
                        require(
                            len(re.findall(r"(?:^|;)\s*transcript_id\s+", a[8])) == 1,
                            err + " duplicate transcript",
                        )
                        # No inferred junctions between exons with ambiguous transcript identity.
                        original_tx = f"__unlinked_exon_{i}"
                        fallback.append((prefix + raw, prefix + original_tx, i))
                    else:
                        original_tx = attr("transcript_id")
                        require(
                            not original_tx.startswith("__unlinked_exon_"),
                            err + " reserved ID",
                        )
                    tx = prefix + original_tx
                    if original_tx.startswith("unknown_transcript_"):
                        tx = prefix + str(len(raw)) + "_" + raw + "_" + original_tx
                    gene = prefix + raw
                    identity = (sp, raw, a[0], a[6])
                    require(
                        genes.setdefault(gene, identity) == identity,
                        err + " conflicting gene",
                    )
                    require(
                        trans.setdefault(tx, gene) == gene,
                        err + " conflicting transcript",
                    )
                    exons[gene].append((start, end))
                    a[8] = f'gene_id "{gene}"; transcript_id "{tx}";'
                    print(*a, sep="\t", file=gtf)
            require(len(genes) > before, sp + " has no exons")
            missing = declared - genes.keys()
            write(
                out / (sp + "_no_exon.txt"),
                "gene_id reason",
                (
                    (g, "model_without_exon" if g in models else "span_only")
                    for g in sorted(missing)
                ),
            )
            require(
                not missing or (exclude_span_only and not missing & models),
                f"{sp} declared genes with no exons: {len(missing)} {sorted(missing)[:8]}",
            )
            write(out / (sp + "_unlinked.txt"), "gene_id transcript_id line", fallback)
    write(
        out / "genes.txt",
        "gene_id species original_id sequence strand length",
        ([g, *genes[g], union(exons[g])] for g in sorted(genes)),
    )
    write(out / "contigs.txt", "sequence length", sorted(lengths.items()))
    write(out / "transcripts.txt", "transcript_id gene_id", sorted(trans.items()))
    return sum(lengths.values()), len(lengths)


def index_budget(lengths, chrom, sa, sparse):
    block = 1 << chrom
    # Round each contig separately, including a guard bin at exact multiples.
    padded = sum((n // block + 1) * block for n in lengths)
    bits = max(32, (2 * padded).bit_length() + 1)
    suffix = (2 * padded * bits + 8 * sparse - 1) // (8 * sparse)
    index_bytes = padded + suffix + 8 * 4**sa
    return padded, index_bytes, index_bytes + 3 * 2**30


def index(files, out, cfg):
    total, nseq = combine(files, out, cfg["exclude_span_only"])
    idx = out / "index"
    idx.mkdir()
    sa = min(cfg["sa_index_nbases"], max(2, int(math.log2(total) / 2 - 1)))
    chrom = min(18, max(4, int(math.log2(max(total / nseq, cfg["read_length"])))))
    with (out / "contigs.txt").open(encoding="utf8") as fp:
        next(fp)
        padded, size, estimate = index_budget(
            [int(line.split()[-1]) for line in fp], chrom, sa, cfg["sa_sparse"]
        )
    write(
        out / "estimate.txt",
        "bases contigs padded_estimate sa_index_nbases index_estimate ram_estimate",
        [[total, nseq, padded, sa, size, int(estimate)]],
    )
    cap = budget(out, cfg, int(estimate), int(size * 1.5) + 2**30)
    run(
        out / "tools.log",
        [
            "STAR",
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            idx,
            "--runThreadN",
            cfg["threads"],
            "--genomeFastaFiles",
            out / "joint.fa",
            "--sjdbGTFfile",
            out / "joint.gtf",
            "--sjdbOverhang",
            cfg["read_length"] - 1,
            "--genomeSAindexNbases",
            sa,
            "--genomeChrBinNbits",
            chrom,
            "--genomeSAsparseD",
            cfg["sa_sparse"],
            "--limitGenomeGenerateRAM",
            cap,
            "--outFileNamePrefix",
            str(out) + "/",
        ],
    )
    for name in ("Genome", "SA", "SAindex", "genomeParameters.txt"):
        require((idx / name).stat().st_size > 0, "incomplete STAR index")
    require(
        len((idx / "chrName.txt").read_text().splitlines()) == nseq, "STAR contig loss"
    )
