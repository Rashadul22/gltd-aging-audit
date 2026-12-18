"""Phase 3 step 12: gene features (protocol_v1 sections 2.9, 6) from GENCODE v44 basic GTF + GRCh38 FASTA.
Annotation only; no expression. Output data/derived/gene_features.parquet (one row per stripped Ensembl gene id).
"""
import gzip, re, time
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
GTF = ROOT / "data/raw/annotation/gencode.v44.basic.annotation.gtf.gz"
# Ensembl 110 GRCh38 primary assembly (same assembly as GENCODE 44; faster server). Names 1..22,X,Y,MT -> chr*
FA = ROOT / "data/raw/genome/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
OUT = ROOT / "data/derived/gene_features.parquet"


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def union_len(starts, ends):
    o = np.argsort(starts); s, e = np.asarray(starts)[o], np.asarray(ends)[o]
    tot, cs, ce = 0, s[0], e[0]
    for a, b in zip(s[1:], e[1:]):
        if a > ce + 1:
            tot += ce - cs + 1; cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + ce - cs + 1


def main():
    rec = []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("gene", "transcript", "exon", "UTR", "CDS"):
                continue
            at = f[8]
            g = re.search(r'gene_id "([^".]+)', at).group(1)
            t = re.search(r'transcript_id "([^"]+)"', at)
            rec.append((f[2], g, t.group(1) if t else None, f[0], int(f[3]), int(f[4]), f[6],
                        'tag "Ensembl_canonical"' in at, re.search(r'gene_type "([^"]+)"', at).group(1),
                        re.search(r'gene_name "([^"]+)"', at).group(1)))
    df = pd.DataFrame(rec, columns=["feat", "gene", "tx", "chr", "start", "end", "strand", "canon", "gtype", "symbol"])
    G = df[df.feat == "gene"].drop_duplicates("gene").set_index("gene")[["chr", "start", "end", "strand", "gtype", "symbol"]]
    G["span"] = G["end"] - G["start"] + 1
    ex = df[df.feat == "exon"]
    G["exon_union"] = ex.groupby("gene").apply(lambda d: union_len(d.start.values, d.end.values))
    G["intron_union"] = G["span"] - G["exon_union"]
    G["n_tx"] = df[df.feat == "transcript"].groupby("gene")["tx"].nunique()
    c = df[df.canon]
    cex = c[c.feat == "exon"].copy(); cex["L"] = cex.end - cex.start + 1
    G["canon_mature"] = cex.groupby("gene")["L"].sum()
    G["canon_n_exons"] = cex.groupby("gene").size()
    cds = c[c.feat == "CDS"].groupby("tx").agg(cs=("start", "min"), ce=("end", "max"))
    utr = c[c.feat == "UTR"].merge(cds, left_on="tx", right_index=True)
    three = utr[((utr.strand == "+") & (utr.start > utr.ce)) | ((utr.strand == "-") & (utr.end < utr.cs))]
    G["canon_3utr"] = three.assign(L=three.end - three.start + 1).groupby("gene")["L"].sum()
    log(f"genes {len(G)}; canonical exons {len(cex)}")

    # GC% of canonical exons, streaming the FASTA one chromosome at a time
    gc = {}
    by_chr = {k: d for k, d in cex.groupby("chr")}
    name, buf = None, []

    def flush():
        if name in by_chr:
            seq = "".join(buf).upper()
            d = by_chr[name]
            for gene, dd in d.groupby("gene"):
                n_gc = n_all = 0
                for s, e in zip(dd.start.values, dd.end.values):
                    sub = seq[s - 1:e]
                    n_gc += sub.count("G") + sub.count("C"); n_all += len(sub) - sub.count("N")
                gc[gene] = n_gc / n_all if n_all else np.nan
            log(f"  GC {name}: {d.gene.nunique()} genes")

    with gzip.open(FA, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    flush()
                raw = line[1:].split()[0]
                name, buf = ("chrM" if raw == "MT" else "chr" + raw if (raw.isdigit() or raw in ("X", "Y")) else raw), []
            else:
                buf.append(line.rstrip())
        flush()
    G["canon_gc"] = pd.Series(gc)
    G.index.name = "gene_id"
    G.drop(columns=["start", "end"]).to_parquet(OUT)
    log(f"DONE {OUT.name}: {len(G)} genes, GC for {G.canon_gc.notna().sum()}")


if __name__ == "__main__":
    main()
