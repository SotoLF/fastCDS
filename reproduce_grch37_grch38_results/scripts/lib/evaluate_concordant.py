#!/usr/bin/env python3
"""Compare fastCDS coordinates with the independent ground truth (build_truth.py).

For each query three mappings are scored against expected_blocks:
  map        original_blocks  (GTF only, what fastCDS 2.3.0 and earlier report)
  <run>      corrected_blocks of each validate run (e.g. internal, bam)

Each comparison is one of
  exact           same genomic positions
  seq_equivalent  different positions, identical genomic sequence in transcript
                  orientation (e.g. another placement of an indel inside a repeat)
  alt_placement   different sequence, but the genome at the reported positions is
                  strictly closer to the mRNA bases of these residues than the genome
                  at NCBI's positions (edit distance) AND at least 90% identical to
                  them: typically another copy of a repeat unit
  wrong           anything else
  missing         query absent from the run (map refused it, e.g.
                  domain_beyond_protein_length)

Usage:
  evaluate.py --expected expected.tsv --genome genome.fna --out-dir DIR \
      --run internal=RUN_DIR --run bam=RUN_DIR [--run ...]
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_truth import Fai, revcomp, read_fasta   # noqa: E402  (no fastCDS code involved)

MAX_EDIT_NT = 3000
ALT_MAX_EDIT = 0.10      # alt_placement needs >= 90% identity with the mRNA window

CATS = ["concordant_whole", "clean", "substitution", "downstream_shift",
        "indel_simple", "indel_repeat", "complex", "unaligned_end"]


def parse_blocks(s):
    out = []
    for part in (s or "").replace(" ", "").split(","):
        if "-" in part:
            a, b = part.split("-")
            if a.isdigit() and b.isdigit():
                out.append((int(a), int(b)))
    return out


def positions(bl):
    return {g for a, b in bl for g in range(a, b + 1)}


def seq(genome, contig, strand, bl):
    s = "".join(genome.fetch(contig, a, b) for a, b in sorted(bl))
    return revcomp(s) if strand == "-" else s


def edit(a, b):
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y)))
        prev = cur
    return prev[-1]


def score(genome, e, got, mrna_window):
    if got is None:
        return "missing"
    exp = parse_blocks(e["expected_blocks"])
    obs = parse_blocks(got)
    if positions(exp) == positions(obs):
        return "exact"
    s_exp = seq(genome, e["contig"], e["strand"], exp)
    s_obs = seq(genome, e["contig"], e["strand"], obs)
    if s_exp == s_obs:
        return "seq_equivalent"
    if mrna_window and max(len(s_obs), len(s_exp), len(mrna_window)) <= MAX_EDIT_NT:
        d_obs = edit(s_obs, mrna_window)
        if d_obs < edit(s_exp, mrna_window) and d_obs <= ALT_MAX_EDIT * len(mrna_window):
            return "alt_placement"
    return "wrong"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("##")), delimiter="\t"))


# validate's tables: fastCDS 2.5.0 names first, then the historical ones
# (earlier runs), so old and new batches are read alike. `status` is the
# historical name of coordinate_status (domains) and genome_vs_mrna
# (transcripts).
VALIDATE_TABLES = {
    "domains": ("validation_summary.tsv", "adjusted_domains.tsv"),
    "domain_placements": ("validation_summary_placements.tsv", "adjusted_domains_copies.tsv"),
    "transcripts": ("validation_transcripts.tsv",),
}
STATUS_COLUMN = {"domains": "coordinate_status", "domain_placements": "coordinate_status",
                 "transcripts": "genome_vs_mrna"}


def validate_table(d, kind):
    """Rows of a validate table in run directory d, or None if absent."""
    for name in VALIDATE_TABLES[kind]:
        p = Path(d) / name
        if p.exists():
            rows = read_tsv(p)
            for r in rows:
                if "status" not in r and STATUS_COLUMN[kind] in r:
                    r["status"] = r[STATUS_COLUMN[kind]]
            return rows
    return None


def by_query(rows, label):
    """{input_id: row}; the benchmark's query ids are unique, which this checks
    (input_id is a label in fastCDS and may repeat in other inputs)."""
    out = {}
    for r in rows:
        if r["input_id"] in out:
            sys.exit(f"{label}: input_id {r['input_id']} repeats; the evaluation keys on it")
        out[r["input_id"]] = r
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--run", action="append", default=[], help="name=validate_out_dir")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--transcripts", required=True, help="truth transcripts.tsv (cds_offset)")
    ap.add_argument("--rna", required=True, help="mRNA FASTA used for the truth")
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    genome = Fai(a.genome)
    expected = read_tsv(a.expected)
    offset = {r["transcript_id"]: int(r["cds_offset"]) for r in read_tsv(a.transcripts)
              if r["cds_offset"]}
    rna = read_fasta(a.rna, {e["transcript_id"] for e in expected})

    def window(e):
        o, t = offset.get(e["transcript_id"]), rna.get(e["transcript_id"])
        if o is None or t is None:
            return ""
        return t[o + 3 * (int(e["aa_start"]) - 1): o + 3 * int(e["aa_end"])]

    runs = {}
    for spec in a.run:
        name, d = spec.split("=", 1)
        adj = {}
        for d_ in d.split(","):
            rows = validate_table(d_, "domains")
            if rows is None:
                sys.exit(f"{d_}: no validation_summary.tsv / adjusted_domains.tsv")
            for k, r in by_query(rows, d_).items():
                if k in adj:
                    sys.exit(f"{d_}: input_id {k} is in another directory too")
                adj[k] = r
        src = {}
        for d_ in d.split(","):
            for r in validate_table(d_, "transcripts") or []:
                src[r.get("transcript_id", "")] = r
        runs[name] = (adj, src)

    rows = []
    names = list(runs)
    for e in expected:
        out = dict(query_id=e["query_id"], transcript_id=e["transcript_id"], contig=e["contig"],
                   strand=e["strand"], aa_start=e["aa_start"], aa_end=e["aa_end"],
                   category=e["category"], expected_blocks=e["expected_blocks"])
        first = None
        win = None
        for n in names:
            adj, src = runs[n]
            r = adj.get(e["query_id"])
            if r is not None and first is None:
                first = r
            if r is not None and r.get("chrom") and r["chrom"] != e["contig"]:
                out[f"{n}_result"] = "wrong_contig"
            else:
                got = None if r is None else r.get("corrected_blocks")
                if got is not None and win is None:
                    win = window(e)
                out[f"{n}_result"] = score(genome, e, got, win)
            out[f"{n}_status"] = "-" if r is None else r.get("status", "")
            out[f"{n}_vs_protein"] = "-" if r is None else r.get("corrected_vs_protein", "")
            out[f"{n}_blocks"] = "-" if r is None else r.get("corrected_blocks", "")
            t = src.get(r["transcript_id"]) if r is not None else None
            out[f"{n}_alignment_source"] = (t or {}).get("alignment_source", "-")
            out[f"{n}_tx_ambiguous"] = (t or {}).get("cds_ambiguous_repeat", "-")
        out["map_blocks"] = "-" if first is None else first.get("original_blocks", "")
        got = None if first is None else first.get("original_blocks")
        if got is not None and win is None:
            win = window(e)
        out["map_result"] = score(genome, e, got, win)
        rows.append(out)

    cols = list(rows[0])
    with open(a.out_dir / "query_results.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # summary by category
    methods = ["map"] + names
    res = ["exact", "seq_equivalent", "alt_placement", "wrong", "missing", "wrong_contig"]
    by = defaultdict(Counter)
    for r in rows:
        for m in methods:
            by[(r["category"], m)][r[f"{m}_result"]] += 1
    with open(a.out_dir / "summary_by_category.tsv", "w") as fh:
        fh.write("category\tmethod\tn\t" + "\t".join(res) + "\n")
        for cat in CATS + sorted({r["category"] for r in rows} - set(CATS)):
            for m in methods:
                c = by[(cat, m)]
                n = sum(c.values())
                if n:
                    fh.write(f"{cat}\t{m}\t{n}\t" + "\t".join(str(c[x]) for x in res) + "\n")

    # transcript level: worst outcome over the transcript's queries
    rank = {"exact": 0, "seq_equivalent": 1, "alt_placement": 2, "missing": 3, "wrong_contig": 4,
            "wrong": 5}
    tx = defaultdict(dict)
    txcat = defaultdict(set)
    for r in rows:
        txcat[r["transcript_id"]].add(r["category"])
        for m in methods:
            v = r[f"{m}_result"]
            cur = tx[r["transcript_id"]].get(m)
            if cur is None or rank[v] > rank[cur]:
                tx[r["transcript_id"]][m] = v
    with open(a.out_dir / "transcript_results.tsv", "w") as fh:
        fh.write("transcript_id\tcategories\t" + "\t".join(f"{m}_worst" for m in methods) + "\n")
        for t in sorted(tx):
            fh.write(f"{t}\t{','.join(sorted(txcat[t]))}\t" + "\t".join(tx[t][m] for m in methods) + "\n")

    # console report
    print(f"{len(rows):,} queries, {len(tx):,} transcripts")
    print(f"{'category':18s} {'method':9s} {'n':>7s} " + " ".join(f"{x:>14s}" for x in res))
    for cat in CATS:
        for m in methods:
            c = by[(cat, m)]
            n = sum(c.values())
            if n:
                print(f"{cat:18s} {m:9s} {n:7d} " + " ".join(f"{c[x]:14d}" for x in res))
    tcount = {m: Counter(v[m] for v in tx.values()) for m in methods}
    print("\ntranscripts (worst query):")
    for m in methods:
        print(f"  {m:9s} " + ", ".join(f"{k}={v}" for k, v in sorted(tcount[m].items())))


if __name__ == "__main__":
    main()
