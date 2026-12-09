#!/usr/bin/env python3
"""Build the independent ground truth for the genome-wide fastCDS validate test.

For every RefSeq NM_ transcript with a CDS on a primary chromosome (NC_*), the
official NCBI transcript-genome alignment (knownrefseq BAM, read through
`samtools view`, not through fastCDS) is used to project each protein residue
onto the genome:

    protein residue r -> mRNA nt (cds_offset + 3r-2 .. 3r) -> genome position
                         (or nothing, when the mRNA base is absent from the genome)

The CDS offset in the mRNA is taken from the GTF start of the CDS projected
through the alignment and then *verified by translating the mRNA*; transcripts
whose mRNA translation does not reproduce the RefSeq protein are excluded and
counted (ribosomal slippage, non-AUG starts that differ, etc.).

Outputs (in --out-dir):
  transcripts.tsv          one row per candidate transcript, with inclusion status
  events.tsv               every CDS difference in the official alignment, clustered
                           (kind clip = mRNA bases soft-clipped by NCBI, i.e. not
                           placed on this contig; class unaligned_end)
  queries_discordant.tsv   10-aa tiles over every discordant transcript (map --bed)
  queries_concordant.tsv   one whole-protein query per concordant transcript
  expected.tsv             expected genomic blocks and category for every query

Nothing here imports fastCDS.
"""
import argparse
import gzip
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

TILE_AA = 10
CLUSTER_NT = 10           # events closer than this (transcript nt) form one cluster
ATTR = re.compile(r'(\S+) "([^"]*)"')
TRANSL_EXC_POS = re.compile(r"pos:(\d+)\.\.(\d+)")
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
SUFFIX = re.compile(r"\.\d+_\d+$")      # NM_x.y_1 : placements on patches/alt loci/PAR

CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TABLE = {a + b + c: CODE[16 * i + 4 * j + k]
         for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def translate(nt):
    return "".join(TABLE.get(nt[i:i + 3].upper(), "X") for i in range(0, len(nt) - 2, 3))


def revcomp(s):
    return s.translate(COMP)[::-1]


class Fai:
    """Minimal indexed-FASTA reader (samtools .fai)."""
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        for line in open(str(path) + ".fai"):
            name, ln, off, lb, lw = line.split("\t")[:5]
            self.idx[name] = (int(ln), int(off), int(lb), int(lw))

    def fetch(self, contig, start, end):          # 1-based inclusive
        ln, off, lb, lw = self.idx[contig]
        start, end = max(1, start), min(ln, end)
        if end < start:
            return ""
        s0, e0 = start - 1, end
        bs = off + (s0 // lb) * lw + s0 % lb
        be = off + (e0 // lb) * lw + e0 % lb
        self.fh.seek(bs)
        return self.fh.read(be - bs).replace(b"\n", b"").replace(b"\r", b"").decode().upper()


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_fasta(path, wanted):
    seqs, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name in wanted:
                buf.append(line.strip())
    if name in wanted:
        seqs[name] = "".join(buf).upper()
    return seqs


def read_gtf(path):
    """NM_ CDS on NC_ contigs: tid -> dict(protein, contig, strand, cds=[(s,e)], flags)."""
    tx = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "CDS" or not c[0].startswith("NC_"):
                continue
            a = dict(ATTR.findall(c[8]))
            tid = a.get("transcript_id", "")
            if not tid.startswith("NM_"):
                continue
            if SUFFIX.search(tid):
                continue
            r = tx.setdefault(tid, dict(protein=a.get("protein_id", ""), contig=c[0],
                                        strand=c[6], cds=[], flags=set(), transl_except_pos=set()))
            r["cds"].append((int(c[3]), int(c[4])))
            if r["contig"] != c[0]:
                r["flags"].add("cds_on_two_contigs")
            for key in ("transl_except", "ribosomal_slippage", "partial"):
                if key in c[8]:
                    r["flags"].add(key)
            if "ribosomal slippage" in c[8]:
                r["flags"].add("ribosomal_slippage")
            if "transl_except" in a:
                for p1, p2 in TRANSL_EXC_POS.findall(a["transl_except"]):
                    for gp in range(int(p1), int(p2) + 1):
                        r["transl_except_pos"].add(gp)
    return tx


def read_bam(samtools, bam, names):
    """Primary records on NC_ contigs: name -> list of (contig, pos, flag, cigar)."""
    recs = defaultdict(list)
    p = subprocess.Popen([samtools, "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        if f[0] in names and f[2].startswith("NC_"):
            recs[f[0]].append((f[2], int(f[3]), int(f[1]), f[5]))
    if p.wait() != 0:
        raise SystemExit("samtools view failed")
    return recs


def project(pos, flag, cigar):
    """qmap[q] (q 1-based along the record) -> genome pos or 0; plus raw events."""
    ops = [(int(n), op) for n, op in CIGAR.findall(cigar)]
    if any(op in "MH" for _, op in ops):
        return None, None, "cigar_has_M_or_H"
    L = sum(n for n, op in ops if op in "=XIS")
    qmap = [0] * (L + 1)
    events = []          # (kind, q_lo, q_hi, g_lo, g_hi) in record (genome-forward) orientation
    q, r = 1, pos
    for n, op in ops:
        if op == "S":       # mRNA bases NCBI could not place on this contig
            events.append(("clip", q, q + n - 1, r - 1, r))
            q += n
        elif op in "=X":
            for k in range(n):
                qmap[q + k] = r + k
            if op == "X":
                events.append(("sub", q, q + n - 1, r, r + n - 1))
            q += n
            r += n
        elif op == "I":
            events.append(("ins", q, q + n - 1, r - 1, r))       # genome interbase r-1|r
            q += n
        elif op == "D":
            events.append(("del", q - 1, q, r, r + n - 1))       # mRNA interbase q-1|q
            r += n
        elif op == "N":
            r += n
    return qmap, events, ""


def blocks(gpos):
    s = sorted(set(gpos))
    out = []
    for g in s:
        if out and g == out[-1][1] + 1:
            out[-1][1] = g
        else:
            out.append([g, g])
    return ",".join(f"{a}-{b}" for a, b in out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--rna", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)

    print("reading GTF ...", file=sys.stderr)
    gtf = read_gtf(a.gtf)
    print(f"  {len(gtf):,} NM_ CDS transcripts on NC_ contigs", file=sys.stderr)
    print("reading BAM ...", file=sys.stderr)
    bam = read_bam(a.samtools, a.bam, set(gtf))
    print("reading FASTA ...", file=sys.stderr)
    rna = read_fasta(a.rna, set(gtf))
    prot = read_fasta(a.protein, {r["protein"] for r in gtf.values()})
    genome = Fai(a.genome)

    prot_use = defaultdict(int)
    for r in gtf.values():
        prot_use[r["protein"]] += 1

    tx_rows, ev_rows, exp_rows = [], [], []
    qd, qc = [], []
    for tid in sorted(gtf):
        g = gtf[tid]
        row = dict(transcript_id=tid, protein_id=g["protein"], contig=g["contig"],
                   strand=g["strand"], gtf_flags=",".join(sorted(g["flags"])) or "-",
                   status="", cds_offset="", protein_len="", n_cds_events=0,
                   classes="-", aln_ops="-")
        def done(status):
            row["status"] = status
            tx_rows.append(row)
        if "cds_on_two_contigs" in g["flags"]:
            done("excluded:cds_on_two_contigs"); continue
        if prot_use[g["protein"]] > 1:
            done("excluded:protein_shared"); continue
        recs = [x for x in bam.get(tid, []) if x[0] == g["contig"]]
        if not recs:
            done("excluded:no_bam_record"); continue
        if len(recs) > 1:
            done("excluded:multiple_bam_records"); continue
        T, P = rna.get(tid), prot.get(g["protein"])
        if not T or not P:
            done("excluded:missing_sequence"); continue
        P = P.rstrip("*")
        contig, pos, flag, cig = recs[0]
        qmap, raw, why = project(pos, flag, cig)
        if why:
            done("excluded:" + why); continue
        L = len(qmap) - 1
        if L != len(T):
            done("excluded:length_mismatch"); continue
        minus = bool(flag & 16)
        if minus != (g["strand"] == "-"):
            done("excluded:strand_mismatch"); continue
        # n (1-based along mRNA) -> genome
        nmap = [0] * (L + 1)
        for q in range(1, L + 1):
            nmap[(L - q + 1) if minus else q] = qmap[q]
        # CDS offset from the GTF CDS start, verified by translation
        first = max(e for _, e in g["cds"]) if minus else min(s for s, _ in g["cds"])
        cand = [n - 1 for n in range(1, L + 1) if nmap[n] == first]
        need = 3 * len(P)
        def ok(o):
            if o < 0 or o + need > L:
                return False
            tr = translate(T[o:o + need])
            bad = [i for i, (x, y) in enumerate(zip(tr, P))
                   if x != y and not (i == 0) and not (y == "U" and x == "*") and y != "X"]
            return not bad
        o = next((c for c in cand if ok(c)), None)
        if o is None:
            for fr in range(3):
                tr = translate(T[fr:])
                k = tr.find(P[1:])
                if k > 0 and ok(fr + 3 * (k - 1)):
                    o = fr + 3 * (k - 1)
                    break
        if o is None:
            done("excluded:translation_mismatch"); continue
        row["cds_offset"], row["protein_len"] = o, len(P)
        cds_lo, cds_hi = o + 1, o + need

        # events in transcript coordinates, restricted to the CDS
        ev = []
        for kind, q1, q2, g1, g2 in raw:
            if minus:
                n1, n2 = L - q2 + 1, L - q1 + 1
            else:
                n1, n2 = q1, q2
            if kind == "del":       # interbase n1|n2 : both flanks must be coding
                if n1 < cds_lo or n2 > cds_hi:
                    continue
            elif n2 < cds_lo or n1 > cds_hi:
                continue
            ev.append([kind, n1, n2, g1, g2])
        ev.sort(key=lambda e: e[1])
        clusters = []
        for e in ev:
            if clusters and e[1] - clusters[-1][-1][2] <= CLUSTER_NT:
                clusters[-1].append(e)
            else:
                clusters.append([e])
        cl_info = []
        for ci, cl in enumerate(clusters):
            kinds = [e[0] for e in cl]
            has_indel = any(k != "sub" for k in kinds)
            if "clip" in kinds:
                cls = "unaligned_end"
            elif not has_indel:
                cls = "substitution"
            elif len(cl) > 1:
                cls = "complex"
            else:
                kind, n1, n2, g1, g2 = cl[0]
                if kind == "ins":
                    s = T[n1 - 1:n2]
                    left, right = T[n1 - 2:n1 - 1], T[n2:n2 + 1]
                else:
                    s = genome.fetch(contig, g1, g2)
                    left, right = genome.fetch(contig, g1 - 1, g1 - 1), genome.fetch(contig, g2 + 1, g2 + 1)
                    if minus:
                        s, left, right = revcomp(s), revcomp(right), revcomp(left)
                shift = (left and left == s[-1]) or (right and right == s[0])
                cls = "indel_repeat" if shift else "indel_simple"
            lo, hi = cl[0][1], max(e[2] for e in cl)
            net = sum((e[2] - e[1] + 1) if e[0] in ("ins", "clip") else -(e[4] - e[3] + 1) if e[0] == "del" else 0
                      for e in cl)
            cl_info.append((lo, hi, cls, net))
            for e in cl:
                ev_rows.append([tid, contig, g["strand"], f"C{ci + 1}", cls, e[0], e[1], e[2], e[3], e[4],
                                (e[2] - e[1] + 1) if e[0] != "del" else (e[4] - e[3] + 1)])
        row["n_cds_events"] = len(ev)
        row["classes"] = ",".join(sorted({c[2] for c in cl_info})) or "-"
        row["aln_ops"] = "".join(sorted(set(re.sub(r"\d", "", cig)) - {"N", "="})) or "-"

        def expected(a1, a2):
            gp = [nmap[n] for n in range(o + 3 * (a1 - 1) + 1, o + 3 * a2 + 1) if nmap[n]]
            return blocks(gp)

        prio = {"unaligned_end": 6, "complex": 5, "indel_repeat": 4, "indel_simple": 3, "substitution": 2}
        if not cl_info:
            row["status"] = "concordant"
            qid = f"{tid}|1-{len(P)}"
            qc.append((g["protein"], 1, len(P), qid))
            exp_rows.append([qid, tid, g["protein"], contig, g["strand"], 1, len(P),
                             "concordant_whole", expected(1, len(P))])
        else:
            row["status"] = "discordant"
            for a1 in range(1, len(P) + 1, TILE_AA):
                a2 = min(len(P), a1 + TILE_AA - 1)
                lo, hi = o + 3 * (a1 - 1) + 1, o + 3 * a2
                hit = [c for c in cl_info if c[0] <= hi and c[1] >= lo]
                if hit:
                    cat = max((c[2] for c in hit), key=prio.get)
                elif sum(c[3] for c in cl_info if c[1] < lo) != 0:
                    cat = "downstream_shift"
                else:
                    cat = "clean"
                qid = f"{tid}|{a1}-{a2}"
                qd.append((g["protein"], a1, a2, qid))
                exp_rows.append([qid, tid, g["protein"], contig, g["strand"], a1, a2, cat,
                                 expected(a1, a2)])
        tx_rows.append(row)

    out = a.out_dir
    cols = list(tx_rows[0])
    with open(out / "transcripts.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in tx_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(out / "events.tsv", "w") as fh:
        fh.write("transcript_id\tcontig\tstrand\tcluster\tcluster_class\tkind\tmrna_start\tmrna_end"
                 "\tgenome_start\tgenome_end\tlength_nt\n")
        for r in ev_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    for name, qs in (("queries_discordant.tsv", qd), ("queries_concordant.tsv", qc)):
        with open(out / name, "w") as fh:
            fh.write("# protein_id\taa_start\taa_end\tdomain_id\n")
            for r in qs:
                fh.write("\t".join(map(str, r)) + "\n")
    with open(out / "expected.tsv", "w") as fh:
        fh.write("query_id\ttranscript_id\tprotein_id\tcontig\tstrand\taa_start\taa_end\tcategory"
                 "\texpected_blocks\n")
        for r in exp_rows:
            fh.write("\t".join(map(str, r)) + "\n")

    from collections import Counter
    print(Counter(r["status"] for r in tx_rows).most_common(), file=sys.stderr)
    print(f"queries: {len(qd):,} discordant tiles, {len(qc):,} concordant whole", file=sys.stderr)


if __name__ == "__main__":
    main()
