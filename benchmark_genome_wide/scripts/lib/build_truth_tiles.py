#!/usr/bin/env python3
"""Ground truth for tiled queries with any window/stride (no fastCDS code).

Same transcript selection, CDS-offset verification, event clustering and tile
categories as build_truth.py, next to this file (its
helpers are imported, the selection loop is reproduced line by line); the
only changes are:
  * tiles come from tiling.tiles(L, window, stride), for one or more tilings;
  * the truth is also written per residue (3 genome positions per codon, 0
    when NCBI's alignment does not place that mRNA base on the contig), so
    tiles of any size, residue-level metrics and overlaps can be scored;
  * the placement truth (other contigs, as in build_copy_truth.py) is written per
    residue as well, from the same BAM pass.

Control: with --tilings 10:10 the outputs transcripts.tsv, events.tsv,
queries_*.tsv and expected.tsv must be byte-identical to the original truth.

Outputs (--out-dir):
  transcripts.tsv, events.tsv, queries_concordant.tsv     (as the original)
  residues.tsv.gz        transcript_id residue g1 g2 g3   (discordant tx, primary contig)
  placement_residues.tsv.gz   transcript_id placement_contig placement_strand residue g1 g2 g3
  w<W>_s<S>/queries_discordant.tsv, w<W>_s<S>/expected.tsv   per tiling
"""
import argparse
import gzip
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORIG = HERE  # build_truth.py sits next to this file
sys.path.insert(0, str(ORIG))
sys.path.insert(0, str(HERE))
from build_truth import (CLUSTER_NT, Fai, blocks, project, read_fasta,  # noqa: E402
                         read_gtf, revcomp, translate)
from tiling import tiles  # noqa: E402


def read_bam_all(samtools, bam, names):
    """Primary-flagged records (-F 0x904) of the wanted names on every contig:
    name -> list of (contig, pos, flag, cigar). The original read_bam keeps
    NC_ contigs only; the NC_ subset is identical."""
    recs = defaultdict(list)
    p = subprocess.Popen([samtools, "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 6)
        if f[0] in names:
            recs[f[0]].append((f[2], int(f[3]), int(f[1]), f[5]))
    if p.wait() != 0:
        raise SystemExit("samtools view failed")
    return recs


def nt_map(pos, flag, cig, L):
    qmap, raw, why = project(pos, flag, cig)
    if why or len(qmap) - 1 != L:
        return None, None, why or "length_mismatch"
    minus = bool(flag & 16)
    nmap = [0] * (L + 1)
    for q in range(1, L + 1):
        nmap[(L - q + 1) if minus else q] = qmap[q]
    return nmap, raw, ""


def main():
    ap = argparse.ArgumentParser()
    for k in ("gtf", "bam", "rna", "protein", "genome"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--tilings", default="10:10,20:10", help="window:stride,...")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args()
    out = a.out_dir
    out.mkdir(parents=True, exist_ok=True)
    tilings = [tuple(int(x) for x in t.split(":")) for t in a.tilings.split(",")]

    print("reading GTF ...", file=sys.stderr)
    gtf = read_gtf(a.gtf)
    print("reading BAM ...", file=sys.stderr)
    allrecs = read_bam_all(a.samtools, a.bam, set(gtf))
    bam = {k: [x for x in v if x[0].startswith("NC_")] for k, v in allrecs.items()}
    print("reading FASTA ...", file=sys.stderr)
    rna = read_fasta(a.rna, set(gtf))
    prot = read_fasta(a.protein, {r["protein"] for r in gtf.values()})
    genome = Fai(a.genome)
    prot_use = defaultdict(int)
    for r in gtf.values():
        prot_use[r["protein"]] += 1

    tx_rows, ev_rows, qc, conc_exp = [], [], [], []
    per_tiling = {t: ([], []) for t in tilings}            # (queries, expected rows)
    res_fh = gzip.open(out / "residues.tsv.gz", "wt")
    res_fh.write("transcript_id\tresidue\tg1\tg2\tg3\n")
    cop_fh = gzip.open(out / "placement_residues.tsv.gz", "wt")
    cop_fh.write("transcript_id\tplacement_contig\tplacement_strand\tresidue\tg1\tg2\tg3\n")
    n_placement_rec = 0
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
        nmap = [0] * (L + 1)
        for q in range(1, L + 1):
            nmap[(L - q + 1) if minus else q] = qmap[q]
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
        cds_mpos = None
        extra_classes = []
        slip_indices = []
        te_res = set()
        if o is None:
            cds_sorted = sorted(g["cds"], key=lambda x: x[0], reverse=minus)
            cds_gpos = [gp for s, e in cds_sorted for gp in (range(e, s - 1, -1) if minus else range(s, e + 1))]
            if len(cds_gpos) == need:
                g2n = {nmap[n]: n for n in range(1, L + 1) if nmap[n]}
                mpos = [g2n.get(gp, 0) for gp in cds_gpos]
                if all(mpos):
                    mrna_cds = "".join(T[n - 1] for n in mpos)
                    tr = translate(mrna_cds)
                    te_pos = g.get("transl_except_pos", set())
                    bad = [i for i, (x, y) in enumerate(zip(tr, P))
                           if x != y and not (i == 0) and not (y == "U" and x == "*") and y != "X"
                           and not all(gp in te_pos for gp in cds_gpos[3 * i:3 * i + 3])]
                    if not bad:
                        cds_mpos = mpos
                        o = mpos[0] - 1
                        slip_indices = [j for j in range(len(mpos) - 1) if mpos[j + 1] - mpos[j] != 1]
                        if slip_indices:
                            extra_classes.append("ribosomal_slippage")
                        te_res = {i + 1 for i, (x, y) in enumerate(zip(tr, P))
                                  if x != y and all(gp in te_pos for gp in cds_gpos[3 * i:3 * i + 3])}
                        if te_res:
                            extra_classes.append("transl_except")
                        if not extra_classes:
                            extra_classes.append("translation_exception")
        if o is None:
            done("excluded:translation_mismatch"); continue
        row["cds_offset"], row["protein_len"] = o, len(P)
        cds_lo, cds_hi = (min(cds_mpos), max(cds_mpos)) if cds_mpos is not None else (o + 1, o + need)

        ev = []
        for kind, q1, q2, g1, g2 in raw:
            if minus:
                n1, n2 = L - q2 + 1, L - q1 + 1
            else:
                n1, n2 = q1, q2
            if kind == "del":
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
        row["classes"] = ",".join(sorted({c[2] for c in cl_info} | set(extra_classes))) or "-"
        row["aln_ops"] = "".join(sorted(set(re.sub(r"\d", "", cig)) - {"N", "="})) or "-"

        def expected(a1, a2, m=nmap):
            if cds_mpos is not None:
                gp = [m[cds_mpos[idx]] for idx in range(3 * (a1 - 1), 3 * a2) if m[cds_mpos[idx]]]
            else:
                gp = [m[n] for n in range(o + 3 * (a1 - 1) + 1, o + 3 * a2 + 1) if m[n]]
            return blocks(gp)

        prio = {"unaligned_end": 6, "complex": 5, "indel_repeat": 4, "indel_simple": 3, "substitution": 2}
        if not cl_info and not extra_classes:
            row["status"] = "concordant"
            qid = f"{tid}|1-{len(P)}"
            qc.append((g["protein"], 1, len(P), qid))
            conc_exp.append([qid, tid, g["protein"], contig, g["strand"], 1, len(P),
                             "concordant_whole", expected(1, len(P))])
        else:
            row["status"] = "discordant"
            for r in range(1, len(P) + 1):
                if cds_mpos is not None:
                    b = 3 * (r - 1)
                    res_fh.write(f"{tid}\t{r}\t{nmap[cds_mpos[b]]}\t{nmap[cds_mpos[b + 1]]}\t{nmap[cds_mpos[b + 2]]}\n")
                else:
                    b = o + 3 * (r - 1)
                    res_fh.write(f"{tid}\t{r}\t{nmap[b + 1]}\t{nmap[b + 2]}\t{nmap[b + 3]}\n")
            for (w, s) in tilings:
                qd, ex = per_tiling[(w, s)]
                for a1, a2 in tiles(len(P), w, s):
                    if cds_mpos is not None:
                        sub_m = cds_mpos[3 * (a1 - 1):3 * a2]
                        lo, hi = min(sub_m), max(sub_m)
                        hit = [c for c in cl_info if c[0] <= hi and c[1] >= lo]
                        if any(3 * (a1 - 1) <= j < 3 * a2 - 1 for j in slip_indices):
                            cat = "ribosomal_slippage"
                        elif any(r in te_res for r in range(a1, a2 + 1)):
                            cat = "transl_except"
                        elif hit:
                            cat = max((c[2] for c in hit), key=prio.get)
                        elif any(j < 3 * (a1 - 1) for j in slip_indices) or sum(c[3] for c in cl_info if c[1] < lo) != 0:
                            cat = "downstream_shift"
                        else:
                            cat = "clean"
                    else:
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
                    ex.append([qid, tid, g["protein"], contig, g["strand"], a1, a2, cat, expected(a1, a2)])
            # placement truth: every other record of this accession (build_copy_truth.py rule)
            for c_contig, c_pos, c_flag, c_cig in allrecs.get(tid, []):
                if c_contig == contig:
                    continue
                m, _, why = nt_map(c_pos, c_flag, c_cig, L)
                if m is None:
                    continue
                n_placement_rec += 1
                st = "-" if c_flag & 16 else "+"
                for r in range(1, len(P) + 1):
                    if cds_mpos is not None:
                        b = 3 * (r - 1)
                        cop_fh.write(f"{tid}\t{c_contig}\t{st}\t{r}\t{m[cds_mpos[b]]}\t{m[cds_mpos[b + 1]]}\t{m[cds_mpos[b + 2]]}\n")
                    else:
                        b = o + 3 * (r - 1)
                        cop_fh.write(f"{tid}\t{c_contig}\t{st}\t{r}\t{m[b + 1]}\t{m[b + 2]}\t{m[b + 3]}\n")
        tx_rows.append(row)
    res_fh.close()
    cop_fh.close()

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
    hdr_q = "# protein_id\taa_start\taa_end\tdomain_id\n"
    hdr_e = ("query_id\ttranscript_id\tprotein_id\tcontig\tstrand\taa_start\taa_end\tcategory"
             "\texpected_blocks\n")
    with open(out / "queries_concordant.tsv", "w") as fh:
        fh.write(hdr_q)
        for r in qc:
            fh.write("\t".join(map(str, r)) + "\n")
    for (w, s), (qd, ex) in per_tiling.items():
        d = out / f"w{w}_s{s}"
        d.mkdir(exist_ok=True)
        with open(d / "queries_discordant.tsv", "w") as fh:
            fh.write(hdr_q)
            for r in qd:
                fh.write("\t".join(map(str, r)) + "\n")
        # expected.tsv in the original order: discordant/concordant rows interleaved by transcript
        with open(d / "expected.tsv", "w") as fh:
            fh.write(hdr_e)
            by_tx = defaultdict(list)
            for r in ex + conc_exp:
                by_tx[r[1]].append(r)
            for t in sorted(by_tx):
                for r in by_tx[t]:
                    fh.write("\t".join(map(str, r)) + "\n")
        print(f"tiling {w}:{s}: {len(qd):,} discordant tiles", file=sys.stderr)
    print(Counter(r["status"] for r in tx_rows).most_common(), file=sys.stderr)
    print(f"placement records used: {n_placement_rec}", file=sys.stderr)


if __name__ == "__main__":
    main()
