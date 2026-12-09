#!/usr/bin/env python3
"""Tile evaluator of the fastCDS genome-wide benchmark (any window/stride). No fastCDS code.

Reads the validate tables of fastCDS 2.5.0 (validation_summary.tsv /
validation_summary_placements.tsv) and, when they are absent, those of earlier
versions (adjusted_domains.tsv / adjusted_domains_copies.tsv); exits on an
input_id repeated within one method. Queries map refused and validate
recovered (status `recovered`, or a row in unmapped_domains.tsv) are flagged
<m>_recovered; `map` stays no_result for them. fastCDS's completeness /
incomplete_reason are kept per method and crossed with the truth state. An
optional method `bamrec` (b*_bamrec) is scored when present (not used in 2.5.0:
its bam mode already recovers).

Truth: build_truth_tiles.py (transcripts.tsv, events.tsv, residues.tsv.gz,
placement_residues.tsv.gz, <tiling>/expected.tsv). Runs: batch directories of map +
validate (b*_map, b*_internal, b*_bam, b*_bamplacements), as written by
scripts/s3_run_tiles.sh.

Methods scored on the PRIMARY placement:
  map              original_blocks of the internal run (GTF-only projection)
  internal         corrected_blocks, validate with its own aligner (no BAM)
  bam              corrected_blocks, validate --alignments (no placements)
  bamplacements    corrected_blocks of adjusted_domains.tsv of the run with placements
Other placements (bamplacements run only): validation_summary_placements.tsv, scored
against NCBI's alignment on each placement contig, reported separately; a correct placement never
changes the primary class.

TILE CLASSES, in order of precedence (first rule that applies):
  1 not_evaluable  truth_unplaced: NCBI places no base of the requested residues
                   on this contig; truth_partially_placed: some requested bases
                   are not placed (the full interval has no coordinates to compare)
  2 no_result      truth complete, fastCDS gives no blocks (query absent from the
                   run -> reason from unmapped_domains.tsv, or empty/NA blocks)
  3 incorrect      wrong contig, or at least one returned position is not a
                   truth position (subtype seq_equivalent when the genomic sequence
                   is identical, e.g. an indel placed elsewhere in a repeat)
  4 partial        every returned position is right but some are missing
  5 correct        returned positions == truth positions (complete and exact)

RESIDUE LEVEL (each residue counted once). A tile's blocks are split into
codons (3 positions per residue, in transcript order) when this is exact:
absent_in_genome_nt == 0 and 3 x residues positions. Per residue, over the
tiles that cover it:
  not_evaluable  the truth does not place all 3 bases (or no covering tile could
                 be split: reason undecomposable)
  no_result      no covering tile returned blocks
  correct        every covering tile that could be split gives the truth codon
  incorrect      every one gives another codon
  inconsistent   the covering tiles disagree with each other
OVERLAPS (truth-free): for consecutive tiles of a transcript, the codons that
both give for each shared residue must be identical.

  evaluate_tiles.py --truth T --tiling w20_s10 --batches DIR --genome G --out-dir O
"""
import argparse
import csv
import gzip
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))   # build_truth.py sits next to this file
from build_truth import Fai, revcomp  # noqa: E402

METHODS = ["map", "internal", "bam", "bamplacements", "bamrec"]
TILE_CLASSES = ["correct", "partial", "incorrect", "no_result", "not_evaluable"]
RES_CLASSES = ["correct", "incorrect", "inconsistent", "no_result", "not_evaluable"]
csv.field_size_limit(10 ** 9)


def R(p):
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("##")), delimiter="\t"))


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


def blocks_str(ps):
    s = sorted(ps)
    out = []
    for g in s:
        if out and g == out[-1][1] + 1:
            out[-1][1] = g
        else:
            out.append([g, g])
    return ",".join(f"{a}-{b}" for a, b in out)


def decompose(G, strand, n, absent):
    """[(g1,g2,g3)] per residue, or None when the split is not exact."""
    if absent != 0 or len(G) != 3 * n:
        return None
    order = sorted(G, reverse=(strand == "-"))
    return [tuple(order[3 * i:3 * i + 3]) for i in range(n)]


def classify(E, state, row, contig, G):
    """(class, reason) for one placement."""
    if state == "empty":
        return "not_evaluable", "truth_unplaced"
    if state == "partial":
        return "not_evaluable", "truth_partially_placed"
    if row is None:
        return "no_result", "absent_from_run"
    if not G:
        return "no_result", "no_blocks"
    if row["chrom"] != contig:
        return "incorrect", "wrong_contig"
    if G - E:
        return "incorrect", "positions"
    if G != E:
        return "partial", "missing_positions"
    return "correct", "-"


def tx_type(cds_offset, events, classes=""):
    cls_set = set(classes.split(",")) if classes and classes != "-" else set()
    if cls_set & {"ribosomal_slippage", "transl_except", "translation_exception"}:
        return "D"
    k = {e["kind"] for e in events}
    if any((e["kind"] == "clip" and e["mrna_start"] == "1") or
           (e["kind"] == "ins" and int(e["mrna_start"]) <= cds_offset + 1 <= int(e["mrna_end"]))
           for e in events):
        return "C"
    if "ins" in k or "clip" in k:
        return "B"
    if "del" in k:
        return "A2"
    return "A1"


def boot_ci(per_tx, reps=1000, seed=13):
    """95% percentile CI of sum(num)/sum(den), resampling transcripts."""
    items = [v for v in per_tx.values() if v[1] > 0]
    if not items:
        return None
    rng = random.Random(seed)
    est = []
    for _ in range(reps):
        smp = [items[rng.randrange(len(items))] for _ in items]
        d = sum(x[1] for x in smp)
        est.append(sum(x[0] for x in smp) / d if d else 0)
    est.sort()
    return [round(100 * est[int(0.025 * reps)], 2), round(100 * est[int(0.975 * reps) - 1], 2)]


def first_table(d, *names):
    """The first of names that exists in d (2.5.0 name first), or None."""
    for n in names:
        if (d / n).exists():
            return d / n
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True, type=Path)
    ap.add_argument("--tiling", required=True)
    ap.add_argument("--batches", required=True, type=Path)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args()
    out = a.out_dir
    out.mkdir(parents=True, exist_ok=True)
    genome = Fai(a.genome)

    txinfo = {r["transcript_id"]: r for r in R(a.truth / "transcripts.tsv") if r["status"] == "discordant"}
    events = defaultdict(list)
    for e in R(a.truth / "events.tsv"):
        events[e["transcript_id"]].append(e)
    ttype = {t: tx_type(int(r["cds_offset"]), events[t], r["classes"]) for t, r in txinfo.items()}
    res_truth = defaultdict(dict)
    for r in R(a.truth / "residues.tsv.gz"):
        res_truth[r["transcript_id"]][int(r["residue"])] = (int(r["g1"]), int(r["g2"]), int(r["g3"]))
    placement_truth = defaultdict(dict)            # (tid, contig) -> {res: codon}; strand
    placement_strand = {}
    for r in R(a.truth / "placement_residues.tsv.gz"):
        k = (r["transcript_id"], r["placement_contig"])
        placement_truth[k][int(r["residue"])] = (int(r["g1"]), int(r["g2"]), int(r["g3"]))
        placement_strand[k] = r["placement_strand"]
    expected = [e for e in R(a.truth / a.tiling / "expected.tsv") if e["category"] != "concordant_whole"]

    def truth_of(codons, a1, a2):
        cs = [codons.get(r, (0, 0, 0)) for r in range(a1, a2 + 1)]
        E = {g for c in cs for g in c if g}
        n0 = sum(1 for c in cs for g in c if not g)
        state = "complete" if n0 == 0 else "empty" if not E else "partial"
        return E, state

    # runs
    runs = {m: {} for m in METHODS}
    placements = defaultdict(list)
    unmapped = {}
    for d in sorted(a.batches.glob("b*_map")):
        p = d / "unmapped_domains.tsv"
        if p.exists():
            for r in R(p):
                unmapped[r["input_id"]] = r["reason"]
    for m, suffix in (("internal", "internal"), ("bam", "bam"), ("bamplacements", "bamplacements"), ("bamrec", "bamrec")):
        for d in sorted(a.batches.glob(f"b*_{suffix}")):
            if not d.is_dir():
                continue
            summ = first_table(d, "validation_summary.tsv", "adjusted_domains.tsv")
            if summ is None:
                sys.exit(f"{d}: no validation_summary.tsv / adjusted_domains.tsv")
            for r in R(summ):
                if r["input_id"] in runs[m]:
                    sys.exit(f"{summ}: input_id {r['input_id']} repeated ({m})")
                runs[m][r["input_id"]] = r
            cp = first_table(d, "validation_summary_placements.tsv", "adjusted_domains_copies.tsv")
            if m == "bamplacements" and cp is not None:
                for r in R(cp):
                    placements[r["input_id"]].append(r)
    runs["map"] = {k: dict(v, corrected_blocks=v["original_blocks"], absent_in_genome_nt="0",
                           status="map", corrected_vs_protein="NA")
                   for k, v in runs["internal"].items()}
    have = [m for m in METHODS if runs[m]]
    print(f"runs found: {have}; queries in truth: {len(expected):,}", file=sys.stderr)

    tile_rows = []
    decomp = {m: defaultdict(dict) for m in have}       # m -> tid -> {(a1,a2): list|None|'none'}
    status_x_class = {m: Counter() for m in have}
    check_blocks = 0
    for e in expected:
        t, contig, strand = e["transcript_id"], e["contig"], e["strand"]
        a1, a2 = int(e["aa_start"]), int(e["aa_end"])
        n = a2 - a1 + 1
        E, state = truth_of(res_truth[t], a1, a2)
        if blocks_str(E) != e["expected_blocks"]:
            check_blocks += 1
        row = dict(query_id=e["query_id"], transcript_id=t, type=ttype[t], aa_start=a1, aa_end=a2,
                   category=e["category"], truth_state=state, truth_blocks=e["expected_blocks"] or "-",
                   map_refused=unmapped.get(e["query_id"], "-"))
        for m in have:
            r = runs[m].get(e["query_id"])
            G = positions(parse_blocks(r["corrected_blocks"])) if r else set()
            cls, why = classify(E, state, r, contig, G)
            if cls == "no_result" and e["query_id"] in unmapped and (r is None or m == "map"):
                why = "map:" + unmapped[e["query_id"]]
            sub = "-"
            if cls == "incorrect" and why == "positions":
                s_e = "".join(genome.fetch(contig, x, y) for x, y in parse_blocks(e["expected_blocks"]))
                s_g = "".join(genome.fetch(contig, x, y) for x, y in sorted(parse_blocks(r["corrected_blocks"])))
                if strand == "-":
                    s_e, s_g = revcomp(s_e), revcomp(s_g)
                sub = "seq_equivalent" if s_e == s_g else "-"
            placed = "-"
            if state == "partial" and G:                  # informative only
                placed = ("matches_placed_part" if G == E else "subset_of_placed_part" if G < E
                          else "outside_placed_part")
            absent = int(r["absent_in_genome_nt"]) if r and r["absent_in_genome_nt"].isdigit() else 0
            if not G or (r and r["chrom"] != contig):
                decomp[m][t][(a1, a2)] = "none"
            else:
                decomp[m][t][(a1, a2)] = decompose(G, strand, n, absent)
            row.update({f"{m}_class": cls, f"{m}_reason": why, f"{m}_subtype": sub,
                        f"{m}_placed_part": placed,
                        f"{m}_status": r.get("status", r.get("coordinate_status", "-")) if r else "-",
                        f"{m}_vs_protein": r.get("corrected_vs_protein", "-") if r else "-",
                        f"{m}_absent_nt": absent, f"{m}_n_returned_nt": len(G),
                        f"{m}_blocks": (r["corrected_blocks"] if r else "-") or "-",
                        f"{m}_recovered": int(r is not None and m != "map" and e["query_id"] in unmapped),
                        f"{m}_completeness": (r.get("validate_completeness", r.get("completeness", "NA")) if r else "-") if m != "map" else "-",
                        f"{m}_fc_reason": (r.get("validate_incomplete_reason", r.get("incomplete_reason", "NA")) if r else "-") if m != "map" else "-"})
            status_x_class[m][(row[f"{m}_status"], row[f"{m}_vs_protein"], cls)] += 1
        # placements
        if "bamplacements" in have:
            res = []
            for c in placements.get(e["query_id"], []):
                k = (t, c["chrom"])
                Gc = positions(parse_blocks(c["corrected_blocks"]))
                if k not in placement_truth:
                    cc, cw = "not_evaluable", "no_placement_truth"
                else:
                    Ec, st = truth_of(placement_truth[k], a1, a2)
                    cc, cw = classify(Ec, st, c, c["chrom"], Gc)
                res.append((c["chrom"], c["transcript_id"], cc, cw, c.get("status", c.get("coordinate_status", "-"))))
            row["placements"] = ";".join(f"{x[0]}:{x[2]}" for x in res) or "-"
            row["placement_correct"] = int(any(x[2] == "correct" for x in res))
            row["placement_evaluable"] = int(any(x[2] != "not_evaluable" for x in res))
            row["any_placement_correct"] = int(row["bamplacements_class"] == "correct" or row["placement_correct"])
            row["rescued_by_placement_only"] = int(row["bamplacements_class"] != "correct" and row["placement_correct"] == 1)
        tile_rows.append(row)
    print(f"truth blocks rebuilt from residues != expected.tsv: {check_blocks}", file=sys.stderr)

    # residue level + overlaps
    res_rows = []
    res_counts = {m: Counter() for m in have}
    res_reason = {m: Counter() for m in have}
    res_tx = {m: defaultdict(lambda: [0, 0]) for m in have}
    ov = {m: Counter() for m in have}
    ov_bad = []
    by_tx_tiles = defaultdict(list)
    for r in tile_rows:
        by_tx_tiles[r["transcript_id"]].append((r["aa_start"], r["aa_end"]))
    for t, tl in by_tx_tiles.items():
        tl.sort()
        cod = res_truth[t]
        L = max(b for _, b in tl)
        cover = defaultdict(list)
        for (a1, a2) in tl:
            for rr in range(a1, a2 + 1):
                cover[rr].append((a1, a2))
        for rr in range(1, L + 1):
            truth = cod.get(rr, (0, 0, 0))
            rec = {"transcript_id": t, "residue": rr}
            for m in have:
                if 0 in truth:
                    cls = "not_evaluable"
                    canon = "-"
                    res_reason[m]["truth_not_fully_placed"] += 1
                else:
                    got = []
                    nores = 0
                    for (a1, a2) in cover[rr]:
                        d = decomp[m][t].get((a1, a2))
                        if d == "none":
                            nores += 1
                        elif d is None:
                            continue
                        else:
                            got.append(d[rr - a1])
                    if not got:
                        cls = "no_result" if nores == len(cover[rr]) else "not_evaluable"
                        canon = "-"
                        if cls == "not_evaluable":
                            res_reason[m]["undecomposable_tiles_only"] += 1
                    else:
                        oks = {g == truth for g in got}
                        cls = ("inconsistent" if len(set(got)) > 1 else
                               "correct" if oks == {True} else "incorrect")
                        canon = ":".join(map(str, got[0])) if len(set(got)) == 1 else "MIXED"
                res_counts[m][cls] += 1
                if cls != "not_evaluable":
                    res_tx[m][t][1] += 1
                    res_tx[m][t][0] += cls == "correct"
                rec[f"{m}_class"] = cls
                rec[f"{m}_codon"] = canon
            res_rows.append(rec)
        # overlaps between consecutive tiles
        for m in have:
            for (x1, x2), (y1, y2) in zip(tl, tl[1:]):
                lo, hi = max(x1, y1), min(x2, y2)
                if lo > hi:
                    continue
                ov[m]["pairs"] += 1
                dx, dy = decomp[m][t].get((x1, x2)), decomp[m][t].get((y1, y2))
                if dx == "none" or dy == "none":
                    ov[m]["one_or_both_no_result"] += 1
                    continue
                if dx is None or dy is None:
                    ov[m]["not_decomposable"] += 1
                    continue
                diff = [rr for rr in range(lo, hi + 1) if dx[rr - x1] != dy[rr - y1]]
                ov[m]["compared"] += 1
                ov[m]["shared_residues_compared"] += hi - lo + 1
                if diff:
                    ov[m]["inconsistent_pairs"] += 1
                    ov[m]["inconsistent_residues"] += len(diff)
                    ov_bad.append(dict(method=m, transcript_id=t, tile_a=f"{x1}-{x2}", tile_b=f"{y1}-{y2}",
                                       residues=f"{diff[0]}-{diff[-1]}", n=len(diff),
                                       codon_a=":".join(map(str, dx[diff[0] - x1])),
                                       codon_b=":".join(map(str, dy[diff[0] - y1])),
                                       truth=":".join(map(str, cod.get(diff[0], (0, 0, 0))))))
                else:
                    ov[m]["consistent_pairs"] += 1

    # write
    def write(path, rows):
        op = gzip.open if str(path).endswith(".gz") else open
        cols = list(rows[0]) if rows else ["empty"]
        with op(path, "wt") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    write(out / "tile_results.tsv", tile_rows)
    write(out / "residue_results.tsv.gz", res_rows)
    write(out / "overlap_inconsistencies.tsv", ov_bad)

    # transcript level
    tx_rows = []
    tiles_by_tx = defaultdict(list)
    for r in tile_rows:
        tiles_by_tx[r["transcript_id"]].append(r)
    tile_tx = {m: {} for m in have}
    for t, rs in sorted(tiles_by_tx.items()):
        row = dict(transcript_id=t, type=ttype[t], tiles=len(rs),
                   evaluable=sum(r["map_class"] != "not_evaluable" for r in rs))
        for m in have:
            ev = [r for r in rs if r[f"{m}_class"] != "not_evaluable"]
            ok = sum(r[f"{m}_class"] == "correct" for r in ev)
            tile_tx[m][t] = (ok, len(ev))
            row[f"{m}_correct_tiles"] = ok
            row[f"{m}_all_evaluable_correct"] = int(bool(ev) and ok == len(ev))
            evp = [r for r in ev if r["map_refused"] == "-"]
            row[f"{m}_all_evaluable_map_placed_correct"] = int(bool(evp) and all(r[f"{m}_class"] == "correct" for r in evp))
            n_res = res_tx[m][t]
            row[f"{m}_residues_correct"] = n_res[0]
            row[f"{m}_residues_evaluable"] = n_res[1]
        if "bamplacements" in have:
            evw = [r for r in rs if r["bamplacements_class"] != "not_evaluable" or r["placement_evaluable"]]
            row["any_placement_all_correct"] = int(bool(evw) and all(r["any_placement_correct"] for r in evw))
            row["tiles_rescued_by_placement_only"] = sum(r["rescued_by_placement_only"] for r in rs)
        tx_rows.append(row)
    if "bamplacements" in have:
        summ_any_by_type = {ty: [sum(r["any_placement_all_correct"] for r in tx_rows if r["type"] == ty),
                                 sum(1 for r in tx_rows if r["type"] == ty)] for ty in ("A1", "A2", "B", "C", "D")}
    else:
        summ_any_by_type = None
    write(out / "transcript_results.tsv", tx_rows)

    summ = {"tiling": a.tiling, "batches": str(a.batches), "tiles": len(tile_rows),
            "transcripts": len(tiles_by_tx), "residues": len(res_rows),
            "truth_blocks_mismatch_vs_expected_tsv": check_blocks,
            "truth_state": dict(Counter(r["truth_state"] for r in tile_rows)),
            "tile_classes": {}, "tile_reasons": {}, "tile_pct_correct_of_evaluable": {},
            "tile_pct_correct_ci95_by_transcript": {}, "residue_classes": {},
            "residue_pct_correct_of_evaluable": {}, "residue_pct_correct_ci95_by_transcript": {},
            "transcripts_all_evaluable_tiles_correct": {}, "overlaps": {}, "status_x_class": {}}
    for m in have:
        c = Counter(r[f"{m}_class"] for r in tile_rows)
        summ["tile_classes"][m] = {k: c[k] for k in TILE_CLASSES}
        summ["tile_reasons"][m] = dict(Counter(f"{r[f'{m}_class']}:{r[f'{m}_reason']}"
                                               + (f":{r[f'{m}_subtype']}" if r[f"{m}_subtype"] != "-" else "")
                                               for r in tile_rows))
        ev = sum(c[k] for k in TILE_CLASSES if k != "not_evaluable")
        summ["tile_pct_correct_of_evaluable"][m] = round(100 * c["correct"] / ev, 3) if ev else None
        summ["tile_pct_correct_ci95_by_transcript"][m] = boot_ci(tile_tx[m])
        # same denominator as the original final tables: tiles that map could place
        evp = [r for r in tile_rows if r[f"{m}_class"] != "not_evaluable" and r["map_refused"] == "-"]
        summ.setdefault("tile_pct_correct_of_evaluable_and_map_placed", {})[m] = (
            round(100 * sum(r[f"{m}_class"] == "correct" for r in evp) / len(evp), 3) if evp else None)
        rc = res_counts[m]
        summ["residue_classes"][m] = {k: rc[k] for k in RES_CLASSES}
        summ.setdefault("residue_not_evaluable_reasons", {})[m] = dict(res_reason[m])
        rev = sum(rc[k] for k in RES_CLASSES if k != "not_evaluable")
        summ["residue_pct_correct_of_evaluable"][m] = round(100 * rc["correct"] / rev, 3) if rev else None
        summ["residue_pct_correct_ci95_by_transcript"][m] = boot_ci(res_tx[m])
        summ["transcripts_all_evaluable_tiles_correct"][m] = sum(r[f"{m}_all_evaluable_correct"] for r in tx_rows)
        summ.setdefault("transcripts_all_evaluable_tiles_correct_by_type", {})[m] = {
            ty: [sum(r[f"{m}_all_evaluable_correct"] for r in tx_rows if r["type"] == ty),
                 sum(r[f"{m}_all_evaluable_map_placed_correct"] for r in tx_rows if r["type"] == ty),
                 sum(1 for r in tx_rows if r["type"] == ty)] for ty in ("A1", "A2", "B", "C", "D")}
        summ.setdefault("transcripts_all_evaluable_map_placed_tiles_correct", {})[m] = sum(
            r[f"{m}_all_evaluable_map_placed_correct"] for r in tx_rows)
        summ["overlaps"][m] = dict(ov[m])
        summ["status_x_class"][m] = {"|".join(k): v for k, v in sorted(status_x_class[m].items())}
    for m in have:
        if m == "map":
            continue
        rec = [r for r in tile_rows if r[f"{m}_recovered"]]
        summ.setdefault("recovered_tiles", {})[m] = {
            "n": len(rec), "classes": dict(Counter(r[f"{m}_class"] for r in rec)),
            "status": dict(Counter(r[f"{m}_status"] for r in rec))}
        summ.setdefault("truth_state_x_fastcds_completeness", {})[m] = {
            f"{k[0]}|{k[1]}|{k[2]}": v for k, v in sorted(Counter(
                (r["truth_state"], r[f"{m}_completeness"], r[f"{m}_fc_reason"]) for r in tile_rows).items())}
        summ.setdefault("class_x_fastcds_completeness", {})[m] = {
            f"{k[0]}|{k[1]}": v for k, v in sorted(Counter(
                (r[f"{m}_class"], r[f"{m}_completeness"]) for r in tile_rows).items())}
    if "bamplacements" in have:
        summ["transcripts_any_placement_all_correct_by_type"] = summ_any_by_type
        summ["placements"] = {
            "tiles_with_placements": sum(r["placements"] != "-" for r in tile_rows),
            "placement_classes": dict(Counter(x.split(":")[-1] for r in tile_rows if r["placements"] != "-"
                                         for x in r["placements"].split(";"))),
            "tiles_primary_correct": sum(r["bamplacements_class"] == "correct" for r in tile_rows),
            "tiles_any_placement_correct": sum(r["any_placement_correct"] for r in tile_rows),
            "tiles_rescued_by_placement_only": sum(r["rescued_by_placement_only"] for r in tile_rows),
            "rescued_by_primary_class": dict(Counter(r["bamplacements_class"] for r in tile_rows
                                                     if r["rescued_by_placement_only"])),
            "transcripts_with_rescued_tiles": len({r["transcript_id"] for r in tile_rows if r["rescued_by_placement_only"]}),
            "primary_bam_vs_bamplacements_class_identical": sum(r["bam_class"] == r["bamplacements_class"]
                                                            and r["bam_blocks"] == r["bamplacements_blocks"]
                                                            for r in tile_rows) if "bam" in have else None,
        }
    (out / "summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: summ[k] for k in ("tiles", "tile_classes", "tile_pct_correct_of_evaluable",
                                           "residue_pct_correct_of_evaluable", "overlaps")}, indent=1))


if __name__ == "__main__":
    main()
