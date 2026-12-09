#!/usr/bin/env python3
"""Accuracy tables of the fastCDS 2.5.0 genome-wide benchmark (GRCh37, GRCh38).

Reads only evaluated results (no fastCDS run) and writes one TSV per table plus
TABLES.md. Standard library only (Python >= 3.8).

Inputs, per assembly (DATA_ROOT/<asm>/...):
  truth/transcripts.tsv.gz, truth/events.tsv.gz, truth/residues.tsv.gz   (s1)
  results/tiles/{tile_results.tsv.gz, residue_results.tsv.gz,
                 transcript_results.tsv.gz, summary.json}                  (s4)
  results/concordant/summary_by_category.tsv                              (s5)

Modes (tiles 20/10, primary placement unless stated):
  map        fastCDS map --output coding (GTF projection)
  internal   validate with its own aligner, --no-placements
  bam        validate --alignments NCBI BAM, --no-placements
  bamplacements  validate --alignments NCBI BAM, placements checked
In 2.5.0, validate recovers the tiles map refused (domain_beyond_protein_length)
whenever --proteins and --alignments are given, so bam and bamplacements include
that recovery. BAM modes measure projection fidelity against the same NCBI
alignment they take as input, not independent accuracy.

Tile classes (evaluator, first rule that applies): not_evaluable (NCBI places
no base, or only part of the requested bases, of the tile) / no_result /
incorrect / partial / correct. Strict metric: evaluable = complete reference;
correct = complete and exact. Extended metric (T13): partial references also
count, correct = complete exact + exact on the available part.

The table numbering follows the definitive 2.5.0 report (T1-T14); T15 (by
discordance type) and T16 (concordant whole proteins) complete it.

usage: accuracy_tables.py --data-root DIR --out-dir DIR [--assemblies grch38,grch37]
"""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10 ** 9)
MODES = ["map", "internal", "bam", "bamplacements"]
LABEL = {"map": "Map", "internal": "Internal", "bam": "BAM", "bamplacements": "Placements"}
TYPES = {"A1": "substitutions only", "A2": "bases only in the genome",
         "B": "bases only in the mRNA", "C": "CDS start outside the chromosome",
         "D": "translation exception (ribosomal slippage / transl_except)"}
SCOPE = {"-": "accepted"}           # map_refused == "-" -> accepted, anything else -> refused
CAUSE = {"clip5": "5' clipping only", "clip3": "3' clipping only", "ins": "internal insertion only",
         "unexplained": "no explaining event"}
CHECKS = []


def opn(p):
    p = Path(p)
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


def rows_of(p):
    with opn(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pct(a, b, nd=2):
    return f"{100 * a / b:.{nd}f}" if b else "NA"


def scope_of(r):
    return SCOPE.get(r["map_refused"], "refused")


def returned(r, m):
    return r[f"{m}_n_returned_nt"] not in ("0", "-", "")


def nblocks(s):
    out = []
    for part in (s or "").replace(" ", "").split(","):
        if "-" in part:
            a, b = part.split("-")
            if a.isdigit() and b.isdigit():
                out.append((int(a), int(b)))
    return out


def npos(s):
    return sum(b - a + 1 for a, b in nblocks(s))


def placement_entries(r):
    return [] if r["placements"] == "-" else [x.rsplit(":", 1) for x in r["placements"].split(";")]


class Tables:
    def __init__(self):
        self.t = defaultdict(list)
        self.header = {}

    def add(self, name, header, row):
        self.header[name] = header
        self.t[name].append(row)

    def write(self, out):
        out.mkdir(parents=True, exist_ok=True)
        for name, rows in self.t.items():
            with open(out / name, "w") as fh:
                fh.write("\t".join(self.header[name]) + "\n")
                for r in rows:
                    fh.write("\t".join(str(x) for x in r) + "\n")


T = Tables()
H = {
    "t1_transcripts.tsv": ["assembly", "status", "discordance_type", "transcripts", "pct_of_total"],
    "t1b_event_classes_overlapping.tsv": ["assembly", "event_class", "transcripts_with_class", "discordant_transcripts"],
    "t1c_event_class_combinations.tsv": ["assembly", "classes", "transcripts"],
    "t2_transcript_accuracy_by_type.tsv": [
        "assembly", "mode", "type", "transcripts", "with_evaluable_tile", "all_evaluable_correct", "pct",
        "with_accepted_evaluable_tile", "all_accepted_evaluable_correct", "pct_accepted",
        "residues_correct", "residues_evaluable", "pct_residues"],
    "t3_query_distribution.tsv": [
        "assembly", "transcripts", "tiles", "accepted_by_map", "refused_by_map", "refusal_reasons",
        "truth_complete", "truth_partial", "truth_empty", "accepted_complete", "accepted_partial", "accepted_empty",
        "refused_complete", "refused_partial", "refused_empty"],
    "t4_accuracy_coverage.tsv": [
        "assembly", "mode", "scope", "evaluable", "correct", "partial", "incorrect", "incorrect_seq_equivalent",
        "no_result", "pct_correct", "pct_coverage", "pct_correct_of_returned", "pct_residues_correct"],
    "t4b_not_evaluable_returned.tsv": ["assembly", "mode", "truth_state", "tiles", "fastcds_returned_blocks",
                                       "fastcds_no_blocks"],
    "t5_recovery_refused.tsv": [
        "assembly", "mode", "truth_state", "refused_tiles", "correct", "partial", "incorrect", "no_result",
        "not_evaluable", "fc_complete", "fc_partial", "fc_unmapped", "fc_absent", "status_recovered",
        "status_no_coordinates", "with_placement_rows", "placement_correct", "primary_not_correct_placement_correct"],
    "t5b_placements.tsv": [
        "assembly", "mode", "scope", "tiles", "tiles_with_placements", "placement_correct", "placement_incorrect", "placement_partial",
        "placement_no_result", "placement_not_evaluable", "primary_correct", "primary_or_placement_correct", "placement_only_correct",
        "placement_only_by_primary_class"],
    "t8_partial_reference_available_blocks.tsv": [
        "assembly", "mode", "scope_map", "tiles_partial_reference", "with_blocks", "exact_available_blocks",
        "pct_exact_of_tiles", "pct_exact_of_with_blocks", "subset_of_available", "outside_available", "no_blocks",
        "exact_and_absent_nt_equals_unplaced_nt", "exact_by_validate_completeness"],
    "t9_unplaced_reference_causes.tsv": ["assembly", "truth_state", "cause_in_ncbi_alignment", "accepted_by_map",
                                         "refused_by_map", "tiles", "pct_of_state"],
    "t9b_empty_reference_returned_blocks.tsv": ["assembly", "cause_in_ncbi_alignment", "map_scope", "tiles"] +
                                               [f"{m}_returned_blocks" for m in MODES],
    "t10_residue_denominators.tsv": [
        "assembly", "mode", "residues", "ne_truth_not_fully_placed", "ne_undecomposable_tiles_only", "evaluable",
        "correct", "incorrect", "inconsistent", "no_result", "pct_correct"],
    "t10b_undecomposable_tiles.tsv": ["assembly", "mode", "truth_state", "reason", "tiles"],
    "t11_placement_partial.tsv": ["assembly", "mode", "query_id", "placement_contig", "primary_truth_state", "primary_class",
                             "map_scope"],
    "t12a_summary_accuracy.tsv": ["assembly", "column", "mode", "scope", "evaluable", "correct", "partial",
                                  "incorrect", "no_result", "pct_correct", "pct_coverage", "pct_correct_of_returned"],
    "t12b_summary_residues.tsv": ["assembly", "column", "mode", "residues_evaluable", "residues_correct", "pct"],
    "t12c_summary_transcripts.tsv": ["assembly", "column", "mode", "type", "transcripts_with_evaluable_tile",
                                     "all_evaluable_correct", "pct"],
    "t12d_summary_not_evaluable.tsv": ["assembly", "column", "mode", "truth_state", "tiles", "returned_blocks",
                                       "exact_available_blocks"],
    "t13a_extended_tile_accuracy.tsv": [
        "assembly", "column", "mode", "scope_map", "tiles", "not_evaluable_empty_reference",
        "evaluable_complete_or_partial", "complete_exact", "partial_exact", "incomplete", "incorrect", "no_result",
        "correct_extended", "pct_correct_extended", "pct_coverage_extended", "pct_correct_of_returned_extended",
        "strict_evaluable", "strict_correct", "pct_strict"],
    "t13b_extended_transcript_accuracy.tsv": [
        "assembly", "column", "mode", "type", "tx_with_evaluable_tile", "tx_all_correct_extended", "pct_extended",
        "tx_with_accepted_evaluable_tile", "tx_all_accepted_correct_extended", "pct_extended_accepted",
        "tx_with_complete_reference_tile", "tx_all_correct_strict", "pct_strict"],
    "t13c_placements_contribution.tsv": [
        "assembly", "scope_map", "tiles", "tiles_with_placement_rows", "evaluable_primary", "primary_correct_extended",
        "pct_primary", "placement_only_correct_in_evaluable", "placement_only_by_primary_class", "primary_or_placement_correct",
        "pct_primary_or_placement", "primary_and_placement_correct", "empty_primary_reference",
        "empty_primary_with_evaluable_placement", "empty_primary_placement_correct", "evaluable_primary_or_placement",
        "correct_primary_or_placement", "pct_correct_primary_or_placement"],
    "t13d_strict_vs_extended.tsv": ["assembly", "column", "strict_evaluable", "strict_correct", "pct_strict",
                                    "extended_evaluable", "extended_correct", "pct_extended", "difference_pp"],
    "t14a_tx_fully_resolved_by_type.tsv": [
        "assembly", "type", "transcripts", "all_tiles_correct_primary", "plus_same_placement_locus", "same_locus_total",
        "plus_tiles_on_different_loci", "any_locus_total", "not_fully_resolved"],
    "t14b_tx_rescued_by_placements.tsv": [
        "assembly", "primary_reference_group", "transcripts", "fully_resolved_any_locus", "of_which_all_on_one_placement",
        "of_which_split_over_loci", "not_fully_resolved", "resolved_A1", "resolved_A2", "resolved_B", "resolved_C",
        "resolved_D"],
    "t14c_tx_by_not_evaluable_tiles.tsv": [
        "assembly", "empty_tiles_map_status", "transcripts", "empty_tiles", "empty_tiles_correct_on_placement",
        "fully_resolved_any_locus", "of_which_split_over_loci", "fully_resolved_same_locus", "not_fully_resolved"],
    "t14d_unresolved_tiles.tsv": ["assembly", "primary", "placements", "tiles", "transcripts"],
    "t15a_type_reference.tsv": ["assembly", "type", "transcripts", "tiles", "reference_complete", "pct_complete",
                                "reference_partial", "pct_partial", "reference_empty", "pct_empty"],
    "t15b_type_map_acceptance.tsv": ["assembly", "type", "map_scope", "tiles", "reference_complete",
                                     "reference_partial", "reference_empty", "pct_of_complete_reference_tiles"],
    "t15c_type_correct_by_mode.tsv": ["assembly", "type", "map_scope", "complete_reference_tiles"] +
                                     [x for m in MODES for x in (f"{m}_correct", f"{m}_pct")],
    "t15d_type_placements.tsv": [
        "assembly", "type", "tiles", "placement_only_accepted", "placement_only_refused", "placement_only_total",
        "placement_only_primary_complete", "placement_only_primary_partial", "placement_only_primary_empty",
        "primary_or_placement_accepted", "primary_or_placement_refused", "primary_or_placement_total", "pct_primary_or_placement"],
    "t15e_resolvable_by_mode.tsv": [
        "assembly", "type", "resolvable_tiles", "unresolvable_excluded",
        "map_correct", "map_pct", "internal_correct", "internal_pct",
        "bam_correct", "bam_pct", "bamplacements_correct", "bamplacements_pct"],
    "t16_concordant_whole_proteins.tsv": ["assembly", "category", "mode", "proteins", "exact", "seq_equivalent",
                                          "alt_placement", "wrong", "missing", "wrong_contig", "pct_exact"],
}


def add(name, row):
    T.add(name, H[name], row)


def cause_label(found):
    order = ["clip5", "clip3", "ins", "unexplained"]
    f = [x for x in order if x in found]
    if len(f) == 1:
        return CAUSE[f[0]]
    return "combination: " + " + ".join(f)


def xclass(r, m):
    st = r["truth_state"]
    if st == "empty":
        return "not_evaluable"
    if st == "complete":
        return {"correct": "complete_exact", "partial": "incomplete", "incorrect": "incorrect",
                "no_result": "no_result"}[r[f"{m}_class"]]
    return {"matches_placed_part": "partial_exact", "subset_of_placed_part": "incomplete",
            "outside_placed_part": "incorrect", "-": "no_result"}[r[f"{m}_placed_part"]]


def loci(r):
    s = {"primary"} if r["bamplacements_class"] == "correct" else set()
    s |= {c for c, k in placement_entries(r) if k == "correct"}
    return s


def assembly(asm, root):
    tr, rt, rc = root / asm / "truth", root / asm / "results/tiles", root / asm / "results/concordant"
    Q = rows_of(rt / "tile_results.tsv.gz")
    S = json.load(open(rt / "summary.json"))
    CHECKS.append(f"{asm}: {len(Q)} tiles, {len({r['transcript_id'] for r in Q})} discordant transcripts")
    bad = sum(1 for r in Q for m in MODES if r[f"{m}_class"] == "correct" and r["truth_state"] != "complete")
    CHECKS.append(f"{asm}: tiles counted correct without a complete reference: {bad}")
    acc = [r for r in Q if scope_of(r) == "accepted"]
    ref = [r for r in Q if scope_of(r) == "refused"]
    byt = defaultdict(list)
    for r in Q:
        byt[r["transcript_id"]].append(r)
    ttype = {t: rs[0]["type"] for t, rs in byt.items()}

    # ---- T1: transcripts
    txs = rows_of(tr / "transcripts.tsv.gz")
    rtype = {r["transcript_id"]: r["type"] for r in rows_of(rt / "transcript_results.tsv.gz")}
    tot = len(txs)
    stc = Counter(r["status"] for r in txs)
    for s in sorted(stc, key=lambda s: (not s.startswith("concordant"), not s.startswith("discordant"), s)):
        add("t1_transcripts.tsv", [asm, s, "-", stc[s], pct(stc[s], tot)])
        if s == "discordant":
            disc = [r for r in txs if r["status"] == "discordant"]
            tc = Counter(rtype.get(r["transcript_id"], "?") for r in disc)
            for ty in TYPES:
                add("t1_transcripts.tsv", [asm, s, f"{ty} ({TYPES[ty]})", tc[ty], pct(tc[ty], tot, 3)])
            CHECKS.append(f"{asm}: discordant transcripts without a type: {tc.get('?', 0)}")
            for c, n in Counter(c for r in disc for c in r["classes"].split(",")).most_common():
                add("t1b_event_classes_overlapping.tsv", [asm, c, n, len(disc)])
            for c, n in Counter(r["classes"] for r in disc).most_common():
                add("t1c_event_class_combinations.tsv", [asm, c, n])
    add("t1_transcripts.tsv", [asm, "total", "-", tot, "100.00"])

    # ---- residues per transcript and mode
    res = {m: defaultdict(lambda: [0, 0]) for m in MODES}
    with opn(rt / "residue_results.tsv.gz") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for m in MODES:
                c = r[f"{m}_class"]
                if c != "not_evaluable":
                    x = res[m][r["transcript_id"]]
                    x[1] += 1
                    x[0] += c == "correct"

    # ---- T3: tiles
    ts, tsa, tsr = (Counter(r["truth_state"] for r in x) for x in (Q, acc, ref))
    rr = Counter(r["map_refused"] for r in ref)
    add("t3_query_distribution.tsv", [asm, len(byt), len(Q), len(acc), len(ref),
                                      ";".join(f"{k}:{v}" for k, v in rr.items()) or "-",
                                      ts["complete"], ts["partial"], ts["empty"], tsa["complete"], tsa["partial"],
                                      tsa["empty"], tsr["complete"], tsr["partial"], tsr["empty"]])

    # ---- T4 / T4b: strict accuracy and coverage; not evaluable tiles
    for m in MODES:
        for scope, qs in (("total", Q), ("accepted", acc)):
            ev = [r for r in qs if r["truth_state"] == "complete"]
            c = Counter(r[f"{m}_class"] for r in ev)
            seq = sum(1 for r in ev if r[f"{m}_class"] == "incorrect" and r[f"{m}_subtype"] == "seq_equivalent")
            ret = c["correct"] + c["partial"] + c["incorrect"]
            rpct = "-"
            if scope == "total":
                rpct = pct(sum(x[0] for x in res[m].values()), sum(x[1] for x in res[m].values()))
            add("t4_accuracy_coverage.tsv", [asm, m, scope, len(ev), c["correct"], c["partial"], c["incorrect"], seq,
                                             c["no_result"], pct(c["correct"], len(ev)), pct(ret, len(ev)),
                                             pct(c["correct"], ret), rpct])
        for state in ("empty", "partial"):
            qs = [r for r in Q if r["truth_state"] == state]
            wb = sum(1 for r in qs if returned(r, m))
            add("t4b_not_evaluable_returned.tsv", [asm, m, state, len(qs), wb, len(qs) - wb])

    # ---- T2: transcripts by type
    for m in MODES:
        for ty in list(TYPES) + ["all"]:
            sel = [t for t in byt if ty == "all" or ttype[t] == ty]
            n_ev = n_ok = n_eva = n_oka = 0
            for t in sel:
                ev = [r for r in byt[t] if r["truth_state"] == "complete"]
                eva = [r for r in ev if scope_of(r) == "accepted"]
                if ev:
                    n_ev += 1
                    n_ok += all(r[f"{m}_class"] == "correct" for r in ev)
                if eva:
                    n_eva += 1
                    n_oka += all(r[f"{m}_class"] == "correct" for r in eva)
            rc_ = sum(res[m][t][0] for t in sel)
            re_ = sum(res[m][t][1] for t in sel)
            add("t2_transcript_accuracy_by_type.tsv", [asm, m, ty, len(sel), n_ev, n_ok, pct(n_ok, n_ev, 1), n_eva,
                                                       n_oka, pct(n_oka, n_eva, 1), rc_, re_, pct(rc_, re_)])
    for ty in list(TYPES) + ["all"]:
        sel = [t for t in byt if ty == "all" or ttype[t] == ty]
        n_w = n_any = 0
        for t in sel:
            w = [r for r in byt[t] if r["truth_state"] == "complete" or r["placement_evaluable"] == "1"]
            if w:
                n_w += 1
                n_any += all(r["bamplacements_class"] == "correct" or r["placement_correct"] == "1" for r in w)
        add("t2_transcript_accuracy_by_type.tsv", [asm, "bamplacements+any_placement", ty, len(sel), n_w, n_any,
                                                   pct(n_any, n_w, 1), "-", "-", "-", "-", "-", "-"])

    # ---- T5: recovery of the tiles map refused
    for m in ("bam", "bamplacements"):
        cp = m == "bamplacements"
        for state in ("complete", "partial", "empty"):
            qs = [r for r in ref if r["truth_state"] == state]
            if not qs:
                continue
            cls = Counter(r[f"{m}_class"] for r in qs)
            comp = Counter(r[f"{m}_completeness"] for r in qs)
            stt = Counter(r[f"{m}_status"] for r in qs)
            add("t5_recovery_refused.tsv", [
                asm, m, state, len(qs), cls["correct"], cls["partial"], cls["incorrect"], cls["no_result"],
                cls["not_evaluable"], comp["complete"], comp["partial"], comp["unmapped"], comp["-"],
                stt.get("recovered", 0), stt.get("no_coordinates", 0),
                sum(1 for r in qs if r["placements"] != "-") if cp else "-",
                sum(1 for r in qs if r["placement_correct"] == "1") if cp else "-",
                sum(1 for r in qs if r["rescued_by_placement_only"] == "1") if cp else "-"])
    # ---- T5b: placements
    for scope, qs in (("total", Q), ("accepted", acc), ("refused", ref)):
        cc = Counter(k for r in qs for _, k in placement_entries(r))
        resc = Counter(r["bamplacements_class"] for r in qs if r["rescued_by_placement_only"] == "1")
        add("t5b_placements.tsv", [
            asm, "bamplacements", scope, len(qs), sum(1 for r in qs if r["placements"] != "-"), cc["correct"],
            cc["incorrect"], cc["partial"], cc["no_result"], cc["not_evaluable"],
            sum(1 for r in qs if r["bamplacements_class"] == "correct"),
            sum(1 for r in qs if r["bamplacements_class"] == "correct" or r["placement_correct"] == "1"), sum(resc.values()),
            ";".join(f"{k}:{n}" for k, n in sorted(resc.items())) or "-"])

    # ---- T8: partial reference, exact match with the available blocks
    part = [r for r in Q if r["truth_state"] == "partial"]
    for m in MODES:
        for scope in ("total", "accepted", "refused"):
            qs = [r for r in part if scope == "total" or scope_of(r) == scope]
            pp = Counter(r[f"{m}_placed_part"] for r in qs)
            exact = [r for r in qs if r[f"{m}_placed_part"] == "matches_placed_part"]
            miss_ok = sum(1 for r in exact if str(3 * (int(r["aa_end"]) - int(r["aa_start"]) + 1)
                                                  - npos(r["truth_blocks"])) == str(r[f"{m}_absent_nt"]))
            comp = Counter(r[f"{m}_completeness"] for r in exact)
            with_b = len(qs) - pp["-"]
            add("t8_partial_reference_available_blocks.tsv", [
                asm, m, scope, len(qs), with_b, pp["matches_placed_part"], pct(pp["matches_placed_part"], len(qs)),
                pct(pp["matches_placed_part"], with_b), pp["subset_of_placed_part"], pp["outside_placed_part"],
                pp["-"], miss_ok if m != "map" else "-",
                ";".join(f"{k}:{v}" for k, v in sorted(comp.items())) if m != "map" else "-"])

    # ---- T9 / T9b: causes of the unplaced reference bases (NCBI CIGAR)
    txd = {r["transcript_id"]: r for r in txs if r["status"] == "discordant"}
    evs = defaultdict(list)
    for e in rows_of(tr / "events.tsv.gz"):
        if e["kind"] in ("clip", "ins"):
            evs[e["transcript_id"]].append((e["kind"], int(e["mrna_start"]), int(e["mrna_end"])))
    unpl = defaultdict(dict)
    with opn(tr / "residues.tsv.gz") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = (int(r["g1"]), int(r["g2"]), int(r["g3"]))
            if 0 in g:
                unpl[r["transcript_id"]][int(r["residue"])] = g
    cz = {}
    for r in Q:
        if r["truth_state"] not in ("empty", "partial"):
            continue
        tid, off, found = r["transcript_id"], int(txd[r["transcript_id"]]["cds_offset"]), set()
        for res_ in range(int(r["aa_start"]), int(r["aa_end"]) + 1):
            g = unpl[tid].get(res_)
            if not g:
                continue
            for i, x in enumerate(g):
                if x:
                    continue
                p = off + 3 * (res_ - 1) + i + 1
                hit = None
                for k, s, e in evs[tid]:
                    if s <= p <= e:
                        hit = ("clip5" if s == 1 else "clip3") if k == "clip" else "ins"
                        break
                found.add(hit or "unexplained")
        cz[r["query_id"]] = cause_label(found)
    for state in ("empty", "partial"):
        qs = [r for r in Q if r["truth_state"] == state]
        c = Counter((cz[r["query_id"]], scope_of(r)) for r in qs)
        for lab in sorted({k[0] for k in c}):
            a, b = c[(lab, "accepted")], c[(lab, "refused")]
            add("t9_unplaced_reference_causes.tsv", [asm, state, lab, a, b, a + b, pct(a + b, len(qs))])
        add("t9_unplaced_reference_causes.tsv", [asm, state, "total", sum(v for (l, s), v in c.items() if s == "accepted"),
                                                 sum(v for (l, s), v in c.items() if s == "refused"), len(qs), "100.00"])
    emp = [r for r in Q if r["truth_state"] == "empty"]
    for lab in sorted({cz[r["query_id"]] for r in emp}):
        for scope in ("accepted", "refused"):
            qs = [r for r in emp if cz[r["query_id"]] == lab and scope_of(r) == scope]
            if qs:
                add("t9b_empty_reference_returned_blocks.tsv",
                    [asm, lab, scope, len(qs)] + [sum(1 for r in qs if returned(r, m)) for m in MODES])

    # ---- T10 / T10b: residue denominators
    for m in MODES:
        rcl, rr_ = S["residue_classes"][m], S["residue_not_evaluable_reasons"][m]
        tot_r = sum(rcl.values())
        evb = tot_r - rcl["not_evaluable"]
        add("t10_residue_denominators.tsv", [asm, m, tot_r, rr_.get("truth_not_fully_placed", 0),
                                             rr_.get("undecomposable_tiles_only", 0), evb, rcl["correct"],
                                             rcl["incorrect"], rcl["inconsistent"], rcl["no_result"],
                                             pct(rcl["correct"], evb)])
        cnt = Counter()
        for r in Q:
            nr = r[f"{m}_n_returned_nt"]
            if nr in ("0", "-", "") or r[f"{m}_class"] == "incorrect" and r[f"{m}_reason"] == "wrong_contig":
                continue
            n3 = 3 * (int(r["aa_end"]) - int(r["aa_start"]) + 1)
            ab = int(r[f"{m}_absent_nt"]) if str(r[f"{m}_absent_nt"]).isdigit() else 0
            if ab == 0 and int(nr) == n3:
                continue
            why = "absent_in_genome_nt>0" if ab else ("fewer nt than 3n" if int(nr) < n3 else "more nt than 3n")
            cnt[(r["truth_state"], why)] += 1
        for (stt, why), n in sorted(cnt.items()):
            add("t10b_undecomposable_tiles.tsv", [asm, m, stt, why, n])

    # ---- T11: placements with class partial
    for r in Q:
        for ctg, k in placement_entries(r):
            if k == "partial":
                add("t11_placement_partial.tsv", [asm, "bamplacements", r["query_id"], ctg, r["truth_state"],
                                             r["bamplacements_class"], scope_of(r)])

    # ---- T12: summary, four columns
    evq = [r for r in Q if r["truth_state"] == "complete"]
    for m in MODES:
        lab = LABEL[m]
        for scope in ("total", "accepted"):
            qs = [r for r in evq if scope == "total" or scope_of(r) == "accepted"]
            c = Counter(r[f"{m}_class"] for r in qs)
            ret = c["correct"] + c["partial"] + c["incorrect"]
            add("t12a_summary_accuracy.tsv", [asm, lab, m, scope, len(qs), c["correct"], c["partial"], c["incorrect"],
                                              c["no_result"], pct(c["correct"], len(qs)), pct(ret, len(qs)),
                                              pct(c["correct"], ret)])
        if m == "bamplacements":
            w = [r for r in Q if r["truth_state"] == "complete" or r["placement_evaluable"] == "1"]
            ok = sum(1 for r in w if r["any_placement_correct"] == "1")
            only = sum(1 for r in Q if r["rescued_by_placement_only"] == "1")
            add("t12a_summary_accuracy.tsv", [asm, "Placements (primary or placement)", m,
                                              "total, evaluable on the primary or on a placement", len(w), ok, "-", "-",
                                              "-", pct(ok, len(w)), "-", "-"])
            add("t12a_summary_accuracy.tsv", [asm, "Placements: placement only", m,
                                              "tiles not correct on the primary, correct on a placement", only, only,
                                              "-", "-", "-", "-", "-", "-"])
        rcl = S["residue_classes"][m]
        evb = sum(rcl.values()) - rcl["not_evaluable"]
        add("t12b_summary_residues.tsv", [asm, lab, m, evb, rcl["correct"], pct(rcl["correct"], evb)])
        for ty in list(TYPES) + ["all"]:
            n_ev = n_ok = 0
            for t, rs in byt.items():
                if ty != "all" and ttype[t] != ty:
                    continue
                e = [r for r in rs if r["truth_state"] == "complete"]
                if e:
                    n_ev += 1
                    n_ok += all(r[f"{m}_class"] == "correct" for r in e)
            add("t12c_summary_transcripts.tsv", [asm, lab, m, ty, n_ev, n_ok, pct(n_ok, n_ev, 1)])
        for state in ("partial", "empty"):
            qs = [r for r in Q if r["truth_state"] == state]
            wb = sum(1 for r in qs if returned(r, m))
            ex = sum(1 for r in qs if r[f"{m}_placed_part"] == "matches_placed_part")
            add("t12d_summary_not_evaluable.tsv", [asm, lab, m, state, len(qs), wb, ex if state == "partial" else "-"])

    # ---- T13: extended metric
    X = {m: {r["query_id"]: xclass(r, m) for r in Q} for m in MODES}
    for m in MODES:
        for r in Q:
            if r["truth_state"] == "complete" and (X[m][r["query_id"]] == "complete_exact") != (r[f"{m}_class"] == "correct"):
                raise SystemExit(f"inconsistent strict/extended class {asm} {m} {r['query_id']}")
    good = ("complete_exact", "partial_exact")
    t13a = {}
    for m in MODES:
        lab = LABEL[m]
        for scope in ("total", "accepted", "refused"):
            qs = [r for r in Q if scope == "total" or scope_of(r) == scope]
            c = Counter(X[m][r["query_id"]] for r in qs)
            ev = len(qs) - c["not_evaluable"]
            ok = c["complete_exact"] + c["partial_exact"]
            ret = ok + c["incomplete"] + c["incorrect"]
            sev = sum(1 for r in qs if r["truth_state"] == "complete")
            row = [asm, lab, m, scope, len(qs), c["not_evaluable"], ev, c["complete_exact"], c["partial_exact"],
                   c["incomplete"], c["incorrect"], c["no_result"], ok, pct(ok, ev), pct(ret, ev), pct(ok, ret),
                   sev, c["complete_exact"], pct(c["complete_exact"], sev)]
            add("t13a_extended_tile_accuracy.tsv", row)
            t13a[(m, scope)] = row
        for ty in list(TYPES) + ["all"]:
            n_x = ok_x = n_s = ok_s = n_xa = ok_xa = 0
            for t, rs in byt.items():
                if ty != "all" and ttype[t] != ty:
                    continue
                ex = [r for r in rs if r["truth_state"] != "empty"]
                if ex:
                    n_x += 1
                    ok_x += all(X[m][r["query_id"]] in good for r in ex)
                exa = [r for r in ex if scope_of(r) == "accepted"]
                if exa:
                    n_xa += 1
                    ok_xa += all(X[m][r["query_id"]] in good for r in exa)
                es = [r for r in rs if r["truth_state"] == "complete"]
                if es:
                    n_s += 1
                    ok_s += all(r[f"{m}_class"] == "correct" for r in es)
            add("t13b_extended_transcript_accuracy.tsv", [asm, lab, m, ty, n_x, ok_x, pct(ok_x, n_x, 1), n_xa, ok_xa,
                                                          pct(ok_xa, n_xa, 1), n_s, ok_s, pct(ok_s, n_s, 1)])
    m = "bamplacements"
    okq = lambda r: X[m][r["query_id"]] in good or r["placement_correct"] == "1"
    for ty in list(TYPES) + ["all"]:
        n_x = ok_x = n_xa = ok_xa = 0
        for t, rs in byt.items():
            if ty != "all" and ttype[t] != ty:
                continue
            ex = [r for r in rs if r["truth_state"] != "empty"]
            if ex:
                n_x += 1
                ok_x += all(okq(r) for r in ex)
            exa = [r for r in ex if scope_of(r) == "accepted"]
            if exa:
                n_xa += 1
                ok_xa += all(okq(r) for r in exa)
        add("t13b_extended_transcript_accuracy.tsv", [asm, "Placements (primary or placement)", m, ty, n_x, ok_x,
                                                      pct(ok_x, n_x, 1), n_xa, ok_xa, pct(ok_xa, n_xa, 1), "-", "-", "-"])
    for scope in ("total", "accepted", "refused"):
        qs = [r for r in Q if scope == "total" or scope_of(r) == scope]
        ev = [r for r in qs if r["truth_state"] != "empty"]
        prim_ok = sum(1 for r in ev if X[m][r["query_id"]] in good)
        only = [r for r in ev if X[m][r["query_id"]] not in good and r["placement_correct"] == "1"]
        any_ok = prim_ok + len(only)
        emp_ = [r for r in qs if r["truth_state"] == "empty"]
        emp_ok = [r for r in emp_ if r["placement_correct"] == "1"]
        emp_ev = [r for r in emp_ if r["placement_evaluable"] == "1"]
        add("t13c_placements_contribution.tsv", [
            asm, scope, len(qs), sum(1 for r in qs if r["placements"] != "-"), len(ev), prim_ok, pct(prim_ok, len(ev)),
            len(only), ";".join(f"{k}:{v}" for k, v in sorted(Counter(X[m][r["query_id"]] for r in only).items())) or "-",
            any_ok, pct(any_ok, len(ev)),
            sum(1 for r in ev if X[m][r["query_id"]] in good and r["placement_correct"] == "1"), len(emp_), len(emp_ev),
            len(emp_ok), len(ev) + len(emp_ev), any_ok + len(emp_ok), pct(any_ok + len(emp_ok), len(ev) + len(emp_ev))])
    for mm in MODES:
        a = t13a[(mm, "total")]
        add("t13d_strict_vs_extended.tsv", [asm, LABEL[mm], a[16], a[17], a[18], a[6], a[12], a[13],
                                            f"{float(a[13]) - float(a[18]):+.2f}"])

    # ---- T14: whole-transcript resolution, bamplacements (primary or placement loci)
    L = {t: [loci(r) for r in rs] for t, rs in byt.items()}
    St = {t: (all("primary" in s for s in ls), bool(set.intersection(*ls)), all(ls)) for t, ls in L.items()}
    for k in list(TYPES) + ["total"]:
        sel = [t for t in byt if k == "total" or ttype[t] == k]
        p = sum(St[t][0] for t in sel)
        s = sum(St[t][1] for t in sel)
        a = sum(St[t][2] for t in sel)
        add("t14a_tx_fully_resolved_by_type.tsv", [asm, k, len(sel), p, s - p, s, a - s, a, len(sel) - a])
    groups = {"partial_only": [], "empty_only": [], "partial_and_empty": []}
    for t, rs in byt.items():
        st = {r["truth_state"] for r in rs}
        if "partial" in st and "empty" in st:
            groups["partial_and_empty"].append(t)
        elif "partial" in st:
            groups["partial_only"].append(t)
        elif "empty" in st:
            groups["empty_only"].append(t)
    groups["total"] = groups["partial_only"] + groups["empty_only"] + groups["partial_and_empty"]
    for g, sel in groups.items():
        s = sum(St[t][1] for t in sel)
        a = sum(St[t][2] for t in sel)
        tc = Counter(ttype[t] for t in sel if St[t][2])
        add("t14b_tx_rescued_by_placements.tsv", [asm, g, len(sel), a, sum(1 for t in sel if St[t][1] and not St[t][0]),
                                              a - s, len(sel) - a] + [tc[x] for x in TYPES])
    grp = defaultdict(list)
    for t, rs in byt.items():
        e = [r for r in rs if r["truth_state"] == "empty"]
        if e:
            na = sum(scope_of(r) == "accepted" for r in e)
            grp["all_accepted" if na == len(e) else "all_refused" if na == 0 else "both"].append(t)
    grp["total"] = grp["all_accepted"] + grp["all_refused"] + grp["both"]
    for g in ("all_accepted", "all_refused", "both", "total"):
        sel = grp[g]
        ne = sum(1 for t in sel for r in byt[t] if r["truth_state"] == "empty")
        ne_ok = sum(1 for t in sel for r in byt[t] if r["truth_state"] == "empty" and loci(r))
        s = sum(St[t][1] for t in sel)
        a = sum(St[t][2] for t in sel)
        add("t14c_tx_by_not_evaluable_tiles.tsv", [asm, g, len(sel), ne, ne_ok, a, a - s, s, len(sel) - a])
    cu, ct = Counter(), defaultdict(set)
    for t, rs in byt.items():
        for r in rs:
            if not loci(r):
                cp = [k for _, k in placement_entries(r)]
                cps = "no_placement_row" if not cp else "placement_" + "/".join(sorted(set(cp)))
                st = r["truth_state"]
                k = (f"primary_complete_ref_{r['bamplacements_class']}" if st == "complete" else f"primary_{st}_ref") + "|" + cps
                cu[k] += 1
                ct[k].add(t)
    for k, v in sorted(cu.items(), key=lambda x: -x[1]):
        p, c = k.split("|")
        add("t14d_unresolved_tiles.tsv", [asm, p, c, v, len(ct[k])])

    # ---- T15: breakdown by discordance type (A1, A2, B, C)
    for ty in list(TYPES) + ["all"]:
        qs = [r for r in Q if ty == "all" or r["type"] == ty]
        n = len(qs)
        st = Counter(r["truth_state"] for r in qs)
        add("t15a_type_reference.tsv", [asm, ty, len({r["transcript_id"] for r in qs}), n,
                                        st["complete"], pct(st["complete"], n), st["partial"], pct(st["partial"], n),
                                        st["empty"], pct(st["empty"], n)])
        for scope in ("accepted", "refused"):
            q2 = [r for r in qs if scope_of(r) == scope]
            s2 = Counter(r["truth_state"] for r in q2)
            add("t15b_type_map_acceptance.tsv", [asm, ty, scope, len(q2), s2["complete"], s2["partial"], s2["empty"],
                                                 pct(s2["complete"], st["complete"])])
        for scope in ("accepted", "refused", "total"):
            q2 = [r for r in qs if r["truth_state"] == "complete" and (scope == "total" or scope_of(r) == scope)]
            row = [asm, ty, scope, len(q2)]
            for mm in MODES:
                k = sum(1 for r in q2 if r[f"{mm}_class"] == "correct")
                row += [k, pct(k, len(q2))]
            add("t15c_type_correct_by_mode.tsv", row)
        co = [r for r in qs if r["rescued_by_placement_only"] == "1"]
        an = [r for r in qs if r["any_placement_correct"] == "1"]
        cs = Counter(r["truth_state"] for r in co)
        add("t15d_type_placements.tsv", [asm, ty, n, sum(scope_of(r) == "accepted" for r in co),
                                     sum(scope_of(r) == "refused" for r in co), len(co), cs["complete"], cs["partial"],
                                     cs["empty"], sum(scope_of(r) == "accepted" for r in an),
                                     sum(scope_of(r) == "refused" for r in an), len(an), pct(len(an), n)])
        res_q = [r for r in qs if r["truth_state"] == "complete" or r["placement_evaluable"] == "1"]
        unres_n = n - len(res_q)
        m_ok = sum(1 for r in res_q if r["map_class"] == "correct")
        i_ok = sum(1 for r in res_q if r["internal_class"] == "correct")
        b_ok = sum(1 for r in res_q if r["bam_class"] == "correct")
        bp_ok = sum(1 for r in res_q if r["any_placement_correct"] == "1")
        add("t15e_resolvable_by_mode.tsv", [
            asm, ty, len(res_q), unres_n,
            m_ok, pct(m_ok, len(res_q)), i_ok, pct(i_ok, len(res_q)),
            b_ok, pct(b_ok, len(res_q)), bp_ok, pct(bp_ok, len(res_q))])

    # ---- T16: concordant transcripts, whole proteins
    for r in rows_of(rc / "summary_by_category.tsv"):
        add("t16_concordant_whole_proteins.tsv", [asm, r["category"], r["method"], r["n"], r["exact"],
                                                  r["seq_equivalent"], r["alt_placement"], r["wrong"], r["missing"],
                                                  r["wrong_contig"], pct(int(r["exact"]), int(r["n"]), 4)])


TITLES = [
    ("t1_transcripts.tsv", "T1. Transcripts by status and discordance type (types are exclusive)"),
    ("t1b_event_classes_overlapping.tsv", "T1b. CDS event classes of the discordant transcripts (overlapping)"),
    ("t1c_event_class_combinations.tsv", "T1c. Combinations of event classes (exclusive)"),
    ("t2_transcript_accuracy_by_type.tsv", "T2. Transcript-level accuracy by type and mode (strict), with residues"),
    ("t3_query_distribution.tsv", "T3. Tiles: accepted / refused by map and state of the reference"),
    ("t4_accuracy_coverage.tsv", "T4. Strict tile accuracy and coverage (tiles with a complete reference)"),
    ("t4b_not_evaluable_returned.tsv", "T4b. Not-evaluable tiles: did fastCDS return coordinates (never counted correct)"),
    ("t5_recovery_refused.tsv", "T5. Tiles refused by map: recovery by validate"),
    ("t5b_placements.tsv", "T5b. Alternative placements (bamplacements)"),
    ("t8_partial_reference_available_blocks.tsv", "T8. Partial reference: exact match with the available blocks (outside the strict metric)"),
    ("t9_unplaced_reference_causes.tsv", "T9. Empty and partial references: cause of the unplaced bases in NCBI's alignment"),
    ("t9b_empty_reference_returned_blocks.tsv", "T9b. Empty reference: tiles for which each mode returned blocks, by cause"),
    ("t10_residue_denominators.tsv", "T10. Residue denominators per mode"),
    ("t10b_undecomposable_tiles.tsv", "T10b. Tiles whose blocks cannot be split into codons, per mode"),
    ("t11_placement_partial.tsv", "T11. Placement results with class partial"),
    ("t12a_summary_accuracy.tsv", "T12a. Summary: strict tile accuracy and coverage (BAM and Placements include the recovery of refused tiles)"),
    ("t12b_summary_residues.tsv", "T12b. Summary: correct residues"),
    ("t12c_summary_transcripts.tsv", "T12c. Summary: transcripts with every evaluable tile correct, by type"),
    ("t12d_summary_not_evaluable.tsv", "T12d. Summary: not-evaluable tiles with returned blocks and exact match with the available part"),
    ("t13a_extended_tile_accuracy.tsv", "T13a. Extended metric (complementary; the strict metric is the main one): tile accuracy"),
    ("t13b_extended_transcript_accuracy.tsv", "T13b. Extended metric: transcripts with every evaluable tile correct, by type"),
    ("t13c_placements_contribution.tsv", "T13c. Contribution of alternative placements (bamplacements), extended metric"),
    ("t13d_strict_vs_extended.tsv", "T13d. Strict versus extended metric (all tiles)"),
    ("t14a_tx_fully_resolved_by_type.tsv", "T14a. Transcripts with every tile correct at some locus (bamplacements), by type"),
    ("t14b_tx_rescued_by_placements.tsv", "T14b. Transcripts with partial or empty primary references: resolution through placements"),
    ("t14c_tx_by_not_evaluable_tiles.tsv", "T14c. Transcripts with empty-reference tiles, by map status of those tiles"),
    ("t14d_unresolved_tiles.tsv", "T14d. Tiles not resolved at any locus, by cause"),
    ("t15a_type_reference.tsv", "T15a. By type: transcripts, tiles and state of the reference"),
    ("t15b_type_map_acceptance.tsv", "T15b. By type: tiles accepted and refused by map"),
    ("t15c_type_correct_by_mode.tsv", "T15c. By type: correct tiles (complete reference) per mode, accepted / refused / total"),
    ("t15d_type_placements.tsv", "T15d. By type: tiles correct only on a placement, and correct on the primary or a placement"),
    ("t15e_resolvable_by_mode.tsv", "T15e. Resolvable tiles (complete on primary chromosome or on a patch/alt locus; unresolvable tiles excluded)"),
    ("t16_concordant_whole_proteins.tsv", "T16. Concordant transcripts: whole-protein queries"),
]


def write_md(out):
    md = ["# fastCDS 2.5.0 genome-wide benchmark: accuracy tables", "",
          "Generated by `scripts/s6_tables.sh` (`scripts/lib/accuracy_tables.py`) from the evaluated results. "
          "Tiles of 20 aa with a step of 10 aa; strict metric unless stated. Each table is the TSV of the same name.",
          "", "Consistency checks (`checks.txt`):", ""] + [f"- {c}" for c in CHECKS] + [""]
    for f, title in TITLES:
        rows = [l.rstrip("\n").split("\t") for l in open(out / f)]
        md += [f"## {title}", "", f"`{f}`", "",
               "| " + " | ".join(rows[0]) + " |", "|" + "|".join("---" for _ in rows[0]) + "|"]
        md += ["| " + " | ".join(r) + " |" for r in rows[1:]] + [""]
    (out / "TABLES.md").write_text("\n".join(md))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--assemblies", default="grch38,grch37")
    a = ap.parse_args()
    for asm in a.assemblies.split(","):
        assembly(asm, a.data_root)
    for name in H:          # empty tables keep their header
        T.header.setdefault(name, H[name])
        T.t[name]           # noqa: B018  (creates the entry)
    T.write(a.out_dir)
    (a.out_dir / "checks.txt").write_text("\n".join(CHECKS) + "\n")
    write_md(a.out_dir)
    print("\n".join(CHECKS))
    print("tables written to", a.out_dir)


if __name__ == "__main__":
    main()
