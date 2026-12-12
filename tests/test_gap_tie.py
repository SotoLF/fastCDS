"""validate's own alignment and short annotated gaps: after the rule that moves
a genome-only stretch onto a gap of its length when that gives the same
sequence, a placement that differs in sequence goes onto the gap only when
the mRNA aligns there with no more mismatches (a tie the annotation
decides); a better alignment elsewhere is never overruled."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402

P = "ATGGCTCGTAAAGATTGTTGGAAACAGGAA"
R = "GGTCATATTCTGAAGATGTTTCCTTCTACT"
W = "AGATTTTCATA"      # genome: 4 of these 11 bases are not in the mRNA
WS = "TTATGCA"         # mRNA
G, T = P + W + R, P + WS + R
GAP = set(range(len(P), len(P) + 4))        # annotated 4-nt gap at the start of W


def aligned():
    blocks, events = fv.align(G, T)
    return blocks, events


def dels(events):
    return [(e.g, e.n) for e in events if e.kind == "del"]


def mismatched(blocks):
    return sum(G[g0 + k] != T[t0 + k] for g0, t0, n in blocks for k in range(n))


def test_tie_goes_to_the_annotated_gap():
    blocks, events = aligned()
    assert dels(events) == [(36, 4)]            # align(): 3'-most of the tied placements
    before = mismatched(blocks)
    fv._snap_deletions_to_gaps(G, blocks, events, GAP)      # same-sequence rule: no change
    assert dels(events) == [(36, 4)]
    fv._snap_deletions_to_gaps(G, blocks, events, GAP, T)
    assert dels(events) == [(30, 4)]
    assert mismatched(blocks) == before == 4                # a tie, not a better alignment
    placed = {g0 + k for g0, _, n in blocks for k in range(n)}
    assert placed == set(range(len(G))) - GAP
    subs = [(e.g, e.n) for e in events if e.kind == "sub"]
    assert sum(n for _, n in subs) == 4 and all(G[g] != T[t] for g0, t0, n in blocks
                                                 for g, t in zip(range(g0, g0 + n), range(t0, t0 + n))
                                                 if any(s <= g < s + m for s, m in subs))


def test_a_better_alignment_is_not_moved():
    """A gap of the same length where the mRNA aligns worse: kept where it is."""
    blocks, events = aligned()
    gap = set(range(45, 49))
    fv._snap_deletions_to_gaps(G, blocks, events, gap, T)
    assert dels(events) == [(36, 4)]


def test_a_deletion_on_a_gap_stays():
    """Already on a gap of its length: not moved to another gap nearby."""
    blocks, events = aligned()
    fv._snap_deletions_to_gaps(G, blocks, events, GAP, T)
    assert dels(events) == [(30, 4)]
    fv._snap_deletions_to_gaps(G, blocks, events, GAP | set(range(36, 40)), T)
    assert dels(events) == [(30, 4)]


def test_an_occupied_gap_is_not_taken():
    """A gap that holds another deletion is not a destination."""
    blocks, events = aligned()
    other = fv.Event("del", 30, 30, 4)
    events = [other] + events
    fv._snap_deletions_to_gaps(G, blocks, events, GAP, T)
    assert dels(events) == [(30, 4), (36, 4)]


def test_same_sequence_rule_comes_first():
    """When the existing rule resolves the case (same sequence), the result
    is the same with or without the mRNA."""
    g, t = P + "CTGCAG" * 2 + R, P + "CTGCAG" + R
    blocks, events = fv.align(g, t)
    assert dels(events) == [(36, 6)]                 # 3'-most copy of the motif
    b2, e2 = fv.align(g, t)
    gap = set(range(30, 36))
    fv._snap_deletions_to_gaps(g, blocks, events, gap)
    fv._snap_deletions_to_gaps(g, b2, e2, gap, t)
    assert dels(events) == dels(e2) == [(30, 6)]
    assert blocks == b2
