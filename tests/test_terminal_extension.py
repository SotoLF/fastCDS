"""validate's own alignment at the 3' end of the exons: when a difference
leaves fewer than ANCHOR shared bases, the rest is aligned if that scores
above 0 (substitutions and indels explain the bases); otherwise, and for
genome-only bases at the very end, the bases stay unaligned (unplaced)."""

from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import run_mapping  # noqa: E402


def seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def other(base):
    return "C" if base != "C" else "G"


def placed(blocks):
    return {g for g0, _, n in blocks for g in range(g0, g0 + n)}


def test_substitution_near_the_end_is_aligned():
    """Two substituted bases 16 bases before the end of G: 14 shared bases
    after them, fewer than ANCHOR, so _resync finds no anchor. The rest is
    aligned: one substitution, every base of G placed."""
    G = seq(120, 1)
    s = len(G) - 16
    T = G[:s] + other(G[s]) + other(G[s + 1]) + G[s + 2:] + seq(30, 2)
    assert fv.ANCHOR > 14 and fv._resync(G, T, s, s) is None
    blocks, events = fv.align(G, T)
    assert placed(blocks) == set(range(len(G)))
    assert [(e.kind, e.g, e.n) for e in events] == [("sub", s, 2)]


def test_indel_near_the_end_is_aligned():
    """An mRNA insertion of 2 bases 15 bases before the end of G."""
    G = seq(120, 3)
    s = len(G) - 15
    T = G[:s] + "TT" + G[s:]
    if T[s:s + 2] == G[s:s + 2]:
        T = G[:s] + "GG" + G[s:]
    blocks, events = fv.align(G, T)
    assert placed(blocks) == set(range(len(G)))
    assert [(e.kind, e.n) for e in events if e.kind != "sub"] == [("ins", 2)]


def test_unrelated_tail_stays_unaligned():
    """The last 16 bases of G share nothing with the mRNA: aligning them
    scores below 0, so they stay unaligned (as before the extension)."""
    G = seq(120, 4)
    T = G[:104] + "".join(other(b) for b in G[104:]) + seq(10, 5)
    blocks, events = fv.align(G, T)
    assert placed(blocks) == set(range(104))
    assert events == []


def test_genome_only_bases_at_the_end_stay_unaligned():
    """After the extension, genome-only bases at the end of G are not a
    deletion: they stay unaligned, with no event."""
    G = seq(160, 6)
    s = 100
    tail = G[s + 1:s + 20] + other(G[s + 20]) + G[s + 21:s + 40]
    G = G[:s] + G[s] + G[s + 1:s + 40] + "AAAAAAAAAAAA"
    T = G[:s] + other(G[s]) + tail + "CGCGCGCGCGCGCGCG"
    blocks, events = fv.align(G, T)
    assert placed(blocks) == set(range(s + 40))
    assert all(e.kind == "sub" for e in events)
    assert [e.g for e in events] == [s, s + 20]


def test_large_tail_is_bounded():
    """Only the first g + g * match / -gap_extend bases of the rest of the
    mRNA can take part in an alignment that scores above 0: a long mRNA
    tail does not change the result."""
    G = seq(120, 7)
    s = len(G) - 16
    T = G[:s] + other(G[s]) + G[s + 1:]
    short = fv.align(G, T + seq(20, 8))
    long_ = fv.align(G, T + seq(50_000, 8))
    assert short[0] == long_[0]
    assert [(e.kind, e.g, e.t, e.n) for e in short[1]] == [(e.kind, e.g, e.t, e.n) for e in long_[1]]


def test_cds_end_with_a_substitution_is_placed(binary, tmp_path):
    """One exon 10-120, CDS 40-114 (mRNA 30-104). The mRNA differs from the
    genome in 2 coding bases 16 bases before the end of the exon: the END
    domain keeps its coordinates and the CDS is wholly compared."""
    cds = "ATG" + "".join(tv.CODONS + tv.CODONS[:4])
    gtf, fa = tv.build(tmp_path, chrom="chrU", strand="+", exons=[(10, 120)],
                       cds=[(40, 114)], cds_seq=cds)
    ex = tv.genome_seq(fa)[9:120]
    mrna = ex[:95] + other(ex[95]) + other(ex[96]) + ex[97:]
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t2\t10\tFRONT\nENSPT\t20\t25\tEND\n", out)
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), "--proteins",
                        tv.protein_fasta(tmp_path, fv.translate(mrna[30:105])))
    tx = tx[0]
    assert (tx["genome_vs_mrna"], tx["cds_unaligned_nt"]) == ("cds_substitution", "0")
    assert tx["mrna_vs_protein"] == "ok"
    end = adj["END"]
    assert (end["coordinate_status"], end["validate_completeness"]) == ("unchanged", "complete")
    assert (end["original_blocks"], end["corrected_blocks"]) == ("97-114", "97-114")
    assert end["unresolved_aa_positions"] == "NA"
