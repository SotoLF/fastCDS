"""Tiling rule shared by the truth builder and the evaluator.

Tiles start at residue 1 and every `stride` residues after that; each tile
covers `window` residues, truncated at the protein length L. Tiling stops
after the first tile that reaches L, so the C-terminal residues are always
covered and no tile lies entirely inside another one at the end:

    L=45, window=20, stride=10:  1-20, 11-30, 21-40, 31-45
    L=40, window=20, stride=10:  1-20, 11-30, 21-40
    L=15, window=20, stride=10:  1-15
    window=10, stride=10 gives exactly the original benchmark tiles
    (1-10, 11-20, ..., last tile truncated at L).
"""


def tiles(L, window, stride):
    out = []
    s = 1
    while s <= L:
        e = min(L, s + window - 1)
        out.append((s, e))
        if e == L:
            break
        s += stride
    return out


if __name__ == "__main__":
    assert tiles(45, 20, 10) == [(1, 20), (11, 30), (21, 40), (31, 45)]
    assert tiles(40, 20, 10) == [(1, 20), (11, 30), (21, 40)]
    assert tiles(41, 20, 10) == [(1, 20), (11, 30), (21, 40), (31, 41)]
    assert tiles(15, 20, 10) == [(1, 15)]
    assert tiles(25, 10, 10) == [(1, 10), (11, 20), (21, 25)]
    assert tiles(30, 10, 10) == [(1, 10), (11, 20), (21, 30)]
    print("tiling self-test ok")
