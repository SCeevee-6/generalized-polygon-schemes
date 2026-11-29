"""Verify the common-point chart and its rank constraints in Ree–Tits."""
from collections import Counter
from itertools import combinations
from math import comb

import numpy as np

from line_exterior_rank import ROOT, echelon, folded_kernel_basis, octagon, rank_mod
from line_exterior_split import folded_layers


def chart(distances, lines, root):
    outer, inward, siblings = folded_layers(distances, lines, root)
    owner = dict(zip(siblings.ravel(), np.repeat(inward, 2)))
    return {r: {owner[p] for p in lines[r]} for r in outer}


def shared_splits(first, second):
    """Use only the two folded supports in their common line indexing."""
    a = second.keys() - first.keys()
    b = first.keys() - second.keys()
    common = first.keys() & second.keys()
    assert (len(a), len(b), len(common)) == (512, 512, 1536)
    edges = {(u, v) for v in b for u in first[v] & a}
    assert edges == {(u, v) for u in a for v in second[u] & b}
    assert len(edges) == 1024
    for r in common:
        assert first[r] - a == second[r] - b and len(first[r] - a) == 1
    assert len(set.union(*(first[r] - a for r in common))) == 192
    points = {}
    for r, columns in first.items():
        left = columns & a
        right = second[r] & b if r in common else {r}
        pairs = {(u, v) for u in left for v in right if (u, v) in edges}
        assert len(left) == len(pairs) == 2
        assert {u for u, v in pairs} == left and {v for u, v in pairs} == right
        points[r] = pairs
    return points


def check_pencil(distances, lines):
    center = lines[0, 0]
    roots = np.flatnonzero((lines == center).any(axis=1))
    charts = {root: chart(distances, lines, root) for root in roots}
    opposite = set(np.flatnonzero(distances[center] == 4))
    for i, j in combinations(roots, 2):
        first, second = charts[i], charts[j]
        for predicted in (shared_splits(first, second),
                          shared_splits(second, first)):
            for r, pairs in predicted.items():
                actual = {next(iter(set(lines[u]) & set(lines[v]))) for u, v in pairs}
                assert actual == opposite.intersection(lines[r])
    print("10 adjacent pairs, both directions: all shared fine incidences agree")


def traded_ranks(distances, lines, root, center, pair):
    outer, inward, siblings = folded_layers(distances, lines, root)
    siblings = siblings.copy()
    a, b = [np.flatnonzero(inward == g).item() for g in pair]
    siblings[[a, b], 1] = siblings[[b, a], 1]
    owner = np.full(len(distances), -1, dtype=int)
    owner[siblings] = np.arange(len(siblings))[:, None]
    table = owner[lines[outer]]
    rows = np.arange(len(outer))[:, None]
    folded = np.zeros((len(outer), 768), dtype=np.int16)
    folded[rows, table] = 1
    assert (folded.sum(axis=1) == 3).all()
    # Opposite points are the edge labels recovered by the adjacent chart.
    opposite = np.flatnonzero(distances[center] == 4)
    retained = np.flatnonzero(distances[center, siblings[:, 0]] == 3)
    partial = np.zeros((len(outer), len(opposite)), dtype=np.int16)
    r, j = np.nonzero(distances[center, lines[outer]] == 4)
    partial[r, np.searchsorted(opposite, lines[outer][r, j])] = 1
    assert np.all(partial.sum(axis=1) == 2)
    return rank_mod(folded), rank_mod(np.column_stack((partial, folded[:, retained])))


def check_shared_trades(distances, lines):
    center = lines[0, 0]
    roots = np.flatnonzero((lines == center).any(axis=1))
    neighbours = np.flatnonzero(distances[center] == 1)
    heights = np.sort(distances[center, lines], axis=1)
    branches = {root: [] for root in roots}
    ancestor = {}
    for g in np.flatnonzero((heights == [2, 3, 3]).all(axis=1)):
        parent = lines[g][distances[center, lines[g]] == 2].item()
        x = neighbours[distances[parent, neighbours] == 1].item()
        k, = (root for root in roots if x in lines[root])
        branches[k].append(g)
        ancestor[g] = x
    profiles = {}
    for root in roots:
        _, inward, siblings = folded_layers(distances, lines, root)
        depth = distances[lines[root]].min(axis=0)
        sector = distances[lines[root]].argmin(axis=0)
        basis = folded_kernel_basis(distances, depth, sector, siblings)
        incidence = chart(distances, lines, root)
        profiles[root] = dict(zip(inward, map(tuple, basis.T)))
        assert rank_mod(basis) == 5
        assert all(not np.any(np.sum([profiles[root][g] for g in cols], axis=0))
                   for cols in incidence.values())
    witness = None
    for i, j in combinations(roots, 2):
        counts = Counter()
        for k in branches.keys() - {i, j}:
            assert len(branches[k]) == 64
            for a, b in combinations(branches[k], 2):
                if any(profiles[r][a] != profiles[r][b] for r in (i, j)):
                    counts["full rank"] += 2
                elif ancestor[a] != ancestor[b]:
                    counts["partial rank"] += 2
                    if witness is None:
                        witness = (i, j, a, b)
                else:
                    counts["girth"] += 2
        assert counts == {"full rank": 9216, "partial rank": 1024, "girth": 1856}
    i, j, a, b = witness
    for root in (i, j):
        assert traded_ranks(distances, lines, root, center, (a, b)) == (763, 1272)
    print("shared trades per pair: 9216 full rank, 1024 partial rank, 1856 girth")
    print(f"roots {i},{j}, exchanged columns {a},{b}: ranks mod 101 are 763,1272 at each")


def check_ranks(distances, lines):
    outer, _, siblings = folded_layers(distances, lines, 0)
    depth = distances[lines[0]].min(axis=0)
    sector = distances[lines[0]].argmin(axis=0)
    a, b = siblings.T
    cosine = np.array([16, -8, 4, -2, 1])
    gram = (cosine[distances[np.ix_(a, a)]] + cosine[distances[np.ix_(b, b)]]
            - cosine[distances[np.ix_(a, b)]] - cosine[distances[np.ix_(b, a)]])
    _, pivots = echelon(gram)
    assert len(pivots) == 76
    witnesses = gram[pivots]
    remaining = np.arange(len(siblings))
    for _ in range(4):
        _, basis = echelon(witnesses[:, remaining])
        assert len(basis) == 76
        remaining = np.delete(remaining, basis)

    profile = folded_kernel_basis(distances, depth, sector, siblings)
    owner = np.full(len(distances), -1, dtype=int)
    owner[siblings] = np.arange(len(siblings))[:, None]
    rows = owner[lines[outer]]
    assert rank_mod(profile) == 5 and not profile[:, rows].sum(axis=2).any()
    equal = unequal = 0
    for s in range(3):
        use = sector[a] == s
        assert np.array_equal(sector[b] == s, use)
        assert rank_mod(witnesses[:, use]) == 72 and rank_mod(witnesses[:, ~use]) == 76
        _, counts = np.unique(profile[:, use].T, axis=0, return_counts=True)
        assert counts.tolist() == [64] * 4
        same = sum(comb(n, 2) for n in counts)
        equal += 2 * same
        unequal += 2 * (comb(use.sum(), 2) - same)
    assert (equal, unequal) == (48384, 147456)
    print("successive sector rank gains 256, 252, 184; four disjoint 76-column bases")
    print(f"same-sector re-pairings: {unequal} fail the rank test, {equal} pass")


if __name__ == "__main__":
    distances, lines = octagon(np.load(ROOT / "data/generators.npy"))
    check_pencil(distances, lines)
    check_ranks(distances, lines)
    check_shared_trades(distances, lines)
