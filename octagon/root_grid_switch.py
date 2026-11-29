"""A root with 2,048 distinct middle triples, and the exact girth cost.

The switch re-pairs depth-five points below their old depth-three parents.
Two independent counts find the resulting 14-cycles.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import bmat, csr_matrix

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "flags"))
from o2_build import octagon


def prefixes(lines, root_distance, sector, outer_ids):
    """For every sector and depth, give the ancestor of each exterior line."""
    n = len(root_distance)
    parent = np.full(n+len(lines), -1, dtype=int)
    for j, line in enumerate(lines):
        if j == 0 or j in outer_ids:
            continue
        depth = root_distance[line]
        p, = line[depth == depth.min()]
        parent[n+j] = p
        parent[line[line != p]] = n+j
    outer = np.array(sorted(outer_ids))
    leaves = lines[outer]
    ids = np.take_along_axis(leaves, np.argsort(sector[leaves], axis=1), axis=1).T
    assert np.array_equal(sector[ids], np.broadcast_to(np.arange(3)[:, None], ids.shape))
    depths = {8: np.broadcast_to(n+outer, ids.shape), 7: ids}
    for h in range(6, 0, -1):
        depths[h] = parent[depths[h+1]]
        assert (depths[h] >= 0).all()
    return depths


def check_two_line_cycles(prefix):
    # Two paths via different sectors have total length below 16 exactly
    # when the sum of their shared-prefix depths is at least nine.
    for a, b in combinations(range(3), 2):
        for h in range(1, 9):
            pairs = np.stack((prefix[h][a], prefix[9-h][b]), axis=1)
            assert len(np.unique(pairs, axis=0)) == 2048


def repair_pairs(lines, point_depth, sector, pd):
    depths = np.sort(point_depth[lines], axis=1)
    middles = np.flatnonzero((depths == [1, 2, 2]).all(axis=1))
    by_sector = [middles[sector[lines[middles, 0]] == i] for i in range(3)]
    children = [np.array([line[point_depth[line] == 2] for line in lines[ms]])
                for ms in by_sector]
    # A child's signature records its actual distances to both other sectors.
    signatures = pd[np.ix_(children[0].ravel(), np.r_[children[1].ravel(), children[2].ravel()])]
    permutation = np.arange(len(pd))
    unused = set(range(32))
    while unused:
        i = min(unused)
        unused.remove(i)
        matches = [(j, k) for j in unused for k in (0, 1)
                   if np.array_equal(signatures[2*i], signatures[2*j+k])]
        (j, k), = matches
        unused.remove(j)
        left, right = lines[by_sector[0][[i, j]]]
        assert np.array_equal(left[point_depth[left] == 1], right[point_depth[right] == 1])
        p, q = children[0][i, 0], children[0][j, k]
        permutation[p], permutation[q] = q, p
    changed = lines.copy()
    changed[by_sector[0]] = permutation[lines[by_sector[0]]]
    return changed, children


def short_cycles(lines, n):
    incidence = csr_matrix((np.ones(lines.size, dtype=np.int32),
                            (lines.ravel(), np.repeat(np.arange(len(lines)), 3))),
                           shape=(n, len(lines)))
    assert np.all(incidence.getnnz(axis=1) == 5) and np.all(incidence.getnnz(axis=0) == 3)
    graph = bmat([[None, incidence], [incidence.T, None]], format="csr")
    degree = np.diff(graph.indptr)[:, None]
    total = 0
    for start in range(0, graph.shape[0], 64):
        sources = np.arange(start, min(start+64, graph.shape[0]))
        last = np.zeros((graph.shape[0], len(sources)), dtype=np.int32)
        last[sources, np.arange(len(sources))] = 1
        cur = graph @ last
        for length in range(2, 8):
            walks = graph @ cur - (degree-int(length != 2))*last
            if length <= 6:
                assert walks.max() <= 1
            else:
                total += int((walks*(walks-1)//2).sum())
            last, cur = cur, walks
    assert total % 14 == 0
    return total // 14


def main():
    pd, lines = octagon(np.load(ROOT / "data/generators.npy"))
    point_depth = pd[lines[0]].min(axis=0)
    sector = pd[lines[0]].argmin(axis=0)
    outer = set(np.flatnonzero((point_depth[lines] == 3).all(axis=1)))
    assert len(outer) == 2048
    changed, children = repair_pairs(lines, point_depth, sector, pd)
    original = prefixes(lines, point_depth, sector, outer)
    modified = prefixes(changed, point_depth, sector, outer)
    for h in (1, 2, 3, 5, 6, 7, 8):
        assert np.array_equal(original[h], modified[h])
    for pref in (original, modified):
        check_two_line_cycles(pref)
    assert Counter(Counter(map(tuple, original[4].T)).values()) == {2: 1024}
    assert Counter(Counter(map(tuple, modified[4].T)).values()) == {1: 2048}
    for i, j in combinations(range(3), 2):
        def cross_pairs(pref):
            return Counter(zip(pref[5][i], pref[5][j]))
        assert cross_pairs(original) == cross_pairs(modified)

    old = {tuple(sorted(pair)) for part in children for pair in part}
    new = {tuple(sorted(line[point_depth[line] == 2])) for line in changed
           if sorted(point_depth[line]) == [1, 2, 2]}
    assert len(old-new) == len(new-old) == 32
    count = short_cycles(changed, len(pd))
    assert count == 256*len(new-old) == 8192
    print("middle triples: 1024 doubled -> 2048 single")
    print("all two-sector complementary prefixes bijective; all depth-five cross pairs preserved")
    print("32 broken sibling pairs; girth 14;", count, "cycles of length 14")


if __name__ == "__main__":
    main()
