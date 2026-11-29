"""Find grids exposed by one inward line, using only the line exterior.

Input to grid_obstructions is an array of triples on consecutively numbered
leaves. The procedure never reads the missing sibling matching or the metric of
the ambient octagon.
"""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "flags"))
from o2_build import octagon


def grid_obstructions(lines):
    npoints, nlines = int(lines.max()) + 1, len(lines)
    incidence = csr_matrix((np.ones(lines.size, dtype=np.int16),
                            (lines.ravel(), np.repeat(np.arange(nlines), 3))),
                           shape=(npoints, nlines))
    assert lines.shape == (2048, 3) and npoints == 1536
    assert np.all(np.diff(incidence.indptr) == 4)
    leaf_distance = shortest_path(incidence @ incidence.T, unweighted=True)
    far = leaf_distance >= 7
    line_distance = shortest_path(incidence.T @ incidence, unweighted=True)

    # At line distance two, record the point slot on the first end line.
    slot = np.full((nlines, nlines), -1, dtype=np.int8)
    through = [[] for _ in range(npoints)]
    for i, line in enumerate(lines):
        for pos, p in enumerate(line):
            through[p].append((i, pos))
    for k, line in enumerate(lines):
        for p, q in combinations(line, 2):
            for a, u in through[p]:
                for b, v in through[q]:
                    if a != k and b != k:
                        assert slot[a, b] == -1 and a != b
                        slot[a, b], slot[b, a] = u, v
    near = slot >= 0
    assert np.array_equal(near, line_distance == 2)
    neighbors = [set(np.flatnonzero(row)) for row in near]
    adjacency = csr_matrix(near.astype(np.int16))
    common = (adjacency @ adjacency.T).toarray()
    starts = np.transpose(np.nonzero(np.triu((line_distance == 4) & (common == 3), 1)))

    # A full grid is read eighteen times (six pairs, three omissions), a new grid twice.
    visible = 0
    marks = Counter()
    for a, b in starts:
        cols = tuple(neighbors[a] & neighbors[b])
        assert len(cols) == 3
        for i, z in enumerate(cols):
            c, d = cols[i-1], cols[i-2]
            assert line_distance[c, d] == 4
            for r in (neighbors[c] & neighbors[d]) - {a, b}:
                if near[r, z]:
                    visible += 1
                    continue
                assert slot[r, c] != slot[r, d] and slot[z, a] != slot[z, b]
                p = int(lines[r, 3-int(slot[r, c])-int(slot[r, d])])
                q = int(lines[z, 3-int(slot[z, a])-int(slot[z, b])])
                if far[p, q]:
                    marks[tuple(sorted((p, q)))] += 1
    assert visible % 18 == 0 and all(value % 2 == 0 for value in marks.values())
    return far, visible // 18, {key: value // 2 for key, value in marks.items()}


def main():
    gens = np.load(ROOT / "data/generators.npy")
    pd, lines = octagon(gens)
    # Check transitivity on root lines before interpreting the single-root count.
    index = {tuple(line): i for i, line in enumerate(lines)}
    orbit = [0]
    seen = {0}
    for i in orbit:
        for g in gens:
            j = index[tuple(sorted(g[lines[i]]))]
            if j not in seen:
                orbit.append(j)
                seen.add(j)
    assert len(orbit) == 2925
    height = pd[lines[0]].min(axis=0)
    leaves = np.flatnonzero(height == 3)
    exterior = lines[(height[lines] == 3).all(axis=1)]
    far, visible, marks = grid_obstructions(np.searchsorted(leaves, exterior))
    # Only here compare against the deleted layer in the source.
    deleted = lines[(np.sort(height[lines], axis=1) == [2, 3, 3]).all(axis=1)]
    truth = {tuple(np.searchsorted(leaves, l[height[l] == 3])) for l in deleted}
    candidates = set(zip(*np.nonzero(np.triu(far, 1))))
    assert len(truth) == 768 and candidates == set(marks) == truth
    assert visible == 0 and Counter(marks.values()) == {48: 768}
    print("line orbit", len(orbit), "visible grids", visible)
    print("far pairs", len(candidates), "marked pairs", len(marks),
          "grids per pair", Counter(marks.values()), "total", sum(marks.values()))


if __name__ == "__main__":
    main()
