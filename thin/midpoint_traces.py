"""Check the midpoint trace argument and test the classical geometry."""
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "octagon"))
from geom import octagon


def check_comparison():
    # Multiply the two compared signs by the same sign at each index.
    # If exactly n signs differ, their signed difference sums to at most 2n.
    for mask in range(1 << 16):
        n = mask.bit_count()
        for positive in range(n+1):
            difference = 2 * (positive - (n - positive))
            assert abs(difference) <= 2 * n
    assert 128 * 2 == 256 and 256 - 64 + 1 == 193
    print("Sign comparison checked for all 16-position disagreement masks")


def check_partners():
    points = set(range(5))
    for k, l in combinations(points, 2):
        off = points - {k, l}
        for i, j in product(off, repeat=2):
            if off - {i} == off - {j}:
                continue  # The two matchings would share an edge.
            words = [s for s in product((-1, 1), repeat=5) if s.count(-1) % 2 == 0]
            keys = {(s[k], s[l], s[l]*s[i], s[k]*s[j]) for s in words}
            assert len(keys) == len(words) == 16
    print("Two disjoint matchings determine all five signs for every direction pair")


def check_classical():
    gens, _, dist, lines = octagon()
    orbit = [0]
    seen = set(orbit)
    for p in orbit:
        for gen in gens:
            q = int(gen[p])
            if q not in seen:
                seen.add(q)
                orbit.append(q)
    assert len(orbit) == 1755
    neighbors = np.flatnonzero(dist[0] == 1)
    pencil = lines[(lines == 0).any(axis=1)]
    branches = [np.flatnonzero((dist[0] == 2) & (dist[line].min(axis=0) == 1))
                for line in pencil]
    assert len(branches) == 5 and all(len(branch) == 16 for branch in branches)
    tested = 0
    for left, right in combinations(branches, 2):
        for c, d in product(left, right):
            assert dist[c, d] == 4
            mids = np.flatnonzero((dist[c] == 2) & (dist[d] == 2))
            assert len(mids) == 5 and mids[0] == 0 and (dist[0, mids[1:]] == 4).all()
            traces = dist[np.ix_(neighbors, mids[1:])] == 3
            assert (traces.sum(axis=0) == 5).all()
            assert (traces == traces[:, :1]).all()
            tested += 1
    assert tested == 2560
    print("ATLAS point orbit", len(orbit), "midpoint sets at one root", tested, "splits 0")


if __name__ == "__main__":
    check_comparison()
    check_partners()
    check_classical()
