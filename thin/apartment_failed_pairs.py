"""Check a joint partial metric for all four opposite-line pairs in an apartment."""
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path

import numpy as np

from failed_pair_types import shell_bounds
from grid_directions import psd_rank
from grid_geodesics import check_geodesics
from grid_path_closure import LineConstraints
from opposite_link_surfaces import failed_metrics


def diagram():
    # Corner j belongs to apartment lines j and j+1. Point 8+j is unused on line j.
    lines = [((i-1) % 8, i, 8+i) for i in range(8)]
    cross = []
    for i in range(4):
        left, right, u, t, v = range(16+5*i, 21+5*i)
        cross.append([8+i, left, right, 12+i, u, t, v])
        lines.extend(((8+i, left, u), (left, right, t), (right, 12+i, v)))

    def arm(i, step):
        start = i if step == 1 else i-1
        corners = [(start+step*j) % 8 for j in range(4)]
        spares = [8+(i+step*j) % 8 for j in (1, 2, 3)]
        return corners + spares

    slots = []
    for i in range(4):
        named = arm(i, 1) + arm(i, -1) + cross[i]
        a, b, c = named[5], named[12], named[19]
        opposite = cross[(i+2) % 4]
        if opposite[0] != a:
            opposite = [opposite[j] for j in (3, 2, 1, 0, 6, 5, 4)]
        assert (opposite[0], opposite[3]) == (a, b)
        named.extend(opposite[j] for j in (1, 2, 4, 5, 6))
        for j, endpoint in enumerate((a, b)):
            left, right, x, y, z = range(36+10*i+5*j, 41+10*i+5*j)
            lines.extend(((endpoint, left, x), (left, right, y), (right, c, z)))
            named.extend((left, right, x, y, z))
        slots.append(named)
    return np.asarray(slots), np.asarray(lines)


def main():
    slots, lines = diagram()
    digits = Path(__file__).with_suffix(".txt").read_text().strip()
    distance = np.zeros((76, 76), dtype=np.int64)
    assert len(digits) == 76*75//2
    for (a, b), digit in zip(combinations(range(76), 2), digits):
        distance[a, b] = distance[b, a] = int(digit)
        assert 1 <= int(digit) <= 4
    assert len(lines) == 44
    metrics = failed_metrics(LineConstraints())
    for named in slots:
        m = distance[np.ix_(named, named)]
        assert any(np.array_equal(m, candidate) for candidate in metrics)
        assert tuple(m[[19, 12, 5], [24, 29, 34]]) == (3, 3, 3)
    for line in lines:
        heights = np.sort(distance[:, line], axis=1)
        assert np.all(heights[:, 0]+1 == heights[:, 1])
        assert np.all(heights[:, 1] == heights[:, 2])
    for x in range(76):
        inward = sum((distance[:, line].min(axis=1) < distance[:, x]).astype(int)
                     for line in lines if x in line)
        assert ((distance[:, x] == 4) | (inward <= 1)).all()
    shell_bounds(distance, lines)
    check_geodesics(distance, lines)
    ranks = []
    for e, multiplicity in ((-5, 78), (-3, 675), (1, 650), (5, 351)):
        cos = [Fraction(1), Fraction(e, 10)]
        for _ in range(3):
            cos.append(((e-1)*cos[-1]-cos[-2])/8)
        scale = lcm(*(v.denominator for v in cos))
        rank = psd_rank(np.array([int(v*scale) for v in cos])[distance])
        assert rank <= multiplicity
        ranks.append(rank)
    print("four 18-cycle pairs on one apartment;", len(distance), "points;", len(lines),
          "lines; cosine ranks", ranks)


if __name__ == "__main__":
    main()
