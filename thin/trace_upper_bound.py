"""Check the two finite steps in the apartment upper-bound criterion."""
from itertools import combinations, permutations, product

import numpy as np

from failed_pair_types import completions
from grid_path_closure import LineConstraints, extend_paths
from theta_profiles import LINES, MIDDLE, seed_distances


def check_factorizations():
    """A partition of K5 into five matchings, each missing its index."""
    points = range(5)
    choices = []
    for k in points:
        a, b, c, d = sorted(set(points) - {k})
        choices.append([((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))])

    def midpoint_property(schedule, labels):
        return all((labels[i] + labels[j] - 2 * labels[k]) % 5 == 0
                   for k, pairs in enumerate(schedule) for i, j in pairs)

    count = 0
    for schedule in product(*choices):
        if len(set().union(*schedule)) != 10:
            continue
        count += 1
        assert any(midpoint_property(schedule, labels) for labels in permutations(points))
    assert count == 6
    for p in permutations(points):
        if all((p[i] + p[j] - 2 * p[(3 * (i + j)) % 5]) % 5 == 0
               for i, j in combinations(points, 2)):
            assert all((p[i] - p[0] - i * (p[1] - p[0])) % 5 == 0 for i in points)
    print(count, "partitions, all affine up to labeling")


def check_forks():
    """Attach the six cross paths with both end lines shared at each tip."""
    constraints = LineConstraints()
    seed = (1 << seed_distances()).astype(np.uint8)
    base, lines, _ = extend_paths(seed, LINES, list(combinations(MIDDLE, 2)))
    assert len(base) == 36
    full_lines = list(lines)
    neighbor = {}
    for i in range(3):
        for offset in (4, 6):
            tip = 7 * i + offset
            first = 36 + 2 * len(neighbor)
            full_lines.append((tip, first, first + 1))
            neighbor[tip] = dict(zip(sorted({0, 1, 2} - {i}), (first, first + 1)))
    for k, (i, j) in enumerate(permutations(range(3), 2)):
        full_lines.append((neighbor[7 * i + 4][j], neighbor[7 * j + 6][i], 48 + k))

    failed = centered = 0
    for metric in completions(constraints, base, lines):
        # 34 is the spare on the middle of the path joining tips 12 and 19.
        masks = np.full((54, 54), 31, dtype=np.uint8)
        np.fill_diagonal(masks, 1)
        masks[:36, :36] = 1 << metric
        possible = constraints.propagate(masks, full_lines)
        if metric[5, 34] == 1:
            assert possible
            centered += 1
        else:
            assert not possible
            failed += 1
    assert (failed, centered) == (32, 1)
    print(failed, "failed metrics incompatible with all six forks,", centered, "centered control")


if __name__ == "__main__":
    check_factorizations()
    check_forks()
