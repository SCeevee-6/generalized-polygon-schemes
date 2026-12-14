"""Five forks suffice. Run with PYTHONPATH=thin from the pinned branch."""
from itertools import combinations, permutations

import numpy as np
from failed_pair_types import completions
from grid_path_closure import LineConstraints, extend_paths
from theta_profiles import LINES, MIDDLE, seed_distances


def check():
    constraints = LineConstraints()
    seed = (1 << seed_distances()).astype(np.uint8)
    base, lines, _ = extend_paths(seed, LINES, list(combinations(MIDDLE, 2)))
    assert len(base) == 36
    metrics = list(completions(constraints, base, lines))
    assert len(metrics) == 33
    assert sum(metric[5,34] == 1 for metric in metrics) == 1
    for omit in range(6):
        # Use the same point slots as thin/trace_upper_bound.py. Remove
        # one shared line completely, retaining its two connector slots.
        augmented = list(lines)
        neighbor = {}
        for arm in range(3):
            for side, offset in enumerate((4, 6)):
                tip = 7*arm + offset
                first = 36 + 2*len(neighbor)
                if 2*arm + side != omit:
                    augmented.append((tip, first, first + 1))
                neighbor[tip] = dict(zip(sorted({0,1,2} - {arm}), (first, first + 1)))
        for k, (i, j) in enumerate(permutations(range(3), 2)):
            augmented.append((neighbor[7*i+4][j], neighbor[7*j+6][i], 48+k))
        failed = centered = 0
        for metric in metrics:
            masks = np.full((54,54), 31, dtype=np.uint8)
            np.fill_diagonal(masks, 1)
            masks[:36,:36] = 1 << metric
            possible = constraints.propagate(masks, augmented)
            if metric[5,34] == 1:
                assert possible
                centered += 1
            else:
                assert not possible, (omit, metric)
                failed += 1
        assert (failed,centered) == (32,1)
        print("Omitted slot",omit,"rejected",failed,"centered control",centered)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
