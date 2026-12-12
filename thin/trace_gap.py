"""Finite checks for the trace gap. Uses only the Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


PAIRS = list(combinations(range(5), 2))
EDGES = [(a, b, 10 - sum(i) - sum(j))
         for a, i in enumerate(PAIRS) for b, j in enumerate(PAIRS)
         if a < b and set(i).isdisjoint(j)]


def check_petersen():
    """Weights in units of 1/64. Each edge is a matching of four directions."""
    assert len(EDGES) == 15
    totals = Counter()
    for mask in range(1, 1 << 15):
        edges = [e for i, e in enumerate(EDGES) if mask >> i & 1]
        degree = Counter(a for a, b, k in edges) + Counter(b for a, b, k in edges)
        if min(degree.values()) == 1:
            continue
        colors = Counter(k for a, b, k in edges)
        assert len(colors) >= 3
        totals[len(edges)] += 1
        if len(edges) <= 6:
            assert all(d == 2 for d in degree.values())
            # The Petersen graph has girth five, so these are single cycles.
            if len(edges) == 5:
                assert sorted(colors.values()) == [1] * 5
            else:
                assert len(edges) == 6 and sorted(colors.values()) == [2] * 3
                outside = tuple(sorted(set(range(5)) - colors.keys()))
                for k in colors:
                    # The product of two different characters for slot k
                    # gives the third up to the sign of k.
                    missing, = [e for e in EDGES if e[2] == k and e not in edges]
                    assert PAIRS.index(outside) in missing[:2]
            continue
        assert len(colors) >= 4
        n2 = sum(d == 2 for d in degree.values())
        n3 = sum(d == 3 for d in degree.values())
        u = sum(2 in (degree[a], degree[b]) for a, b, k in edges)
        assert max(12 * u, 12 * n2 + 9 * n3) >= 90
    print("Nonempty subgraphs of minimum degree two by size", dict(sorted(totals.items())))


def check_slots():
    choices = []
    for k in range(5):
        matchings = [frozenset((a, b)) for a, b, c in EDGES if c == k]
        choices.append([frozenset(), *matchings, frozenset.union(*matchings)])
    for slots in product(*choices):
        count = Counter(e for slot in slots for e in slot)
        weight = sum(n * (n - 1) // 2 for n in count.values())
        full = sum(len(s) == 6 for s in slots)
        assert weight <= 6 + 4 * full + full * (full - 1) // 2
    for values in product((-1, 0, 1), repeat=4):
        variance16 = 4 * sum(v * v for v in values) - sum(values) ** 2
        assert variance16 >= 3 * (max(values) - min(values))
    print("3125 slot choices and 81 parent value lists checked")


def check_global_bound():
    """Linear forms in the constant and the four average distance counts."""
    q = Fraction
    e1 = [1, q(1, 10), -q(1, 8), -q(1, 80), q(1, 64)]
    e5 = [1, -q(1, 2), q(1, 4), -q(1, 8), q(1, 16)]
    c, b = (0, 1, 1, 1, 5), (10, 8, 8, 8, 0)
    for eigenvalue, row in [(1, e1), (-5, e5)]:
        for i in range(5):
            assert (c[i] * row[i-1] + (10-c[i]-b[i]) * row[i]
                    + b[i] * row[(i+1) % 5]) == eigenvalue * row[i]
    bound = [-1440, 0, 0, q(149, 4), 6]
    assert 36 + q(12 * 66, 640) <= q(149, 4)
    assert q(149, 4) * 31 + 6 * (66 - 31) < 1440
    assert 32 * 8 + 6 * 32 + (67 - 32 - 6) * 16 < 32 * 32
    result = [8080 * e1[i] + 7788 * e5[i] + 54 * bound[i] + 4023 * (i == 1)
              for i in range(5)]
    assert result == [-61892, 937, 937, 937, 937]
    assert q(61892, 937) > 66
    print("Exact global inequality checked, at least 68 exceptional roots")


def check_middle_lines():
    """Count a tree rooted on a minority line down to incidence depth seven."""
    assert 25 * (25 + 4) // 32 == 22
    assert 3 * 1462 // 5 == 877
    feasible = [i for i in range(1, 878)
                if 1755 * 100 * i <= (i + 23) * (1755 * 25 + 75 * i)]
    assert max(feasible) == 7
    costs = [j - 1 if j % 2 == 0 else 5 - j for j in range(1, 6)]
    assert costs == [4, 1, 2, 3, 0]

    def combine(left, right):
        return [min(left[a] + right[q-a] for a in range(q+1)) for q in range(5)]

    bounds = [1] * 5
    for expected in ([9, 3, 3, 3, 1], [73, 19, 13, 7, 1], [585, 147, 93, 39, 1]):
        children = [0] * 5
        rows = []
        for cost in costs:
            rows.append([None if q < cost else 1 + children[q-cost] for q in range(5)])
            children = combine(combine(children, bounds), bounds)
        bounds = [min(t for t in column if t is not None) for column in zip(*rows)]
        assert bounds == expected
    assert min(row[4] for row in rows[1:]) == 33
    print("Minority line bounds checked, at least 26 roots with counts above 20")


if __name__ == "__main__":
    check_petersen()
    check_slots()
    check_global_bound()
    check_middle_lines()
