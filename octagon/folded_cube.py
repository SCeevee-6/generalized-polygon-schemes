"""Check the seven-row cube witnesses in the Ree–Tits folded matrix."""
from collections import Counter
from itertools import combinations

import numpy as np

from line_exterior_rank import ROOT, octagon
from line_exterior_split import folded_layers, support_tables, cycles


def cube_at(root, adjacency):
    # Bits describe the three steps from the origin in the ordinary cube.
    vertex = {0: root, **dict(zip((1, 2, 4), sorted(adjacency[root])))}
    for i, j in combinations((1, 2, 4), 2):
        k, = (adjacency[vertex[i]].keys() & adjacency[vertex[j]].keys()) - {root}
        vertex[i | j] = k
    vertex[7], = set.intersection(*(set(adjacency[vertex[i]]) for i in (3, 5, 6)))
    assert len(set(vertex.values())) == 8
    columns = []
    for u, a in vertex.items():
        assert adjacency[a].keys() == {vertex[u ^ bit] for bit in (1, 2, 4)}
        columns.extend(adjacency[a][vertex[u ^ bit]] for bit in (1, 2, 4) if not u & bit)
    assert len(set(columns)) == 12
    return set(vertex.values()), columns


def check():
    distances, lines = octagon(np.load(ROOT / "data/generators.npy"))
    outer, inward, siblings = folded_layers(distances, lines, 0)
    rows, supports = support_tables(lines[outer], siblings)
    sector = distances[lines[0]].argmin(axis=0)[siblings[:, 0]]
    adjacency = [dict() for _ in rows]
    count = Counter()
    for square in cycles(rows, supports, 8):
        colors = frozenset(sector[col] for col, a, b in square)
        assert len(colors) == 2
        count[colors] += 1
        for col, a, b in square:
            assert supports[col][a] != supports[col][b]
            for u, v in ((a, b), (b, a)):
                assert adjacency[u].setdefault(v, col) == col
    assert sorted(count.values()) == [512] * 3
    assert all(set(row) == set(adj.values()) and len(adj) == 3 for row, adj in zip(rows, adjacency))
    unseen = set(range(len(rows)))
    frequency = Counter()
    cubes = 0
    while unseen:
        vertices, columns = cube_at(min(unseen), adjacency)
        assert vertices <= unseen
        unseen -= vertices
        frequency.update(columns)
        cubes += 1
    assert cubes == 256 and len(frequency) == len(inward) and set(frequency.values()) == {4}
    print("1536 two-sector squares; 256 row-disjoint cubes; each column occurs in four cubes")


if __name__ == "__main__":
    check()
