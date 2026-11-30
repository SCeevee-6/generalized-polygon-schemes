"""Construct a connected square-free contraction example over the classical outer component."""
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

from line_exterior_rank import ROOT, octagon


def classical_component():
    distances, lines = octagon(np.load(ROOT / "data/generators.npy"))
    p = 0
    roots = lines[(lines == p).any(axis=1)]
    starts = [line[line != p] for line in roots]
    outer = np.flatnonzero(distances[p] == 4)
    matches = {int(x): {} for x in outer}
    for line in lines:
        ends = line[distances[p, line] == 4]
        if len(ends) != 2:
            continue
        a, b = map(int, ends)
        parent = line[distances[p, line] == 3].item()
        color, = (k for k, pair in enumerate(starts) if distances[pair, parent].min() == 2)
        matches[a][color], matches[b][color] = b, a
    vertices = [min(matches)]
    seen = set(vertices)
    for a in vertices:
        for b in matches[a].values():
            if b not in seen:
                seen.add(b)
                vertices.append(b)
    assert len(seen) == 512
    index = {x: i for i, x in enumerate(sorted(seen))}
    return np.array([[index[matches[x][k]] for k in range(5)] for x in sorted(seen)])


def contractions(matches):
    n = len(matches)
    counts = []
    for color in range(5):
        owner = np.empty(n, dtype=int)
        a = np.flatnonzero(np.arange(n) < matches[:, color])
        b = matches[a, color]
        assert len(a) == n // 2 and np.array_equal(matches[b, color], a)
        owner[a] = owner[b] = np.arange(len(a))
        adj = np.zeros((n // 2, n // 2), dtype=np.int16)
        for k in range(5):
            if k != color:
                np.add.at(adj, (owner, owner[matches[:, k]]), 1)
        assert adj.max() == 1 and not np.diag(adj).any() and (adj.sum(axis=1) == 8).all()
        common = (adj @ adj)[np.triu_indices(len(adj), 1)].astype(np.int64)
        counts.append(int((common * (common - 1)).sum()) // 4)
    return counts


def signed_lift(matches):
    n = len(matches)
    edges = sorted((a, b) for a, row in enumerate(matches) for b in row if a < b)
    index = {edge: i for i, edge in enumerate(edges)}
    pivots = {}
    equations = []
    for i, j in combinations(range(5), 2):
        seen = set()
        for start in range(n):
            if start in seen:
                continue
            a = start
            mask = 0
            length = 0
            while a not in seen:
                seen.add(a)
                b = matches[a, (i, j)[length % 2]]
                mask ^= 1 << index[tuple(sorted((a, b)))]
                a = b
                length += 1
            assert a == start and length == 8
            equations.append(mask)
            row = (mask << 1) | 1
            while row > 1:
                pivot = row.bit_length() - 1
                if pivot not in pivots:
                    pivots[pivot] = row
                    break
                row ^= pivots[pivot]
            assert row != 1
    assert len(set(equations)) == len(equations) == 640 and len(pivots) == 562
    solution = 1   # the low bit represents the constant term
    for k, row in sorted(pivots.items()):
        if (row & solution).bit_count() % 2:
            solution |= 1 << k
    signs = solution >> 1
    assert all((mask & signs).bit_count() % 2 == 1 for mask in equations)
    assert len(edges) - len(pivots) - (n - 1) == 207
    lift = np.empty((2*n, 5), dtype=int)
    for a, row in enumerate(matches):
        for k, b in enumerate(row):
            flip = (signs >> index[tuple(sorted((a, b)))]) & 1
            for sheet in range(2):
                lift[2*a+sheet, k] = 2*b + (sheet ^ flip)
    return lift


def check_spectrum(matches, lift):
    # Sheet-symmetric and sheet-antisymmetric functions give the two blocks.
    n = len(matches)
    for weights in (np.ones_like(matches), 1 - 2 * (lift[::2] % 2)):
        matrix = 4 * np.eye(n, dtype=np.int64)
        matrix[np.arange(n)[:, None], matches] = weights
        assert np.array_equal(matrix, matrix.T)
        scale = 100000
        factor = np.rint(scale * np.linalg.cholesky(matrix - np.eye(n)/32)).astype(np.int64)
        # Bound every dot product before using signed 64-bit arithmetic.
        assert n * int(abs(factor).max())**2 + 4 * scale**2 < 2**63
        residual = scale**2 * matrix - factor @ factor.T
        assert np.all(2 * np.diag(residual) > np.abs(residual).sum(axis=1))
    print("exact positive-definiteness certificates give least eigenvalue greater than -4")


def check():
    matches = classical_component()
    assert contractions(matches) == [256] * 5
    lift = signed_lift(matches)
    assert contractions(lift) == [0] * 5
    n = len(lift)
    graph = csr_matrix((np.ones(n*5), (np.repeat(np.arange(n), 5), lift.ravel())), shape=(n, n))
    assert connected_components(graph, directed=False)[0] == 1
    dist = shortest_path(graph, indices=0, unweighted=True)
    assert np.any(dist[:, None] == dist[lift])  # an edge within a BFS level rules out bipartiteness
    check_spectrum(matches, lift)
    print("640 odd-voltage equations of rank 562; 2^207 switching classes over the fixed base")
    print("explicit connected nonbipartite 1024-vertex lift; squares after each contraction: 0")


if __name__ == "__main__":
    check()
