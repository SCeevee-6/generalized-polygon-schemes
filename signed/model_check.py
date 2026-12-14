"""Model check only. From the 727b4a4 checkout run
python path/to/model_check.py data/generators.npy
Requires numpy and scipy.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path


def rank2(rows):
    pivots = {}
    for a in np.packbits(rows, axis=1):
        v = int.from_bytes(a.tobytes(), 'little')
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def build(path):
    generators = np.load(path, allow_pickle=False)
    edges = [(0, 72)]
    visited = set(edges)
    for a, b in edges:
        for g in generators:
            pair = tuple(sorted((int(g[a]), int(g[b]))))
            if pair not in visited:
                edges.append(pair)
                visited.add(pair)
    assert len(edges) == 8775
    a, b = np.array(edges).T
    adj = csr_matrix((np.ones(len(a)), (a, b)), shape=(1755, 1755))
    d = shortest_path(adj+adj.T, unweighted=True).astype(np.int8)
    assert np.bincount(d[0]).tolist() == [1, 10, 80, 640, 1024]
    lines = []
    for a, b in edges:
        c, = np.flatnonzero((d[a] == 1) & (d[b] == 1))
        if b < c:
            lines.append((a, b, c))
    assert len(lines) == 2925
    orbit, seen = [0], {0}
    for v in orbit:
        for g in generators:
            w = int(g[v])
            if w not in seen:
                orbit.append(w)
                seen.add(w)
    assert len(seen) == 1755
    return d, np.array(lines)


def test(path):
    d, lines = build(path)
    N = np.flatnonzero(d[0] == 1)
    rank_counts = Counter(rank2(d[(d[0] <= 1) | (d[v] <= 1)] == 4) for v in N)
    sizes = Counter()
    for parent in np.flatnonzero(d[0] == 2):
        targets = np.flatnonzero((d[0] == 4) & (d[parent] == 2))
        assert len(targets) == 64
        signs = (d[np.ix_(N, targets)] == 3).T
        sizes[len(np.unique(signs, axis=0))] += 1
    partitions = Counter()
    for u in lines[(lines == 0).any(1)]:
        outer = lines[(d[u][:, lines].min(axis=(0, 2)) == 3)]
        assert len(outer) == 2048
        labels = []
        for x in u:
            dirs = lines[(lines == x).any(1) & ~(lines == u).all(1)]
            distances = d[dirs][:, :, outer].min(axis=(1, 3))
            assert np.all(np.sort(distances, axis=0) == np.array([[2], [3], [3], [3]]))
            labels.append(distances.argmin(0))
        a, b, c = labels
        for f, g in combinations(labels, 2):
            assert np.all(np.bincount(4*f+g, minlength=16) == 128)
        masks = np.array([[int(j in (0, i)) for j in range(4)] for i in (1, 2, 3)])
        possible = sum(int(np.ptp(masks[i,a] ^ masks[j,b] ^ masks[k,c]) == 0)
                       for i, j, k in product(range(3), repeat=3))
        partitions[possible] += 1
    print('Joint binary ranks:', dict(rank_counts))
    print('Trace word counts per parent:', dict(sizes))
    print('Number of partitions up to signs per line:', dict(partitions))
    assert rank_counts == {7: 10} and sizes == {4: 80} and partitions == {1: 5}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are enabled.')
    test(Path(sys.argv[1] if len(sys.argv) > 1 else 'data/generators.npy'))
