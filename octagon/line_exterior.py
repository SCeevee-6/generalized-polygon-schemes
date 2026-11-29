"""Recover the Ree–Tits incidence graph from the last two shells at a line.

The reconstruction uses only the input incidence graph. Original vertex
identifiers are used afterwards to check every recovered incidence.
"""

from collections import Counter
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import bmat, csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "flags"))
from o2_build import octagon


def distances(graph, sources, targets):
    return shortest_path(graph, unweighted=True, indices=sources)[:, targets]


def far_classes(graph, frontier, size):
    far = distances(graph, frontier, frontier) >= 14
    count, labels = connected_components(csr_matrix(far), directed=False)
    if not (np.all(far.sum(axis=1) == size - 1)
            and np.all(np.bincount(labels, minlength=count) == size)):
        raise ValueError("far graph does not give a forced partition into cliques")
    return labels


def add_parents(graph, frontier, labels):
    count = int(labels.max()) + 1
    edges = csr_matrix((np.ones(len(frontier), dtype=np.int8), (frontier, labels)),
                       shape=(graph.shape[0], count))
    parents = graph.shape[0] + np.arange(count)
    return bmat([[graph, edges], [edges.T, None]], format="csr"), parents


def reconstruct(graph, frontier, sizes, root=None):
    """Use only distances in the supplied graph. Return child-parent incidences."""
    history = []
    for size in sizes:
        labels = far_classes(graph, frontier, size)
        graph, parents = add_parents(graph, frontier, labels)
        history.append((frontier, parents, labels))
        frontier = parents
    if root is not None:
        assert len(frontier) == 1
        a, b = int(frontier[0]), root
        edge = csr_matrix(([1, 1], ([a, b], [b, a])), shape=graph.shape)
        graph = graph + edge
    return graph, history


def check_against_model(ambient, initial, recovered, history):
    actual = list(initial)
    used = set(actual)
    for children, parents, labels in history:
        for group, new in enumerate(parents):
            ids = [actual[x] for x in children[labels == group]]
            common = set(ambient[ids[0]].indices)
            for child in ids[1:]:
                common.intersection_update(ambient[child].indices)
            parent, = common
            assert parent not in used and new == len(actual)
            actual.append(parent)
            used.add(parent)
    assert len(actual) == len(used) == ambient.shape[0]
    assert (recovered != ambient[actual][:, actual]).nnz == 0


def signatures(graph, initial, npoints, tips, probes, first_lines):
    """Infer distances from depth-three probes to the erased points on outer lines."""
    retained_points = np.flatnonzero(initial < npoints)
    dist = distances(graph, probes, retained_points)
    point_dist = (np.minimum(dist, 8) / 2).astype(int)
    incident = graph[tips][:, retained_points]
    assert np.all(np.diff(incident.indptr) == 2)
    endpoints = incident.indices.reshape(-1, 2)
    a, b = point_dist[:, endpoints[:, 0]], point_dist[:, endpoints[:, 1]]
    hidden = np.where(a == b, a-1, np.maximum(a, b))
    assert np.isin(hidden, [3, 4]).all()
    # Each consecutive probe pair consists of the two children of one root-neighbor line.
    assert np.all((hidden == 3).reshape(8, 2, -1).sum(axis=1) == 1)
    words = (hidden[::2] == 3).T @ (1 << np.arange(8))
    # Each hidden leaf contributes once in each of four first lines on either side.
    for side in range(2):
        groups = first_lines[:, side]
        assert len(np.unique(groups)) == 4
        assert all(Counter(words[groups == g]) == Counter(words[groups == groups[0]])
                   for g in np.unique(groups))
    return words


def main():
    gens = np.load(ROOT / "data/generators.npy")
    pd, lines = octagon(gens)
    n = len(pd)
    incidence = csr_matrix((np.ones(lines.size, dtype=np.int8),
                            (lines.ravel(), np.repeat(np.arange(len(lines)), 3))),
                           shape=(n, len(lines)))
    ambient = bmat([[None, incidence], [incidence.T, None]], format="csr")
    root = n
    level = shortest_path(ambient, unweighted=True, indices=root).astype(int)
    outer = np.flatnonzero(level == 8)
    leaves = np.flatnonzero(level == 7)
    assert len(outer) == 2048 and len(leaves) == 1536
    initial = np.r_[leaves, outer]
    graph = ambient[initial][:, initial]
    rebuilt, history = reconstruct(graph, np.arange(len(leaves)), (2, 4, 2, 4, 2, 4, 3))
    check_against_model(ambient, initial, rebuilt, history)
    print("unlabelled exterior:", [len(leaves)] + [len(p) for _, p, _ in history])

    # Independent metric recovery by the three-point line rule.
    local_lines = np.searchsorted(leaves, lines[outer-n])
    masks = distances(graph, np.arange(len(leaves)), np.arange(len(leaves)))
    known = np.where(masks <= 8, masks / 2, -1).astype(np.int8)
    passes = []
    for start in range(0, len(leaves), 64):
        values = known[start:start+64].copy()
        for step in range(4):
            if len(passes) == step:
                passes.append(set())
            passes[step].update((values >= 0).sum(1).tolist())
            if (values >= 0).all():
                break
            triples = values[:, local_lines]
            row, line = np.nonzero((triples >= 0).sum(axis=2) == 2)
            ordered = np.sort(triples[row, line], axis=1)
            a, b = ordered[:, 1:].T
            assert ((b-a <= 1) & ((a > 0) | (a != b))).all()
            slot = triples[row, line].argmin(axis=1)
            point = local_lines[line, slot]
            inferred = np.where(a == b, a-1, b)
            values[row, point] = inferred
            assert np.array_equal(values[row, point], inferred)
        assert np.array_equal(values, pd[np.ix_(leaves[start:start+64], leaves)])
    print("leaf distances fixed per observer:", passes)

    # Erase a whole sector and forget which of its points/lines were identified.
    root_points = lines[0]
    branch = pd[root_points].argmin(axis=0)
    for omitted in range(3):
        retained = np.flatnonzero(branch != omitted)
        keep_lines = np.flatnonzero((branch[lines] != omitted).any(axis=1))
        initial = np.r_[retained, n+keep_lines]
        graph = ambient[initial][:, initial]
        tip = np.searchsorted(initial, outer)
        probes = []
        first = []
        for side in sorted(set(range(3)) - {omitted}):
            r = root_points[side]
            pivots = [l for l in incidence[r].indices if l != 0]
            descendants = np.full(len(outer), -1, dtype=int)
            end = lines[outer-n][branch[lines[outer-n]] == side]
            for l in pivots:
                xs = lines[l][lines[l] != r]
                probes.extend(np.searchsorted(initial, xs))
                under = (pd[np.ix_(xs, end)].min(axis=0) == 2)
                assert (descendants[under] == -1).all()
                descendants[under] = l
            assert (descendants >= 0).all()
            first.append(descendants)
        words = signatures(graph, initial, n, tip, probes, np.array(first).T)
        missing = lines[outer-n][branch[lines[outer-n]] == omitted]
        assert all(len(set(words[missing == v])) == 1 for v in np.unique(missing))
        assert Counter(Counter(words).values()) == {64: 32}
        rebuilt, history = reconstruct(graph, tip, (4, 2, 4, 2, 4, 2, 4),
                                       root=int(np.searchsorted(initial, root)))
        check_against_model(ambient, initial, rebuilt, history)
        print("omitted sector", omitted, "outer lines per signature", Counter(Counter(words).values()),
              "folds", [len(tip)] + [len(p) for _, p, _ in history])


if __name__ == "__main__":
    main()
