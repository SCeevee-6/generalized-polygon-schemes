"""Enumerate opposite points and completions for a fixed aligned signed pencil."""
import argparse
from collections import Counter
from itertools import combinations, permutations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from middle_pencil_orbits import model, synthetic


def compatible_codes(charts, parents):
    # Each part has 128 signed vertices. Its unsigned line is vertex//2.
    adjacency = {}
    for i, j in permutations(range(5), 2):
        masks = [0]*128
        for g, h in np.ndindex(64, 64):
            a = 2*g + int(charts[i, j][1][parents[j][h], g])
            b = 2*h + int(charts[j, i][1][parents[i][g], h])
            masks[a] |= 1 << b
        adjacency[i, j] = masks

    def visit(code, domains):
        if not domains:
            yield code
            return
        i = 5-len(domains)
        choices = domains[0]
        while choices:
            bit = choices & -choices
            choices ^= bit
            a = bit.bit_length()-1
            next_domains = [domain & adjacency[i, j][a]
                            for j, domain in enumerate(domains[1:], i+1)]
            yield from visit(code | ((a//2) << (6*i)), next_domains)

    codes = np.fromiter(visit(0, [(1 << 128)-1]*5), dtype=np.int32)
    codes.sort()
    assert np.all(codes[1:] > codes[:-1])
    return codes


def unpack(codes):
    return (codes[:, None] >> (6*np.arange(5, dtype=np.int32))) & 63


def moves(points, color, charts, parents):
    v = parents[color][points[:, color]]
    moved = points.copy()
    for i in range(5):
        if i != color:
            moved[:, i] = charts[i, color][0][v, points[:, i]]
    return moved


def closed_components(charts, parents):
    codes = compatible_codes(charts, parents)
    neighbors = np.full((len(codes), 5), len(codes), dtype=np.int32)
    weights = 1 << (6*np.arange(5, dtype=np.int32))
    for start in range(0, len(codes), 8192):
        chunk = codes[start:start+8192]
        points = unpack(chunk)
        for j in range(5):
            targets = moves(points, j, charts, parents) @ weights
            where = np.searchsorted(codes, targets)
            present = (where < len(codes)) & (codes[np.minimum(where, len(codes)-1)] == targets)
            neighbors[start+np.flatnonzero(present), j] = where[present]
    viable = np.ones(len(codes)+1, dtype=bool)
    viable[-1] = False
    while True:
        survivors = viable[neighbors].all(axis=1)
        if np.array_equal(viable[:-1], survivors):
            break
        viable[:-1] = survivors
    ids = np.flatnonzero(viable)
    if not len(ids):
        return len(codes), []
    target = np.searchsorted(ids, neighbors[ids])
    assert np.array_equal(ids[target], neighbors[ids])
    rows = np.repeat(np.arange(len(ids)), 5)
    graph = csr_matrix((np.ones(len(rows)), (rows, target.ravel())), shape=(len(ids), len(ids)))
    number, labels = connected_components(graph, directed=False)
    return len(codes), [unpack(codes[ids[labels == i]]) for i in range(number)]


def edge_lines(points, charts, parents, children):
    index = {tuple(p): k+731 for k, p in enumerate(points)}
    lines = []
    for j in range(5):
        i = (j+1)%5
        bit = charts[j, i][1][parents[i][points[:, i]], points[:, j]]
        inward = children[j, points[:, j], bit]
        other = [index[tuple(p)] for p in moves(points, j, charts, parents)]
        ends = np.column_stack((inward, np.arange(731, 731+len(points)), other))
        lines.extend(ends[ends[:, 1] < ends[:, 2]])
    return np.asarray(lines)


def has_short_cycle(lines):
    # Every cycle uses the exterior, and each exterior line has only one inner point.
    # Two distinct nonbacktracking walks of equal length <=7 witness a short cycle.
    n = int(lines.max())+1
    inc = csr_matrix((np.ones(lines.size, dtype=np.int16),
                      (np.repeat(np.arange(len(lines)), 3), lines.ravel())), shape=(len(lines), n))
    reverse = inc.T.tocsr()
    degree = reverse.getnnz(axis=1)[:, None]
    for start in range(731, n, 48):
        sources = np.arange(start, min(start+48, n))
        previous = np.zeros((n, len(sources)), dtype=np.int16)
        previous[sources, np.arange(len(sources))] = 1
        current = inc @ previous
        for length in range(2, 8):
            if length % 2:
                following = inc @ current - 2*previous
            else:
                following = reverse @ current - (degree - int(length > 2))*previous
            if following.max() > 1:
                return True
            previous, current = current, following
    return False


def model_completions():
    charts, parents, actual, inner, children = model()
    count, components = closed_components(charts, parents)
    assert count == 360448 and Counter(map(len, components)) == {512: 64}
    signatures = []
    outer = []
    for points in components:
        masks = []
        for i, j in permutations(range(5), 2):
            slots = 16*points[:, i] + parents[j][points[:, j]]
            assert len(np.unique(slots)) == 512
            masks.append(sum(1 << int(s) for s in slots))
        signatures.append(masks)
        outer.append(edge_lines(points, charts, parents, children))
    viable = [not has_short_cycle(np.vstack((inner, half))) for half in outer]
    assert sum(viable) == 32
    covers = []
    completions = []
    for i, j in combinations(range(len(components)), 2):
        if any(a & b for a, b in zip(signatures[i], signatures[j])):
            continue
        covers.append((i, j))
        if viable[i] and viable[j]:
            half = outer[j].copy()
            half[:, 1:] += 512
            lines = np.vstack((inner, outer[i], half))
            if not has_short_cycle(lines):
                assert lines.shape == (2925, 3) and np.all(np.bincount(lines.ravel()) == 5)
                completions.append((i, j))
    assert len(covers) == 512 and len(completions) == 16
    assert sum(set(map(tuple, np.vstack((components[i], components[j])))) == actual
               for i, j in completions) == 1
    print('Classical signed pencil: 360448 tuples, 64 closed components of 512;')
    print('512 slot covers, 32 halves of girth at least sixteen, 16 full labelled completions.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model-control', action='store_true')
    args = parser.parse_args()
    charts, parents = synthetic()
    count, parts = closed_components(charts, parents)
    assert count == 2097152 and not parts
    print('Synthetic pencil: 2097152 sign-compatible tuples, no closed component.')
    if args.model_control:
        model_completions()


if __name__ == '__main__':
    main()
