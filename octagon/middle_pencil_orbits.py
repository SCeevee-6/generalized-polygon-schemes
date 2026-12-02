"""Reciprocal middle projections at a point of a GO(2,4).

Only numpy/scipy are needed. Run from the repository root. The optional
--model-control checks the projection onto all ten pairs in the ATLAS model.
"""
import argparse
from collections import Counter
from itertools import combinations, permutations

import numpy as np


def binary_rank(rows):
    pivots = {}
    for word in rows:
        while word:
            pivot = word.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = word
                break
            word ^= pivots[pivot]
    return len(pivots)


def pencil_rank(charts, parents):
    equations = []
    for (i, j), (mate, _) in charts.items():
        for v, g in np.ndindex(mate.shape):
            other = mate[v, g]
            if g < other:
                equations.append((1 << (16*i + int(parents[i][g])))
                                 ^ (1 << (16*i + int(parents[i][other])))
                                 ^ (1 << (16*j + v)))
    return binary_rank(equations)


def pair_cycles(i, j, charts, parents):
    """A state (g,h) specifies depth-five lines in branches i and j."""
    left, sign_i = charts[i, j]
    right, sign_j = charts[j, i]
    u, v = parents[i], parents[j]
    done = set()
    for start in np.ndindex(64, 64):
        if start in done:
            continue
        walk = []
        g, h = start
        signed = True
        while (g, h) not in done:
            done.add((g, h))
            walk.append((g, h))
            if len(walk) % 2:
                other = left[v[h], g]
                signed &= sign_j[u[g], h] == sign_j[u[other], h]
                g = other
            else:
                other = right[u[g], h]
                signed &= sign_i[v[h], g] == sign_i[v[other], g]
                h = other
        assert (g, h) == start and len(walk) % 4 == 0
        yield walk, bool(signed)


def check_cover(i, j, charts, parents, occupied):
    """Test the projected point and line incidences, including the signed endpoints."""
    assert len(occupied) == 1024
    u, v = parents[i], parents[j]
    assert len({(g, v[h]) for g, h in occupied}) == 1024
    assert len({(u[g], h) for g, h in occupied}) == 1024
    seen, all_lengths, used_lengths = set(), Counter(), Counter()
    for walk, signed in pair_cycles(i, j, charts, parents):
        all_lengths[len(walk)] += 1
        if walk[0] in occupied:
            assert signed and occupied.issuperset(walk)
            used_lengths[len(walk)] += 1
            seen.update(walk)
    assert seen == occupied
    # A depth-six point in each of the two branches owns four lines
    # of its color. Each such line has two opposite points.
    for k, l, points in ((i, j, occupied), (j, i, {(h, g) for g, h in occupied})):
        signs = charts[k, l][1]
        counts = Counter((g, signs[parents[l][h], g]) for g, h in points)
        assert len(counts) == 128 and set(counts.values()) == {8}
    return dict(sorted(all_lengths.items())), dict(sorted(used_lengths.items()))


def offset(i, j, bit):
    # The two offsets for (i,j) differ by the negative of the increment
    # for (j,i). At either fixed bit the four other branches use all slots.
    d = (j-i) % 5
    base = d-1
    return base ^ bit


def synthetic():
    parents = [np.arange(64)//4 for _ in range(5)]
    charts = {}
    for i, j in permutations(range(5), 2):
        mate = np.empty((16, 64), dtype=int)
        signs = np.empty_like(mate)
        for v, g in np.ndindex(mate.shape):
            b, s = divmod(v, 8)
            a, rt = divmod(g, 32)
            r, t = divmod(rt, 4)
            target = (t + (1-2*a)*offset(i, j, b)) % 4
            mate[v, g] = (1-a)*32 + 4*(r ^ s) + target
            low = r % 2
            signs[v, g] = (s % 2) ^ (b*low) ^ ((offset(i, j, 0) % 2)*(1 ^ low))
        assert np.array_equal(np.take_along_axis(mate, mate, axis=1),
                              np.broadcast_to(np.arange(64), mate.shape))
        charts[i, j] = mate, signs
    return charts, parents


def signed_root(i, charts):
    # The low bit in each of the three output labels is the chosen child.
    # Under first child b of a branch, siblings s differ by 1 (b=0)
    # or 3 (b=1). The latter permutation creates noncube pieces.
    rows = []
    branch_ids = [j for j in range(5) if i != j]
    for branch, j in enumerate(branch_ids):
        mate, signs = charts[i, j]
        for v in range(16):
            b, s = divmod(v, 8)
            parent = (s ^ (2*b*(s % 2))) // 2
            for g in range(32):
                h = mate[v, g]
                rows.append((16*branch + 8*b + 2*parent + s % 2,
                             2*g + signs[v, g], 2*((h-32) ^ (8*((h//4) % 2))) + signs[v, h]))
    return np.array(rows)


def check_root(table):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    middle = table//2
    assert len(set(map(tuple, middle))) == 2048
    # Parent labels in the two noncentral sectors are r, grouped into
    # pairs according to b's sibling mask in signed_root.
    ancestor = np.column_stack((table[:, 0]//8, middle[:, 1]//4, middle[:, 2]//4))
    edges = []
    for i, j in permutations(range(3), 2):
        assert len(set(zip(middle[:, i], table[:, j]))) == 2048
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        pair = 32*middle[:, j] + middle[:, k]
        assert (np.bincount(pair, minlength=1024) == 2).all()
        x, y = np.argsort(pair).reshape(-1, 2).T
        assert (ancestor[x, i] != ancestor[y, i]).all()
        edges.append((x, y))
    x, y = np.concatenate(edges, axis=1)
    _, labels = connected_components(csr_matrix((np.ones(len(x)), (x, y)),
                                                shape=(2048, 2048)), directed=False)
    return Counter(np.bincount(labels))


def synthetic_cover(i, j):
    result = set()
    for g, v in np.ndindex(64, 16):
        a, b = g//32, v//8
        slot = (g%4 - a*offset(i, j, 0) + b*offset(j, i, a)) % 4
        result.add((g, 4*v+slot))
    return result


def model():
    from line_exterior_rank import ROOT, octagon
    distances, lines = octagon(np.load(ROOT/'data/generators.npy'))
    p = 0
    roots = lines[(lines == p).any(axis=1)]
    depth = distances[p, lines]
    opposite = np.flatnonzero(distances[p] == 4)
    outward = lines[(np.sort(depth, axis=1) == [3, 4, 4]).all(axis=1)]
    branches = []
    boundary_children = []
    for root in roots:
        near = distances[root].min(axis=0)
        group = lines[((np.sort(depth, axis=1) == [2, 3, 3]).all(axis=1))
                      & (near[lines].min(axis=1) == 1)]
        assert len(group) == 64
        u = group[distances[p, group] == 2]
        children = group[distances[p, group] == 3].reshape(64, 2)
        boundary_children.append(children)
        dist = distances[children.ravel()][:, opposite]
        assert ((dist == 1).sum(axis=0) == 1).all()
        child = dist.argmin(axis=0)
        _, parents = np.unique(u, return_inverse=True)
        rows = outward[near[outward].min(axis=1) == 2]
        assert len(rows) == 512
        ends = np.searchsorted(opposite, rows[distances[p, rows] == 4].reshape(512, 2))
        branches.append((parents, child//2, child%2, ends))
    charts = {}
    for i, j in permutations(range(5), 2):
        _, g, sign, _ = branches[i]
        parent_j, h, _, ends = branches[j]
        x, y = ends.T
        assert np.array_equal(h[x], h[y])
        mate = np.full((16, 64), -1)
        signs = mate.copy()
        for x, y in (ends.T, ends.T[::-1]):
            v = parent_j[h[x]]
            mate[v, g[x]] = g[y]
            signs[v, g[x]] = sign[x]
        assert (mate >= 0).all()
        charts[i, j] = mate, signs
    parents = [b[0] for b in branches]
    assert pencil_rank(charts, parents) == 80
    for i, j in combinations(range(5), 2):
        cover = set(zip(branches[i][1], branches[j][1]))
        assert check_cover(i, j, charts, parents, cover) == ({8: 512}, {8: 128})
    print('Ree–Tits: pencil rank 80; each of ten pairs has 512 candidate eight-cycles, 128 occupied.')
    inner_points = np.flatnonzero(distances[p] <= 3)
    inner_lines = lines[depth.max(axis=1) <= 3]
    return (charts, parents, set(zip(*(b[1] for b in branches))),
            np.searchsorted(inner_points, inner_lines),
            np.searchsorted(inner_points, np.array(boundary_children)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model-control', action='store_true')
    args = parser.parse_args()
    charts, parents = synthetic()
    for i in range(5):
        sizes = check_root(signed_root(i, charts))
        assert sizes == {32: 64}
    print('All five synthetic roots have 64 components on 32 distinct faces.')
    assert pencil_rank(charts, parents) == 77
    print('Synthetic rank 77 (three independent kernel vectors).')
    for i, j in combinations(range(5), 2):
        for bit in (1, 2, 4):
            # Three independent kernel certificates b_i(a,r) = bit of r.
            mate = charts[i, j][0]
            assert np.array_equal(((parents[i] ^ parents[i][mate]) & bit),
                                  np.broadcast_to(np.arange(16)[:, None] & bit, mate.shape))
        counts = check_cover(i, j, charts, parents, synthetic_cover(i, j))
        assert counts == ({16: 4, 48: 84}, {16: 1, 48: 21})
    print('Every synthetic pair covers 1,024 slots with one 16-cycle and 21 cycles of length 48.')
    if args.model_control:
        model()


if __name__ == '__main__':
    main()
