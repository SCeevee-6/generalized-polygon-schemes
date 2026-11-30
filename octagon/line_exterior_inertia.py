"""Exact checks of the leaf inertia theorem and the two-column trades."""
import numpy as np

from line_exterior_rank import ROOT, echelon, octagon, rank_mod


def inverse_mod(matrix, prime):
    n = len(matrix)
    augmented = np.column_stack((matrix, np.eye(n, dtype=np.int64))) % prime
    for j in range(n):
        pivot = j + np.flatnonzero(augmented[j:, j])[0]
        augmented[[j, pivot]] = augmented[[pivot, j]]
        augmented[j] = augmented[j] * pow(int(augmented[j, j]), -1, prime) % prime
        factors = augmented[:, j].copy()
        factors[j] = 0
        augmented = (augmented - factors[:, None] * augmented[j]) % prime
    assert np.array_equal(augmented[:, :n], np.eye(n, dtype=int))
    return augmented[:, n:]


def check_joint(dist, lines):
    depths = dist[lines[0, 0]]
    outer = np.flatnonzero(depths == 4)
    inward = lines[(np.sort(depths[lines], axis=1) == [2, 3, 3]).all(axis=1)]
    pairs = np.array([line[depths[line] == 3] for line in inward])
    p = sum((dist[np.ix_(points, outer)] == 1).astype(np.int16) for points in pairs.T)
    assert p.shape == (320, 1024) and p.max() == 1
    assert np.all(p.sum(axis=1) == 16) and np.all(p.sum(axis=0) == 5)
    x = (dist[np.ix_(outer, outer)] == 1).astype(np.int16)
    joint = 8*(x + 3*np.eye(1024, dtype=np.int16)) - p.T @ p
    nullity = 1024 - rank_mod(joint)
    assert nullity == 275
    print("joint five-branch nullity modulo 101", nullity)


def check():
    dist, lines = octagon(np.load(ROOT / "data/generators.npy"))
    check_joint(dist, lines)
    depth = dist[lines[0]].min(axis=0)
    sector = dist[lines[0]].argmin(axis=0)
    boundary = np.flatnonzero(depth == 2)
    leaves = np.flatnonzero(depth == 3)
    inward = lines[(np.sort(depth[lines], axis=1) == [2, 3, 3]).all(axis=1)]
    siblings = np.array([line[depth[line] == 3] for line in inward])
    a, b = np.searchsorted(leaves, siblings).T
    row, col = np.triu_indices(768, 1)
    same = sector[siblings[row, 0]] == sector[siblings[col, 0]]
    unchecked = np.broadcast_to(same, (2, len(row))).copy()
    cosine = np.array([320, -96, 8, 8, -5])
    gram = cosine[dist]
    for prime in (101, 103, 107, 109):
        if not unchecked.any():
            break
        block = gram[np.ix_(boundary, boundary)]
        _, pivots = echelon(block, prime)
        assert len(pivots) == 190
        basis = boundary[pivots]
        inverse = inverse_mod(gram[np.ix_(basis, basis)], prime)
        cross = gram[np.ix_(leaves, basis)]
        reduced = (gram[np.ix_(leaves, leaves)] - ((cross @ inverse) % prime) @ cross.T) % prime
        for k, (c, d) in enumerate(((a[col], b[col]), (b[col], a[col]))):
            u, v = a[row], b[row]
            xx = reduced[u, u] + reduced[c, c] - 2*reduced[u, c]
            yy = reduced[v, v] + reduced[d, d] - 2*reduced[v, d]
            xy = reduced[u, v] - reduced[u, d] - reduced[c, v] + reduced[c, d]
            unchecked[k] &= (xx*yy - xy*xy) % prime == 0
    print("same-sector trades checked", 2*int(same.sum()), "unresolved determinants", unchecked.sum())
    assert not unchecked.any()
    leaf_shift = (dist[np.ix_(leaves, leaves)] == 1).astype(np.int16) + 3*np.eye(1536, dtype=np.int16)
    assert rank_mod(leaf_shift) == 1536 - 485
    print("depth-five Gram rank 190; shifted leaf rank 1051 modulo 101")


if __name__ == "__main__":
    check()
