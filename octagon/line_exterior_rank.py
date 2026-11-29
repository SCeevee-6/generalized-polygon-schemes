"""Exact rank checks for the line exterior and its first two inward layers."""
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "flags"))
from o2_build import octagon


def echelon(matrix, prime=101):
    a = matrix.astype(np.int32, copy=True)
    pivots = []
    row = 0
    for j in range(a.shape[1]):
        nz = np.flatnonzero(a[row:, j])
        if not len(nz):
            continue
        pivot = row + nz[0]
        a[[row, pivot]] = a[[pivot, row]]
        indices = row+nz[1:]
        normalized = a[row, j:] * pow(int(a[row, j]), -1, prime) % prime
        a[indices, j:] = (a[indices, j:]-a[indices, j, None]*normalized) % prime
        pivots.append(j)
        row += 1
    return a, pivots


def rank_mod(matrix):
    return len(echelon(matrix)[1])


def check_splittings(fine, folded, sib, pd):
    # Only a small set of left-kernel vectors is needed. Every resulting
    # rank certificate is verified, so the choice of free coordinates is harmless.
    prime = 101
    a, pivots = echelon(fine.T, prime)
    rng = np.random.default_rng(24)
    kernel = rng.integers(prime, size=(fine.shape[0], 16), dtype=np.int64)
    for row in reversed(range(len(pivots))):
        j = pivots[row]
        rhs = a[row, j+1:] @ kernel[j+1:]
        kernel[j] = -rhs * pow(int(a[row, j]), -1, prime) % prime
    assert not ((fine.T @ kernel) % prime).any()
    for group in folded.T:
        support = np.flatnonzero(group)
        assert len(support) == 8 and rank_mod(kernel[support]) == 6

    a, b = sib.T
    cosine = np.array([16, -8, 4, -2, 1])
    gram = (cosine[pd[np.ix_(a, a)]] + cosine[pd[np.ix_(b, b)]]
            - cosine[pd[np.ix_(a, b)]] - cosine[pd[np.ix_(b, a)]])
    assert rank_mod(gram) == 76
    assert np.all(np.diag(gram) == 48)
    assert set(np.abs(gram[np.triu_indices(len(sib), 1)])) == {0, 3, 6, 9, 18}
    return len(pivots)


def folded_kernel_basis(pd, depth, sector, sib):
    # Five independent integer kernel vectors certify the other direction for
    # the 768-column matrix. The universal rank drop then gives the first rank.
    basis = []
    for i in (0, 1):
        basis.append((sector[sib[:, 0]] == i).astype(int) - (sector[sib[:, 0]] == 2))
    for i in range(3):
        use = np.flatnonzero((depth == 3) & (sector != i))
        count, labels = connected_components(csr_matrix(pd[np.ix_(use, use)] == 1))
        assert count == 2
        value = np.zeros(len(pd), dtype=int)
        value[use] = (1-2*labels) * np.where(sector[use] == (i+1) % 3, 1, -1)
        assert np.array_equal(value[sib[:, 0]], value[sib[:, 1]])
        basis.append(value[sib[:, 0]])
    return np.array(basis)


def main():
    pd, lines = octagon(np.load(ROOT / "data/generators.npy"))
    depth = pd[lines[0]].min(axis=0)
    sector = pd[lines[0]].argmin(axis=0)
    heights = np.sort(depth[lines], axis=1)
    leaves = np.flatnonzero(depth == 3)
    outer = lines[(heights == 3).all(axis=1)]
    inward = lines[(heights == [2, 3, 3]).all(axis=1)]
    sib = np.array([line[depth[line] == 3] for line in inward])
    parents = np.array([line[depth[line] == 2].item() for line in inward])
    layer5 = np.flatnonzero(depth == 2)
    sibling_id = np.full(len(pd), -1, dtype=int)
    sibling_id[sib] = np.arange(len(sib))[:, None]
    assert sibling_id[outer].min() >= 0
    tables = (np.searchsorted(leaves, outer), sibling_id[outer],
              np.searchsorted(layer5, parents[sibling_id[outer]]))
    ranks = []
    matrices = []
    for count, table in zip((1536, 768, 192), tables):
        matrix = np.zeros((2048, count), dtype=np.int16)
        matrix[np.arange(2048)[:, None], table] = 1
        assert np.all(matrix.sum(axis=1) == 3)
        matrices.append(matrix)
        ranks.append(rank_mod(matrix))
    assert ranks == [1455, 763, 190]

    basis = folded_kernel_basis(pd, depth, sector, sib)
    assert rank_mod(basis) == 5 and not basis[:, sibling_id[outer]].sum(axis=2).any()
    assert check_splittings(matrices[0], matrices[1], sib, pd) == 1455
    print("all 768 eight-line supports have modular restriction rank 6")
    print("columns 1536, 768, 192; exact real ranks", ranks, "first drop", ranks[0]-ranks[1])


if __name__ == "__main__":
    main()
