"""Checks for GO24-branch-matrix.md. Python 3.10+, assertions on."""
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import sys

assert __debug__


def constants():
    count = 0
    for perm in permutations(range(4)):
        for signs in product((-1, 1), repeat=8):
            # Scale cross blocks of K,T by 16. Near-near Gram entries
            # use distances (2,3,3,4) or (4,4,4,3).
            kt = 0
            for i, j in product(range(4), repeat=2):
                sign = signs[i]*signs[4+j]
                gram = (4+2+2+1 if perm[i] == j else 1-1-1-2)*sign
                k, t = gram//3, 4*sign
                assert 4*k+t == 16*sign*(perm[i] == j)
                kt += k*t
            assert kt == 0
            count += 1
    assert count == 6144
    assert 320*256//16 == 5120
    assert 1755*320 == 2925*6*32
    assert 1755*640 == 2925*6*32*2
    assert Q(-4, 3)*8*Q(-3, 16) == 2
    assert -Q(2, 12)*Q(-3, 16) == Q(1, 32)
    print(f'{count:,} oriented permutation blocks and path multiplicities checked.')

    for n, m in product(range(17), repeat=2):
        def inner(k):
            return Q(16-2*k, 8)
        assert 2*(2*inner(4)-inner(n)-inner(m)) == Q(n+m, 2)-4
    assert 3*2925*256 == 2246400
    # Compare the affine forms on each formal basis element.
    for b, d, mu, h in [(1, 0, 0, 0), (0, 1, 0, 0),
                        (0, 0, 1, 0), (0, 0, 0, 1)]:
        delta = 512*d
        bd = Q(mu, 32)
        norm = 16*(5*12*d-4*bd)
        assert norm == Q(15, 8)*delta-2*mu
        jk2 = 5*160*b-(160*b-6*d)
        jq2 = jk2-2*160*b
        jqt = 4*(-bd+6*d)
        jt2 = h-16*jq2-8*jqt
        local = 5120*b+jt2
        assert local == h-288*d+mu
        assert local-Q(norm, 4) == h+Q(3, 2)*mu-Q(33, 32)*delta
    assert Q(12*32, 512) == Q(3, 4)
    assert Q(15, 8)-2*Q(3, 4) == Q(2, 5)*(1-Q(3, 4*12))
    lower = Q(1024*3020, 3)
    assert Q(2, 5)*lower > 1755*234
    assert Q(33, 32)*lower == 1063040
    assert (Q(3, 2)-Q(33, 32*12))*1755*10*1024/2246400 == Q(181, 16)
    assert Q(1063040, 2246400) > Q(473, 1000)
    print('289 switched cardinality pairs, trace coefficients, and thresholds checked.')


def model():
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    import check
    check.np, check.csr_matrix, check.shortest_path = np, csr_matrix, shortest_path
    d, lines = check.build(Path(__file__).with_name('generators.npy'))
    g = np.array([16, -8, 4, -2, 1], dtype=np.int64)[d]
    root = 0
    depth = d[root, lines]
    pairs = lines[(depth.min(axis=1) == 2) & (depth.max(axis=1) == 3)]
    c = pairs[d[root, pairs] == 2]
    p, q = pairs[d[root, pairs] == 3].reshape(-1, 2).T
    assert c.shape == p.shape == q.shape == (320,)
    near = np.flatnonzero(d[root] == 1)
    half = near[(d[c[:, None], near] == 1).argmax(axis=1)]
    off = d[c[:, None], c] == 4
    assert np.array_equal(off, d[half[:, None], half] == 2)
    # Integer matrices 48 K, 4 T, 48 J.
    k48 = (g[p[:, None], p]-g[p[:, None], q]
           -g[q[:, None], p]+g[q[:, None], q])
    e = np.where(off, 7-2*d[p[:, None], c].astype(np.int64), 0)
    t4 = e*e.T
    j48 = np.where(off, 0, k48)-48*np.eye(320, dtype=np.int64)
    o = np.flatnonzero(d[root] == 4)
    # A common opposite matches exactly one pair of lines per parent pair.
    inc = ((d[o[:, None], p] == 1).astype(np.int64)-(d[o[:, None], q] == 1))
    f = inc.T@inc-16*np.eye(320, dtype=np.int64)
    assert np.array_equal(12*f, np.where(off, k48, 0)+3*t4)
    assert np.all((f*f).sum(axis=1) == 64)
    assert not (k48@t4).any()
    assert not ((j48+48*np.eye(320, dtype=np.int64))@t4).any()
    print('Model root 0 only: F from opposite incidence agrees with 4Q+T, '
          'and KT = (I+J)T = 0.')

    count = 0
    for line in lines[(lines == root).any(axis=1)]:
        y, z = line[line != root]
        ix = (half != y) & (half != z)
        h, hs, a = p[ix], q[ix], near[(d[c[ix, None], near] == 1).argmax(axis=1)]
        assert len(h) == 256

        def midpoints(endpoint, leaves):
            mask = ((d[leaves] == 2) & (d[endpoint] == 2)
                    & (np.arange(len(d)) != a[:, None]))
            assert np.all(mask.sum(axis=1) == 4)
            return np.nonzero(mask)[1].reshape(-1, 4)

        local = 0
        for leaves, sibs in [(h, hs), (hs, h)]:
            left = midpoints(y, leaves)
            for right in [midpoints(z, leaves), midpoints(z, sibs)]:
                n = (d[left[:, :, None], right[:, None, :]] == 3).sum(axis=(1, 2))
                assert np.all(n == 4)
            local += int(n.sum())-4*len(n)
            count += len(n)
        sub = f[np.ix_(~ix, ix)]
        assert (sub*(j48[np.ix_(~ix, ~ix)]@sub)).sum() == 24*local
    assert count == 2560
    print(f'Model root 0 only: {count:,} outward paths, both midpoint counts 4 on each.')


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--model'])
    constants()
    if sys.argv[1:]:
        model()
