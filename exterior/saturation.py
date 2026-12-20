"""Exact checks for GO24-saturation.md. Use --model for the optional model test."""
from fractions import Fraction as Q
from pathlib import Path
import sys

assert __debug__


def bounds():
    loss = Q(2880**2, 2*17915904)
    assert loss == Q(25, 108)
    assert Q(78*(1-loss), 1-loss/5) == Q(6474,103)
    assert 62 < Q(6474,103) < 63
    assert 650*Q(1,2)-1026*Q(1,6)+2 == 156
    assert 156//4 == 39 and 156-39 == 117
    assert 78*4 == 312
    for m in range(58, 63):
        d = m*(m+1)//2
        t = Q(25*m*m,3*78)+Q(25*m*(78-m),12*78)
        assert t < Q(325*d,325+171)
        bound = 4 + 325**2/t + 171**2/(d-t) + Q(117**2,d-1677)
        assert bound > 312
        print(f'm={m}: squared norm >= {bound} > 312')
    assert 57*58//2 < 1677 <= 58*59//2
    assert 5*1755 == 3*2925
    assert 5*1755*32-2925*48 == 48*2925 == 140400
    assert 3*32+6*16 == 192
    print('Rank contradiction and score constants verified.')


def model():
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    import check
    import verify
    check.np, check.csr_matrix, check.shortest_path = np, csr_matrix, shortest_path
    verify.np = np
    path = Path(__file__).with_name('generators.npy')
    d, lines = check.build(path)
    G = np.array([16,-8,4,-2,1],dtype=np.int64)[d]
    for perm in np.load(path,allow_pickle=False):
        assert np.array_equal(d[perm][:,perm],d)
    basis = verify.independent(G)
    V = G[:,basis]
    a,b = lines[:,:2].T

    def R(i,Z):
        # Evaluations of 24 R_i applied to the vectors represented by Z.
        near,far = d[i]<=1,d[i]==2
        return 24*Z+G[:,near]@Z[near]-G[:,far]@Z[far]

    x = 0
    flags = lines[(lines==x).any(axis=1)]
    assert flags.shape == (5,3)
    maps = []
    for flag in flags:
        y,z = flag[flag!=x]
        det = G[x,a]*G[y,b]-G[x,b]*G[y,a]
        assert np.max(abs(det)) <= 192

        def J(Z):
            # Evaluations of 576 J, removing 3/2 times the original wedge.
            assert abs(Z).max() <= 50000
            return (G[:,a]@(det[:,None]*Z[b])-G[:,b]@(det[:,None]*Z[a])
                    -288*(G[:,[x]]*Z[y]-G[:,[y]]*Z[x]))

        U = J(V)
        assert abs(U).max() <= 576*16
        M = sum(R(t,V) for t in flag)
        assert np.array_equal(U.T@U, (360*576**2//48)*M[basis])
        # Check J(2I-M_raw)=0 and [J,R_t]=0 on the spanning columns.
        assert np.array_equal(sum(R(t,U) for t in flag),48*U)
        for t in flag:
            # Both J and R_t are determined by their action on the basis.
            # R_t J is skew iff J commutes with R_t.
            B = R(t,U)[basis]
            assert np.array_equal(B,-B.T)
        raw = R(y,U)-R(z,U)
        assert not np.any(raw%24)
        raw //= 24
        assert abs(raw).max() <= 576*16
        assert np.array_equal(raw[basis],-raw[basis].T)
        assert np.array_equal(R(x,raw),24*raw)
        assert np.array_equal(raw.T@raw,(360*576**2//24)*R(x,V)[basis])
        maps.append(raw)
    assert all(np.array_equal(Z,maps[0]) for Z in maps)
    print('Five flags: J^t J=M/2, JM=2J, commutation, support and agreement.')
    print('By point transitivity: 5*1755*32 - 2925*48 =',5*1755*32-2925*48)


if __name__ == '__main__':
    bounds()
    if '--model' in sys.argv:
        model()
