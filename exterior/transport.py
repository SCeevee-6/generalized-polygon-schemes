"""Exact checks for GO24-transport.md and GO24-flags.md.

Python 3.10+, with assertions.  --model uses check.build, NumPy and SciPy.
No contraction or near-pair kernel from verify.py is used.
"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

assert __debug__


def constants():
    n = 2925
    assert 1755*5 == 3*n and 1755*10 == 17550
    assert 16*4 == 64 and 1+64*F(1, 16) == 5
    assert 2*128*4 == 1024 and F(3, 64**2)*1024 == F(3, 4)
    f2 = n*(1+F(2048, 64**2))
    td = 17550
    fd = td*F(3, 4)
    d2 = 236925-9*f2-6*fd
    assert f2 == F(8775, 2) and d2 == F(236925, 2)
    assert td**2/d2 == 2600
    for r in range(n+1):
        slack = (n-r)*(f2-F(9, 16)*r)-(n-F(3, 4)*r)**2
        assert slack == F(9*n, 16)*(2600-r)
    assert 325*3+2600*F(3, 4) == n
    assert 325*9+2600*F(9, 16) == f2
    for count in range(4):
        cross = F(12-8*count, 128)
        assert F(15, 8)-F(3, 4)+12*cross == F(3, 4)*(3-count)
    # Row/column sign classes for the compression of two opposite pencils.
    words = list(product((-1, 1), repeat=4))
    for a in words:
        for b in words:
            for s in words:
                if prod4(s) != prod4(a):
                    continue
                t = [i*j*k for i,j,k in zip(a,b,s)]
                dot = sum(i*j for i,j in zip(a,s))
                out = [4*z-dot*y for z,y in zip(t,b)]
                if abs(dot) == 4:
                    assert out == [0]*4
                else:
                    assert dot == 0 and out == [4*z for z in t] and prod4(t) == prod4(b)
    # Jacobi operator of F on a point, indexed by distances 0,...,4.
    val = [16,-8,4,-2,1]
    arr = [[0,10,0,0,0], [1,1,8,0,0], [0,1,1,8,0],
           [0,0,1,1,8], [0,0,0,5,5]]
    jac = [sum(a*v*v for a,v in zip(row,val))-5*t*t for row,t in zip(arr,val)]
    assert jac == [-640,128,32,8,20]
    for j,t in enumerate(val):
        rhs = F(15,360)+F(9,24)*((j==1)-(j==0))-F(3,2)*(j==0)
        assert jac[j] == 384*rhs+4*t
    assert 4320*F(2,3) == 2880 and 2880**2 == 2400*3456
    assert 10*3*8 == 240
    print('Frame moments, dimension bounds, transport and flag constants verified.')


def prod4(a):
    return a[0]*a[1]*a[2]*a[3]


def line_test(lines, G):
    # Determinants on two orthogonal neighbor differences against oriented lines.
    a, b = lines[:, :2].T
    aa = G[a[:, None], a].astype(np.int16)
    ab = G[a[:, None], b].astype(np.int16)
    bb = G[b[:, None], b].astype(np.int16)
    det = aa*bb-ab*ab.T
    assert np.all(det.diagonal() == 192)
    np.fill_diagonal(det, 0)
    assert np.isin(det, [-3, 0, 3]).all()
    S = (det//3).astype(np.int32)
    assert np.all(np.count_nonzero(S, axis=1) == 2048)
    i, j = lines[(lines == 0).any(axis=1), 1:].T
    Y = G[i]-G[j]
    cols = []
    for k, h in combinations(range(5), 2):
        col = Y[k,a]*Y[h,b]-Y[k,b]*Y[h,a]
        assert np.isin(col, (-18, 0, 18)).all() and np.count_nonzero(col) == 1024
        cols.append(col//18)
    V = np.stack(cols, axis=1).astype(np.int32)
    assert np.array_equal(V.T@V, 1024*np.eye(10, dtype=int))
    assert np.array_equal(S@V, -16*V)
    print('All 10 direction pairs at zero give signed line eigenvectors of eigenvalue -16.')


def solve_seed(rows):
    """Rational row reduction on the four seed entries."""
    piv = {}
    for r in rows:
        row = [F(int(i)) for i in r]
        for i, v in sorted(piv.items()):
            if row[i]:
                row = [a-row[i]*b for a,b in zip(row, v)]
        k = next((j for j,a in enumerate(row) if a), None)
        if k is not None:
            piv[k] = [a/row[k] for a in row]
    free, = set(range(4))-piv.keys()
    x = [F(0)]*4
    x[free] = F(1)
    for k, v in sorted(piv.items(), reverse=True):
        x[k] = -sum(a*b for a,b in zip(x,v))
    assert all(a.denominator == 1 for a in x)
    return np.array(x, dtype=np.int64)


def local(d, lines, G):
    parents = np.flatnonzero(d[0] == 2)
    near = np.flatnonzero(d[0] == 1)
    first = near[(d[parents][:,near] == 1).argmax(axis=1)]
    other = d[parents][:,parents] == 4
    assert np.array_equal(other, d[first][:,first] == 2)
    assert np.all(other.sum(axis=1) == 64)
    adj = d[parents][:,parents] == 1
    assert np.all(adj.sum(axis=1) == 1)
    sib = adj.argmax(axis=1)
    arms = []
    for c in parents:
        L = lines[(lines == c).any(axis=1) & ((d[0,lines] == 3).sum(axis=1) == 2)]
        arms.append(L[d[0,L] == 3].reshape(4,2))
    arms = np.array(arms)
    a,b = arms.transpose(2,0,1)
    Z = G[a]-G[b]
    # The two absent signed directions at each parent, without normalization.
    choices = np.array([(1,)+s for s in product((-1, 1), repeat=3)], dtype=np.int64)
    bases = []
    for i in range(80):
        signs = Z[i][:, parents[other[i]]].T
        assert np.all(abs(signs) == 3)
        signs = signs*signs[:, :1]//9
        present, freq = np.unique(signs, axis=0, return_counts=True)
        assert freq.tolist() == [32,32]
        N = choices[(choices@present.T == 0).all(axis=1)]
        assert N.shape == (2,4) and np.array_equal(N@N.T, 4*np.eye(2, dtype=int))
        bases.append(N)
    N = np.array(bases)
    # E consists of evaluations of sqrt(192) times the two unit vectors per parent.
    E = N@Z
    assert not np.any(E[:,:,d[0] <= 2])
    M = E.reshape(160,-1)
    gram = (M[:,a]-M[:,b]).reshape(80,2,80,4).transpose(0,2,1,3)
    gram = gram@N.transpose(0,2,1)[None]
    assert not np.any(gram % 48)
    H = gram//48  # four times the normalized Gram
    assert np.all(H[np.arange(80),np.arange(80)] == 4*np.eye(2, dtype=int))
    assert not np.any(H[~other & ~np.eye(80, dtype=bool)])
    assert np.all(np.abs(H[other]).sum(axis=1) == 1)
    assert np.all(np.abs(H[other]).sum(axis=2) == 1)
    # Propagate a seed to each parent by at most two steps.
    def propagate(A):
        C = np.zeros((80,2,2), dtype=np.int64)
        C[0] = A
        j = np.flatnonzero(other[0])[0]
        for i in list(np.flatnonzero(other[0]))+list(np.flatnonzero(~other[0])[1:]):
            h = 0 if other[0,i] else j
            C[i] = H[sib[i],sib[h]]@C[h]@H[h,i]
        return C

    opposites = np.flatnonzero(d[0] == 4)
    penultimate = np.nonzero((d[opposites] == 1) & (d[0] == 3))[1].reshape(-1, 5)
    u, v = penultimate[0, :2]
    assert d[u,v] == 2
    branch = np.flatnonzero(~other[0])
    def operator(C):
        # One branch is an orthonormal basis of the residual space.
        source = E[branch].reshape(32, len(d))
        target = C[branch].transpose(0,2,1)@E[sib[branch]]
        return source.T@target.reshape(32,len(d))

    def constraints(C):
        eq = H[sib][:,sib]@C[None]-C[:,None]@H
        skew = C[sib]+C.transpose(0,2,1)
        test = (E[sib[branch],:,v,None].transpose(0,2,1)@C[branch]@
                E[branch,:,u,None]).sum()
        return np.r_[eq.ravel(),skew.ravel(),test]

    rows = np.stack([constraints(propagate(seed))
                     for seed in np.eye(4, dtype=int).reshape(4,2,2)], axis=1)
    rows = np.unique(rows, axis=0)
    sol = solve_seed(rows)
    assert not np.any(rows@sol)
    C = propagate(sol.reshape(2,2))
    assert not np.any(constraints(C))
    assert np.all(C.transpose(0,2,1)@C == np.eye(2, dtype=int))
    print('80 parent planes, five orthogonal decompositions. Four seed entries, rank 3.')
    L = operator(C)
    assert L[u,v] == 0 and np.array_equal(L,-L.T)
    assert not np.any(L[d[0] <= 2]) and not np.any(L[d <= 2])
    # L[p,q] = 192 <A p,q>. Check A^t A=R_0 by the tight point frame.
    near = d[0] <= 1
    far = d[0] == 2
    R24 = 24*G+G[:,near]@G[near]-G[:,far]@G[far]
    assert np.array_equal(L@L.T, (360*192**2//24)*R24)
    # Check (5) against direct apartment counts at the reversed roots.
    for i,j in combinations(range(5), 2):
        h, k = penultimate[:,i], penultimate[:,j]
        counts = ((d[h] == 3) & (d[k] == 3) & far).sum(axis=1)
        assert np.all(counts == 20)
        assert np.array_equal(R24[h,k], 9*(24-counts))
    print('Reversed apartment formula checked for all 10,240 entries ending at zero.')
    for i in range(80):
        for h in arms[i].ravel():
            # A h belongs to U_{sibling}, and to R_h by the near-pair test above.
            z = L[h]
            t = parents[sib[i]]
            hood = d[t] == 1
            assert np.any(z) and np.array_equal(z[hood]@G[hood]-z[t]*G[t], 24*z)
    print('The resulting skew map has rank 32 and all 640 middle-line values are nonzero.')
    return L


def flag_check(d, lines, G, L, basis):
    # Work with u wedge v = u v^t - v u^t. The P,Q entry below is
    # 192 <P, F(0 wedge y) Q>, not divided by the length of 0 wedge y.
    a, b = lines[:, :2].T
    flags = lines[(lines==0).any(axis=1)]
    assert flags.shape == (5,3) and np.all(flags[:,0] == 0)
    sign = None
    for y,z in flags[:,1:]:
        det = G[0,a]*G[y,b]-G[0,b]*G[y,a]
        def weights(i):
            return (d[i]<=1).astype(np.int64)-(d[i]==2)
        coeff = weights(y)-weights(z)
        J = np.flatnonzero(coeff)
        M = ((G[basis][:,a]*det)@G[b][:,J]-
             (G[basis][:,b]*det)@G[a][:,J])
        # 24 times the difference of residual projections contributes
        # the coefficients above. The extra factor 3 is the normalization.
        Q = (M*coeff[J])@G[J]
        if sign is None:
            sign = 1 if np.array_equal(Q,72*L[basis]) else -1
        assert np.array_equal(Q,sign*72*L[basis])
    print('Canonical formula agrees at all five flags at zero, up to a common sign.')


def glue(d, lines, G, L, gens):
    # Pull each evaluation back to the root. Verify exchange on coordinates
    # spanning V by exact elimination modulo 101, independently of verify.py.
    B = G.copy() % 101
    basis = []
    for j in range(len(G)):
        i = len(basis)
        nz = np.flatnonzero(B[i:,j])
        if not len(nz):
            continue
        B[[i,i+nz[0]]] = B[[i+nz[0],i]]
        B[i+1:] = (B[i+1:] - (B[i+1:,j,None]*pow(int(B[i,j]),-1,101)%101)*B[i])%101
        basis.append(j)
        if len(basis) == 78:
            break
    assert len(basis) == 78
    flag_check(d, lines, G, L, basis)
    back = np.zeros_like(d, dtype=np.int32)
    back[0] = np.arange(len(d))
    queue = [0]
    seen = {0}
    inverses = np.argsort(gens,axis=1)
    for x in queue:
        for g, gi in zip(gens,inverses):
            y = int(g[x])
            if y not in seen:
                back[y] = back[x,gi]
                seen.add(y)
                queue.append(y)
    assert len(seen) == len(G)
    C = back[:,basis]
    n = 0
    for r in np.array_split(np.arange(len(G)), 80):
        i,j = np.nonzero(d[r] == 3)
        i = r[i]
        a = L[back[i,j,None],C[i]]
        b = L[back[j,i,None],C[j]]
        assert np.array_equal(a,-b)
        n += len(i)
    assert n == 1123200
    print(f'Exchange verified on all {n:,} ordered pairs, using only the transported local map.')


def model():
    path = Path(__file__).with_name('generators.npy')
    d, lines = check.build(path)
    G = np.array([16,-8,4,-2,1], dtype=np.int64)[d]
    gens = np.load(path, allow_pickle=False)
    for g in gens:
        assert np.array_equal(d[g][:,g],d)
    # Intersection array tested on a representative of the checked point orbit.
    C = csr_matrix((d == 1).astype(int))
    R = np.array([[0,10,0,0,0],[1,1,8,0,0],[0,1,1,8,0],[0,0,1,1,8],[0,0,0,5,5]])
    assert np.array_equal(C@np.eye(5,dtype=int)[d[0]],R[d[0]])
    line_test(lines, G)
    L = local(d, lines, G)
    glue(d, lines, G, L, gens)


if __name__ == '__main__':
    constants()
    if '--model' in sys.argv:
        import numpy as np
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import shortest_path
        import check
        check.np, check.csr_matrix, check.shortest_path = np, csr_matrix, shortest_path
        model()
