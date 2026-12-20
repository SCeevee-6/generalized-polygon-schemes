"""Computational checks for GO24-reversal.md. Python 3.10+, assertions on."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

assert __debug__


def constants():
    # The two eigenvalues of the sibling swap on centered parent data.
    assert (-5+3)*(-5-1)*(-5-5) == -120
    for m in (-1, 1):
        assert 64*(m-5) + Q(120*16,360)*12*(1-m) == -256
    assert 3*32 + 6*16 == 192
    assert 64-3*32+3*16 == 16
    assert 32**3-8**3*16 == 24576
    assert 3*16+48 == 96 and 9*16+48 == 192
    assert 2*48 == 96 and 4*48 == 192
    assert 3*32+6*3*16-4*192+4*96 == 0
    assert Q(3,4)*(6-2) == 3
    # The half-means of an indicator on a half with eight parents and
    # four lines per parent have denominator 32.
    possibilities = []
    for a in product(range(-32,33), repeat=3):
        if sum(a)%64 or any(v%32 for v in a):
            continue
        scores = [sum(t*s for t,s in zip(a,word)) for word in product((-1,1), repeat=3)]
        assert all(s%64==0 for s in scores)
        if any(a):
            assert sorted(map(abs,a)) == [0,32,32]
            assert sum((s//64)**2 for s in scores)*128 == 512
            possibilities.append(a)
    assert len(possibilities)==12
    assert 1024-64*16*Q(1,4) == 768 > 512
    print('Centered coefficients, 12 nonzero sign patterns, variance and triple constants verified.')


def model():
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    import check
    check.np, check.csr_matrix, check.shortest_path = np, csr_matrix, shortest_path
    path = Path(__file__).with_name('generators.npy')
    d, lines = check.build(path)
    for perm in np.load(path, allow_pickle=False):
        assert np.array_equal(d[perm][:,perm],d)
    C = csr_matrix((d==1).astype(np.int64))
    G = np.array([16,-8,4,-2,1],dtype=np.int64)[d]
    N = np.flatnonzero(d[0]==1)
    P = np.flatnonzero(d[0]==2)
    S = np.flatnonzero(d[0]==3)
    O = np.flatnonzero(d[0]==4)
    H = C[O][:,O]
    B = C[O][:,S]
    T = C[P][:,S]
    M = C[P][:,P]
    U = C[S][:,S]
    assert (T@U-T).nnz==0
    assert (C@C)[P][:,S].shape == (80,640)
    assert ((C@C)[P][:,S]-M@T-T).nnz==0
    # L ranges over lines with one parent and two third-shell children.
    depth = d[0,lines]
    L = lines[(depth.min(axis=1)==2)&(depth.max(axis=1)==3)]
    assert L.shape==(320,3)
    ci,si = d[0,L]==2, d[0,L]==3
    parents = L[ci].reshape(-1)
    children = L[si].reshape(-1,2)
    half = N[(d[np.ix_(parents,N)]==1).argmax(axis=1)]
    direction = np.minimum(half, N[((d[np.ix_(half,N)]==1)).argmax(axis=1)])
    line_fibers = np.asarray((d[O[:,None],children[:,0]]==1) |
                             (d[O[:,None],children[:,1]]==1),dtype=np.int64)
    assert np.all(line_fibers.sum(axis=0)==16)
    assert np.all(line_fibers.sum(axis=1)==5)
    parent_fibers = (d[np.ix_(O,P)]==2).astype(np.int64)
    assert np.array_equal(parent_fibers,(B@T.T).toarray())
    assert np.all(parent_fibers.sum(axis=0)==64)
    overlaps = parent_fibers.T@line_fibers
    idx = (parents[None,:]==P[:,None]).astype(np.int64)
    assert np.all(idx.sum(axis=1)==4)
    parent_direction = direction[idx.argmax(axis=1)]
    assert np.array_equal(overlaps,16*idx+(parent_direction[:,None]!=direction[None,:]))
    # All 310 contrasts within the ten first-neighbor halves at once.
    groups = np.stack([np.flatnonzero(half==h) for h in N])
    assert groups.shape==(10,32)
    i = groups[:,1:].ravel()
    j = np.repeat(groups[:,0],31)
    v = line_fibers[:,i]-line_fibers[:,j]
    b4 = idx[:,i]-idx[:,j]
    assert np.array_equal(T@(B.T@v),16*b4)
    assert np.array_equal(G[:,O]@v,4*G[:,P]@b4)
    assert np.array_equal(G[np.ix_(P,P)]@b4,12*(b4-M@b4))
    # With no hypothesis on the contrast, the outer remainder contributes
    # T B^t (H+3I)v in (6). It must cancel -256 times the parent means.
    assert np.array_equal(T@(B.T@(H@v+3*v)),64*b4)
    print('All parent vs. other-direction line fibers and 310 centered contrasts checked.')

    # Gather the eight outward neighbors of every point on each root line.
    neighbors = np.stack([np.flatnonzero(row==1) for row in d])
    outward = [[p[p!=a] for p in lines[(lines==a).any(axis=1)]] for a in range(len(d))]
    outward = np.asarray(outward)
    def sector(x,y):
        aa = neighbors[x]
        aa = aa[d[y,aa]==2]
        assert len(aa)==8
        pairs = outward[aa].reshape(-1,2)
        pairs = pairs[d[x,pairs[:,0]]==2]
        assert pairs.shape==(32,2)
        assert np.all(d[x,pairs[:,1]]==2)
        assert np.all(d[y,pairs.ravel()]==3)
        return pairs

    total = 0
    for x,y,z in lines:
        sectors = [sector(x,y),sector(y,z),sector(z,x)]
        direct, signed = [], []
        for p,q in zip(sectors,sectors[1:]+sectors[:1]):
            block = d[np.ix_(p.ravel(),q.ravel())]
            assert np.all((block==3)|(block==4))
            adj = (block==3).astype(np.int64)
            assert np.all(adj[::2,:]+adj[1::2,:]==1)
            assert np.all(adj[:,::2]+adj[:,1::2]==1)
            direct.append(adj)
            signed.append(2*adj[::2,::2]-1)
        a,b,c = direct
        count = int(((a@b)*c.T).sum())
        assert count==24576
        total+=count
        a,b,c = signed
        assert count==32**3+int(((a@b)*c.T).sum())
        for s,t,u in [(a,b,c),(b,c,a),(c,a,b)]:
            assert np.array_equal(s@t,-8*u.T)
    assert total==2925*24576
    print(f'All {len(lines):,} lines give 24,576 triples each. Total {total:,}.')
    print('All signed cross products match, in all three orders.')


if __name__ == '__main__':
    constants()
    if '--model' in sys.argv:
        model()
