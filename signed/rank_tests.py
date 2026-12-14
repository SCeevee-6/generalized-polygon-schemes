"""Finite algebra checks and a separate Ree-Tits check for the rank note.

python rank_tests.py
python rank_tests.py data/generators.npy   # also needs model_check.py, numpy, scipy
"""
import sys
from collections import Counter
from itertools import product, combinations, permutations
from fractions import Fraction

def parity(a):
    return sum(a) % 2


def tests():
    # Exhaust all oriented local matrices with even row and column parity.
    even = [r for r in product(range(2),repeat=4) if not parity(r)]
    counts = Counter()
    for rows in product(even, repeat=4):
        cols = list(zip(*rows))
        if any(map(parity, cols)):
            continue
        def classes(vectors):
            return [tuple(b ^ v[0] for b in v[1:]) for v in vectors]
        n = len(set(classes(rows)))
        assert n == len(set(classes(cols))) and n in [1,2,4]
        assert sum(sum(v)==2 for v in cols)%2 == (n==4)
        counts[n] += 1
    assert sum(counts.values()) == 512
    print("4 by 4 parity matrices by number of classes",dict(counts))
    # Check all real rank and residual estimates used for a group of four signs.
    patterns = list(product([1,-1],repeat=4))
    for p in patterns:
        for q in patterns:
            d = sum(a*b for a,b in zip(p,q))
            assert d in ([-4,0,4] if parity([i<0 for i in p+q])==0 else [-2,2])
            if abs(d)==2:
                assert all(abs(Fraction(s,8)-Fraction(d,8))>=Fraction(1,8)
                           for s in (-1,1))
    # Affine spans on the four classes and odd forms on that space.
    for order in permutations(range(4)):
        assert len({order[j]^order[j^1] for j in range(4)}) == 1
        assert len({order[j]^order[j^2] for j in range(4)}) == 1
    for bits in product(range(2),repeat=4):
        if parity(bits):
            assert sum((-1)**b for b in bits) in (-2,2)
    # The same-target argument, checking the three signs on paired leaves.
    # For fixed sector names and labels, conditional leaf means for the
    # product at one sector are either +1, -1, or 0. If the product at i
    # is constant, pairing with j gives event probability (1 + c_i m_j)/2.
    good = set()
    for m in product([-1,0,1],repeat=3):
        probs = {1+m[i]*m[j] for i,j in permutations(range(3),2) if m[i]}
        if len(probs)==1:
            val=probs.pop()
            if m[0] and m[1]: assert val==2
            if m[0] and not m[1]: assert val==1
            good.add((sum(bool(x) for x in m),val))
    assert good=={(3,2),(1,1)}
    print("Feasible (number assigned, twice frequency)",sorted(good))
    # Line eigenvalues from the intersection array and the spectral count.
    evals = []
    for a in [7,3,-1,-3]:
        v = a*a - 3*a -12
        w = (a-3)*v - 8*a
        evals.append(-1-a-v-w)
    print("Nonprincipal line opposition eigenvalues",evals)
    assert min(evals)==-32
    for b in range(170):
        size = 2925-7*b
        assert size*2 > 2925
        assert 13*b < 2925-Fraction(65,64)*size*(1-Fraction(size,2925))
    assert 13*170 >= 2925-Fraction(65,64)*1735*(1-Fraction(1735,2925))
    print("Mark bound",170)


def model(path):
    import numpy as np
    from model_check import build,rank2
    d,lines = build(path)
    p=d==4
    n=len(d)
    g=np.array([16,-8,4,-2,1],dtype=np.int32)[d]
    # The distance-three matrix K is also built directly from the local
    # sign matrices at one point. Point transitivity is checked by build().
    adj=np.array([[l[l!=x] for l in lines[(lines==x).any(1)]] for x in range(n)])
    first=p.argmax(axis=1)
    aa=adj[:,:,0].copy()
    rev=p[aa,first[:,None]]
    aa[rev]=adj[:,:,1][rev]
    ng=g[aa].sum(axis=1,dtype=np.int32)
    assert (ng%2==0).all()
    v=-g-ng//2
    k=v[:,aa].sum(axis=2,dtype=np.int32)%2
    assert not k.any()
    for h in np.flatnonzero(d[0]==3):
        ai=adj[0][d[h,adj[0]].min(axis=1)==4,0]
        bj=adj[h][d[0,adj[h]].min(axis=1)==4,0]
        m=p[np.ix_(ai,bj)]
        assert m.shape==(4,4)
        assert len(np.unique(m^m[:,0,None],axis=0))==2
    r,t,k0=rank2(p),rank2(np.vstack([p,v%2])),rank2(k)
    ds=rank2(p[d[0]<=2])
    ss=[rank2(p[d[u].min(axis=0)<=1]) for u in lines[(lines==0).any(1)]]
    print("Ree-Tits r,t,k,d_0 and s_U through 0",r,t,k0,ds,ss)
    assert (r,t,k0,ds,ss)==(26,52,0,14,[8]*5)
    assert 2*t-r-k0==78
    for u in lines[(lines==0).any(1)]:
        bases=[]
        for x in u:
            groups=[]
            for a in np.flatnonzero((d[x]==1)&~np.isin(np.arange(n),u)):
                groups.extend([l[l!=a] for l in lines[(lines==a).any(1)] if x not in l])
            bases.append(np.array(groups))
        def gram(u,v):
            return (g[np.ix_(u[:,0],v[:,0])]-g[np.ix_(u[:,0],v[:,1])]
                    -g[np.ix_(u[:,1],v[:,0])]+g[np.ix_(u[:,1],v[:,1])])
        for i,b in enumerate(bases):
            assert np.array_equal(gram(b,b),48*np.eye(32))
            for c in bases[i+1:]:
                assert (abs(gram(b,c))==6).all()
    print("Model frame checks passed")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    tests()
    if len(sys.argv)>1: model(sys.argv[1])
