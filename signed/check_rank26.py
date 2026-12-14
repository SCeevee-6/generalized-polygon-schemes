"""Finite checks used by the radius-two theorem. Python 3.10+, standard library."""
from collections import Counter
from itertools import combinations, product, permutations

def char(i,x):
    return (-1)**((i & x).bit_count()%2)

def local_sums():
    # A half records the four signed coordinates modulo its first coordinate.
    # An affine plane with ordered origin and generators p,q in the dual.
    # Fix the first origin at 0 by simultaneous translation.
    planes = sorted(set(tuple(sorted((0,p,q,p^q))) for p,q in product(range(8),repeat=2)))
    valid = Counter()
    coords = range(8)
    for a,b,t in product(planes,planes,coords):
        f = a + tuple(j^t for j in b)
        if max(Counter(f).values())>2:
            continue
        w = [abs(sum(char(i,x) for i in f)) for x in range(1,8)]
        if a==b:
            assert sum(w)<=8 and set(w)<={0,8}
        if set(a).isdisjoint({i^t for i in b}):
            bound = 8*((len(set(a))==2)+(len(set(b))==2))
            assert sum(w)<=bound
            if bound==8:assert sorted(w)==[0,0,0,0,0,4,4]
        if len(set(a))==len(set(b))==2 and sum(w)==16:
            assert sorted(w)==[0,0,0,4,4,4,4]
        valid[(len(set(a)),len(set(b)),sum(w))] += 1
    print("Two halves (sizes, absolute Fourier sum)",dict(sorted(valid.items())))
    for parity in [-1,1]:
        signs = [(1,a,b,parity*a*b) for a,b in product([-1,1],repeat=2)]
        for i,j in combinations(range(4),2):
            for c in [-1,1]:
                assert {abs(4*v[i]+4*c*v[j]) for v in signs} == {0,8}
        for p,q in combinations(signs,2):
            assert sum(a*b for a,b in zip(p,q))==0
        for p,q in product(signs,repeat=2):
            assert abs(sum(a*b for a,b in zip(p,q[:3]+(-q[3],))))==2

def matchings():
    groups = []
    for k in range(5):
        a,b,c,d = sorted(set(range(5))-{k})
        def m(i,j,l,h):return {frozenset((i,j)),frozenset((l,h))}
        groups.append((m(a,b,c,d),m(a,c,b,d),m(a,d,b,c)))
    for k,group in enumerate(groups):
        for m,n in combinations(group,2):
            possible=[q for j,g in enumerate(groups) if j!=k for q in g if not q & (m|n)]
            assert not any(len(a|b|c)==6 for a,b,c in combinations(possible,3))
    print("All 15 choices of two matchings of a color leave at most two disjoint other matchings")

def line_maps():
    # Four signs of fixed parity modulo simultaneous reversal have four classes.
    for parity in [-1,1]:
        signs=[(1,a,b,a*b*parity) for a,b in product([-1,1],repeat=2)]
        assert {sum(x[i]*y[i] for i in range(4)) for x,y in product(signs,repeat=2)}=={0,4}
        for p in permutations(range(4)):
            assert p[0]^p[1]^p[2]^p[3]==0
    print("Class characters and agreement checks passed")

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    local_sums()
    matchings()
    line_maps()
