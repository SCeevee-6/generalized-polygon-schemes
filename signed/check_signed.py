"""Finite checks for the signed triple and evaluation rank note. Python 3.10+."""
from itertools import combinations, permutations, product
from collections import Counter
from functools import reduce
from operator import xor


def check_transport():
    # Relabel the x,z pencils using the two permutations so both are
    # identity permutations. The two independent sign choices remain.
    n = 0
    def diag(i, t):
        return 1 if i == t else -1
    for a, b in product(product((1, -1), repeat=4), repeat=2):
        for i, j in permutations(range(4), 2):
            def row(t, l):
                return diag(i,t)*a[t]*diag(l,t)*b[t]*diag(j,t)
            assert {t for t in range(4) if row(t,i)!=row(t,j)} == {i,j}
            n += 1
    print('Disagreeing labels after independent column relabeling',n)
    unit = [tuple(s*int(t==k) for t in range(4)) for k,s in product(range(4),[1,-1])]
    for three in product(unit,repeat=3):
        v = list(map(sum, zip(*three)))
        if max(map(abs,v)) <= 1:
            assert sum(abs(t) == 1 for t in v) >= 1
    assert sum(a*b**3 for a,b in zip((1,10,80,640,1024),(16,-8,4,-2,1))) == 0


def check_four():
    V=range(16)
    def chi(a,t):
        return (-1)**((a&t).bit_count()%2)
    # Distinct frequency groups are unions of disjoint 2-flats.
    planes={frozenset((0,a,b,a^b)) for a,b in combinations(range(1,16),2)}
    assert len(planes)==35
    flats={frozenset(x^v for x in p) for p in planes for v in V}
    groups={p|q for p in planes for q in flats if not p&q}
    counts=Counter()
    for g in groups:
        sums={i^j for i in g for j in g}
        A=[abs(sum(chi(i,x) for i in g)) for x in range(1,16)]
        assert sum(t*t for t in A)==64
        if g==sums:
            assert sorted(A)==[0]*14+[8]
        else:
            assert len(sums)==14 and sorted(A)==[0]*11+[4]*4
        counts[len(sums)] += 1
    assert set(counts)=={8,14}
    print('Distinct frequency sets by size of sumset',dict(counts))
    for a,b in combinations(range(1,16),2):
        assert set(Counter((chi(a,x),chi(b,x)) for x in V).values())=={4}
    for normals in combinations(range(1,16),4):
        span={reduce(xor,s,0) for k in range(5) for s in combinations(normals,k)}
        assert len(span) in (8,16)
    for parity in [-1,1]:
        pats=[(1,a,b,parity*a*b) for a,b in product([-1,1],repeat=2)]
        for w in product([-8,-4,0,4,8],repeat=4):
            L=[sum(a*b for a,b in zip(w,v)) for v in pats]
            assert sum(x*x for x in L)==4*sum(x*x for x in w)
            if 8 in map(abs,w) and set(map(abs,L))<={0,8}:
                assert set(map(abs,L))=={8} and sum(x!=0 for x in w)==1
    print('Character, normal and pattern checks passed')


def check_counts():
    for n,expected in [(26,(130,87,44)),(351,(702,468,234))]:
        for b in range(16,16*n+1):
            t,z=divmod(16*n,b)
            if b>=2*n and b*t*(t-1)+2*t*z <= 4*n*((b-16)//12):
                break
        out=(b,(2*b+2)//3,(b+2)//3)
        assert out==expected
        print('High points, defective flags, rank >=4 flags, lines',n,*out)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check_transport()
    check_four()
    check_counts()
