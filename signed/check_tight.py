"""Exact finite checks in GO24-tight-flags.md. Python 3.10+, no dependencies."""
import functools
from collections import Counter
from itertools import combinations, product

def chi(i, x):
    return (-1) ** ((i & x).bit_count() % 2)

def check_fourier():
    chars = list(range(8))
    lists = set(tuple(sorted((0,a,b,a^b))) for a,b in product(chars,repeat=2))
    counts = Counter()
    for h,k,t in product(lists,lists,chars):
        v = h + tuple(i^t for i in k)
        if max(Counter(v).values()) > 2:
            continue
        w = [abs(sum(chi(i,d) for i in v)) for d in chars[1:]]
        assert sum(a*a for a in w) <= 64
        if sum(a*a for a in w) != 64:
            continue
        assert set(Counter(v).values()) == {2}
        rank = 2 if not functools.reduce(int.__xor__,set(v)) else 3
        if rank == 2:
            assert sorted(w) == [0]*6+[8]
        else:
            assert len(set(h)) == len(set(k)) == 2
            assert sorted(w) == [0]*3 + [4]*4
        counts[(rank,len(set(h)),len(set(k)))] += 1
    print('Saturated group counts by rank and half sizes', dict(sorted(counts.items())))
    for par in [-1,1]:
        pats = [(1,i,j,i*j*par) for i,j in product([-1,1],repeat=2)]
        dot = lambda a,b:sum(i*j for i,j in zip(a,b))
        for a,b in combinations(pats,2):
            assert dot(a,b)==0
        for w in product([0,4,8],repeat=4):
            squares = [dot(s,w)**2 for s in pats]
            assert sum(squares) == 4*dot(w,w)
            if set(squares) == {64}:
                assert sorted(w) in [[0,0,0,8],[4,4,4,4]]
    print('Signed sum and energy identities passed')

def check_cycles():
    edges = list(combinations(range(4),2))
    cycles = []
    for v in product(range(2),repeat=6):
        deg = [sum(a for a,e in zip(v,edges) if i in e) for i in range(4)]
        if any(a%2 for a in deg):
            continue
        cycles.append(v)
        assert (sum(v),deg.count(0)) in [(0,4),(3,1),(4,0)]
    assert len(cycles)==8
    assert sum(sum(v)%2==0 for v in cycles)==4
    print('Cycles by number of edges',dict(Counter(map(sum,cycles))))

def check_sizes():
    def possible(s,t):
        n=max(s,26)
        e=8*n+2*s
        d,rem=divmod(e,t)
        need=t*d*(d-1)+2*d*rem
        cap=(n-s)*((t-8)//6)
        return (need <= cap+s*((t-10)//6)
                and n*t >= e+6*need+2*max(0,need-cap))
    for s in range(31,1171):
        assert 2340*s > (s+84)*(585+s)
    best = []
    for s in range(31):
        for t in range(max(s,10 if s else 8),180):
            if possible(s,t):
                best.append((t-s,s,t))
                break
        else:
            raise AssertionError
    assert min(best)[0]==85
    print('Smallest allowed (bad, split, total)',min(best))
    assert (2*85+2)//3==57
    print('Lower bounds on lines and flags', (85+2)//3, (2*85+2)//3)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check_fourier()
    check_cycles()
    check_sizes()
