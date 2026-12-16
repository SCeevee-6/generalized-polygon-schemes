"""Check the binary block rank obstruction. Standard library, no model data."""
from itertools import product, combinations
from collections import Counter

def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)

def forms():
    # All 2^6 alternating matrices of order four.
    for v in product(range(2), repeat=6):
        a = [0]*4
        for (i,j), bit in zip(combinations(range(4),2), v):
            a[i] |= bit << j
            a[j] |= bit << i
        if rank(a) <= 2:
            yield tuple(a)

def rows(a,b,c):
    return [x | y<<4 | z<<8 for x,y,z in zip(a,b,c)]

def dot(a,b):
    return (a&b).bit_count() & 1

def exponents(g,h):
    # Labels are 0, (1,0), (0,1). Group (1,1) has the forced fourth sign.
    X=[(0,0),(1,0),(2,0),(0,1),(0,2)]
    def sgn(x,d,p):
        s,m = x
        return dot(m,d) ^ dot(s,p) ^ (g[s] if d==3 else 0)
    def zgn(z,d,p):
        t,n = z
        return dot(n,d) ^ dot(t^d,p) ^ (h[t] if d==3 else 0)
    def cross(x,z):
        val = sum((-1)**(sgn(x,d,p)^zgn(z,d,p)) for d,p in product(range(4),repeat=2))
        assert abs(val)==4
        return int(val<0)
    def polar(f):
        return tuple(sum((f(x,y)^f(X[0],y)^f(x,X[0])^f(X[0],X[0]))<<j
                         for j,y in enumerate(X[1:])) for x in X[1:])
    return polar(lambda x,y:sgn(x,*y)),polar(lambda z,y:zgn(z,*y)),polar(cross)

def main():
    J=(4,8,1,2)
    B=(2,1,0,0)
    mats=list(forms())
    assert len(mats)==36
    # The side parity functions have the same linear part.
    for a,c,e in product(range(4),range(2),range(2)):
        g=[dot(a,i)^c for i in range(4)]
        h=[dot(a,i)^e for i in range(4)]
        P,Q,R = exponents(g,h)
        assert P==Q==J
        assert R==tuple(j^((g[1]^h[2])*b) for j,b in zip(J,B))
    for bit in (0,1):
        M=tuple(j^(bit*b) for j,b in zip(J,B))
        hist=Counter(rank(rows(A,J,M)+rows(J,B,J)+rows(M,J,C))
                     for A,C in product(mats,repeat=2))
        print("twist",bit,"rank histogram",dict(sorted(hist.items())))
        assert sum(hist.values())==1296 and min(hist)==8
    print("Mixed sign and block rank tests passed.")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    main()

