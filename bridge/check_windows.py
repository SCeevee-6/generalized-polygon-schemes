"""Exact checks for the overlapping geodesic calculation. Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import ceil

D = tuple(range(5))
pairs = list(combinations(D, 2))
match = []
for k in D:
    a, b, c, d = (i for i in D if i != k)
    match.append([((a,b),(c,d)), ((a,c),(b,d)), ((a,d),(b,c))])


def matrix_check():
    # A 2 by 2 matrix is stored in row-major order as bits from low to high.
    def rank(t):
        a,b,c,d = [(t >> i) & 1 for i in range(4)]
        return int(t != 0) + ((a*d) ^ (b*c))
    gl = [x for x in range(16) if rank(x) == 2]
    assert len(gl) == 6
    count = Counter()
    for x,y,z in product(gl, repeat=3):
        w = x ^ y ^ z
        if w not in gl:
            continue
        p,q = x ^ y, x ^ z
        if p and q:
            assert p == q and x == w and y == z
        count[rank(p), rank(q)] += 1
    print("Ordered zero-sum GL squares by two ranks", sorted(count.items()))


def moment_check():
    # Labels 0,1,2 are single, 3 full and 4 empty.
    for labels in product(range(5), repeat=5):
        active = Counter()
        for k, t in enumerate(labels):
            if t == 3:
                active.update(e for e in pairs if k not in e)
            if t < 3:
                active.update(match[k][t])
        lhs = sum(n*(n-2) for n in active.values())
        assert lhs >= 6*(labels.count(3)-2)-3*labels.count(4)
    print("Moment bound on all", 5**5, "slot types")


# Representatives, common denominators, 16 inequality and 5 equality weights.
CERT = """
00003 8 4 0 2 1 3 1 2 0 0 4 0 2 0 4 2 2 -2 -4 0 -4 -4
00103 2 0 0 1 0 1 0 0 0 1 1 0 0 1 1 0 1 -1 -1 0 -1 -1
00113 2 0 1 0 0 1 0 1 1 0 1 0 0 1 0 0 1 0 -1 -1 -1 -1
00123 4 0 1 0 1 0 2 1 0 2 0 0 2 1 1 1 2 -2 -2 -1 -2 -1
01123 6 0 3 1 0 3 2 0 1 0 3 1 0 1 2 0 3 -3 -3 -3 -1 0
01213 6 0 1 1 0 3 0 3 2 1 1 0 2 3 3 0 0 -3 0 -1 -3 -3
"""


def orbit(h):
    for perm in permutations(range(4)):
        g = perm + (4,)
        out = [None]*4
        for k in range(4):
            e = tuple(sorted(g[i] for i in match[k][h[k]][0]))
            out[g[k]] = next(t for t in range(3) if e in match[g[k]][t])
        yield tuple(out)


def certificate_check():
    # Variables s[k,t] have t=0,1,2 for single and t=3 for full.
    covered = set()
    for row in CERT.strip().splitlines():
        name, *weights = row.split()
        assert name[4] == '3'
        h = tuple(map(int,name[:4]))
        orbit_h = set(orbit(h))
        assert not covered.intersection(orbit_h)
        covered.update(orbit_h)
        den,*w = map(int,weights)
        assert len(w) == 21 and den > 0 and min(w[:16]) >= 0
        assert all(-den <= 2*z <= 0 for z in w[16:])
        coef = Counter()
        i = 0
        for e in pairs:
            available = [k for k in D if k not in e]
            label = {k:next(t for t in range(3) if e in match[k][t])
                     for k in available}
            for k in available:
                if k == 4 or label[k] == h[k]:
                    continue
                for j in available:
                    if j != k:
                        coef[j,label[j]] += w[i]
                        coef[j,3] += w[i]
                i += 1
        assert i == 16
        for k in D:
            for t in range(4):
                coef[k,t] += w[16+k]
                assert coef[k,t] >= (den if t == 3 else 0)
        rhs = Fraction(sum(w), den)
        assert rhs <= Fraction(5,3)
        print(name[:4], "orbit", len(orbit_h), "upper bound", rhs)
    assert covered == set(product(range(3),repeat=4))


def count_check():
    gap = Fraction(15,8)-Fraction(5,3)
    cost = 5*Fraction(15,8)+Fraction(6,3)
    assert cost == Fraction(91,8)
    assert 24*gap*1755 == 8775
    assert ceil(1755*gap/cost) == 33
    print("Minimum centers with no empty slots", ceil(1755*gap/cost))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    matrix_check()
    moment_check()
    certificate_check()
    count_check()
