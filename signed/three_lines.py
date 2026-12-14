"""Exact finite checks for the three-line criterion and the exceptional set.
Run with python3 three_lines.py. No model files or third-party modules needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

D = frozenset(range(5))
pairs = list(map(frozenset, combinations(D, 2)))
edges = [frozenset((a, b)) for a, b in combinations(pairs, 2) if a.isdisjoint(b)]
color = {m: next(iter(D.difference(*m))) for m in edges}
pencils = [[m for m in edges if color[m] == i] for i in D]


def core(allowed):
    while True:
        degree = Counter(p for m in allowed for p in m)
        new = [m for m in allowed if all(degree[p] >= 2 for p in m)]
        if len(new) == len(allowed):
            return new
        allowed = new


def verify_case(chosen, direct):
    plain = chosen[:direct]
    twisted = chosen[direct:]
    A = frozenset().union(*plain)
    T = frozenset().union(*twisted)
    if len(A) != 2*len(plain) or len(T) != 2*len(twisted):
        return 'repeat'
    allowed = []
    for m in edges:
        if m & A or m in twisted:
            continue
        i = color[m]
        if i < len(chosen) and chosen[i] in twisted:
            other, = [g for g in pencils[i] if g != chosen[i] and g != m]
            # Products of any two characters from distinct matchings
            # in the same slot run over the third matching.
            assert {u ^ v for u in chosen[i] for v in m} == set(other)
            if other & T:
                continue
        allowed.append(m)
    H = core(allowed)
    if not H:
        return 'empty'
    # Confirm it is one cycle. Then every nonempty subgraph of
    # minimum degree two is the entire cycle.
    vertices = frozenset().union(*H)
    assert all(sum(v in m for m in H) == 2 for v in vertices)
    seen = set(H[0])
    for _ in range(len(H)):
        for m in H:
            if seen & m:
                seen.update(m)
    assert seen == vertices
    used = Counter(color[m] for m in H)
    if len(H) == 6:
        assert sorted(used.values()) == [2, 2, 2]
        outside = D.difference(used)
        for i in used:
            missing, = [m for m in pencils[i] if m not in H]
            assert outside in missing
    elif len(H) == 5:
        assert len(used) == 5 and plain
        for g in plain:
            h, = [m for m in H if color[m] == color[g]]
            assert h != g
            third, = [m for m in pencils[color[g]] if m != g and m != h]
            assert third not in H
            assert {u ^ v for u in g for v in h} == set(third)
    else:
        assert len(H) == 9 and direct == 0 and len(used) == 5
        unused, = [p for p in pairs if p not in vertices]
        for i in range(3):
            h, = [m for m in H if color[m] == i]
            assert unused in {u ^ v for u in chosen[i] for v in h}
    return str(len(H))


def check_cycles():
    assert len(edges) == 15 and all(len(g) == 3 for g in pencils)
    for pencil in pencils:
        for left, right in combinations(pencil, 2):
            assert not core([m for m in edges if not m & (left | right)])
    two_direct = Counter(verify_case(chosen, 2) for chosen in product(*pencils[:2]))
    assert two_direct == {'repeat': 3, '5': 6}
    print('Two direct assignments:', dict(two_direct))
    rows = []
    for direct in range(4):
        counts = Counter(verify_case(chosen, direct) for chosen in product(*pencils[:3]))
        rows.append([counts[c] for c in ['repeat', 'empty', '5', '6', '9']])
    assert rows == [[19, 6, 0, 0, 2], [9, 6, 6, 6, 0],
                    [9, 6, 12, 0, 0], [19, 8, 0, 0, 0]]
    print('direct, repeated, empty, C5, C6, C9')
    for i, row in enumerate(rows):
        print(i, *row)
    print('Choices with the three directions fixed:',
          sum(sum(r) * w for r, w in zip(rows, [1, 3, 3, 1])))


def spectrum(t):
    # A A_1 = 10 I + A_1 + A_2 and A A_2 = 8 A_1 + A_2 + A_3.
    p2 = t*t - t - 10
    p3 = (t-1)*p2 - 8*t
    return (1, p2, p3)


def capacity(coeff, lower, b):
    def eig(t):
        return sum(c*v for c, v in zip(coeff, spectrum(t)))
    r = max(abs(eig(t)) for t in [5, 1, -3, -5])
    N = 1755
    excess = N*lower - b*eig(10)
    assert excess > 0
    return Fraction(r*r*b*(N-b)*N, excess*excess)


def check_counts():
    assert spectrum(10) == (1, 80, 640)
    for b in range(1, 187):
        assert 5+Fraction(5*b, 1755) < 6
        assert capacity((4, 8, 1), 8*32+64, b) < 35
        assert capacity((20, 12, 5), 12*32+5*128, b) < 10
    # One marked attachment per marked line.
    assert 32+128+(4*(128-10*9)+4)//5 == 191
    # Costs in the tree at a marked line.
    heavy = 8+8*4
    light = 8+2*8
    minimum = 8+2*light
    assert (heavy, light, minimum) == (40, 24, 56)
    assert 8+4*light+minimum+heavy > 186
    assert 2*minimum+heavy+3*(heavy-light) > 186
    assert 3*minimum+2*(heavy-light) > 186
    assert 2*minimum+heavy+2*(heavy-light)+3 == 187
    assert 3*minimum+(heavy-light)+3 == 187
    assert 3*sum(2**i for i in range(4)) == 45 > 34
    assert 187*480 == 89760
    print('Exact spectral and tree bounds verified')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are enabled.')
    check_cycles()
    check_counts()
