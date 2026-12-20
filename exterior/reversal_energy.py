"""Exact checks for GO24-reversal-energy.md. Python 3.10+, assertions on."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb
from pathlib import Path
import sys

assert __debug__


def margins():
    # Units 1/64 for means and 1/4096 for squares.
    pairs = [(a+b, a-b) for a in range(0, 33, 2) for b in range(0, a+1, 2)]
    assert len(pairs) == 153

    def cost(p, a, other_max, bound):
        cap = min(bound, 16*((64-other_max)//16))
        return cap*(min(cap, p+a)+min(cap, p-a))//2

    count = 0
    for (p, a), (q, b), (r, c) in combinations_with_replacement(pairs, 3):
        mu, rho = p+q+r-64, a*a+b*b+c*c

        def lower(bound):
            return (4096 - cost(p, a, max(q+b, r+c), bound)
                    - cost(q, b, max(r+c, p+a), bound)
                    - cost(r, c, max(p+a, q+b), bound))

        d = lower(64)
        assert 2*(d+mu*mu-rho) >= d
        z = lower(48)+mu*mu-rho
        assert z-16*mu >= 1280  # 5/16
        if mu == 0:
            assert z >= 1408  # 11/32
            assert lower(32)-rho >= 1536  # 3/8
        count += 1
    assert count == comb(155, 3)
    print(f'{count:,} activity margins checked with the conditional caps.')


def slots():
    # The ten vertices are the pairs. An edge of color k is a matching off k.
    colors = range(5)
    pairs = list(combinations(colors, 2))
    off = [frozenset(e for e in pairs if k not in e) for k in colors]
    choices = []
    for block in off:
        match = [frozenset((e, d)) for e, d in combinations(sorted(block), 2)
                 if not set(e).intersection(d)]
        assert len(match) == 3
        choices.append([frozenset(), *match, block])
    count = 0
    for slots_at_y in product(*choices):
        r = {e: sum(e in slot for slot in slots_at_y)-1 for e in pairs}
        touched = set().union(*(e for e in pairs if r[e]))
        if all(len(slot) == 2 for slot in slots_at_y):
            assert not touched or len(touched) >= 4
            assert sum(t*t for t in r.values()) <= 12
        for k in colors:
            if slots_at_y[k] == off[k]:
                assert sum(r[e] for e in off[k]) <= 5*len(touched-{k})-8
        count += 1
    assert count == 3125
    print(f'{count:,} ordered slot patterns checked, including every full slot.')
    # A nonconstant list with no constant-sign active parent and no inactive
    # value cannot obey the active-line lower bound if the support is < 1/2.
    for g in product((-1, 0, 1), repeat=4):
        m = Q(sum(g), 4)
        if abs(m) < 1 and all((1-t*m < 1 if t else abs(m) < Q(1, 2)) for t in g):
            assert sum(map(abs, g)) <= 1
    # Counting exceptional parents at a high root with zero means.
    assert ceil(16*Q(12, 5))+8 == 47
    for s in range(40, 44):
        a = Q(s, 16)
        assert 2*(Q(4, 5)*a*a-2*a+2) < 5
    for k in range(6):
        w = 6+40+4*k
        if w >= 52:
            assert Q(30, 8)-Q(comb(k, 2), 32) >= Q(30, 8)-Q(w-52, 16)
        else:
            assert comb(k, 2) == 0
    assert 4*Q(1, 2)+4*Q(5, 16) >= Q(25, 8)


def totals():
    n = 1755
    best, min_b, count = 10**10, n, 0
    for light in range(n+1):
        # Least possible number of high roots from the off-diagonal bound.
        hmin = 0
        while (light and 64*n > 87*hmin and
               (64*n-87*hmin)**2*light > 144*hmin*(n-light)*(n-hmin)):
            hmin += 1
        for b in range(max(1, light+hmin), n+1):
            m = b-light
            w = (15*b+75*b*b//n)//2*2
            if w < 52*m+64*light:
                continue
            count += 1
            min_b = min(min_b, b)
            base = 50*m+10*light
            gap = 62*m+64*light-w
            # Scale 144 = 9*16. Eliminate the number of heavy clean roots.
            value = max(9*(base-10*(m-hmin)), 9*(base+gap), 9*base+5*gap)
            best = min(best, value)
    assert (count, min_b, best) == (276185, 866, 434880)
    assert best == 3020*144
    print(f'{count:,} possible size pairs after the spectral tests. '
          f'At least {min_b} exceptional roots, sum of adjusted energies >= {best//144:,}.')
    unit = Q(4*1024, 12*144)
    excess = 8*ceil(unit*best/8)
    assert excess == 1030832 and 2925*352 < excess
    print(f'Triple excess >= {excess:,}. Total >= {2925*24576+excess:,} in a second octagon.')


def model():
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    import check
    check.np, check.csr_matrix, check.shortest_path = np, csr_matrix, shortest_path
    d, lines = check.build(Path(__file__).with_name('generators.npy'))
    n = np.flatnonzero(d[0] == 1)
    o = np.flatnonzero(d[0] == 4)
    depth = d[0, lines]
    lines = lines[(depth.min(axis=1) == 2) & (depth.max(axis=1) == 3)]
    c = lines[d[0, lines] == 2]
    h = lines[d[0, lines] == 3].reshape(-1, 2)
    half = n[(d[np.ix_(c, n)] == 1).argmax(axis=1)]
    fibers = np.any(d[o[:, None, None], h] == 1, axis=2).astype(np.int64)
    groups = np.stack([np.flatnonzero(half == a) for a in n])
    assert groups.shape == (10, 32)
    q = fibers[:, groups[:, 1:].ravel()]-fibers[:, np.repeat(groups[:, 0], 31)]
    H = csr_matrix((d[np.ix_(o, o)] == 1).astype(np.int64))
    assert not np.any(q.T @ (H@q-q))
    assert np.count_nonzero(q) == 310*32
    print('Model root 0 only: all 310 by 310 centered contrast pairings vanish.')


if __name__ == '__main__':
    assert (-6)**3-16*(-6) == -120 and Q(-120*12, 360*4) == -1
    assert Q(16, 9)*12*48*6 == 12*512
    assert Q(512, 3*128) == Q(4, 3)
    margins()
    slots()
    totals()
    if '--model' in sys.argv:
        model()
