"""Finite arithmetic in GO24-rank28-windows.md, Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import ceil


def dot(x, y):
    return (x & y).bit_count() % 2


def check():
    even = [v for v in range(32) if dot(v,31) == 0]
    for v in even:
        assert all(dot(v, 31^(1<<k)) == dot(v,1<<k) for k in range(5))
    partitions = [v for v in range(16) if v.bit_count() == 2]
    for v, w in product(partitions,repeat=2):
        assert (dot(v,w) == 0) == (v^w in (0,15))

    count = Counter()
    for labels in product(range(4),repeat=4):
        words = [sum(dot(m,t)<<j for j,t in enumerate(labels)) for m in [1,2,3]]
        if any(w in (0,15) for w in words):
            count['witness'] += 1
        elif any(w.bit_count() % 2 for w in words):
            count['odd'] += 1
            assert len(set(labels)) == 3
        else:
            assert len(set(labels)) == 4
            assert all(dot(v,w)==1 for v,w in combinations(words,2))
            count['nonorthogonal'] += 1
    assert count == {'witness':88, 'odd':144, 'nonorthogonal':24}
    print("Full-parent ordered class lists",dict(count))

    pairs = list(combinations(range(5),2))
    for G in range(1024):
        degrees = Counter(i for j, e in enumerate(pairs) if G>>j&1 for i in e)
        D = sum(degrees.values())
        q = len(degrees)
        for p in range(1+sum(v==4 for v in degrees.values())):
            assert 9*p+8*(q>=2) <= 4*D
    print("Degree bound checked on all 1024 graphs and possible pure counts")
    per_empty = Fraction(16,6)+Fraction(1,2)
    lower = Fraction(5,24)*1755*128/per_empty
    assert 8*ceil(lower/8) == 14784
    print("Unrounded bound",lower,"rounded to multiple of eight",8*ceil(lower/8))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
