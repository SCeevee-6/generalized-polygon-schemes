"""Check three binary polynomial flags on the 2,048 labels of exterior lines."""

from collections import Counter
from itertools import combinations

import numpy as np


def at_one(f):
    """Coefficient word of f(t+1) over F_2."""
    value = 0
    for j in range(11):
        if f & (1 << j):
            for k in range(j + 1):
                if k & j == k:
                    value ^= 1 << k
    return value


# Each mask encodes the product of its selected input bits over F_2.
MONOMIALS = (
    (3, 5, 9, 12, 32, 64, 66, 72, 80, 130, 132, 144, 192, 257, 260, 272, 384, 528, 576, 1026, 1032, 1088, 1152, 1536),
    (1, 3, 5, 9, 12, 18, 33, 36, 40, 48, 65, 72, 80, 130, 132, 136, 144, 192, 257, 260, 264, 272, 320, 384, 513, 528, 576, 640, 768, 1025, 1028, 1040, 1088, 1536),
    (5, 10, 20, 24, 32, 68, 72, 129, 132, 136, 144, 258, 264, 272, 320, 384, 513, 528, 576, 1026, 1032, 1040, 1088, 1152, 1280, 1536),
)

def quadratic_example(flags):
    words = np.arange(2048)
    labels = np.array(flags).T % 32
    signs = [1 - 2 * (sum((words & m) == m for m in masks) % 2)
             for masks in MONOMIALS]
    q = np.zeros((2048, 96), dtype=np.int64)
    for i in range(3):
        q[words, 32*i + labels[i]] = signs[i]
    gram = q.T @ q
    for i, j in combinations(range(3), 2):
        for x, y in ((i, j), (j, i)):
            states = 64*labels[x] + 2*labels[y] + (signs[y] == 1)
            assert len(np.unique(states)) == 2048
        cross = gram[32*i:32*i+32, 32*j:32*j+32]
        assert (abs(cross) == 2).all()
        square = (cross // 2) @ (cross.T // 2)
        assert any(np.array_equal(square @ square, k*square) for k in (32, 64))
    identity = np.eye(96, dtype=np.int64)
    t = (80*identity - gram) // 2
    vector = np.linalg.matrix_power(8*identity - t, 3)[:, 1]
    assert vector @ t @ vector == -3407872
    print("Quadratic signed margins and pair norms pass. Joint form value -3407872.")


def main():
    flags = [(x, at_one(x), int(f"{x:011b}"[::-1], 2)) for x in range(2048)]
    assert len({tuple(v % 32 for v in row) for row in flags}) == 2048
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        for k in range(12):
            assert len({(r[i] % (1 << k), r[j] % (1 << (11-k))) for r in flags}) == 2048
        pairs = Counter((r[i] % 32, r[j] % 32) for r in flags)
        assert set(pairs.values()) == {2} and len(pairs) == 1024
        signs = {}
        for r in flags:
            pair = r[i] % 32, r[j] % 32
            sign = 1 - 2 * (((r[i] ^ r[j]) >> 5) & 1)
            assert signs.setdefault(pair, sign) == sign
        assert all(signs[a,b] == signs[a,0]*signs[0,0]*signs[0,b]
                   for a in range(32) for b in range(32))
    quadratic_example(flags)
    print("2048 distinct triples, 36 complementary prefix bijections, three rank-one sign matrices")


if __name__ == "__main__":
    main()
