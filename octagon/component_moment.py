"""Integer moment certificate excluding any 256-point opposite component."""
from fractions import Fraction

import numpy as np


def tree_moments(length):
    # Counts per vertex in each level of the infinite 5-regular tree.
    shell = [1] + [0] * (length + 1)
    result = [shell[0]]
    for _ in range(length):
        shell = [5 * shell[1]] + [shell[i-1] + 4 * shell[i+1] for i in range(1, length+1)] + [0]
        result.append(shell[0])
    return result


def check():
    base = [word for word in range(32) if word.bit_count() % 2 == 0]
    adjacency = np.array([[(a ^ b).bit_count() == 4 for b in base] for a in base], dtype=np.int64)
    assert np.all(adjacency.sum(axis=1) == 5)
    returns = tree_moments(7)
    moments = []
    power = np.eye(16, dtype=np.int64)
    for k, value in enumerate(returns):
        old = int(power.trace())
        assert old == 5**k + 10 + 5*(-3)**k
        moments.append(256 * value - old)
        power = power @ adjacency
    assert moments == [240, 0, 1200, 0, 10480, -1920, 104880, -67200]
    q = [6, -11, -3, 2]
    norm, numerator = (sum(a*b*moments[i+j+s] for i, a in enumerate(q) for j, b in enumerate(q))
                       for s in (0, 1))
    assert (norm, numerator) == (186400, -675360)
    assert numerator < 0 and numerator**2 > 13 * norm**2
    print("new-space moments", *moments)
    print("weighted eigenvalue mean", Fraction(numerator, norm), "< -sqrt(13)")
    # P(t)=(t+5)(t+3)(t-5). Subtracting the variance bound for the
    # sibling term gives P(t)+(2t+2)(t+5)=(t+5)(t^2-13).
    for t in range(-5, 6):
        assert (t+5)*(t+3)*(t-5) + (2*t+2)*(t+5) == (t+5)*(t*t-13)


if __name__ == "__main__":
    check()
