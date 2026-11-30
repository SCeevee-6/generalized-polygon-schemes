"""Independent checks of the ball inertia and the explicit graph exclusion."""
import numpy as np

from contracted_square_covers import classical_component, signed_lift


def check_ball():
    # Leaf-antisymmetric directions have eigenvalue -1 with multiplicity 40.
    # Four leaf symmetric values at each parent give three differences at 1.
    # On the last 21 directions use normalized sums of the four leaf pairs.
    # The five parent-antisymmetric 2-by-2 blocks have diagonal (-1,1)
    # and off-diagonal sqrt(8), hence eigenvalues +/-3.
    # Four contrasts of parent-symmetric branches have diagonal (1,1)
    # and off-diagonal sqrt(8). The radial 3-by-3 block has diagonal
    # (0,1,1) and off-diagonal sqrt(10), sqrt(8).
    # Its characteristic polynomial is (x-5)(x^2+3x-2).
    # Check these factors against integer traces of the actual ball.
    ball = np.zeros((91, 91), dtype=np.int64)
    for j in range(10):
        parent = j + 1
        ball[0, parent] = ball[parent, 0] = 1
        ball[parent, 1 + (j ^ 1)] = 1
        for k in range(8):
            child = 11 + 8*j + k
            ball[parent, child] = ball[child, parent] = 1
            ball[child, 11 + 8*j + (k ^ 1)] = 1
    # Use exact root power sums of x^2-2x-7 for the four contrast blocks.
    contrast = [2, 2]
    radial = [2, -3]
    for _ in range(2, 9):
        radial.append(-3*radial[-1] + 2*radial[-2])
        contrast.append(2*contrast[-1] + 7*contrast[-2])
    known = [(-1, 40), (1, 30), (-3, 5), (3, 5), (5, 1)]
    # Cayley-Hamilton can be checked cheaply on the distinct-root polynomial.
    identity = np.eye(91, dtype=np.int64)
    annihilator = ball @ ball - 2*ball - 7*identity
    annihilator = annihilator @ (ball @ ball + 3*ball - 2*identity)
    for value in sorted({x for x, _ in known}):
        annihilator = annihilator @ (ball - value*identity)
    assert not annihilator.any()
    power = identity
    for k in range(9):
        assert int(power.trace()) == sum(m*x**k for x, m in known) + 4*contrast[k] + radial[k]
        power = power @ ball


def check():
    check_ball()
    matches = classical_component()
    lift = signed_lift(matches)
    counts = []
    for signs in (np.ones_like(matches), 1 - 2 * (lift[::2] % 2)):
        n = len(matches)
        matrix = -np.eye(n, dtype=np.int64)
        matrix[np.arange(n)[:, None], matches] = signs
        values, basis = np.linalg.eigh(matrix)
        factor = np.rint(10**6 * basis[:, values > 0.01]).astype(np.int64)
        # Six signed entries per row of the shifted adjacency. Bound also
        # every absolute row sum of the final compressed quadratic form.
        bound = 6 * n * int(np.abs(factor).max())**2
        assert (factor.shape[1] + 2) * bound < 2**63
        gram = factor.T @ (matrix @ factor)
        assert np.all(2 * np.diag(gram) > np.abs(gram).sum(axis=1))
        counts.append(factor.shape[1])
    assert counts == [131, 193] and sum(counts) > 312
    print("positive subspace dimensions", *counts, "total", sum(counts), "ambient allowance", 312)


if __name__ == "__main__":
    check()
