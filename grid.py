"""Check the shifted Pfaffian, including folds, against direct grid enumeration."""

from itertools import combinations
from math import prod
import numpy as np


def pf(h):
    if h.size == 0:
        return 1
    return sum(
        (-1) ** (j + 1) * h[0, j] * pf(np.delete(np.delete(h, [0, j], 0), [0, j], 1))
        for j in range(1, len(h))
    )


def test(n):
    roots = np.exp(1j * np.pi * np.arange(2 * n) / n)
    z = roots[np.array(list(combinations(range(2 * n), n)))]
    V = z[:, :, None] ** np.arange(n)
    weights = abs(np.linalg.det(V)) ** 4
    weights /= weights.sum()
    e = z.prod(1)
    assert abs(weights @ (e**2) - 1 / (2 * n - 1)) < 1.0e-11
    assert abs(weights @ abs(z.sum(1)) ** 2 - n / (2 * n - 1)) < 1.0e-11
    grid = np.arange(2 * n) - n + 0.5

    # A product of four factors with both Fourier directions.
    def symbol(t):
        return (1 - 0.31 * t) * (1 + 0.23j / t) / ((1 - 0.46j * t) * (1 - 0.52 / t))

    vals = symbol(z).prod(1)
    denom = prod(range(1, 2 * n, 2))
    for shift in (0, 1):
        a = grid + shift
        H = (a[None, :] - a[:, None]) * np.mean(
            roots ** (a[None, :] + a[:, None])[:, :, None] * symbol(roots), axis=2
        )
        trial = pf(H) / denom
        target = weights @ (vals * e ** (2 * shift))
        print(n, shift, abs(trial - target))
        assert abs(trial - target) < 2.0e-11
        if shift:
            H[-2, -1] = 0
            H[-1, -2] = 0
            assert abs(pf(H) / denom - target) > 1.0e-3


if __name__ == "__main__":
    for n in (3, 4, 5, 6):
        test(n)
