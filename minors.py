"""Finite-ring derivatives by separate expansion of the occupied minors."""

from itertools import combinations, islice
import numpy as np
from scipy.special import gammaln


def many(n, cutoffs):
    t = 1 / (4 * n * np.tan(np.pi * (np.arange(n) + 0.5) / n))
    ts = np.array(
        [
            np.where(np.minimum(np.arange(n), np.arange(n)[::-1]) < k, t, 0)
            for k in cutoffs
        ]
    )
    F = np.exp(1j * np.pi / n * np.outer(np.arange(2 * n), np.arange(n)))
    it = combinations(range(2 * n), n)
    accum = np.zeros(len(cutoffs))
    mass = 0.0
    while chunk := list(islice(it, 2000)):
        sites = np.array(chunk)
        V = F[sites, :]
        A = np.linalg.solve(V, V * ((-1.0) ** sites)[:, :, None])
        weight = (np.abs(np.linalg.det(V)) / (2 * n) ** (n / 2)) ** 4
        mass += weight.sum()
        tr = np.diagonal(A, axis1=1, axis2=2) @ ts.T
        assert np.max(abs(tr.real)) < 1.0e-6
        pair = np.einsum("ijk,ikj,bj,bk->ib", A, A, ts, ts, optimize=True)
        assert np.max(abs(pair.imag)) < 1.0e-5
        accum += weight @ (8 * tr.imag**2 + 2 * pair.real)
    target = np.exp(gammaln(2 * n + 1) - n * np.log(4 * n) - gammaln(n + 1))
    assert abs(mass / target - 1) < 1e-9
    return accum / mass - 2 * np.sum(ts**2, axis=1)


def single(n):
    t = 1 / (4 * n * np.tan(np.pi / (2 * n)))
    return t * t * (12 - (12 + 4 * n) / (2 * n - 1))


if __name__ == "__main__":
    for n in range(2, 13, 2):
        v = many(n, [1, 2, n // 2])
        print(n, *v, flush=True)
        assert abs(v[0] - single(n)) < 1e-9
