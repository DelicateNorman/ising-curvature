"""Numerical quadrature independent of the beta recurrence. Not a bound."""

import numpy as np
from scipy.special import roots_legendre, ellipkm1


def direct(order):
    x, w = roots_legendre(order)
    a = (x + 1) * np.pi / 4
    w = w * np.pi / 4
    prod = np.outer(np.sin(a), np.sin(a))
    jac = np.outer(np.cos(a), np.cos(a))
    weights = np.outer(w, w)
    # Average 1/|1-rho exp(i phi)| = 2 K(rho^2)/pi.
    j0 = 2 * np.sum(weights * ellipkm1(1 - prod**2)) / np.pi
    j1 = np.sum(weights * jac / (1 - prod**2))
    # Half-angle t=(2/pi)*a^2 resolves the narrow layer at zero.
    extra = 0.0
    for t, v in zip((2 / np.pi) * a**2, (4 / np.pi) * a * w):
        D = np.sqrt((1 - prod) ** 2 + 4 * prod * np.sin(t) ** 2)
        extra += 2 / np.pi * v * np.sum(weights / (D + jac))
    result = 2 * (3 * j0 + extra - j1) / np.pi**2
    return j0, j1, extra, result


if __name__ == "__main__":
    for n in (64, 128, 256, 512):
        values = direct(n)
        print(n, *values)
    assert (
        max(
            abs(values[i] - target)
            for i, target in enumerate(
                [2.76012465249359, np.pi**2 / 8, 1.99691260131488, 1.832613677537327]
            )
        )
        < 3.0e-9
    )
