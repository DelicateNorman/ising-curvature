"""Direct spin-space calculation: no fermionic input."""

import numpy as np
from scipy.linalg import eigh


def hadamard(a):
    a = a.copy()
    n = 1
    while n < a.shape[-1]:
        v = a.reshape(-1, 2, n)
        left, right = v[:, 0].copy(), v[:, 1].copy()
        v[:, 0], v[:, 1] = left + right, left - right
        n *= 2
    return a


def spin(n):
    N = 2**n
    H = np.diag([2 * j.bit_count() - n for j in range(N)]).astype(float)
    B = np.zeros_like(H)
    for i in range(n):
        flip = (1 << i) ^ (1 << ((i + 1) % n))
        B[np.arange(N), np.arange(N) ^ flip] -= 1
    E, U = eigh(H + B)
    psi = U[:, 0]
    W = U[:, 1:]

    def correction(x):
        return W @ ((W.T @ x) / (E[0] - E[1:]))

    D = -B / n
    v = correction(D @ psi)
    w = (
        correction(D @ v + B @ psi / (2 * n * n) - (psi @ D @ psi) * v)
        - (v @ v) * psi / 2
    )
    # Each Pauli string is X^flip Z^mask up to phase; the fourth power removes it.
    J = np.arange(N)
    xor = J[:, None] ^ J[None, :]
    a = hadamard(psi[xor] * psi)
    b = hadamard(v[xor] * psi + psi[xor] * v)
    c = hadamard(w[xor] * psi + psi[xor] * w + v[xor] * v)
    assert abs((a**3 * b).sum()) < 1e-10
    return (6 * a * a * b * b + 4 * a**3 * c).sum() / (a**4).sum()


if __name__ == "__main__":
    from minors import many

    for n in [4, 6, 8]:
        a = spin(n)
        b = many(n, [n // 2])[0]
        print(n, a, b)
        assert abs(a - b) < 1.0e-10
