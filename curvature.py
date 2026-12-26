"""Enclose the proposed curvature by beta integrals and rational telescoping."""

from math import comb
from fractions import Fraction as Q
from flint import arb as R, ctx


def mul(a, b):
    c = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def power(k, x=1):
    return [Q(comb(k, i)) * x**i for i in range(k + 1)]


def A(q):
    return R(q.numerator) / q.denominator


def corr(m, N=512, K=16):
    D = mul(power(K + 1), power(2, Q(m + 2, 2)))
    B = mul(power(2, Q(1, 2)), power(2, Q(m + 1, 2)))
    # Coefficients of t D(t) (F(n) - ratio(n)*F(n+1) - 1)
    rem = [Q(0)] + [-x for x in D] + [Q(0)] * K
    val = 0
    for j in range(K + 1):
        col = [Q(0)] * j + D + [Q(0)] * (K + 1 - j)
        for k, x in enumerate(mul(B, power(K - j))):
            col[k + j] -= x
        assert not any(col[: j + 1]) and col[j + 1] == j + 1
        a = -rem[j + 1] / (j + 1)
        val += Q(N) * a / N**j
        assert len(rem) == len(col)
        rem = [x + a * y for x, y in zip(rem, col)]
    assert not any(rem[: K + 2]) and len(rem) == 2 * K + 5
    delta = sum(abs(x) / N ** (i - 1) for i, x in enumerate(rem) if i)
    assert delta < Q(1, 10**15) and val > 0
    return val, delta


def moment(m, N=512, K=16):
    a = (R(m) + 1) / 2
    term = (R.pi().sqrt() * a.gamma() / (a + R(1) / 2).gamma()) ** 2 / 4
    acc = R(0)
    for n in range(N):
        acc += term
        term *= (
            R((2 * n + 1) * (2 * n + m + 1)) / ((2 * n + 2) * (2 * n + m + 2))
        ) ** 2
    val, eps = corr(m, N, K)
    return acc + term * A(val) / R(1, A(eps))


def enclosure(L=51):
    J = [moment(m) for m in range(L)]
    assert (J[1] - R.pi() ** 2 / 8).contains(0)
    s = R(0)
    row = J
    for i in range(L):
        s += row[0] / 2 ** (i + 1)
        row = [a - b for a, b in zip(row, row[1:])]
    s += R(0, J[0].abs_upper() / 2**L)
    print("J0, J1", J[:2], "sum", s)
    value = 2 * (3 * J[0] + s - J[1]) / R.pi() ** 2
    print("curvature", value)
    return value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.prec = 192
    result = enclosure()
    assert abs(result - R("1.832613677537327")) < R("7e-16")
