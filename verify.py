"""Rational bounds on the normalized half-line Lyapunov integral."""

from fractions import Fraction as Q
from math import isqrt


def E(u):
    return (1 + 2 * u) / (1 + Q(8, 5) * u)


def X(u):
    return max(0, (1 - Q(16, 5) * u * u) / (1 + Q(8, 5) * u) ** 2)


def R(u):
    s = 2 * u + Q(18, 5) * u * u
    low = Q(isqrt(s.numerator * 10**18 // s.denominator), 10**9)
    return low, low + Q(1, 10**9)


def run(n):
    # u in [0,sqrt(5)/4], q in {0,.71} by concavity.
    least = 1
    worst = 0
    for j in range(n):
        lft = Q(14 * j, 25 * n)
        rgt = Q(14 * (j + 1), 25 * n)
        a, b = E(lft), E(rgt)
        m, M = X(rgt), X(lft)
        for q in [0, Q(71, 100)]:
            p = (1 + q * R(lft)[0]) / b
            P = (1 + q * R(rgt)[1]) / a
            # x^2 in [m,M], h2(0)=-x*p, p in [p,P].
            den = 2 * (b + 1) * (b + M)
            f = a + 1 + 2 * m * p + p * p * m * m + m
            g = M * P * P * (b * b + b) - 2 * a * m * p + P * P * M * M + M
            least = min(least, (f - Q(9, 4) * g) / den)
            worst = max(worst, M * P * P)
    print(
        "cells", n, "gap at least", float(least), "squared ratio at most", float(worst)
    )
    if least <= Q(1, 20) or worst >= Q(3, 2):
        raise ArithmeticError("refine")


if __name__ == "__main__":
    run(512)
