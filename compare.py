"""Rigorous comparison tests for the odd guided wave; pure interval arithmetic."""

from fractions import Fraction as F
import sys
from flint import arb, arb_mat, ctx


def r(v):
    v = F(v)
    return arb(v.numerator) / v.denominator


def impedance(M, a):
    # Neumann at 0; input is a value at a. Start at tiny length,
    # where the even fundamental matrix is close to the identity.
    n = M.nrows()
    unit = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    zero = arb_mat(n, n)
    G = arb_mat(
        [
            [
                (zero if (i < n) == (j < n) else unit if i < n else M)[i % n, j % n]
                for j in range(2 * n)
            ]
            for i in range(2 * n)
        ]
    )
    k = 0
    h = a
    while h * max([arb(1)] + [abs(x).upper() for x in M.entries()]) > r("1/4"):
        k += 1
        h = h / 2
    E = (G * h).exp()
    P = arb_mat([[E[i, j] for j in range(n)] for i in range(n)])
    Q = arb_mat([[E[i + n, j] for j in range(n)] for i in range(n)])
    R = Q * P.inv()
    for _ in range(k):
        R = 2 * R * M * (M + R * R).inv()
    return R


def kernel(m, high):
    if m == 0:
        return r("3/2" if high else 1), []
    if type(m) is not int or m < 2 or m % 2:
        raise ValueError("order must be even")
    terms = []
    for j in range(1, m // 2 + (0 if high else 1)):
        angle = arb(2 * j if high else 2 * j - 1) / (2 * m)
        length = 1 / angle.sin_pi()
        coeff = 2 * angle.cot_pi() ** 2 / m
        terms.append((coeff, length))
    return (1 + arb(1) / m if high else arb(1)), terms


def response(a, gamma, eta, d, terms):
    # Components g, u, (v if eta>0), z_j.
    off = 2 if eta.is_zero() else 3
    n = off + len(terms)
    M = arb_mat(n, n)
    M[0, 0] = 2
    M[0, 1] = gamma
    M[1, 0] = -1 / d
    M[1, 1] = (2 + sum(c for c, L in terms)) / d
    if off == 3:
        M[0, 2] = eta
        M[2, 0] = -1
    for j, (c, L) in enumerate(terms, off):
        M[1, j] = -c * L * L / d
        M[j, 1] = -1
        M[j, j] = L * L
    R = impedance(M, a)
    const = M.inv() * arb_mat([[int(i == 0)] for i in range(n)])
    bc = arb_mat(R)
    b = arb_mat(n, 2)
    b[0, 1] = 1
    for i in range(1, off):
        for j in range(n):
            bc[i, j] = int(i == j)
        b[i, 0] = -const[i, 0]
    for i, (c, L) in enumerate(terms, off):
        bc[i, i] += L
        b[i, 0] = -L * const[i, 0]
    y = bc.solve(b)
    J = M.inv() * R * y
    c11 = J[0, 0] + a * const[0, 0]
    c12 = y[0, 0] + const[0, 0]
    c22 = y[0, 1]
    if not c12.overlaps(J[0, 1]):
        raise ArithmeticError("nonreciprocal response")
    if not (c11 > 0 and c22 > 0):
        raise ZeroDivisionError("uncertain diagonal")
    return c12 + (c11 * c22).sqrt()


def bracket(a, p, eta, nu, m=0):
    if not (a > 0 and p > 0 and 0 <= eta < 1 and 0 < nu <= F(1, 2)):
        raise ValueError("parameter range")
    a, g, h, v = map(r, (a, 1 / F(p), eta, nu))
    return tuple(v * response(a, g, h, *kernel(m, side)) for side in [False, True])


def decision(pair):
    lo, hi = pair
    if not lo.is_finite() or not hi.is_finite():
        return "UNRESOLVED"
    if lo > hi:
        raise ArithmeticError("inconsistent comparison")
    if lo > 1:
        return "ODD"
    if hi <= 1:
        return "NONE"
    return "UNRESOLVED"


def main():
    if len(sys.argv) != 8:
        raise SystemExit("python compare.py p eta nu a1 a2 order bits")
    p, h, v, a, b = map(F, sys.argv[1:6])
    if not (0 < h < 1 and 0 < a < b):
        raise ValueError("need 0 < eta < 1 and 0 < a1 < a2")
    m, bits = map(int, sys.argv[6:])
    if bits < 64:
        raise ValueError("use at least 64 bits")
    ctx.prec = bits
    results = []
    for x in [a, b]:
        try:
            pair = bracket(x, p, h, v, m)
        except ZeroDivisionError:
            print("UNRESOLVED: insufficient precision")
            return 1
        results.append(decision(pair))
        print("width parameter", x, *[z.str(14) for z in pair], results[-1])
    if results == ["ODD", "NONE"]:
        print("CERTIFIED LOSS")
        return 0
    print("NO LOSS CERTIFICATE")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
