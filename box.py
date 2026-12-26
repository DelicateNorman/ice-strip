"""Nonrigorous direct displacement and whole-water sine-grid check.

No slope reduction, pole approximation or Robin boundary conditions.
Odd at the center, even reflection at a remote end of the water box.
"""

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.fft import dct
from scipy.linalg import solve


def direct(a, p, eta, nu, n, degree, padding):
    # Restrict the inverse of the full DST-IV water operator (1-H)
    # to the n plate cells. Its inverse prices the optimal exterior.
    size = padding * n
    h = a / n
    k = (np.arange(size) + 0.5) * np.pi / (size * h)
    weights = (1 + np.hypot(1, k)) / k**2
    table = dct(weights, type=2) / (2 * size)
    i = np.arange(n)
    water = np.eye(n) + table[abs(i[:, None] - i)] - table[i[:, None] + i + 1]
    # Approximate displacement on (0,a) by polynomials vanishing at zero.
    # Odd continuation in H^2 needs no extra restriction on w'(0).
    t, q = leggauss(degree + 1)
    point = 2 * (i + 0.5) / n - 1
    basis = [Legendre.basis(j) - (-1.0) ** j for j in range(1, degree + 1)]
    V = np.column_stack([b(point) for b in basis])
    B = h / p * V.T @ solve(water, V, assume_a="pos")
    for j, weight in enumerate((eta, 2, 1)):
        X = np.column_stack([b.deriv(j)(t) for b in basis]) * (2 / a) ** j
        B += (X.T * (q * a * weight / 2)) @ X
    ends = np.array([[b(1), b.deriv()(1) * 2 / a] for b in basis])
    G = ends.T @ solve(B, ends, assume_a="pos")
    return nu * (G[1, 0] + np.sqrt(G[0, 0] * G[1, 1]))


if __name__ == "__main__":
    for case in [
        (1, 0.1, 0.04, 0.5),
        (11, 100, 0.06, 0.5),
        (30, 1, 0, 0.3),
        (30, 1, 0.001, 0.3),
        (35, 1, 0.001, 0.3),
    ]:
        v = [
            direct(*case, n, deg, pad)
            for n, deg, pad in [(256, 20, 32), (512, 28, 64), (1024, 36, 128)]
        ]
        print(
            case,
            "grids",
            *(round(x, 9) for x in v),
            "extrapolated",
            round((4 * v[-1] - v[-2]) / 3, 9),
        )
