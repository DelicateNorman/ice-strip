"""Independent floating point check using decaying and reflected exponentials."""

import numpy as np
from scipy.linalg import expm, sqrtm


def modal(a, gam, eta, m, hi):
    angles = np.arange(2 if hi else 1, m, 2) * np.pi / (2 * m)
    inv = np.sin(angles) ** 2
    al = 2 * np.cos(angles) ** 2 / (m * inv)
    lam = 1 / np.sin(angles)
    d = 1 + int(hi) / m
    # Reverse order: exterior auxiliary variables, integral primitive,
    # fluid variable, slope. Solve for modal amplitudes, not a transfer map.
    n = len(al) + 2 + int(eta != 0)
    # Similarity scaling by sqrt(gamma*d), sqrt(eta), sqrt(gamma*c*L^2).
    A = np.zeros((n, n))
    A[-1, -1] = 2
    A[-1, -2] = np.sqrt(gam / d)
    A[-2, -1] = -A[-1, -2]
    A[-2, -2] = (2 + al.sum()) / d
    for i, c in enumerate(al):
        A[i, i] = lam[i] ** 2
        A[i, -2] = A[-2, i] = -lam[i] * np.sqrt(c / d)
    if eta:
        A[-1, -3] = np.sqrt(eta)
        A[-3, -1] = -np.sqrt(eta)
    roots = sqrtm(A)
    # Even continuation at the center. Value, derivative and integral at edge.
    E = expm(-2 * a * roots)
    val = np.eye(n) + E
    der = roots @ (np.eye(n) - E)
    integ = np.linalg.solve(roots, np.eye(n) - E)
    source = np.zeros(n)
    source[-1] = 1
    p = np.linalg.solve(A, source)
    C = val.copy()
    C[-1] = der[-1]
    rhs = np.stack((-p, source), axis=1).astype(complex)
    rhs[-1, 0] = 0
    for i, b in enumerate(lam):
        C[i] = der[i] + b * val[i]
        rhs[i, 0] *= b
    t = np.linalg.solve(C, rhs)
    j = (integ @ t)[-1] + np.array([a * p[-1], 0])
    e = (val @ t)[-1] + np.array([p[-1], 0])
    return (np.sqrt(j[0] * e[1]) + (j[1] + e[0]) / 2).real


def sweep():
    n = 0
    turned = []
    badly = 0
    uncertain = 0
    for gam in [0.1, 1, 10, 40, 100, 400]:
        for eta in [0, 1e-7, 1e-6, 1e-5, 1e-4, 0.001, 0.005, 0.01, 0.02, 0.04]:
            last = 0
            for a in np.geomspace(1, 25000, 60):
                lo, h = [modal(a, gam, eta, 8, b) for b in (False, True)]
                if lo > h + 1e-7 or not np.isfinite(lo + h):
                    raise ArithmeticError
                if h < last - 1e-6:
                    badly += 1
                if lo < last - 1e-6:
                    uncertain += 1
                    turned.append((gam, round(float(a), 5)))
                last = max(lo, last)
                n += 1
    print(
        "width samples",
        n,
        "upper below earlier lower",
        badly,
        "lower below earlier lower",
        uncertain,
    )
    print("where", sorted(set(turned)))


if __name__ == "__main__":
    sweep()
