"""Independent symbolic Lyapunov and positive-coefficient proof."""

from pathlib import Path
import sympy as s

if not __debug__:
    raise RuntimeError("enable assertions")

u, z = s.symbols("u z", real=True)
A = (5 + 10 * u) / (5 + 8 * u)
m = (25 - 80 * u**2) / (5 + 8 * u) ** 2
f = 2 * u + 18 * u * u / 5
# Check the Lyapunov solution before reducing to u.
a, x, t = s.symbols("a x t")
M = s.Matrix([[a, x], [-x, 1]])
v = s.Matrix([1, -t])
den = 2 * (a + 1) * (a + x * x)
xx = a + 1 + 2 * t * x + t * t * x * x + x * x
yy = t * t * (a * a + a) - 2 * a * t * x + t * t * x * x + x * x
xy = s.cancel((-t * den + x * (xx - yy)) / (a + 1))
Y = s.Matrix([[xx, xy], [xy, yy]]) / den
assert (M * Y + Y * M.T - v * v.T).applyfunc(s.cancel) == s.zeros(2)

certificate = []
for p in (1 / A, (1 + s.Rational(71, 100) * (f + s.Rational(1, 4))) / A):
    X = A + 1 + 2 * m * p + p * p * m * m + m
    Z = m * p * p * (A * A + A) - 2 * A * m * p + p * p * m * m + m
    for gap in [X - 9 * Z / 4 - (A + 1) * (A + m) / 10, s.Rational(3, 2) - m * p * p]:
        num, div = s.cancel(gap).as_numer_denom()
        assert min(s.Poly(div, u).all_coeffs()) > 0
        n = s.degree(num, u)
        for test in [
            num.subs(u, z + s.Rational(1, 3)),
            num.subs(u, z / (3 + 3 * z)) * (1 + z) ** n,
        ]:
            w = s.Poly(s.cancel(test), z)
            certificate.append((w.degree(), min(w.all_coeffs())))
            print("degree", w.degree(), "least coefficient", min(w.all_coeffs()))
            assert min(w.all_coeffs()) > 0

# Match all four rows to the typeset table source.
paper = Path(__file__).with_name("proof.md").read_text()
for (n, c), (n2, d) in zip(certificate[::2], certificate[1::2]):
    assert n == n2 and f"&{n}&{c}&{d}" in paper
print("all eight minima match Section 8")

# m=2,4,6,8: verify rational functions without hyperbolic evaluations.
for n in [2, 4, 6, 8]:
    for high in (True, False):
        H = (1 + z) ** n
        L = (1 - z) ** n
        target = s.cancel(z * (H + L) / (H - L) if high else z * (H - L) / (H + L))
        a = z * z - 1
        approx = 1 + (a / n if high else 0)
        for j in range(1, n // 2 + (0 if high else 1)):
            theta = s.pi * (2 * j if high else 2 * j - 1) / (2 * n)
            approx += 2 * s.cos(theta) ** 2 * a / (n * (1 + s.sin(theta) ** 2 * a))
        assert s.cancel(approx - target, extension=True) == 0
        print("kernel", n, high, "exact")
