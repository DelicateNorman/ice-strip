"""Check benchmark decisions at high precision and compare two numerical routes."""

from compare import bracket, decision, F, ctx
from modal import modal
from math import factorial


def controls():
    # finite-width estimates in Sections 6 and 9
    eps = F(1, 1600)
    assert sum(F(15, 2) ** i / factorial(i) for i in range(16)) > 1600
    assert F(9, 4) * 2 * eps**2 / (1 - eps**2) < F(2, 10**6)
    assert 6 * F(16, 10) / (10**6 - 6) < F(1, 50000)
    assert F(8, 5) * ((eps + eps**2) / (1 - eps**2) + eps) + F(1, 50000) < F(21, 10000)
    assert F(21, 10000) ** 2 < 2 * F(1, 500) ** 2
    assert F(9, 4) * F(1, 500) * (2 * F(8, 5) + F(1, 500)) < F(1, 20)
    assert F(13, 4) < 4 and F(3, 2) - F(2, 5) == F(11, 10) and F(11, 10) ** 2 > F(6, 5)
    # wrong domains fail
    for case in [
        [0, 1, 0, F(1, 3), 2],
        [1, 0, 0, F(1, 3), 2],
        [1, 1, 1, F(1, 3), 2],
        [1, 1, F(-1, 100), F(1, 3), 2],
        [1, 1, 0, F(3, 5), 2],
        [1, 1, 0, 0, 2],
        [1, 1, 0, F(1, 3), 3],
    ]:
        try:
            bracket(*case)
        except ValueError:
            continue
        raise ArithmeticError(case)
    print("checked reflection constants and rejected seven invalid cases")


def bench():
    ctx.prec = 1536
    diff = 0
    count = 0
    for a, g, h, n, goal in [
        (449, 40, F(0), F(3, 10), "NONE"),
        (450, 40, F(0), F(3, 10), "ODD"),
        (488, 40, F(1, 40000), F(3, 10), "NONE"),
        (492, 40, F(1, 40000), F(3, 10), "ODD"),
        (30, 1, F(0), F(3, 10), "ODD"),
        (F(1, 2), 10, F(1, 25), F(1, 2), "NONE"),
        (1, 10, F(1, 25), F(1, 2), "NONE"),
        (F(3, 2), 10, F(1, 25), F(1, 2), "NONE"),
    ]:
        old = None
        for m in [0, 2, 4, 8, 16]:
            v = bracket(a, F(1, g), h, n, m)
            if old is not None:
                assert not (v[0] < old[0] or v[1] > old[1])
                for i in (0, 1):
                    y = modal(float(a), g, float(h), m, i) * float(n)
                    diff = max(diff, abs(y - float(v[i])))
                    count += 1
            old = v
        print(
            "a",
            a,
            "p",
            F(1, g),
            "eta",
            h,
            "nu",
            n,
            *[z.str(11) for z in v],
            decision(v),
        )
        assert decision(v) == goal
    print("matrix-exponential comparisons", count, "max discrepancy", diff)
    assert diff < 1e-9
    assert decision(bracket(449, F(1, 40), 0, F(3, 10), 0)) == "UNRESOLVED"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    controls()
    bench()
