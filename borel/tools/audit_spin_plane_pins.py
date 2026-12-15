"""Test the signed pin minors against polynomial alternants and count profiles."""

from itertools import combinations
from sage.all import QQ, PolynomialRing, matrix

X = PolynomialRing(QQ, "X").gen()


def ordinary_test(es, p, kind):
    # Use only the numerical Vandermonde condition from the statement.
    if kind == "B":
        signs = [(-1) ** e for e in es]
    else:
        signs = [(-1) ** int(e - QQ(1) / 2) * e for e in es]
    rows = [[e ** (2 * i) for e in es] for i in range(p)]
    rows += [[s * e ** (2 * i) for s, e in zip(signs, es)] for i in range(len(es) - p)]
    return matrix(QQ, rows).det() != 0


def poly_table(shift, n=50):
    # Exact Chebyshev recurrence AFTER removing the pin factors.
    # B exponent one and D exponent one-half both start with constant 1.
    polys = [X**0, X + shift]
    for _ in range(n):
        polys.append(X * polys[-1] - polys[-2])
    return polys


def actual_test(es, p, kind, sine=False):
    shift = 0 if kind == "B" else (1 if sine else -1)
    idx = [int(e) - 1 if kind == "B" else int(e) for e in es]
    rows = []
    for t, count in ((2, p), (-2, len(es) - p)):
        rows += [[table[shift, t, i][j] for j in idx] for i in range(count)]
    return matrix(QQ, rows).det() != 0


table = {
    (shift, t, i): [f.derivative(i)(t) for f in poly_table(shift)]
    for shift in (-1, 0, 1)
    for t in (2, -2)
    for i in range(10)
}


def check(es, kind):
    tests = [ordinary_test(es, p, kind) for p in range(len(es) + 1)]
    for p, v in enumerate(tests):
        assert actual_test(es, p, kind) == v
        if kind == "D":
            assert actual_test(es, len(es) - p, kind, True) == v
    return all(tests)


if __name__ == "__main__":
    for kind, m in [("B", 3), ("B", 5), ("D", 5)]:
        nr = passed = 0
        for vals in combinations(range(1, 15), m):
            if min(b - a for a, b in zip(vals, vals[1:])) < 2:
                continue
            es = [QQ(a) if kind == "B" else a + QQ(1) / 2 for a in vals]
            ok = check(es, kind)
            if all((b - a) % 2 == int(kind == "B") for a, b in zip(vals, vals[1:])):
                assert ok
            passed += int(ok)
            nr += 1
        print(
            kind,
            m + 1,
            passed,
            "of",
            nr,
            "profiles pass, exact polynomial checks agree",
        )
    for n in range(4, 11):
        assert check([QQ(1 + 3 * i) for i in range(n - 1)], "B")
        if n % 2 == 0:
            assert check([QQ(1) / 2 + 2 * i for i in range(n - 1)], "D")

    from math import factorial

    def val(i):
        return (i & -i).bit_length() - 1

    def all_hooks(m):
        # Independent factorial-product comparison through length m+1.
        for lo in range(1, m + 1):
            for hi in range(m, lo + m + 1):
                if val(factorial(hi) // factorial(lo - 1)) >= 2 * (hi - lo + 1):
                    return False
        return True

    good = [n for n in range(6, 48, 2) if all_hooks(n - 1)]
    assert good == [6, 8, 10, 12, 14, 20, 22, 24, 26, 28, 30, 36, 38, 40, 42, 44, 46]
    print("D automatic ranks through 46", good)
