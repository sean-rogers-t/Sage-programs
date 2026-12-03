"""Independent E6 packet check. Run with sage -python from borel/.

Read the published-in-repository character coefficients and raw point lists.
Reconstruct all six fundamental characters and test the full Jacobian before
elimination, the central action, the critical triple, and Frobenius fixed counts.
"""
import json
from functools import lru_cache
from pathlib import Path

from sage.all import (
    GF,
    ZZ,
    PolynomialRing,
    diagonal_matrix,
    divisors,
    matrix,
    power_mod,
    prod,
    vector,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE.parent / "src/sage_borel/data/e6_geometry.json").read_text())
MODEL = DATA["representations"]["adjoint"]
F = GF(32003)
R = PolynomialRing(F, "t")
t = R.gen()
C = matrix(
    ZZ,
    6,
    6,
    lambda i, j: 2
    if i == j
    else -int(
        tuple(sorted((i + 1, j + 1))) in {(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)}
    ),
)
E = C.change_ring(F)


def orbit(first):
    seen = {first}
    pending = [first]
    while pending:
        w = pending.pop()
        for i in range(6):
            v = tuple(vector(ZZ, w) - w[i] * C.row(i))
            if v not in seen:
                seen.add(v)
                pending.append(v)
    return sorted(seen)


roots = orbit((2, 0, -1, 0, 0, 0))
weights = orbit((1, 0, 0, 0, 0, 0))
assert len(roots) == 72 and sorted(map(tuple, DATA["roots"])) == roots
assert len(weights) == 27 and sorted(map(tuple, DATA["weights_27"])) == weights
V = matrix(F, roots)
assert V.transpose() * V == 24 * E
assert C.det() == 3
assert all(sum(a * b for a, b in zip(w, (1, 0, 2, 0, 1, 2))) % 3 == 0 for w in roots)


def fold():
    z = tuple(map(F, (6189, 25333, 19220, 14454, 7863, 84)))

    def mon(w):
        return prod(a**b for a, b in zip(z, w))

    r = vector(F, [mon(w) for w in roots])
    H = V.transpose() * diagonal_matrix(r) * V
    assert H.rank() == 5
    v = vector(F, [1, 5594, 11063, 21915, 31355, 8014])
    assert not H * v
    # Log derivative of det H along the first fundamental coordinate.
    D = V.transpose() * diagonal_matrix([a * w[0] for a, w in zip(r, roots)]) * V
    slope = (H.adjugate() * D).trace()
    cubic = r.dot_product(vector(F, [a**3 for a in V * v]))
    assert slope and cubic == 31785
    print("log slope, kernel cubic", slope, cubic, flush=True)
    A = [mon(w) for w in weights]

    def elementary(vals):
        s = sum(vals)
        b = sum(x**2 for x in vals)
        return (
            s,
            (s * s - b) / 2,
            (s**3 - 3 * s * b + 2 * sum(x**3 for x in vals)) / 6,
        )

    c1, c3, c4 = elementary(A)
    c6, c5, _ = elementary([1 / a for a in A])
    return (24 * E).solve_right(V.transpose() * r), (c1, 6 + sum(r), c3, c4, c5, c6)


def check_degrees(g, lengths):
    # The number fixed by Frobenius^k is the sum of all cycle lengths dividing k.
    tests = {int(k) for d in lengths for k in divisors(d)}
    a = t
    for k in range(1, max(tests) + 1):
        a = power_mod(a, 32003, g)
        if k in tests:
            assert g.gcd(a - t).degree() == sum(d for d in lengths if not k % d)
    assert sum(lengths) == g.degree()


def check(seed, target, lengths=None, critical=None):
    h = vector(F, target)
    assert all(vector(F, w).dot_product(h) for w in roots + weights)
    values = matrix(F, weights) * h

    def moment(d):
        return sum(a**d for a in values)

    record = json.loads(
        (HERE / "exceptional_inverse_witnesses" / ("e6-%s.json" % seed)).read_text()
    )
    p, n, _, labels, _, (_, (elim, denom, nums)) = record[1]
    assert p == 32003 and n == 5
    # x4 and x5 here correspond to chi5 and chi6 after chi4 was eliminated.
    assert labels == ["x1", "x2", "x5", "x4", "x3"]
    f = R(elim[1]).monic()
    assert f[0] and f.gcd(f.derivative()).degree() == 0
    assert f.degree() == (2751 if critical else 2754)
    d = R(denom[1])
    assert len(nums) == 4 and d.gcd(f).degree() == 0
    a, b, z, y = [(-R(u[0][1]) * d.inverse_mod(f)) % f for u in nums]
    c4 = (b * b - 4 * a * z - 3 * b - 9 - 48 * moment(2)) % f
    xs = (a, b, t, c4, y, z)
    g = R(f.list()[::3])
    assert f == g(t**3)
    # Scaling the parameter by a cube root of unity scales chi_i by its
    # prescribed central power relative to chi_3 (charge 2).
    for x, charge in zip(xs, (1, 0, 2, 0, 1, 2)):
        assert all((2 * j - charge) % 3 == 0 for j in x.exponents())

    @lru_cache(None)
    def term(e):
        if sum(e) == 0:
            return R.one()
        left = tuple(n // 2 for n in e)
        if not any(left):
            i = e.index(1)
            left = tuple(int(i == j) for j in range(6))
            if left == e:
                return xs[i]
        return (term(left) * term(tuple(a - b for a, b in zip(e, left)))) % f

    jac = []
    for rec in MODEL["coordinates"]:
        row = [R.zero() for _ in range(6)]
        val = R.zero()
        for e, raw in rec["terms"]:
            c = F(int(raw)) / F(rec["scale"])
            val += c * term(tuple(e))
            for i, exponent in enumerate(e):
                if exponent:
                    v = e.copy()
                    v[i] -= 1
                    row[i] += c * exponent * term(tuple(v))
        assert val == moment(rec["degree"])
        jac.append(row)
    # Work in the polynomial domain, reducing only after determinant evaluation.
    bad = f.gcd(matrix(R, jac).det())
    print("seed, parameter degree, critical gcd", seed, f.degree(), bad, flush=True)
    if critical:
        assert bad == t**3 - critical[2] ** 3
        assert all(x(critical[2]) == c for x, c in zip(xs, critical))
    else:
        assert bad == 1
        check_degrees(g, lengths)
        print("Frobenius cycles", lengths, flush=True)


if __name__ == "__main__":
    target, critical = fold()
    assert list(map(int, target)) == [10041, 27794, 14904, 15211, 23892, 23516]
    check(0, target, critical=critical)
    check(3, [7797, 19419, 17833, 4273, 12122, 30013], [14, 313, 591])
    check(1, [4402, 18651, 27768, 26288, 25027, 2067], [402, 516])
