"""Independent axis, weight and valuation checks for E8_ALL_PHASE_AXIS.md.

Use python -B tools/check_e8_all_phase_axis.py with SymPy.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod
import sympy as sp


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y, k=1):
    return tuple(a + k * b for a, b in zip(x, y))


def radial(w):
    assert (w[7] + w[6]) % 2 == 0
    return (w[7] + w[6]) // 2


def moments(M, N, sign):
    # Doubled Euclidean coordinates.
    f = c = d = 0
    for w, m in M.items():
        if radial(w) != N:
            continue
        y = (w[7] - w[6]) // 2
        coeff = m * (sign if y % 2 else 1)
        f += coeff
        c += coeff * w[0] ** 2
        d += coeff * y**2
    assert c % 4 == 0 and d % 2 == 0
    return f, c // 4, d // 2


def root_check():
    R = set()
    for i, j in combinations(range(8), 2):
        for a, b in product([-2, 2], repeat=2):
            w = [0] * 8
            w[i], w[j] = a, b
            R.add(tuple(w))
    half = [v for v in product([-1, 1], repeat=8) if sum(v) % 4 == 0]
    R.update(half)
    assert len(R) == 240
    assert {(1, 0), (0, 1)} <= {(radial(w), (w[7] - w[6]) // 2) for w in R}
    for i, j in combinations(range(6), 2):
        diffs = set()
        for w in half:
            u = list(w)
            u[i] *= -1
            u[j] *= -1
            assert tuple(u) in R
            diffs.add(add(w, u, -1))
        assert len(diffs) == 4 and all(sum(x * x for x in d) == 8 for d in diffs)

    B = sp.Matrix(
        [[1] + [-1] * 6 + [1], [2, 2] + [0] * 6]
        + [[-2 * int(j == i) + 2 * int(j == i + 1) for j in range(8)] for i in range(6)]
    )
    C = B * B.T / 4
    assert C.det() == 1
    fund = (C.inv() * B).tolist()
    fund = [tuple(map(int, r)) for r in fund]
    assert radial(fund[6]) == 3 and radial(fund[7]) == 2
    rho = tuple(map(sum, zip(*fund)))
    assert all(dot(rho, b) == 4 for b in B.tolist())
    pos = [a for a in R if dot(a, rho) > 0]
    assert len(pos) == 120
    weyl_vector_check(pos)
    top = add(fund[6], rho)
    assert prod(Fraction(dot(top, a), dot(rho, a)) for a in pos) == 30380

    A = list(R) + [(0,) * 8] * 8
    base = Counter(A)
    # Compute q=0 by the complete exterior square; do not insert E7
    # characters or the moment formulas from the proof.
    exterior = Counter(add(a, b) for a, b in combinations(A, 2))
    exterior.subtract(base)
    assert min(exterior.values()) >= 0 and sum(exterior.values()) == 30380
    assert max(radial(t) for t in exterior) == 3
    assert moments(exterior, 2, +1) == (1673, 684, 684)
    assert moments(exterior, 2, -1)[0] == 9

    # Compute q=1 via simple strings and Freudenthal, independently of
    # the parabolic first layer calculation for arbitrary positive q.
    lam = add(fund[6], fund[7])
    bound = radial(lam) - 1
    simple = [tuple(map(int, b)) for b in B.tolist()]
    weights = {lam}
    queue = [lam]
    for mu in queue:
        for b in simple:
            for i in range(1, dot(mu, b) // 4 + 1):
                nu = add(mu, b, -i)
                if radial(nu) < bound:
                    break
                if nu not in weights:
                    weights.add(nu)
                    queue.append(nu)
    top = add(lam, rho)
    mult = {lam: 1}
    for mu in sorted(weights, key=lambda x: -dot(x, rho))[1:]:
        u = add(mu, rho)
        den = dot(top, top) - dot(u, u)
        total = 0
        for a in pos:
            y = add(mu, a)
            while y in mult:
                total += 2 * dot(y, a) * mult[y]
                y = add(y, a)
        assert den > 0 and total > 0 and total % den == 0
        mult[mu] = total // den
    assert sum(mult.values()) == 56 + 3136
    for sign in (1, -1):
        expected = (56, 12, 12) if sign == 1 else (8, 4, -12)
        assert moments(base, 1, sign) == expected
        assert moments(exterior, 3, sign) == expected
        assert moments(mult, 5, sign) == expected
        f, d, y = expected
        second = (f * f, 2 * f * d, 2 * f * y)
        assert moments(mult, 4, sign) == second
        print("pin", sign, "q=0/1 top", expected, "q=1 layer two", second)
    print("Exterior square dimension 30380. Freudenthal layer weights", len(mult))
    assert moments(base, 0, +1) == (134, 36, 36)
    assert moments(base, 0, -1)[0] == 6
    return exterior


def vp(n, p):
    assert n != 0
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def lift(N, p, sign, exterior):
    e = vp(N, p)
    if N == 3:
        assert sign == 1
        layers = [moments(exterior, N - j, sign) for j in range(7)]
    else:
        # Stress the valuation comparison by arbitrary integral lower
        # coefficients. They are not supposed to be character data.
        f, d, y = (56, 12, 12) if sign == 1 else (8, 4, -12)
        layers = [(f, d, y), (f * f, 2 * f * d, 2 * f * y)]
        layers += [(j * (-1) ** j, 2 * j + 1, 3 - 5 * j) for j in range(2, 6)]

    def at(s, col, n):
        return sum(s**j * r[col] * (N - j) ** n for j, r in enumerate(layers))

    s = 0
    mod = p
    for _ in range(4 * e + 5):
        good = [s + j * mod for j in range(p) if at(s + j * mod, 0, 2) % (p * mod) == 0]
        assert len(good) == 1
        s = good[0]
        mod *= p
    assert vp(s, p) == 2 * e and vp(at(s, 0, 1), p) == e
    for col in [1, 2]:
        T = at(s, col, 0)
        DT = at(s, col, 1)
        m = layers[0][0]
        tau = layers[0][col]
        assert vp(T, p) == vp(tau, p)
        assert vp(DT, p) == vp(tau, p) + e
        G = at(s, 0, 1)
        residue = Fraction(G * DT * tau, T * T * m * N * N)
        assert (
            residue.denominator % p
            and (residue.numerator - residue.denominator) % p == 0
        )
    print("Hensel check", N, p, sign, e)


def curvature_check():
    # Verify the radial graph Hessian for a generic local potential with
    # one radial, one transverse variable and nonconstant mixed moment.
    z, w, t, h, c, d, g = sp.symbols("z w t h c d g", nonzero=True)
    phi = (
        g * z + c * z**3 / 6 + t * w**2 / 2 + h * z * w**2 / 2 + d * z * z * w * w
    )
    H = sp.hessian(phi, (z, w))
    # Stationary determinant starts c*t*z+(2*d*t-h^2)*w^2.
    z0 = (h * h - 2 * d * t) * w * w / (c * t)
    assert sp.series(H.det().subs(z, z0), w, 0, 3).removeO() == 0
    y = phi.diff(w).subs(z, z0)
    r = phi.diff(z).subs(z, z0)
    assert sp.series(r - g - h * y * y / (2 * t * t), w, 0, 3).removeO() == 0


def weyl_vector_check(pos):
    # Every chosen positive root has nonnegative X degree. Split its
    # angular sign directly in the Euclidean frame.
    pieces = {}
    for a in pos:
        k = (radial(a), ((a[7] - a[6]) // 2) % 2)
        n, d, y = pieces.get(k, (0, 0, 0))
        pieces[k] = (
            n + 1,
            d + Fraction(a[0] ** 2, 4),
            y + Fraction((a[7] - a[6]) ** 2, 8),
        )
    assert pieces == {
        (0, 0): (31, 10, 2),
        (0, 1): (32, 8, 16),
        (1, 0): (32, 8, 0),
        (1, 1): (24, 4, 12),
        (2, 0): (1, 0, 0),
    }
    assert sum(n * h for (h, _), (n, _, _) in pieces.items()) == 58
    assert all((3 * j * j + 1) % 29 != 0 for j in range(29))
    assert 10**24 * 840**8 < 29**1680
    x, m = sp.symbols("x m")

    def num(f):
        return sp.cancel(f).as_numer_denom()[0]

    def sylvester(F, H):
        # Coefficients as polynomials over Z[m]. Compute the square
        # determinant and also check it against Euclidean elimination.
        a = sp.Poly(F, x).all_coeffs()
        b = sp.Poly(H, x).all_coeffs()
        rows = []
        for row, count in [(a, len(b) - 1), (b, len(a) - 1)]:
            rows.extend([[0] * j + row + [0] * (count - 1 - j) for j in range(count)])
        R = sp.Matrix(rows).det(method="domain-ge")
        assert sp.expand(R - sp.resultant(F, H, x)) == 0
        return sp.Poly(R, m, domain=sp.ZZ)

    for sign in (1, -1):
        V = (
            29 * (m - 1)
            - 32 * x / (1 - x)
            - 24 * sign * x / (1 - sign * x)
            - 2 * x * x / (1 - x * x)
        )
        F = num(V**2 - x * V.diff(x))
        for k in range(1, 2 if sign == 1 else 3):
            # Rebuild A from the root moments, independently of k_a.
            A = sum(
                (
                    row[k]
                    * (
                        (m * m - 1) * sp.Rational(3 if sign**j == -1 else 1, 12)
                        if h == 0
                        else (x**h * sign**j) / (1 - x**h * sign**j) ** 2
                    )
                )
                for (h, j), row in pieces.items()
            )
            H = num(A)
            R = sylvester(F, H)
            assert sum(abs(a) for a in R.all_coeffs()) < 10**24
            Q, r = sp.div(R, sp.Poly(m * m - 1, m), domain=sp.ZZ)
            assert r.is_zero and Q.degree() == 6
            if Q.LC() < 0:
                Q = -Q
            a, b, c, d = Q.nth(6), -Q.nth(4), Q.nth(2), -Q.nth(0)
            assert min(a, b, c, d) > 0 and b + c + d < 100 * a
            assert all(Q.nth(i) == 0 for i in (1, 3, 5))
            print("Weyl-vector resultant", sign, k, sp.factor(R.as_expr()))


def weyl_hensel_controls():
    # Independently evaluate the geometric sums themselves, including
    # the interior of the large-cancellation progression. Truncation is
    # exact at this precision because v(s)>=1 throughout.
    p, k = 29, 11
    M = p**k
    for m in [2, 3, 28, 29, 30, 57, 840, 842, 1681, 29**3 - 1]:
        for sign in [1, -1] if m % 2 else [1]:
            N = 29 * (m - 1)

            def moments(z):
                sums = [
                    sum(i**d * pow(z, i, M) for i in range(min(k, m))) % M
                    for d in range(4)
                ]
                a, b, c = (u * pow(sums[0], -1, M) % M for u in sums[1:])
                return a, (b - a * a) % M, (c - 3 * a * b + 2 * a**3) % M

            def values(s):
                a, b, c = moments(s)
                h, j, l = moments(sign * s)
                u, v, _ = moments(s * s)
                V = (N - 32 * a - 24 * h - 2 * u) % M
                Q = (V**2 + 32 * b + 24 * j + 4 * v) % M
                A = (
                    (18 if sign == 1 else 34) * (m * m - 1) * pow(12, -1, M)
                    + 8 * b
                    + 4 * j
                )
                B = (18 if sign == 1 else 50) * (m * m - 1) * pow(12, -1, M) + 12 * j
                return Q, V, A % M, B % M, (-8 * c - 4 * l) % M, (-12 * l) % M

            s = 0
            for i in range(1, k):
                d = p**i
                q = values(s)[0]
                shift = (values(s + d)[0] - q) // d
                s = s + d * ((-(q // d) * pow(shift, -1, p)) % p)
            Q, V, A, B, dA, dB = values(s)
            assert Q == 0 and vp(s, p) == 2 * vp(N, p)
            assert A and B and vp(V, p) == vp(N, p)
            if sign == -1 and (m + 1) % p**2 == 0:
                assert ((V * A + dA) * B**2 - (V * B + dB) * A**2) % M
    print("Weyl-vector geometric-sum controls passed.")


def progression_check():
    # Adjoint top. The arithmetic does not require the lower character
    # coefficients beyond integrality. Vary them as a control.
    p = 11
    assert pow(5, 10, p * p) * pow(133, -10, p * p) % (p * p) == 89
    for q in (10, 21, 120):
        N = 2 + 2 * q
        e = vp(N, p)
        mod = p ** (5 * e + 4)
        outputs = []
        for sign, m, r in ((1, 133, 56), (-1, 5, 8)):
            coeff = [m, m * r, 133 + sign, 2 - sign, -7]

            def poly(s, k):
                return sum(c * s**j * (N - j) ** k for j, c in enumerate(coeff))

            s = 0
            a = p
            while a < mod:
                candidates = [
                    s + j * a for j in range(p) if poly(s + j * a, 2) % (p * a) == 0
                ]
                assert len(candidates) == 1
                s = candidates[0]
                a *= p
            assert vp(s, p) == 2 * e and vp(poly(s, 1), p) == e
            # Multiply g by p^(2 e N-e) before taking the ratio.
            outputs.append(
                poly(s, 1) // p**e * pow(s // p ** (2 * e), -N, p ** (3 * e))
            )
        ratio = outputs[1] * pow(outputs[0], -1, p ** (3 * e))
        assert (133 * ratio * 7**N - 5) % p ** (3 * e) == 0
        assert pow(ratio, p - 1, p**2) == 89


if __name__ == "__main__":
    A = root_check()
    curvature_check()
    progression_check()
    weyl_hensel_controls()
    for p, e in [(3, 1), (3, 2), (3, 4), (5, 1), (5, 2), (7, 1), (7, 3), (11, 1)]:
        for sign in (1,) if p ** e == 3 else (-1,) if p == 7 else (-1, 1):
            lift(p**e, p, sign, A)
    print("All fixed-axis controls passed.")
