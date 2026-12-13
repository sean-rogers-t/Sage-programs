"""Checks for E6_ODD_STRETCH.md. Python 3.9+ with SymPy."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd, prod

import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def roots():
    # Generate E6 in simple roots and compute the image of the fixed-torus equations.
    cartan = 2 * s.eye(6)
    for i, j in [(1, 3), (3, 4), (4, 2), (4, 5), (5, 6)]:
        cartan[i - 1, j - 1] = cartan[j - 1, i - 1] = -1
    assert cartan.det() == 3
    assert list(3 * cartan.inv()[0, :]) == [4, 3, 5, 6, 4, 2]
    reflections = [s.eye(6) - s.eye(6)[:, i] * cartan[i, :] for i in range(6)]
    cycle = reflections[5] * reflections[4]
    fix = cycle - s.eye(6)
    assert cycle**3 == s.eye(6) and fix[:4, :] == s.zeros(4, 6)
    assert sorted(abs(x) for x in smith_normal_form(fix, domain=s.ZZ).diagonal()) == [
        0,
        0,
        0,
        0,
        1,
        1,
    ]
    seen = set()
    todo = [tuple(s.eye(6)[:, 0])]
    while todo:
        a = todo.pop()
        if a not in seen:
            seen.add(a)
            todo.extend(tuple(g * s.Matrix(a)) for g in reflections)
    assert len(seen) == 72
    # Angular projected simple roots 2,3,4 become r+s,r-s,y-r, in an even-sum basis.
    B = s.Matrix([[0, 0, 1], [1, 1, -1], [1, -1, 0]])
    assert abs(B.det()) == 2
    proj = Counter(tuple(a[1:4]) for a in seen if not a[0] and min(a) >= 0)
    actual = {tuple(B * s.Matrix(a)): c for a, c in proj.items()}
    assert actual == {
        (0, 0, 0): 3,
        (2, 0, 0): 3,
        (1, 1, 0): 3,
        (1, -1, 0): 3,
        (1, 0, 1): 3,
        (1, 0, -1): 3,
        (0, 1, 1): 1,
        (0, 1, -1): 1,
    }
    del proj[(0, 0, 0)]
    exceptions = []
    for size in range(1, len(proj) + 1):
        for A in combinations(proj, size):
            diag = smith_normal_form(s.Matrix(A), domain=s.ZZ).diagonal()
            if any(abs(d) > 1 for d in diag):
                assert sorted(map(abs, diag)) == [1, 1, 2]
                exceptions.append({tuple(B * s.Matrix(a)) for a in A})
    assert exceptions == [{(2, 0, 0), (0, 1, 1), (0, 1, -1)}]
    print("E6 fixed lattice, projected roots and all 127 saturation tests passed.")


def signs():
    # Compute both symbolic traces, removing a common sign from two columns.
    def determinant(a, eps):
        return s.Matrix(
            [[1, x * x, x**4, e, e * x * x] for x, e in zip(a, eps)]
        ).det()

    d = s.symbols("d")
    rho = [4, 3, 2, 1, 0]
    parity = [1, -1, 1, -1, 1]
    den = determinant(rho, parity)
    assert den != 0
    for sg in [-1, 1]:
        spin = determinant([4 + d, 3 + d, 2 + d, 1 + d, sg * d], parity) / den
        assert s.factor(spin - (d + 1) * (d + 2) ** 2 * (d + 3) / 12) == 0
    opposite = determinant([2 * d + 3, 4, 2, 1, 0], [-1, 1, 1, -1, 1]) / den
    assert s.factor(opposite + (d + 1) * (d + 2) / 2) == 0

    # Independent D5 Weyl sum in one-parameter limits. z_i = sign_i exp(c_i t).
    def coeff(a):
        vals = [0] * 9
        for p in permutations(range(5)):
            sn = (-1) ** sum(p[i] > p[j] for i in range(5) for j in range(i + 1, 5))
            for bits in product([-1, 1], repeat=5):
                if prod(bits) != 1:
                    continue
                v = [a[i] * b for i, b in zip(p, bits)]
                w = sn * (1 if (v[3] + v[4]) % 2 == 0 else -1)
                h = sum((i + 1) * x for i, x in enumerate(v))
                for j in range(9):
                    vals[j] += w
                    w *= h
        assert vals[:8] == [0] * 8 and vals[8]
        return vals[8]

    d0 = 9
    den1 = coeff(rho)
    assert coeff([x + d0 for x in rho]) == 1210 * den1
    assert coeff([2 * d0 + 3, 4, 2, 1, 0]) == -55 * den1

    # Half-spin weights directly, in log parameters
    # y=exp(t^2 a), r=-exp(t^3(b+c)), s=-exp(t^3(b-c)).
    a, b, c, t = s.symbols("a b c t")
    for orient in [-1, 1]:
        initial = s.S.Zero
        for u in product([-1, 1], repeat=5):
            if prod(u) != orient:
                continue
            pin_factor = -u[3] * u[4]
            log = (
                sum(u[:3]) * a * t**2 + (u[3] * (b + c) + u[4] * (b - c)) * t**3
            ) / 2
            initial += pin_factor * sum(log**k / s.factorial(k) for k in range(4))
        initial = s.Poly(initial, t)
        assert not any(initial.nth(k) for k in range(6))
        lead = s.Poly(initial.nth(6), a, b, c)
        assert set(lead.monoms()) == {(3, 0, 0), (0, 2, 0), (0, 0, 2)}
        assert lead.coeff_monomial(b**2) == -lead.coeff_monomial(c**2)
    print("Symbolic traces, signed Weyl sums at q=17 and both spin initials passed.")


def euler_projective(n, degree):
    # Euler of a smooth degree-d hypersurface in P^n by top Chern coefficient.
    from math import comb

    return sum(comb(n + 1, i) * degree * (-degree) ** (n - 1 - i) for i in range(n))


def euler_open(n, degree):
    # Delete the coordinate hyperplanes by inclusion-exclusion.
    from math import comb

    if n < 0:
        return 0
    return sum(
        (-1) ** (n - i) * comb(n + 1, i + 1) * euler_projective(i, degree)
        for i in range(n + 1)
    )


P = (3, 2, 2)


def upstairs(S, b, q, H, L, varying):
    """Direct divisor/pair contributions. No use of (7), (8) or mod 3."""
    n = len(S)
    v = L // q
    d = {i: L // P[i] for i in S}
    degree = v * prod(d.values())
    assert all(d[i] * P[i] == L for i in S) and v * q == L
    cut = L if varying else 0
    section = euler_open(n, cut)
    Eopen = int(n == 0) - section
    # The residual zero piece enters with scalar zero.
    answer = v * section
    if any(b[i] for i in range(3) if i not in S):
        return Q(answer + v * Eopen, degree)
    # E plus incident neighbors, including strict zero section if present.
    order = cut + sum(b[i] * d[i] for i in S) - H * v
    if order >= 0:
        answer += v * Eopen
    if n:
        coord = int(n == 1) - euler_open(n - 1, cut)
        neighbors = [(v, -H * v, coord), (0, 1, section)]
        neighbors += [(0, b[i] * d[i], coord) for i in S]
        for w, a, chi in neighbors:
            if order < 0 <= a:
                answer += (order * w - a * v) * chi
            if a < 0 <= order:
                answer += (a * v - order * w) * chi
    return Q(answer, degree)


def totals(q, m, H, L):
    out = 0
    for n in range(4):
        for S in combinations(range(3), n):
            for bits in product([0, 1], repeat=3):
                b = (3 * bits[0], bits[1], bits[2])
                got = upstairs(S, b, q, H, L, True)
                unit = upstairs(S, b, q, Q(7, 5), L, False)
                if any(b[i] for i in range(3) if i not in S):
                    assert got == unit == int(not S)
                else:
                    a = q * (1 + sum(Q(b[i], P[i]) for i in S))
                    predicted = -sum(b[i] * prod(-P[j] for j in S if j != i) for i in S)
                    predicted += int(H <= a) * prod(-P[i] for i in S)
                    assert got == predicted
                    assert unit == (-b[S[0]] if n == 1 else 0)
                out -= (m - 1) ** sum(bits) * (got - unit)
    assert out.denominator == 1
    return int(out)


def replay():
    trials = 0
    for m in range(3, 40, 6):
        # On lifts the three root tests are independent modulo odd m.
        assert gcd(2, m) == 1
        for q in range(1, 83, 2):
            actual = Q(4 * q + 25, 3) - Q(8, m)
            for h in [actual, Q(3 * q, 2), Q(2 * q), Q(5 * q, 2)]:
                a = totals(q, m, h, 6 * q)
                assert a == totals(q, m, h, 12 * q)
                assert (a + 4 * int(3 * q < 2 * h <= 4 * q)) % 3 == 0
                if h == actual and q == 17:
                    assert a % 3 == 2
                trials += 1
    print(trials, "local comparisons passed with two covers, including exact equality.")


if __name__ == "__main__":
    roots()
    signs()
    replay()
