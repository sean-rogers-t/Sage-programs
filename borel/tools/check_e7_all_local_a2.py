"""Exact checks for E7_ALL_LOCAL.md §§10–11. Uses SymPy only."""

from itertools import combinations_with_replacement

import sympy as sp


def endpoint():
    # Check the series derivative identity with an arbitrary denominator
    # supplied by the other letters, then test the quotient at infinity.
    x, y, w = sp.symbols("x y w")
    f = 1 / (1 - w * x) / (1 - w * y)
    assert sp.cancel((x - y) * f.diff(x, y) - f.diff(x) + f.diff(y)) == 0
    assert sp.cancel((f.diff(x, x) - 2 * f.diff(x, y)).subs(y, x)) == 0
    for n in range(2, 8):
        roots = list(range(1, n + 1))
        D = sp.prod(w - z for z in roots)
        series = sum(sum(sp.prod(row) for row in combinations_with_replacement(roots, j)) * w**j for j in range(8))
        for d in range(1, 8):
            h = sum(w ** (d - 1 - k) * series.coeff(w, k) for k in range(d))
            R = sp.div((1 - w) * w ** (n + d - 1), D, w)[0]
            assert sp.expand(R - (1 - w) * h + series.coeff(w, d)) == 0
    print("Endpoint derivatives and quotient checks passed")


def reciprocal():
    x, y, z = sp.symbols("x y z")
    C = sp.Matrix([[1, x, 1 / z], [1 / x, 1, y], [z, 1 / y, 1]])
    assert sp.cancel((C - sp.ones(3)).det() - (x - 1) * (y - 1) * (z - 1) * (1 - 1 / (x * y * z))) == 0
    # Verify the row-renormalized identity directly from interpolation.
    X = sp.Matrix([2, 3, -5])
    for m, n in ((2, 4), (3, 8), (7, 10)):
        A = sp.Matrix([[1, r**m, r**n] for r in X])
        w = A.inv()[2, :]
        M = A * sp.diag(0, m, n) * A.inv()
        B = sp.diag(*w) * M * sp.diag(*w).inv()
        P = sp.Matrix([x**n * w[j] for j,x in enumerate(X)])
        L = sp.eye(3) + B - sp.diag(*X).inv() * B * sp.diag(*X)
        for i in range(3):
            V = [r * (1 + z) if i == j else r for j, r in enumerate(X)]
            U = (sp.Matrix([[1, t**m, t ** (n + 1)] for t in V]).det()
                 / sp.Matrix([[1, t**m, t**n] for t in V]).det())
            assert U.diff(z).subs(z, 0) == X[i] * (L * P)[i]
    print("A2 reciprocal matrix and interpolation checks passed")


def repeated():
    a, b, u, V, W = sp.symbols("a b u V W")
    m, n = b + 1, a + b + 2
    D = m * (V - 1) - n * (W - 1)
    Q = (u + 2) * D - (m * (u * V - 1) - (n + 1) * (W - 1))

    def dot(r):
        return r.diff(u) * u + r.diff(V) * n * V + r.diff(W) * m * W

    H1 = (u - 1)**2 * (D * dot(dot(D)) - dot(D)**2) + 2 * u * D**2
    H2 = (u - 1)**2 * (m*(m**2 - 1)*V - n*(n**2 - 1)*W
                         + (n-m)*((n-m)**2 - 1)) + 6*u*D
    L = a * n * (u + 1) + m
    C = sp.Matrix([[z.diff(v) for v in (V, W)] for z in (Q, dot(Q))])
    assert sp.expand(C.det() - 2 * m * L) == 0
    G = sp.solve([Q, dot(Q)], [V, W])
    assert sp.cancel(G[W] - 1 - m * (u - 1) / L) == 0
    R1 = sp.cancel(H1.subs(G) * (2 * L)**2 / ((u - 1) * m)**2)
    R2 = sp.cancel(H2.subs(G) * (2 * L) / ((u - 1) * m))
    for h in (R1, R2):
        assert sp.Poly(h, u, a, b, domain="ZZ").degree(u) == 3
    res = sp.resultant(R1, R2, u)
    coeff, factors = sp.factor_list(res, a, b)
    assert coeff and max(sp.total_degree(f) for f, e in factors) == 10
    for f, e in factors:
        for A in (1, a + 2):
            F = sp.Poly(f.subs({a: A, b: b + 1}), a, b)
            assert F.nth(0, 0) != 0 and all(c * F.nth(0, 0) > 0 for c in F.coeffs())
    print("Repeated A2 factors checked", [(sp.total_degree(f), e) for f, e in factors])


def three_values():
    u, p, q, Z, W, l = sp.symbols("u p q Z W l")
    A = (q - 1) * (u + 2) - 2
    B = p * ((q - p) * (u + 2) - 2)
    R = A + (u - 1) * B
    expected = (-p * (p - 1) * (u - 1)**2 * (p - q + 2)
                * ((p - q)*(2*u**2 + 5*u + 2) + 3*u))
    assert sp.cancel(u**2 * (R * R.subs(u, 1/u) - A * A.subs(u, 1/u)) - expected) == 0
    F = (q - 2*l)*(W - 1)*Z - q*(W - Z**2)
    G = (q - 2*l)*W*Z - (q - l)*W + l*Z**2
    assert sp.expand(sp.resultant(F, G, W) + Z*(q - 2*l)*(q - l)*(Z - 1)**2) == 0

    # Independently compare the split-letter limit of C_{1v} to
    # the second derivative of the confluent cardinal polynomial.
    x = sp.symbols("x")
    for a, b in [(2, 6), (3, 6), (-3, 4), (-2, 4)]:
        E = (0, 1, a, b)
        # Use the average and divided-difference rows of the split
        # pair. Both have zero first derivative in the splitting.
        U = sp.Matrix([[sp.Integer(z)**j for j in E] for z in (1, -1, 3)])
        U = U.row_insert(1, sp.Matrix([E]))
        V = U.inv()
        derivative = sp.Matrix([E]) * sp.diag(*E) * V
        split_limit = (1 - 3) * derivative[0, 3] * V[3, 1] / (2 * V[3, 3])
        ell = (1 - sp.Integer(-1)**a) / 2
        Fv = V[3, 3] * (x**b - 1 - b*(x**a - 1 - ell*(x-1))/(a-ell))
        assert Fv.subs(x, 3) == 1
        assert split_limit == -V[3, 1] * Fv.diff(x, x).subs(x, 1) / V[3, 3]
    print("A3 confluent limit, modulus and elimination verified")


if __name__ == "__main__":
    endpoint()
    reciprocal()
    repeated()
    three_values()
