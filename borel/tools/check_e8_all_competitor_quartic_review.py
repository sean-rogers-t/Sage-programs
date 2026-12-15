"""Independent high quartic audit at the second prime. Use sage -python."""

from check_e8_all_competitor_jets_review import harmonic, prime, K
from sage.all import PolynomialRing, matrix, prod, gcd
from itertools import combinations


L = PolynomialRing(K, "X")
x = L.gen()
Y = PolynomialRing(K, "a,b,c,d")
a, b, c, d = Y.gens()


def restricted_basis(n):
    out = []
    for H in harmonic(n):
        f = Y(H(a, b, c, 0, d, 0))
        h = H.parent().gen(3)
        if H.subs({h: -h}) == H:
            out.append(f)
        else:
            assert not f
    S = sorted(set().union(*(set(f.dict()) for f in out)))
    assert matrix(
        K, len(out), len(S), lambda i, j: out[i].dict().get(S[j], 0)
    ).rank() == len(out)
    return out


def newton16(basis):
    Z = PolynomialRing(K, "A,B,C,D,p,q,r")
    u, v, w, h, p, q, r = Z.gens()
    m = sum(t * f(u, v, w, h) for f, t in zip(basis, (p, q, r)))
    elem = [Z(1), u, v, w, h]
    powers = [Z(4)]
    for t in range(1, 15):
        powers.append(
            sum(
                (-1) ** (j + 1) * elem[j] * powers[t - j]
                for j in range(1, min(5, t + 1))
            )
        )
        if t <= 4:
            powers[t] += (-1) ** (t + 1) * (t - 4) * elem[t]
    X = PolynomialRing(Z, "z")
    z = X.gen()
    G = sum(
        m.derivative(elem[j]) * sum((-z) ** (j - i - 1) * elem[i] for i in range(j))
        for j in range(1, 5)
    )
    a = sum(c * powers[j] for j, c in enumerate((z**2 * G**4).list()))
    b = sum(c * powers[j] for j, c in enumerate((z * G**2).list()))
    return a, b


def polar_samples(V, data):
    """A different pair of polars on a line in squared coordinates."""
    R = PolynomialRing(K, "j0,j1,j2,j3")
    j = R.gens()
    pts = [K(a) + x * K(b) for a, b in zip(*data)]
    E = [sum(prod(p) for p in combinations(j, k)) for k in range(1, 5)]
    out = []
    for f in V:
        g = f(*E).gradient()
        out.append(
            [
                [L(z(*pts)) for z in fam]
                for fam in (
                    g,
                    [u.derivative(j[2]) for u in g],
                    [u.derivative(j[3]) for u in g],
                )
            ]
        )

    def value(c):
        g, H, I = [
            [sum(z * q for z, q in zip(c, col)) for col in zip(*rows)]
            for rows in zip(*out)
        ]
        Y = [v * w**2 for v, w in zip(pts, g)]
        b = sum(Y)
        a = sum(w**2 for w in Y)
        ans = []
        for t, der in ((2, H), (3, I)):
            D = [
                (u**2 if i == t else 0) + 2 * u * z * w
                for i, (z, u, w) in enumerate(zip(pts, g, der))
            ]
            ans.append(b * sum(u * v for u, v in zip(Y, D)) - a * sum(D))
        return ans

    return value


def bezout(F, G, d):
    """Coefficients of (F(t)G(z)-F(z)G(t))/(t-z)."""
    assert F.degree() <= d and G.degree() <= d
    # anti-symmetric coefficient matrix, then sum down antidiagonals.
    v = matrix(K, d + 1, 1, F.list() + [K(0)] * (d - F.degree()))
    w = matrix(K, d + 1, 1, G.list() + [K(0)] * (d - G.degree()))
    U = v * w.transpose() - w * v.transpose()
    Z = matrix(K, d, d)
    for i in range(d - 1, -1, -1):
        Z[i, 0] = U[i + 1, 0]
        if i == d - 1:
            for j in range(1, d):
                Z[i, j] = U[i + 1, j]
        else:
            for j in range(1, d):
                Z[i, j] = U[i + 1, j] + Z[i + 1, j - 1]
    assert Z == Z.transpose()
    return Z


def bezout_test(n, V):
    d = 3 * n - 4
    vals = []
    assert len(V) <= 2
    for line in (
        ((47, 13, 79, 89), (31, 73, 73, 97)),
        ((202, 41, 70, 306), (101, 68, 54, 18)),
        ((89, 81, 71, 93), (17, 19, 35, 555)),
    ):
        test = polar_samples(V, line)
        if len(V) == 1:
            if bezout(*test([1]), d).is_invertible():
                return
            continue
        m = 12 * d
        assert m < prime
        ZZ = [bezout(*test([1, i]), d) for i in range(13)]
        N = matrix(K, m + 1, 13, lambda i, j: K(i) ** j)
        Vals = N * N[:13, :].inverse() * matrix(K, [Z.list() for Z in ZZ])
        f = L.lagrange_polynomial(
            [(K(i), matrix(K, d, d, Vals[i]).det()) for i in range(m + 1)]
        )
        assert f[m] == bezout(*test([0, 1]), d).det()
        vals.append(f)
    assert vals and max(u.degree() for u in vals) == m and gcd(vals).is_unit()


def strata(A):
    u, v, w, h, p, q, r = A.parent().gens()
    f = A.subs({u: 0, v: 1, w: 0})
    F = f.resultant(f.derivative(h), h)
    factors = [g for g, _ in F.factor()]
    assert F.degree() == 52 and sorted(g.degree() for g in factors) == [
        1,
        1,
        1,
        1,
        2,
        10,
    ]
    lines = [g for g in factors if g.degree() == 1]
    assert (prod(lines) ** 4 % f.coefficient({h: 7})).is_zero()
    assert 354 * p + q - 277 * r in lines
    return lines, prod(g for g in factors if g.degree() > 1)


def check_lines(V, A):
    p, q, r = A.parent().gens()[-3:]
    lines, residual = strata(A)
    for z in lines:
        R = matrix(K, [[z.monomial_coefficient(t) for t in (p, q, r)]])
        basis = R.right_kernel().basis()
        bezout_test(16, [sum(c * g for c, g in zip(row, V)) for row in basis])
    return residual


def d_equation(A, B, point, R):
    u, v, w, h, p, q, r = A.parent().gens()
    Q = PolynomialRing(K, "t,j,k")
    t, j, k = Q.gens()
    x = L.gen()
    spec = list(map(Q, point)) + [t, j, 1 - 354 * j + 277 * k, k]
    F, G = [(B * A.derivative(z) - 2 * A * B.derivative(z))(*spec) for z in (u, w)]
    assert max(F.degree(t), G.degree(t)) <= 10
    n = 126
    root = K.multiplicative_generator() ** 8
    assert root.multiplicative_order() == n
    grid = matrix(K, n, n, lambda i, j: root ** (i * j))
    S = grid[:13, :13].inverse()

    def at(i, j):
        f, g = [L(z(x, root**i, root**j)) for z in (F, G)]
        return bezout(f, g, 10).list()

    Z = matrix(K, [at(i, j) for i in range(13) for j in range(13)])
    T = grid[:, :13] * S
    values = matrix(
        K, [(T * matrix(K, 13, 13, z) * T.transpose()).list() for z in Z.columns()]
    ).transpose()
    V = matrix(K, n, n, [matrix(K, 10, 10, z).det() for z in values.rows()])
    coef = grid.inverse() * V * grid.inverse()
    f = R(coef.dict())
    assert f.degree() <= 120
    return f


def residual_check(A, B, W):
    R = PolynomialRing(K, "a0,a1")
    x, y = R.gens()
    H = W(0, 0, 0, 0, x, 1 - 354 * x + 277 * y, y)
    assert H.degree() == 12
    M = [d_equation(A, B, point, R) for point in ((17, 21, 27), (3, 19, 38))]
    J = R.ideal(M + [H])
    Z = prod(strata(A)[0])(0, 0, 0, 0, x, 1 - 354 * x + 277 * y, y)
    assert J.vector_space_dimension() == 10
    assert Z**2 in J


def main():
    dims = []
    for n in range(12, 40, 2):
        V = restricted_basis(n)
        dims.append(len(V))
        if n == 16:
            A, B = newton16(V)
            W = check_lines(V, A)
            residual_check(A, B, W)
        elif V:
            bezout_test(n, V)
        print(n, len(V), "verified", flush=True)
    assert dims == [2, 1, 3, 1, 2, 2, 1, 1, 1, 0, 1, 0, 0, 0]
    print("Independent nonradial high even quartic exclusion passed at prime 1009.")


if __name__ == "__main__":
    main()
