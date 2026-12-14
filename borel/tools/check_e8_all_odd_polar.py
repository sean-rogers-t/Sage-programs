"""High odd quartics. Read E8_ALL_ODD_POLAR.md and run with sage -python."""
from check_e8_all_competitor import h, harmonics
from sage.all import GF, PolynomialRing, matrix, gcd, prod
from itertools import combinations
from random import Random

K = GF(32003)
L = PolynomialRing(K, "x")
x = L.gen()


def oddH(l):
    """At l=22 return only the kernel of the b*v coefficient."""
    V = [f // h for f in harmonics(l) if f.subs({h: 0}) == 0]
    S = PolynomialRing(K, "a,b,c,d,e,v")
    F = []
    for f in V:
        assert f.subs({h: -h}) == f
        F.append(S({tuple(m[:5]) + (m[5] // 2,): K(u) for m, u in f.dict().items()}))
    if l == 22:
        a0, b0, c0, d0, e0, v = S.gens()
        A = matrix(K, [[f.monomial_coefficient(b0 * v) for f in F]])
        assert A.rank() == 1
        F = [sum(z * w for z, w in zip(row, F)) for row in A.right_kernel().basis()]
    return F


def elementary(y, m):
    return sum((prod(w) for w in combinations(y, m)), L.zero()) if m >= 0 else L.zero()


def evaluate(f, Y):
    return L(f(*Y))


def W0(y, q):
    """Compute J+2 y_i J_i and its first two coordinate derivatives."""
    E = [elementary(y, k) for k in range(1, 7)]
    g = q.gradient()
    X = q.parent().gens()
    h = [[evaluate(row.derivative(v), E) for v in X] for row in g]
    G = [evaluate(row, E) for row in g]
    E1 = [
        [elementary([r for u, r in enumerate(y) if u != j], k) for k in range(6)]
        for j in range(6)
    ]
    j = evaluate(q, E)
    B = [sum(u * v for u, v in zip(E1[k], G)) for k in range(6)]
    W = [j + 2 * u * v for u, v in zip(y, B)]
    Wp = []
    for t in range(2):
        row = []
        for i in range(6):
            v = sum(E1[i][k] * E1[t][m] * h[k][m] for k in range(6) for m in range(6))
            if i != t:
                v += sum(
                    elementary([r for u, r in enumerate(y) if u not in (i, t)], k - 1)
                    * G[k]
                    for k in range(1, 6)
                )
            row.append(B[t] + 2 * y[i] * v + 2 * int(i == t) * B[i])
        Wp.append(row)
    return W, Wp


def polars(y, B0):
    """The two coordinate polars, removing the other five y factors."""

    def deriv(params):
        W = [sum(z * w[0][i] for z, w in zip(params, B0)) for i in range(6)]
        Y = [prod(y[j] for j in range(6) if i != j) * W[i] ** 2 for i in range(6)]
        N = sum(Y)
        A = sum(t**2 for t in Y)
        out = []
        for t in range(2):
            U = sum(
                (N * Y[i] - A)
                * (
                    2
                    * prod(y[j] for j in range(6) if i != j)
                    * W[i]
                    * sum(z * w[1][t][i] for z, w in zip(params, B0))
                    + (
                        prod(y[j] for j in range(6) if j not in (i, t)) * W[i] ** 2
                        if i != t
                        else 0
                    )
                )
                for i in range(6)
            )
            g, r = U.quo_rem(prod(y[j] for j in range(6) if j != t))
            assert not r
            out.append(g)
        return out

    return deriv


def res(f, g, n):
    """Degree (n,n) homogeneous resultant, including the point at infinity."""
    assert f.degree() <= n and g.degree() <= n
    if f.degree() == n:
        return f.resultant(g) * f.leading_coefficient() ** (n - g.degree())
    if g.degree() == n:
        return (-1) ** n * g.resultant(f) * g.leading_coefficient() ** (n - f.degree())
    return K.zero()


def check(l, F):
    n = 3 * l - 9
    vals = []
    for seed in [117, 321]:
        rng = Random(seed)
        y = [K(rng.randint(1, 32002)) + K(rng.randint(1, 32002)) * x for j in range(6)]
        at = polars(y, [W0(y, q) for q in F])
        if len(F) == 1:
            assert res(*at([K.one()]), n)
            return
        assert len(F) == 2
        m = 12 * n
        G = L.lagrange_polynomial(
            [(K(i), res(*at([K(i), K.one()]), n)) for i in range(m + 1)]
        )
        assert G[m] == res(*at([K.one(), K.zero()]), n)
        vals.append(G)
    print("gcd", l, gcd(vals).degree(), [v.degree() for v in vals], flush=True)
    assert gcd(vals).degree() == 0 and max(v.degree() for v in vals) == m


V = [f // h for f in harmonics(22) if f.subs({h: 0}) == 0]


def invariant(V, field):
    """At degree 22 take the power sums after setting a=c=e=0."""
    S = PolynomialRing(field, "a,b,c,d,e,v,r,s,t")
    a, b, c, d, e, v, r, s, t = S.gens()
    E = [1, a, b, c, d, e, v]
    J = S.zero()
    for f, x in zip(V, [r, s, t]):
        for m, u in f.dict().items():
            assert m[5] % 2 == 0
            J += (
                field(u)
                * x
                * prod(g**z for g, z in zip(E[1:], list(m[:5]) + [m[5] // 2]))
            )
    Y = PolynomialRing(S, "y")
    y = Y.gen()
    J0 = J.subs({a: 0, c: 0, e: 0})
    W = J0 + 2 * sum(
        J.derivative(E[i]).subs({a: 0, c: 0, e: 0})
        * sum((-y) ** k * E[i - k - 1] for k in range(i))
        * y
        for i in range(1, 7)
    )
    W = Y([u.subs({a: 0, c: 0, e: 0}) for u in W.list()])
    base = y**6 + b * y**4 + d * y**2 + v
    YI = (W * W * (-d * y - b * y**3 - y**5)) % base
    powr = [6]
    for m in range(1, 6):
        powr.append(
            sum((-1) ** (i + 1) * E[i] * powr[m - i] for i in range(1, m))
            + (-1) ** (m + 1) * m * E[m]
        )

    def tr(U):
        R = U % base
        return sum(R[i] * powr[i] for i in range(6))

    return S, J0, tr(YI).subs({a: 0, c: 0, e: 0}), tr(YI**2).subs({a: 0, c: 0, e: 0})


def sextic_test():
    S, J, N, M = invariant(V, K)
    a, b, c, d, e, v, r, s, t = S.gens()
    assert not N
    T = PolynomialRing(K, "r,s,t")
    A = matrix(
        K,
        [
            [J.monomial_coefficient(u * x0) for x0 in (r, s, t)]
            for u in (b**4, b**2 * d, d**2)
        ],
    )
    assert A.rank() == 3
    L = J.coefficient({b: 1, v: 1})
    assert L
    assert M.coefficient({v: 7}) == -96 * L**4
    assert M.coefficient({v: 1}) == -2 * d * J.subs({v: 0}) ** 4
    assert M.degree(v) == 7
    assert not M.subs({v: 0})

    def get(F):
        return T(F(0, 0, 0, 0, 0, 0, *T.gens()))

    checks = []
    for B, D in [(0, 1), (1, 1), (1, 2)]:
        u = M.subs({b: B, d: D}) // v
        z = get(u.resultant(u.derivative(v), v))
        assert z
        n = 0
        while not z % get(L):
            n += 1
            z = z // get(L)
        print("residual", B, D, n, z.degree(), flush=True)
        checks.append(z)
        assert n == (12 if B == 0 else 11)
    assert T.ideal(checks).dimension() == 0
    print("PASS ternary tests")


if __name__ == "__main__":
    for l in range(12, 40, 2):
        F = oddH(l)
        if F:
            check(l, F)
        print("passed", l, len(F), flush=True)
    sextic_test()
    print("PASS high odd quartic. Every invariant square divisor is supported on h=0.")
