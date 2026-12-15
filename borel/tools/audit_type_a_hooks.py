"""Exact checks of type A hook gradients, generic degrees and escape places.

Run with sage -python. The checks use no formulas imported from the project.
"""

from math import comb

from sage.all import (
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    PowerSeriesRing,
    WeylCharacterRing,
    matrix,
    prod,
    vector,
    zero_matrix,
)


def predicted(n):
    return n * 3 ** (n - 1) - sum(
        comb(n, l) * comb(l, (l - 1) // 2) * min(n, 3 * (n - l)) for l in range(1, n, 2)
    )


def small_degree(n):
    # Solve directly on determinant-one coordinates, with no ratio curve.
    R = PolynomialRing(QQ, "x", n)
    x = R.gens()
    S = sum(x)
    F = [t * (S * S - t * t) for t in x]
    coeff = [2, 7, 23, 61]
    I = R.ideal([prod(x) - 1] + [F[i] - F[-1] - coeff[i] for i in range(n - 1)])
    assert I.vector_space_dimension() == predicted(n)
    print("SL", n, "three-box full length", predicted(n), flush=True)


def wall(n, l):
    # Independent determinant-one degeneration, using x_1=1 for ratios.
    # The effective scale is 1/u for cubics. Derive actual output and its
    # differential from expansions, imposing determinant one at every u.
    assert n % 3 == 0 and 2 * n < 3 * l < 3 * n and l % 2 == 1
    b = n // 3 - (n - l)
    R = PolynomialRing(QQ, "z", n - 1)
    z = [R.zero(), *R.gens()]
    T = PolynomialRing(R, "u")
    u = T.gen()
    signs = [1] * ((l + 1) // 2) + [-1] * ((l - 1) // 2)
    x = [e + u * T(c) for e, c in zip(signs, z)]
    x += [u * T(c) for c in z[l:-1]] + [u ** (b + 1) * T(z[-1])]
    assert x[0] == 1
    determinant = prod(x).shift(-n // 3)
    s = sum(x)
    numerators = [v * (s * s - v * v) for v in x]
    assert all(not f[0] for f in numerators)
    F = [f.shift(-1) for f in numerators]
    # Verify the wall equation without centering, by subtracting outputs.
    c = [f[0] - sum(g[0] for g in F) / n for f in F]
    assert (3 * (n - l) - n) * c[-1] - 3 * sum(c[l:]) == 0
    # At u=0 product one determines the last unit. Test the Jacobian of the
    # actual outputs augmented by product, in u and all ratio coefficients.
    vals = [QQ(i + 1) for i in range(n - 2)]
    vals.append(1 / (prod(signs) * prod(vals[l - 1 :])))
    assert determinant[0](*vals) == 1
    equations = [determinant] + [f - F[-1] for f in F[:-1]]
    J = matrix(
        QQ, [[f[1](*vals)] + [a(*vals) for a in f[0].gradient()] for f in equations]
    )
    assert J.det() != 0
    # Every pattern is transported by permutation. Its lift winds by a
    # primitive cube root on a single circuit of u.
    print(
        "SL",
        n,
        "wall support",
        l,
        "Jacobian rank",
        J.rank(),
        "classes modulo 3",
        comb(l, (l - 1) // 2) % 3,
        flush=True,
    )


def critical(n, a, b):
    # Construct the log Hessian of the actual Weyl character. Vary two
    # opposite determinant-one coordinates and interpolate a cleared
    # determinant on the resulting one-dimensional torus.
    k, m = a + b + 1, max(a, b)
    K = GF(65537)
    R = PolynomialRing(K, "X")
    X = R.gen()
    A = WeylCharacterRing("A%d" % (n - 1), style="coroots")
    wt = [a] + [0] * (n - 2)
    wt[b] += 1
    terms = []
    for w, mult in A(*wt).weight_multiplicities().items():
        v = list(w.to_vector())
        v = [ZZ(s - v[-1]) for s in v]
        shift = ZZ(QQ(k - sum(v)) / n)
        assert min(v) + shift >= 0
        terms.append((vector(K, v[:-1]), K(mult), v))
    # Aggregate identical powers before each determinant test.
    for seed in range(2, 24):
        x = [K(seed + i * i) for i in range(n - 2)]
        last = 1 / prod(x)
        B = {j: zero_matrix(K, n - 1) for j in range(-k, k + 1)}
        vals = []
        for v, mult, w in terms:
            coeff = mult * prod(t**e for t, e in zip(x, w)) * last ** w[-1]
            exponent = w[-2] - w[-1]
            vals.append((v, coeff, exponent))
            B[exponent] += coeff * v.column() * v.row()

        def H(t):
            return sum(t**j * B[j] for j in B)

        width = k * (n - 1)
        det = R.lagrange_polynomial(
            [(K(j), K(j) ** width * H(K(j)).det()) for j in range(1, 2 * width + 2)]
        )
        if not det:
            continue
        for t, mult in det.roots():
            if not t or mult != 1:
                continue
            roots = x + [t, last / t]
            v = H(t).right_kernel().basis()[0]
            target = sum(c * t**j * u for u, c, j in vals)
            cubic = sum(c * t**j * (u * v) ** 3 for u, c, j in vals)
            if not cubic or not v * target or len(set(list(target) + [K(0)])) < n:
                continue
            v = vector(list(v) + [-sum(v)])
            # Differentiate the complete and elementary factors by dual
            # numbers. This computes the coefficient derivative separately
            # from the full Hessian above.
            S = PowerSeriesRing(K, "eps", default_prec=2)
            eps = S.gen().add_bigoh(2)
            xx = [z * (1 + eps * u) for z, u in zip(roots, v)]
            h = [S.one()] + [S.zero()] * a
            e = [S.one()] + [S.zero()] * b
            for z in xx:
                for i in range(1, a + 1):
                    h[i] += z * h[i - 1]
                for i in range(b, 0, -1):
                    e[i] += z * e[i - 1]
            coeff = [S.zero()] * (k + 1)
            for i in range(a + 1):
                for j in range(b + 1):
                    coeff[i + j + 1] += (-1) ** j * h[a - i] * e[b - j]
            P = R([c[0] for c in coeff])
            T = X * P.derivative()
            K0 = k * sum(v[i] * target[i] for i in range(n - 1)) / n
            N = K0 - R([c[1] for c in coeff])
            assert N.degree() <= m
            assert all(P(roots[i]) - P(roots[-1]) == target[i] for i in range(n - 1))
            assert all(v[i] * T(z) == N(z) for i, z in enumerate(roots))
            if (
                not T.is_squarefree()
                or T.gcd(N).degree()
                or not all(T(z) for z in roots)
            ):
                continue
            # Verify independence directly in log coordinates, without jets.
            rows = [[z**i for z in roots] for i in range(m + 1)]
            for i in range(m + 1):
                U = X**i * N
                D = X * (U.derivative() * T - U * T.derivative())
                rows.append([D(z) / T(z) ** 2 for z in roots])
            assert matrix(K, rows).rank() == 2 * m + 2
            print(
                "SL",
                n,
                "hook",
                a,
                b,
                "seed",
                seed,
                "last",
                t,
                "rank",
                2 * m + 2,
                flush=True,
            )
            return
    raise AssertionError("No simple witness in the test range")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in [3, 4, 5]:
        small_degree(n)
    for row in [(6, 5), (9, 7), (12, 9), (12, 11)]:
        wall(*row)
    for row in [(9, 1, 1), (12, 2, 1), (12, 1, 2), (14, 2, 2)]:
        critical(*row)
