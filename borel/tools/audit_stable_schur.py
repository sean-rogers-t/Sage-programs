"""Independent full-weight check of the zero-pole variation for shape (2,2)."""

from sage.all import (
    GF,
    ZZ,
    QQ,
    PolynomialRing,
    WeylCharacterRing,
    prod,
    vector,
    zero_matrix,
)


def check():
    K = GF(65537)
    R = PolynomialRing(K, "X")
    X = R.gen()
    n = 16
    W = WeylCharacterRing("A15", style="coroots")
    orbit = W(0, 2, *([0] * 13)).weight_multiplicities()
    weights = []
    for w, m in orbit.items():
        raw = w.to_vector()
        u = [ZZ(t - raw[-1]) for t in raw]
        shift = ZZ(QQ(4 - sum(u)) / n)
        assert min(u) + shift >= 0
        e = [z + shift for z in u]
        weights.append((e, vector(K, u[:-1]), K(m)))

    for seed in range(2, 15):
        x = [K(seed + i * i) for i in range(n - 2)]
        last = 1 / prod(x)
        B = {j: zero_matrix(K, n - 1) for j in range(-4, 5)}
        terms = []
        for e, u, m in weights:
            c = m * prod(t**i for t, i in zip(x, e)) * last ** e[-1]
            j = e[-2] - e[-1]
            terms.append((e, u, c, j))
            B[j] += c * u.column() * u.row()

        def H(z):
            return sum(z**j * b for j, b in B.items())

        width = 4 * (n - 1)
        det = R.lagrange_polynomial(
            [(K(j), K(j) ** width * H(K(j)).det()) for j in range(1, 2 * width + 2)]
        )
        if not det:
            continue
        for z, mult in det.roots():
            if not z or mult != 1:
                continue
            roots = x + [z, last / z]
            v0 = H(z).right_kernel().basis()[0]
            v = vector(list(v0) + [-sum(v0)])
            data = [(vector(K, e), c * z**j, u * v0) for e, u, c, j in terms]
            F = sum(c * e for e, c, _ in data)
            constant = 4 * (F * v) / n
            if (
                not constant
                or len(set(F)) < n
                or not sum(c * w**3 for _, c, w in data)
            ):
                continue
            p, q, r = [sum(t**j for t in roots) for j in range(1, 4)]
            P = (p**3 - r) / 3 * X + q * X**2 - p * X**3
            T = X * P.derivative()
            if P.degree() != 3 or not T[1] or not all(T(t) for t in roots):
                continue
            assert all(P(t) == f for t, f in zip(roots, F))
            s1, s2, s3 = [
                sum(u * t**j for u, t in zip(v, roots)) for j in range(1, 4)
            ]
            A = constant - (p * p * s1 - s3) * X - 2 * s2 * X**2 + s1 * X**3
            assert all(T(t) * u == A(t) for t, u in zip(roots, v))

            f = prod(X - t for t in roots)

            def velocity(df):
                return vector([-df(t) / (t * f.derivative()(t)) for t in roots])

            # Compare full third derivatives, summed using the original
            # character weights, against the zero-pole residue formula.
            for df, expected in [
                (T * T // X, constant**2 * T[1] / f[0]),
                (T * T, K(0)),
            ]:
                log_speed = velocity(df)
                assert all(log_speed)
                assert all(
                    not sum(u * t**j for u, t in zip(log_speed, roots))
                    for j in range(4)
                )
                actual = sum(c * w * w * (e * log_speed) for e, c, w in data)
                assert actual == expected
            print(
                "SL16 shape (2,2)",
                len(weights),
                "weights, seed",
                seed,
                "last",
                z,
                "nonzero derivative",
                constant**2 * T[1] / f[0],
            )
            return
    raise AssertionError("No transverse witness found")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
