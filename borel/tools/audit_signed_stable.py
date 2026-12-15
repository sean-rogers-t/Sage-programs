"""Independent Weyl-character and local normal checks at the stated rank bound."""

from sage.all import (
    GF,
    ZZ,
    PolynomialRing,
    WeylCharacterRing,
    matrix,
    prod,
    vector,
    zero_matrix,
)


F = GF(65537)
R = PolynomialRing(F, "X")
X = R.gen()


def verify(family, k, sign):
    n = max(3 * k, 4 * k - 3)
    A = WeylCharacterRing(family + str(n), style="coroots")
    wt = [0] * n
    if sign == 1:
        wt[0] = k
    else:
        wt[k - 1] = 1
    # Construct the full Hessian from independently generated weights.
    weights = [
        (vector(F, w.to_vector()), F(m), tuple(map(ZZ, w.to_vector())))
        for w, m in A(*wt).weight_multiplicities().items()
    ]
    for seed in range(2, 30):
        ts = [F(seed + j**2) for j in range(n - 1)]
        terms = [
            (u, m * prod(t**a for t, a in zip(ts, w)), w[-1]) for u, m, w in weights
        ]
        coefficients = {j: zero_matrix(F, n) for j in range(-k, k + 1)}
        for u, val, j in terms:
            coefficients[j] += val * u.column() * u.row()

        def mat(z):
            return sum(z**j * B for j, B in coefficients.items())

        # Interpolate the cleared determinant of width at most 2*n*k.
        det = R.lagrange_polynomial(
            [(F(j), F(j) ** (n * k) * mat(F(j)).det()) for j in range(1, 2 * n * k + 2)]
        )
        if not det:
            continue
        for last, mult in det.roots():
            if last == 0 or mult != 1:
                continue
            vals = [(u, val * last**j) for u, val, j in terms]
            target = sum(val * u for u, val in vals)
            if not all(target) or len({t * t for t in target}) < n:
                continue
            H = mat(last)
            assert H.rank() == n - 1
            v = H.right_kernel().basis()[0]
            if not v * target or not sum(val * (u * v) ** 3 for u, val in vals):
                continue
            t = ts + [last]
            x, y = [a + 1 / a for a in t], [a - 1 / a for a in t]
            assert len(set(x)) == n and all(y)
            extra = int(family == "B")
            contraction = int((family, sign) in [("C", -1), ("D", 1)])
            h1 = sum(x) + extra
            h2 = (h1**2 - extra + sign * sum(a * a - 2 for a in x)) / 2 - contraction
            l0 = v * vector(y)
            l1 = v * vector(a * b for a, b in zip(x, y))
            if k == 2:
                Q, P = sign * X + h1, R(-l0)
            else:
                Q = X**2 - 1 + sign * X * h1 + h2
                P = -(sign * X + h1) * l0 - sign * l1
            T = X * Q + (X**2 - 4) * Q.derivative()
            num = (X**2 - 4) * P
            assert all(target[i] == y[i] * Q(x[i]) for i in range(n))
            assert all(v[i] * T(x[i]) == y[i] * P(x[i]) for i in range(n))
            if (
                not all(T(a) for a in x)
                or not T.is_squarefree()
                or T.gcd(num).degree()
                or (T * Q).gcd(P).degree()
            ):
                continue
            # Check the independent equation count by differentiating in
            # the individual roots at fixed parameters. The first rows fix
            # the top coefficients. Further rows fix the signed moments.
            rows = [[a**j for a in x] for j in range(k - 1)]
            for j in range(k - 1):
                U = X**j * num
                deriv = U.derivative() * T - U * T.derivative()
                rows.append([deriv(a) / T(a) ** 2 for a in x])
            B = matrix(F, rows)
            assert B.rank() == 2 * (k - 1)
            # Root velocities from f -> f+c*T^2 preserve the constraints.
            f = prod(X - a for a in x)
            speed = vector([-T(a) ** 2 / f.derivative()(a) for a in x])
            assert all(speed) and B * speed == 0
            print(
                family + str(n),
                "symmetric" if sign == 1 else "exterior",
                k,
                "seed",
                seed,
                "last",
                last,
                "rank",
                B.rank(),
                flush=True,
            )
            return
    raise AssertionError("No simple witness in the stated search range")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for kind in "BCD":
        for exponent in (2, 3):
            for direction in (1, -1):
                verify(kind, exponent, direction)
