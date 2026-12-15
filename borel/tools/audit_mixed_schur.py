"""Independent finite checks for stable mixed Schur characters.

Generate critical points using moment equations. Compare gradients, Hessians
and transverse derivatives with the ordinary Weyl bialternant quotient.
"""

from sage.all import (
    GF,
    Partitions,
    PolynomialRing,
    ZZ,
    diagonal_matrix,
    identity_matrix,
    matrix,
    prod,
    vector,
)


K = GF(65537)
R = PolynomialRing(K, "X")
X = R.gen()


def hook(shape):
    return shape[0] + len(shape) - 1


def character(lam, mu):
    h, l = hook(lam), hook(mu)
    ids = list(range(-l, 0)) + list(range(1, h + 1))
    M = PolynomialRing(K, "p", len(ids))
    p = dict(zip(ids, M.gens()))

    def complete(sign, d):
        out = [M.one()]
        for j in range(1, d + 1):
            out.append(sum(p[sign * i] * out[j - i] for i in range(1, j + 1)) / K(j))
        return out

    def skew(shape, tau, H):
        inner = list(tau) + [0] * len(shape)

        def entry(i, j):
            index = shape[i] - inner[j] - i + j
            return M.zero() if index < 0 else H[index]

        return matrix(M, len(shape), len(shape), entry).det()

    Hp, Hm = complete(1, h), complete(-1, l)
    S = M.zero()
    for size in range(min(sum(lam), sum(mu)) + 1):
        for t in Partitions(size):
            s = t.conjugate()
            if (
                len(t) > len(lam)
                or len(s) > len(mu)
                or any(a > b for a, b in zip(t, lam))
                or any(a > b for a, b in zip(s, mu))
            ):
                continue
            S += (-1) ** size * skew(lam, t, Hp) * skew(mu, s, Hm)
    return ids, S


def weyl(weights, roots):
    # Logarithmic derivatives of one alternant. Determinant differentiation
    # uses row-wise Euler operators and matrix traces, with no moment inputs.
    A = matrix(K, [[t**j for j in weights] for t in roots])
    B = A * diagonal_matrix(K, weights) * A.inverse()
    D2, D3 = B**2, B**3
    log1 = vector(B.diagonal())
    log2 = diagonal_matrix(D2.diagonal()) - B.elementwise_product(B.transpose())

    def log3(v):
        V = diagonal_matrix(v)
        H = V * B
        return (V**3 * D3 - 3 * V**2 * D2 * H + 2 * H**3).trace()

    return A.det(), log1, log2, log3


def case(lam, mu):
    ids, S = character(lam, mu)
    h, l = hook(lam), hook(mu)
    n = 4 * (h + l) + 4
    signed = list(lam) + [0] * (n - len(lam) - len(mu)) + [-v for v in reversed(mu)]
    base = list(range(n - 1, -1, -1))
    powers = [u + v for u, v in zip(signed, base)]
    mvars = S.parent().gens()
    grad = [j * S.derivative(t) for j, t in zip(ids, mvars)]
    C = [[j * f.derivative(t) for j, t in zip(ids, mvars)] for f in grad]
    E = identity_matrix(K, n).matrix_from_rows(range(n - 1))
    E = E - matrix(K, [[0] * (n - 1) + [1]] * (n - 1))

    def data(roots):
        V = matrix(K, [[t**j for j in ids] for t in roots])
        p = list(sum(V.rows()))
        co = vector([K(f(*p)) for f in grad])
        B = matrix(K, [[f(*p) for f in row] for row in C])
        H = (
            diagonal_matrix(V * vector([j * u for j, u in zip(ids, co)]))
            + V * B * V.transpose()
        )
        return K(S(*p)), V * co, H, co, B, V

    width = (n - 1) * (lam[0] + mu[0])
    for seed in range(2, 24):
        fixed = [K(seed + j * j) for j in range(n - 2)]

        def roots(z):
            return fixed + [z, 1 / (z * prod(fixed))]

        def value(z):
            H = data(roots(z))[2]
            return (E * H * E.transpose()).det() * z**width

        poly = R.lagrange_polynomial(
            [(K(j), value(K(j))) for j in range(1, 2 * width + 2)]
        )
        assert poly(K(-1)) == value(K(-1))
        if not poly:
            continue
        for z, mult in poly.roots():
            if not z or mult != 1:
                continue
            x = roots(z)
            chi, F, H, co, B, V = data(x)
            if not chi or len(set(F)) != n or len(set(x)) != n:
                continue
            v = E.transpose() * (E * H * E.transpose()).right_kernel().basis()[0]
            if not F * v:
                continue
            c = (H * v)[0]
            assert H * v == vector([c] * n) and n * c == (sum(lam) - sum(mu)) * (F * v)
            # P,Q,T below are all cleared by multiplication by X^l.
            P = sum(a * X ** (j + l) for j, a in zip(ids, co))
            T = sum(j * a * X ** (j + l) for j, a in zip(ids, co))
            A = c * X**l - sum(
                a * X ** (j + l) for j, a in zip(ids, B * V.transpose() * v)
            )
            if (
                T.degree() != h + l
                or not T[0]
                or not T.is_squarefree()
                or not all(T(t) for t in x)
            ):
                continue
            assert all(v[i] * T(t) == A(t) for i, t in enumerate(x))
            # An independent, stronger indecomposability test at this point:
            # all finite critical values of P/X^l are distinct.
            crit = R.lagrange_polynomial(
                [(K(j), T.resultant(P - K(j) * X**l)) for j in range(h + l + 1)]
            )
            if not crit.is_squarefree() or crit.degree() != h + l:
                continue
            alpha = weyl(powers, x)
            beta = weyl(base, x)
            assert chi == alpha[0] / beta[0]
            b = alpha[1] - beta[1]
            D = alpha[2] - beta[2]
            assert F == chi * b and H == chi * (D + b.column() * b.row())
            cubic = chi * (
                (b * v) ** 3 + 3 * (b * v) * (v * D * v) + alpha[3](v) - beta[3](v)
            )
            if not cubic:
                continue
            # Directly test preservation along the root variation of the proof.
            g = prod(X - t for t in x)
            speed = vector([-(t ** (l + 1)) * T(t) ** 2 / g.derivative()(t) for t in x])
            assert all(speed) and all(
                not sum(j * t ** (j - 1) * w for t, w in zip(x, speed)) for j in ids
            )
            for j in [0] + ids:
                numerator = X ** (j + l) * A
                denominator = X**l * T
                derivative = (
                    numerator.derivative() * denominator
                    - numerator * denominator.derivative()
                )
                assert not sum(
                    w * derivative(t) / denominator(t) ** 2 for t, w in zip(x, speed)
                )
            print(
                "SL",
                n,
                lam,
                mu,
                "seed",
                seed,
                "last",
                z,
                "cubic",
                cubic,
                "constant",
                c,
                flush=True,
            )
            return
    raise AssertionError("No witness in the stated search range")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for shapes in [
        ((2,), (1,)),
        ((2,), (2,)),
        ((2, 1), (3,)),
        ((2, 2), (2,)),
        ((2, 2), (2, 2)),
    ]:
        case(*shapes)
