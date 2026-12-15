"""Exact controls for the residual radial line, using a nongeneric model."""

from itertools import combinations, product

from sympy import Matrix, Poly, Rational, cancel, expand, prod, sqrt, symbols


def test_radial():
    t, H = symbols("t H")
    x = t**3
    p, c, eta = 1, 2, Rational(2, 5)
    conic = H**2 - p**2 * x**2 - c**2 - eta * p * x * c
    cells = list(product([1, -1], repeat=2))
    weights = [6]
    slopes = [0]
    letters = [2]
    inv = [3]
    for sigma, tau in cells:
        w = 1 if tau == 1 else 2
        a = 2 if sigma == tau else 3
        r = a / ((eta - 2 * sigma * tau) * sigma * w)
        weights.append(a)
        slopes.append(r)
        Z = r * (H + sigma * p * x + tau * c)
        letters.append(Z)
        inv.append(sigma * w * (H - sigma * p * x - tau * c) / (p * c * x))

    def check_zero(f):
        num, den = f.together().as_numer_denom()
        assert not den.has(H)
        assert Poly(num, H).rem(Poly(conic, H)).is_zero

    # Confirm the inverse formulas before using them in either sum.
    for a, V, Z in zip(weights[1:], inv[1:], letters[1:]):
        check_zero(V * Z - a)
    check_zero(sum(inv))
    check_zero(sum(v * b for v, b in zip(inv, slopes)))

    # Characteristic exponent A-1 and constant modulo the quadratic.
    G = prod(Z**a for Z, a in zip(letters, weights))
    rem = Poly(expand(G), H).rem(Poly(conic, H))
    assert rem.degree() == 0
    assert Poly(rem.as_expr(), t).monoms() == [(sum(weights) - 1,)]

    # Check the second logarithmic speed and the separated kernel.
    Hp = -conic.diff(t) / (2 * H)
    speed = sum((t * (Z.diff(t) + slopes[i] * Hp) * inv[i])**2 / weights[i]
                for i, Z in enumerate(letters) if i)
    check_zero(H**2 * (speed - 45))
    v, S = symbols("v S")
    kernel = 6 + sum(V * Z.subs({t: v, H: S})
                     for V, Z in zip(inv[1:], letters[1:]))
    check_zero(kernel - 11 - 5 * (v/t)**3)

    # At t=1 no proper reciprocal subsum vanishes. Nonetheless the two
    # independent constraints (5) hold, so this point is nongeneric.
    h0 = sqrt(Rational(29, 5))
    V = [inv[0]] + [y.subs({t: 1, H: h0}) for y in inv[1:]]
    for k in range(1, len(V)):
        for subset in combinations(V, k):
            assert expand(sum(subset)) != 0
    M = Matrix([[1 / (h0 - i * p - j * c) for i, j in cells],
                [j * c / (h0 - i * p - j * c) for i, j in cells]])
    assert M.rank() == 2
    assert (M * Matrix(V[1:])).applyfunc(lambda z: z.simplify()).is_zero_matrix
    print("Radial conic: both sums, product, speed, kernel, 30 proper subsets, rank 2.")


def test_two_rows():
    v, w, X, z, c, a = symbols("v w X z c a")

    def ord_at(f, point):
        local = 1/w if point is None else point + w
        P, Q = cancel(f.subs(v, local)).as_numer_denom()
        return min(k[0] for k in Poly(P, w).monoms()) - min(
            k[0] for k in Poly(Q, w).monoms())

    # Cubic base of the two-row proof. The rational function t(v)
    # has three real simple poles of positive residue.
    t = (v**2 - 3)/(v*(v**2 - 4))
    s = v*t
    assert cancel(t - 3/(4*v) - 1/(8*(v-2)) - 1/(8*(v+2))) == 0
    assert cancel((s**2 - 4*t**2)*(s-1) - t**2) == 0
    P, Q, R = sqrt(3), -sqrt(3), None
    zero = [P, Q, R]
    infinity = [2, -2, 0]
    for f, at_zero, at_poles in (
            (t, [1, 1, 1], [1, 1, 1]),
            (s-2*t, [1, 1, 0], [0, 1, 1]),
            (s+2*t, [1, 1, 0], [1, 0, 1]),
            (s-1, [0, 0, 2], [1, 1, 0]),
            (s-P*t, [2, 1, 0], [1, 1, 1])):
        assert [ord_at(f, p) for p in zero] == at_zero
        assert [-ord_at(f, p) for p in infinity] == at_poles

    # Tangent and ordinary slots on a conic, including two
    # different signs at the opposite endpoint.
    t = 2*v/(1-v**2)
    s = (1+v**2)/(1-v**2)
    assert cancel(s**2 - t**2 - 1) == 0
    for f, at_zero, at_poles in (
            (s-t-1, [1, 0], [0, 1]),
            (s+t+1, [0, 1], [1, 0]),
            (s-1, [2, 0], [1, 1])):
        assert [ord_at(f, p) for p in (0, None)] == at_zero
        assert [-ord_at(f, p) for p in (1, -1)] == at_poles

    # Generic, uneliminated leading row system with delta_j = 0,1.
    # At h_2=z the two denominators are opposite. Check explicitly
    # the two row values and the derivative of the shifted sum.
    r = 2*c/(1-2*z)
    D1, D2 = [a*r/(c+r*(X-d)) for d in (0, 1)]
    assert cancel(D1.subs(X,z) - 2*a) == 0
    assert cancel(D2.subs(X,z) + 2*a) == 0
    assert cancel((D1+D2).diff(X).subs(X,z) + 8*a) == 0
    print("Radial endpoints: 42 exact orders, conic and cubic, two rows and derivative.")


if __name__ == "__main__":
    test_radial()
    test_two_rows()
