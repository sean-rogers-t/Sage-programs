"""Exact inverse algebras. No reliance on the differential trace argument."""

from itertools import combinations
from sage.all import QQ, PolynomialRing, matrix, vector, prod


def algebra(I, Phi, degree, exact=False):
    basis = list(I.normal_basis())
    assert len(basis) == degree

    def row(f):
        d = I.reduce(f).dict()
        return vector(QQ, [d.get(t.exponents()[0], 0) for t in basis])

    M = matrix(QQ, [row(b * Phi) for b in basis])
    D = M.charpoly()
    assert D.is_squarefree() and D.degree() == degree
    if not exact:
        return D

    # Each element of the whole inverse algebra expressed using Phi alone.
    e = row(Phi.parent().one())
    rows = []
    for _ in basis:
        rows.append(e)
        e = e * M
    Q = matrix(QQ, rows).inverse()
    C = D.parent().quotient(D, "c")
    tr = [QQ(degree)]
    for i in range(1, degree):
        tr.append(
            -i * D[degree - i] - sum(D[degree - j] * tr[i - j] for j in range(1, i))
        )

    def express(f):
        return C(D.parent()(list(row(f) * Q)))

    def trace(f):
        p = C(f).lift()
        return sum(tr[j] * p[j] for j in range(max(0, int(p.degree()) + 1)))

    assert express(Phi) == C.gen()
    assert trace(C.gen()) == M.trace()
    return D, express, trace


def reciprocal(f):
    C = f.parent()
    return C(f.lift().inverse_mod(C.modulus()))


def det(H):
    # Direct expansion works on the quotient whether or not it is a field.
    if H.nrows() == 0:
        return H.base_ring().one()
    return sum(
        (-1) ** i * H[0, i] * det(H.delete_rows([0]).delete_columns([i]))
        for i in range(H.nrows())
    )


def cancellation(H, trace, finite):
    assert H.nrows() == 3
    # Test every complementary minor directly in the generic-point model
    # specialized at a rational value giving the entire reduced fiber.
    inv = reciprocal(det(H))
    zero_orders = []
    for p in range(1, 4):
        minors = list(combinations(range(3), 3 - p))
        values = [
            trace(det(H.matrix_from_rows_and_columns(list(a), list(b))) * inv)
            for a in minors
            for b in minors
        ]
        if not any(values):
            zero_orders.append(p)
    assert zero_orders == ([1, 2, 3] if finite else [2, 3])
    return zero_orders


def three_box():
    R = PolynomialRing(QQ, "t", 4)
    t = R.gens()
    Phi = (sum(t) ** 3 - sum(x**3 for x in t)) / 3

    def d(f, i):
        return t[i] * f.derivative(t[i]) - t[3] * f.derivative(t[3])

    F = [d(Phi, i) for i in range(3)]
    I = R.ideal([prod(t) - 1] + [a - b for a, b in zip(F, [2, 7, 23])])
    D, express, trace = algebra(I, Phi, 56, True)
    H = matrix([[express(d(f, i)) for i in range(3)] for f in F])
    print("SL4 (2,1)", D.degree(), cancellation(H, trace, False), flush=True)


def c3():
    # Primitive third column. At nonzero outputs the equations for x_i
    # recover y_i rationally, hence the actual vector points.
    R = PolynomialRing(QQ, "x", 3)
    x = R.gens()
    Phi = prod(x) + sum(x)
    P = [Phi.derivative(t) for t in x]
    b = [2, 7, 23]
    I = R.ideal([(t**2 - 4) * g**2 - q**2 for t, g, q in zip(x, P, b)])
    D, express, trace = algebra(I, Phi, 48, True)
    assert D(-D.parent().gen()) == D
    y = [q * reciprocal(express(g)) for g, q in zip(P, b)]
    H = matrix(
        [
            [
                express(x[i] * P[i])
                if i == j
                else y[i] * y[j] * express(P[i].derivative(x[j]))
                for j in range(3)
            ]
            for i in range(3)
        ]
    )
    print("C3 primitive column", D.degree(), cancellation(H, trace, True), flush=True)


def radial():
    # Sym^2 for SL3. Check the leading form independently by recovering
    # the full norm along the direction of differences (1,4) from values.
    R = PolynomialRing(QQ, "t", 3)
    x = R.gens()
    Phi = (sum(x) ** 2 + sum(t**2 for t in x)) / 2
    F = [t * Phi.derivative(t) for t in x]
    samples = []
    for s in range(1, 17):
        I = R.ideal([prod(x) - 1, F[0] - F[2] - s, F[1] - F[2] - 4 * s])
        samples.append((s, algebra(I, Phi, 12)))
    S = PolynomialRing(QQ, "s")
    Z = PolynomialRing(QQ, "z")
    top = Z.zero()
    for j in range(13):
        p = S.lagrange_polynomial([(s, D[j]) for s, D in samples])
        assert p.degree() <= 12 - j
        top += Z.gen() ** j * p[12 - j]
    # On a facet omitting i, Phi at leading order is half the sum
    # of the two active output differences from i. Four branches each.
    assert top == prod((Z.gen() - QQ(a) / 2) ** 4 for a in (5, 2, -7))
    print("SL3 Sym^2 leading form", top.factor(), flush=True)


if __name__ == "__main__":
    radial()
    three_box()
    c3()
