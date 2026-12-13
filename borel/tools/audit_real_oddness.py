"""Exact checks for REGULAR_REAL_ODDNESS.md. Run with sage -python."""

from itertools import product

from sage.all import CartanMatrix, PolynomialRing, QQ, matrix, vector


def variations(seq):
    return sum(a != b for a, b in zip(seq, seq[1:]))


def root_bound(kind, exponents, imaginary=False):
    """Run sign variation on the actual expanded Laurent numerator."""
    exponents = tuple(exponents)
    n = len(exponents)
    top = exponents[0]
    worst = 0
    for signs in product((-1, 1), repeat=n):
        coeff = dict(zip(exponents, signs))
        if kind != "A":
            for j, a in zip(exponents, signs):
                if not j:
                    assert kind == "D"
                    continue
                factor = 1 if kind == "D" else -1
                if imaginary:
                    factor *= (-1) ** int(j)
                coeff[-j] = factor * a
        terms = sorted(coeff.items())
        count = variations([a for _, a in terms])
        if not imaginary:
            count += variations([a * (-1) ** int(top + j) for j, a in terms])
        worst = max(worst, count)
    if imaginary or kind == "A":
        return worst
    return (worst - {"B": 1, "C": 2, "D": 0}[kind]) // 2


def check_bounds():
    tested = 0
    for n in range(3, 8):
        for kind in "ABCD":
            for odd in range(n if kind == "C" else n - 1):
                if kind == "D" and odd == n - 2:
                    continue
                gaps = [2 if i == odd else 3 for i in range(n)]
                end = {"A": 0, "B": QQ(3) / 2, "C": gaps[-1], "D": 0}[kind]
                exp = [end + sum(gaps[i:-1]) for i in range(n)]
                for imag in [False, True] if kind in "CD" else [False]:
                    full = root_bound(kind, exp, imag)
                    assert full <= n
                    if full == n:
                        assert (
                            root_bound(kind, exp[:odd] + exp[odd + 1 :], imag) <= n - 2
                        )
                    tested += 1
    print(tested, "classical Descartes profiles and critical subsystems")


def check_cosets():
    # Weyl orbits from simple reflections in the fundamental-weight basis.
    # Compute inversion roots independently by the sign of w^{-1}(alpha).
    tested = 0
    for cartan in ["A3", "B3", "C3", "D4", "F4"]:
        A = CartanMatrix(cartan).change_ring(QQ).dense_matrix()
        n = A.nrows()
        identity = A**0
        simples = [
            identity - A.column(i).column() * identity.row(i).row() for i in range(n)
        ]

        def immutable(x):
            x.set_immutable()
            return x

        group = {immutable(identity)}
        todo = [identity]
        while todo:
            w = todo.pop()
            for s in simples:
                v = immutable(w * s)
                if v not in group:
                    group.add(v)
                    todo.append(v)
        roots = {tuple(A.inverse() * w * A.column(i)) for w in group for i in range(n)}
        pos = [vector(QQ, r) for r in roots if min(r) >= 0]
        rho = vector(QQ, [1] * n)
        lam = vector(QQ, [2 * i + 2 for i in range(n)])
        for w in group:
            action_inv = A.inverse() * w.inverse() * A
            inv = [r for r in pos if max(action_inv * r) <= 0]
            for bits in product((0, 1), repeat=n):
                v = vector(QQ, bits)
                if any(v * r % 2 == 0 for r in inv):
                    continue
                for beta in [rho, rho + lam]:
                    shift = v * A.inverse() * (w * beta - beta)
                    assert w.det() * (-1) ** int(shift) == 1
                tested += 1
    print(tested, "subsystem coset signs including F4")


def check_pin():
    # C4, ordinary labels (1,2,2,2). Evaluate both cluster derivatives.
    X = PolynomialRing(QQ, "X").gen()
    cheb = [0 * X, X**0]
    for _ in range(10):
        cheb.append(X * cheb[-1] - cheb[-2])
    fs = [cheb[i] for i in (11, 9, 6, 3)]

    def row(t, k):
        return vector(QQ, [f.derivative(k)(t) for f in fs])

    m = matrix(QQ, [row(2, 0), row(2, 1), row(-2, 0), row(-2, 1)])
    assert m.det() == 0 and m.rank() == 3
    vals = []
    for j, t in [(1, 2), (3, -2)]:
        d = m.__copy__()
        d[j] = row(t, 2)
        vals.append(d.det() / 4**4)
    assert vals[0] and vals[1]
    # Independent direct Weyl evaluation along a regular ray off all walls.
    T = PolynomialRing(QQ, "T").gen()
    K = T.parent().fraction_field()
    slopes = [1, 2, 3, 5]

    def value(exp):
        return matrix(
            K,
            [
                [z**e - z ** (-e) for e in exp]
                for z in [K(s) * K(T) ** v for s, v in zip([1, 1, -1, -1], slopes)]
            ],
        ).det()

    f = value([11, 9, 6, 3]) / value([4, 3, 2, 1])
    assert f(1) == 0 and f.derivative()(1) == 0
    assert f.derivative().derivative()(1) == vals[0] * 5 - vals[1] * 34
    print(
        "C4 pin cluster derivatives",
        vals,
        "and radial second derivative",
        f.derivative().derivative()(1),
    )


if __name__ == "__main__":
    check_bounds()
    check_cosets()
    check_pin()
