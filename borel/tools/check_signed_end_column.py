"""Exact arithmetic, tangent cones and low-rank exterior determinants."""

from math import comb

from sage.all import QQ, ZZ, PolynomialRing, matrix, prod


def check_ratios():
    R = PolynomialRing(QQ, "n")
    n = R.fraction_field().gen()
    special = []
    for typ in "BCD":
        for off in ([0, 1] if typ != "D" else [1]):
            def ratio(j):
                N = 2 * (n - j) + int(typ == "B")
                t = n - off - j
                z = t * (N - t) / (N * (N - 1))
                if typ == "C":
                    z *= (
                        1 - (t - 1) * (t - 2) / ((N - t) * (N - t + 1))
                    ) / (1 - t * (t - 1) / ((N - t + 1) * (N - t + 2)))
                return z

            r = 1 / ratio(1) - 2
            g = ratio(2)
            a = 1 - (r + 2) * g
            c = (2 - r) / r

            def integers(f):
                assert f
                bad = [x for x, _ in f.denominator().roots(ZZ) if x >= 3]
                assert not bad
                return [x for x, _ in f.numerator().roots(ZZ) if x >= 3]

            for f in [r, r + 2, r - 4, r + 4, a, a - c, 3 * a - 2 * (n - 1) * (a - c)]:
                assert not integers(f)
            special.extend((typ, i, i - off) for i in integers(r - 2))
            for rank in range(3, 51):
                def direct(j):
                    N = 2 * (rank - j) + int(typ == "B")
                    t = rank - off - j
                    coeff = lambda i: comb(N, i) if 0 <= i <= N else 0
                    return coeff(t) - int(typ == "C") * coeff(t - 2)
                assert (r(rank) + 2) * direct(2) == direct(1)
                assert g(rank) * direct(2) == direct(3)
            print(typ, "offset", off, "r", r, "g", g, flush=True)
    assert sorted(special) == [("B", 5, 4), ("C", 3, 2), ("D", 3, 2)]


def case(typ, n, k):
    R = PolynomialRing(QQ, "x", n)
    x = list(R.gens())
    z = PolynomialRing(R, "z").gen()
    B = {"B": 1 + z, "C": 1 - z**2, "D": 1}[typ]
    f = (B * prod(1 + t * z + z**2 for t in x))[k]
    J = matrix(
        R,
        [
            [
                t * f.derivative(t) * int(t == u) + (t * t - 4) * f.derivative(t).derivative(u)
                for u in x
            ]
            for t in x
        ],
    ).det()
    # Factor the full determinant over QQ and certify geometric
    # irreducibility by a smooth rational zero.
    assert [(e, h.total_degree()) for h, e in J.factor()] == [(1, J.total_degree())]
    assert not J(*([2] * (n - 1)), 0)
    assert J.derivative(x[-1])(*([2] * (n - 1)), 0)
    assert [J.degree(t) for t in x] == [n] * n
    D, A, C = [QQ(f.derivative(*x[:j])(*([2] * n))) for j in (1, 2, 3)]
    r = D / A - 2
    a = 1 - (r + 2) * C / A
    c = (2 - r) / r

    # Extract the actual tangent cone by total-degree translation.
    # Truncated convolution avoids expanding the entire shifted determinant.
    shift = [2] * (n - 1) + [-r]
    cone = R.zero()
    for mon, coeff in J.dict().items():
        parts = [R(coeff)] + [R.zero()] * (n - 1)
        for h, t, value in zip(mon, x, shift):
            if not h:
                continue
            seq = [comb(h, j) * value ** (h - j) * t**j for j in range(h + 1)]
            parts = [
                sum(seq[l] * parts[j - l] for l in range(min(h, j) + 1))
                for j in range(n)
            ]
        cone += sum(parts)
    W = x[-1] + a * sum(x[:-1])
    p = [W - 3 * a * t for t in x[:-1]]
    expected = prod(p) + 2 * (a - c) * sum(
        t * prod(p[:i] + p[i + 1 :]) for i, t in enumerate(x[:-1])
    )
    assert cone == (-r * D) * (2 * A) ** (n - 1) * expected
    # Explicit smooth witness transverse to a minus endpoint.
    if r == 2:
        assert any(
            J(*([-2, q, -2 - q] + [2] * (n - 3))) == 0
            and J.derivative(x[2])(*([-2, q, -2 - q] + [2] * (n - 3)))
            for q in range(4, 10)
        )
    else:
        assert any(
            J(*([-2, q] + [2] * (n - 2))) == 0
            and J.derivative(x[1])(*([-2, q] + [2] * (n - 2)))
            for q in (0, -r)
        )
    print(typ, n, k, "determinant terms", len(J.dict()), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_ratios()
    for n in (3, 4):
        for typ in "BCD":
            for k in ([n - 1, n] if typ != "D" else [n - 1]):
                case(typ, n, k)
    case("B", 5, 4)
