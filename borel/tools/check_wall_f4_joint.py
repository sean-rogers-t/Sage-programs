"""Independent edge and compact estimates for joint F4 rays. Run with Sage."""
from math import factorial
from audit_f4_axis import QQ, R, t, alternant, moments
from check_wall_fold_compact import bern
from sage.all import (
    AA,
    PolynomialRing,
    WeylCharacterRing,
    matrix,
    vector,
    ZZ,
    CyclotomicField,
)


def compact():
    # Large labels. Test the sine Taylor upper at the whole initial peak interval.
    m, _ = moments(5)
    for i in [0, 3]:
        a = next(
            n for n in range(1, 30) if m[1](*(n * (j == i) - 1 for j in range(4))) >= 15
        )
        M = [R(p(*((t + a) * int(j == i) - 1 for j in range(4)))) for p in m]
        f = [QQ(69) / 100 * M[1] ** 5] + [R.zero()] * 9
        for k in range(5):
            f[2 * k + 1] = (
                -((-1) ** k) * M[k + 1] * M[1] ** (4 - k) / factorial(2 * k + 1)
            )
        assert all(min(g.coefficients()) > 0 for g in bern(f, QQ(0), QQ(107) / 100))
        print("large end upper bound", i + 1, a, flush=True)

    def rows(l=(0,) * 4, i=0):
        var = m[1](*(j - 1 for j in l))
        if var >= 15:
            return
        if var:
            yield l, var
        for j in range(i, 4):
            yield from rows(l[:j] + (l[j] + 1,) + l[j + 1 :], j)

    count = 0
    for l, var in rows():
        end = not l[1] and not l[2] and (not l[0] or not l[3])
        inside = all(l) or (not l[0] and not l[3] and (not l[1] or not l[2]))
        if not end and not inside:
            continue
        a, g, _ = alternant(tuple(j + 1 for j in l))
        b, h, _ = alternant((1,) * 4)
        n = a - b
        f, rem = g.quo_rem(h)
        assert not rem
        U = [R.zero(), R.one()]
        for j in range(2, n + 1):
            U.append(2 * t * U[-1] - U[-2])
        p = 2 * sum(j * f[n + j] * U[j] for j in range(1, n + 1)) / f(1)
        if inside:
            # One rational point suffices to check a lower bound.
            assert any(
                (1 - x * x) * p(x) ** 2 > var * (QQ(60) / 100) ** 2
                for x in [QQ(j) / 200 for j in range(201)]
            )
        if end and max(l) >= 3:
            # Exact real roots.
            q = var * (QQ(69) / 100) ** 2 - (1 - t * t) * p * p
            assert q(0) > 0 and not any(-1 <= u <= 1 for u, e in q.roots(AA))
        count += 1
    print("small compact checks", count, flush=True)


def edge_identities():
    a, b = PolynomialRing(QQ, names="a,b").fraction_field().gens()
    c = (a * a - 1) / 3
    c1 = b + c * (2 * b + 1) * (b - 1)
    s1 = 1 + c * (b - 1)
    assert (
        c1**2 - a * a * (b * b - 1) * s1**2 - 1
        == -(a * a - 1)
        * (a * a - 4)
        * (b - 1) ** 2
        * ((a * a - 1) * b * b + 2 * b + 2 - a * a)
        / 9
    )
    c = (a * a - 1) / 8
    c1 = b + 4 * c * b * (b * b - 1)
    s1 = 1 + 4 * c * (b * b - 1) / 3
    assert (
        c1**2 - a * a * (b * b - 1) * s1**2 - 1
        == -(a * a - 1)
        * (a * a - 9)
        * (b * b - 1) ** 2
        * ((a * a - 1) * b * b + 4 - a * a)
        / 36
    )
    # Independent finite checks use direct edge characters, no sine formula.
    for typ in ["B", "C"]:
        A = WeylCharacterRing([typ, 3], style="coroots")
        for m in range(1, 6):
            f = sum(
                c * t ** ZZ(m + w[0])
                for w, c in A(m, 0, 0).weight_multiplicities().items()
            )
            assert (
                f.degree() == 2 * m
                and f[0] == f[2 * m] == 1
                and f(-1)
                and f.is_squarefree()
            )
        for labels in [(0, 1, 0), (0, 0, 3), (0, 2, 1), (0, 2, 3)]:
            wt = A(*labels).weight_multiplicities()
            top = max(w[0] for w in wt)
            f = sum(c * t ** ZZ(top + w[0]) for w, c in wt.items())
            assert not f.gcd(f.derivative()).gcd(f.derivative().derivative()).degree()
    print("edge identities and pinned characters", flush=True)


def actual_layers():
    # Direct full F4 weights in orthogonal coordinates, independently of
    # the first and second layer formulas. Substitute in actual log moments.
    A = WeylCharacterRing(["F", 4], style="coroots")
    K = CyclotomicField(4)
    ii = K.gen()
    for i, d in [(1, 1), (1, 2), (4, 1), (4, 2), (4, 3)]:
        M = [matrix(K, 4, 4) for _ in range(3)]
        third = K(0)
        tail = K(0)
        for w, c in (
            A(*[d * int(j == i) for j in range(1, 5)]).weight_multiplicities().items()
        ):
            a, b, h, k = [w[j] for j in range(4)]
            if i == 1:
                # r=(e1+e2)^{-1/2}, angular coordinate z=(e2-e1)/2.
                v = vector(K, [-a - b, b - a, h + k, h - k])
                phi = ii ** ZZ(b - a)
                j = ZZ(2 * d - a - b)
            else:
                # r=e1^{-1/2}, w=e2^{-1}, choose square root i.
                v = vector(K, [-2 * a, -b, -h, -k])
                phi = ii ** ZZ(-2 * b)
                j = ZZ(2 * d - 2 * a)
            if j > 2:
                continue
            M[j] += c * phi * v.column() * v.row()
            if j == 1:
                third += c * phi * v[1] ** 3
                tail += c * phi * v[1] * v[2] ** 2
        assert M[0][0, 0] == 4 * d * d
        assert not M[1][1, 1] and M[1][0, 1] and third
        if i == 1:
            assert M[1][2:, 2:] == matrix.diagonal(K, [2, 2])
        else:
            assert not M[1][2:, 2:]
            # Implicit angular variation obtained directly from the plane determinant.
            slope = (M[1][0, 1] ** 2 / M[0][0, 0] - M[2][1, 1]) / third
            value = M[2][2, 2] + slope * tail
            assert value == (20 - 16 * (QQ(2 * d - 1) / (2 * d)) ** 2 if d > 1 else 0)
    # Check the two corner coefficients by B2 dimension subtraction.
    B = WeylCharacterRing(["B", 2], style="coroots")
    for d, e in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        a, b = 2 * d + 3 * QQ(e) / 2, d + QQ(e) / 2
        A0 = 2 * a
        B0 = a + b
        m = {}
        for w, c in A(0, d, e, 0).weight_multiplicities().items():
            k = (A0 - 2 * w[0], B0 - w[0] - w[1])
            m[k] = m.get(k, 0) + c
        h = B(d, e).degree()
        assert m[0, 0] == h
        assert m[1, 0] == 4 * h - B(d, e + 1).degree() > 0
        assert m[0, 1] == 5 * h - B(d + 1, e).degree() > 0
    print("actual F4 end folds and middle coefficients", flush=True)


if __name__ == "__main__":
    compact()
    edge_identities()
    actual_layers()
