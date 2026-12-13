"""Exact checks for all-weight F4 sign independence. Run with Sage's Python."""

from math import factorial
from sage.all import QQ, ZZ, PolynomialRing, WeylCharacterRing, CyclotomicField, vector


def tails():
    # Direct products after subtracting their Cartan characters.
    A = WeylCharacterRing(["B", 2], style="coroots")
    for r in range(5):
        for s in range(5):
            if r + s == 0:
                continue
            for j in range(2):
                f = A(r, s) * A(1 - j, j) - A(r + 1 - j, s + j)
                M = f.weight_multiplicities()
                assert M and min(M.values()) > 0
                h = r + QQ(s) / 2
                k = QQ(s) / 2
                assert max(w[0] for w in M) - h == (
                    (QQ(1) / 2 if s else -QQ(1) / 2) if j else 0
                )
                assert max(w[0] + w[1] for w in M) - h - k == (
                    int(r > 0) if not j else 0
                )
    print("subtracted tail products passed", flush=True)


def pin(typ, n, p):
    # All three shifted labels n. Initial phases agree at a primitive
    # n-th root. Evaluate actual rank-three characters in the full frame.
    A = WeylCharacterRing([typ, 3], style="coroots")
    K = CyclotomicField(2 * n)
    q = K.gen()
    root = q * q
    assert root.multiplicative_order() == n
    half = QQ(1) / 2 if typ == "B" else QQ(1)
    rho = vector(QQ, [half + 2, half + 1, half])
    E = n * rho + vector([p * half] * 3)

    def jet(labels):
        weights = A(*labels).weight_multiplicities()
        out = {}
        for w, m in weights.items():
            v = m * q ** ZZ(2 * w[0])
            for b in (0, 2):
                for a in range(6 - b):
                    key = a, b
                    out[key] = out.get(key, 0) + v * w[0] ** a * w[1] ** b / (
                        factorial(a) * factorial(b)
                    )
        return out

    f = jet([n - 1] * 3)
    B = jet([n - 1, n - 1, n - 1 + p])
    if typ == "C" and n == 2:
        assert f[4, 0] and B[4, 0]
        assert all(f[i, 0] == B[i, 0] == 0 for i in range(4))
        print("persistent diagonal denominator", flush=True)
        return
    assert f[5, 0] and all(f[i, 0] == 0 for i in range(5))
    assert f[3, 2] == -f[5, 0] and all(f[i, 2] == 0 for i in range(3))
    assert B[0, 0]
    slope = B[1, 0] / B[0, 0]
    assert slope.conjugate() == -slope
    expected = -2 * (root + 1) / (root - 1)
    expected -= (
        (root + 1) / (2 * (root - 1))
        if typ == "B"
        else (root * root + 1) / (root * root - 1)
    )
    assert slope == expected
    if n == 2:
        assert typ == "B" and slope == 0 and B[2, 0]
        assert 2 * (B[2, 0] + 10 * B[0, 2]) == (E * E - rho * rho) * B[0, 0] != 0
    else:
        assert slope
    print("full pin", typ, n, p, flush=True)


def full_arc(axial, k):
    # Independently reconstruct the full character and graph jets via
    # the two full F4 alternants. No grouping by Levi orbits.
    from audit_f4_axis import simple, actual

    n = 2 if axial else 3
    shifted = (2, 2, 2, 1) if axial else (1, 3, 3, 3)
    K = CyclotomicField(2 * n)
    q = K.gen()
    R = PolynomialRing(K, names="r,u")
    r, u = R.gens()
    cutoff = 15
    keys = sorted(
        [(j, t) for j in range(cutoff // k + 1) for t in range(cutoff + 1 - k * j)],
        key=lambda e: k * e[0] + e[1],
    )

    def coordinates(w):
        a, b, c, d = w
        return (2 * a, b, c, d) if axial else (a + b, a - b, c + d, c - d)

    def alternant(labels):
        vertex = vector(QQ, actual(labels))
        L = coordinates(vertex)[0]
        S = {tuple(vertex): 1}
        todo = [vertex]
        f, h = {e: K(0) for e in keys}, {e: K(0) for e in keys}
        while todo:
            w = todo.pop()
            sign = S[tuple(w)]
            for alpha in simple:
                v = w - 2 * (w * alpha) / (alpha * alpha) * alpha
                if tuple(v) not in S:
                    S[tuple(v)] = -sign
                    todo.append(v)
            a, b, c, d = coordinates(w)
            j = ZZ(L - a)
            # The tail denominator starts with y_2^3 y_3-y_2 y_3^3.
            # Compare this coefficient and the one for y_2^5 y_3.
            v = sign * q ** ZZ(2 * b) * c**3 * d / 6
            for t in range(cutoff + 1 - k * j):
                f[j, t] += v
                h[j, t] += v * c * c / 20
                v *= b / (t + 1)
        assert len(S) == 1152
        return L, R(f), R(h)

    m, f, h = alternant(shifted)
    l, g, d = alternant((1, 1, 1, 1))
    L = m - l

    def divide(lhs):
        a = {tuple(e): v for e, v in lhs.dict().items()}
        b = {tuple(e): v for e, v in g.dict().items()}
        v = {}
        for i, j in keys:
            v[i, j] = (
                a.get((i, j), 0)
                - sum(
                    c * v[i - p, j - s]
                    for (p, s), c in b.items()
                    if p + s and p <= i and s <= j
                )
            ) / b[0, 0]
        return R(v)

    P = divide(f)
    tail = 2 * divide(h - d * P)
    radial = lambda v: L * v - r * v.derivative(r)
    angle = lambda v: v.derivative(u)
    a, b, c = radial(radial(P)), radial(angle(P)), angle(angle(P))
    D = a * c - b**2
    # Solve the actual first implicit equation for r=s u^k. A simple
    # nonzero s lifts. For the asserted orders only initial terms are used.
    s = PolynomialRing(K, "s").gen()

    def initial(v):
        f = v.dict()
        j = min(k * i + t for i, t in f)
        return j, sum(c * s**i for (i, t), c in f.items() if k * i + t == j)

    j, poly = initial(D)
    assert j == (8 if k == 5 else 6)
    roots = [(b, m) for b, m in poly.roots() if b]
    assert len(roots) == 1 and roots[0][1] == 1
    slope = roots[0][0]

    def order(v):
        j, f = initial(v)
        assert f(slope) and j <= cutoff - 3
        return j

    X, Y = (c, -b) if k == 5 else (-b, a)
    assert order(X) - order(Y) == (-1 if k == 5 else 1)
    assert order(X * (-r * D.derivative(r)) + Y * angle(D)) == (11 if k == 5 else 8)
    M = X * radial(tail) + Y * angle(tail)
    T = angle(P) if k == 5 else radial(P)
    value = order(T) + order(M) - min(order(X), order(Y)) - 2 * order(tail)
    assert value == (1 if k == 5 else -1)
    print(
        "full F4 implicit arc",
        shifted,
        "radial order",
        k,
        "normalized curvature",
        value,
        flush=True,
    )


def determinant_balances():
    # Compute the lowest coefficients for generic letters by direct
    # weighted convolution of the plane moments. Each summand below is
    # (radial deficit, angular Taylor degree) -> coefficient.
    R = PolynomialRing(QQ, names="L,p,C,B,D,X,Y,Z,U,V")
    L, p, C, B, D, X, Y, Z, U, V = R.gens()

    def plane(f, m, rweight, power):
        # u has weight one. A radial deficit k stands for k*p and
        # has weight k*rweight. Keep the two variables separate.
        out = {}
        for (k, j), a in f.items():
            for (l, h), b in f.items():
                if (k + l) * rweight + j + h - 2 > m:
                    continue
                term = (
                    a
                    * b
                    * (
                        (L - k * power) ** 2 * h * (h - 1)
                        - (L - k * power) * (L - l * power) * j * h
                    )
                )
                e = (k + l, j + h - 2)
                out[e] = out.get(e, 0) + term
        return {e: term for e, term in out.items() if term}

    f = {(0, 5): C, (0, 6): X, (1, 0): B, (1, 1): Y, (1, 2): D, (2, 0): Z}
    F = plane(f, 8, 5, p)
    assert F == {(0, 8): -5 * L**2 * C**2, (1, 3): 20 * (L - p) ** 2 * C * B}
    # On the leading kernel, apply -r*d_r-L*u*d_u/4.
    rates = [-k * p - L * j / 4 for k, j in [(0, 8), (1, 3)]]
    assert rates[1] - rates[0] == 5 * L / 4 - p
    # Changing axial pin at -1. B_u=0. Include the first free terms
    # in r and u and test the determinant without eliminating a pivot.
    f[1, 1] = 0
    f[2, 1] = U
    f[1, 3] = V
    F = plane(f, 6, 3, 1)
    assert F == {(1, 3): 20 * C * (L - 1) ** 2 * B, (2, 0): 2 * D * (L - 1) ** 2 * B}
    # Leading r/u^3 ratio solves 20C+2D*r/u^3=0.
    b = -10 * C / D
    M = sum(c * (L - k) * j * b**k for (k, j), c in f.items() if 3 * k + j - 1 == 4)
    assert M / b == (3 * L / 4 - 1) * 2 * D
    assert -2 * C / b == 2 * D / 10
    print("weighted plane moments passed", flush=True)


def empty_tail():
    # Actual highest characters with H=1, at the prescribed corner solution.
    A = WeylCharacterRing(["F", 4], style="coroots")
    for i, j in [(1, 1), (2, 1), (1, 2)]:
        a, b = i + j, i
        d1, d2 = 2 * a, a + b
        n = d1 + d2
        beta1, beta2 = QQ(d2), -QQ(d1)
        z = d1 / (4 * (n - 1) * beta1)
        w = d2 / (5 * (n - 1) * beta2)
        H = 0
        V = 0
        for v, c in A(i, 0, 0, j).weight_multiplicities().items():
            s = ZZ(d1 - 2 * v[0])
            t = ZZ(d2 - v[0] - v[1])
            if s + t != 1:
                continue
            f = c * z**s * w**t * v[2] ** 2
            H += f
            V -= (s * beta1 + t * beta2) * f
        assert H == z + 2 * w != 0
        assert V == -beta1 * z - 2 * beta2 * w != 0
    print("empty tail Hessian and derivative passed", flush=True)


if __name__ == "__main__":
    determinant_balances()
    tails()
    empty_tail()
    pin("B", 2, 1)
    pin("B", 2, 3)
    pin("B", 3, 1)
    pin("C", 3, 1)
    pin("C", 2, 1)
    full_arc(True, 3)
    full_arc(True, 5)
    full_arc(False, 5)
