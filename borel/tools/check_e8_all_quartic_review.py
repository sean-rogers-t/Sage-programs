"""Four-coordinate quartics and independent axis ranks. Run with sage -python."""
from itertools import combinations_with_replacement
from functools import lru_cache
from random import Random
from sage.all import QQ, GF, matrix, vector, prod, PolynomialRing
from check_e8_all_competitor import R, VARS, h, e, harmonics


@lru_cache(None)
def split(l):
    if l > 38:
        return [], []
    E, O = [], []
    for f in harmonics(l):
        if f.subs({h: 0}):
            assert all(m[5] % 2 == 0 for m in f.dict())
            E.append(f.subs({h: 0}))
        else:
            assert all(m[5] % 2 == 1 for m in f.dict())
            O.append(f.derivative(h).subs({h: 0}))
    return E, O


def gradient_norms(E, coords):
    # First and second traces of the squares of the gradient.
    n = len(coords)
    W = E.parent()
    assert all(z.parent() is W for z in coords)
    T = PolynomialRing(W, "t")
    t = T.gen()
    f = t**n + sum(
        (-1) ** (i + 1) * z * t ** (n - 1 - i) for i, z in enumerate(coords)
    )
    w = 0
    c = T(1)
    for z in coords:
        w += c * E.derivative(z)
        c = z - t * c
    v = (4 * t * w**2) % f

    # sum over roots of f using the trace on the quotient.
    def tr(G):
        return sum((t**i * G % f)[i] for i in range(n))

    return tr(v), tr(v**2)


def form(l, tail):
    W = PolynomialRing(QQ, "a,b,c,d,q,r,s,x")
    a, b, c, d, q, r, s, x = W.gens()
    # Two missing coordinates project away all odd gradients.
    phi = R.hom([a, b, c, d, 0, 0], W)
    E = [phi(f) for f in split(l)[0]]
    if len(E) == 2:
        E = E[1] if tail else E[0] + x * E[1]
    else:
        (E,) = E
    Q = [phi(f) for f in split(4 * l - 4)[0]]
    O = [phi(f) for f in split(4 * l - 4)[1]]
    N, M = gradient_norms(E, [a, b, c, d])
    if l == 10:
        assert not Q and not O
        F = M + r * N**2
    else:
        assert len(Q) <= 2
        # independent arbitrary Q coefficients, N^2, M
        F = sum(c0 * f for c0, f in zip([q, x], Q)) + s * M + r * N**2
    return F, N, Q, O


def coeffs(F):
    A = PolynomialRing(QQ, "q,r,s,x")
    data = {}
    for m, v in F.dict().items():
        key = tuple(m[:4])
        data[key] = data.get(key, A.zero()) + v * prod(
            z**n for z, n in zip(A.gens(), m[4:])
        )
    return A, data


def exclusions(l, F, N, Q, O):
    A, C = coeffs(F)
    q, r, s, x = A.gens()
    targets = [A(1)] if l == 10 else [q, s] + ([x] if len(Q) > 1 else [])
    for i in range(4):
        eq = [
            v
            for m, v in C.items()
            if sum((j + 1) * m[j] for j in range(i + 1)) < 2 * i + 2
        ]
        I = A.ideal(eq)
        for k in range(max(m[i] for m in C), 1, -1):
            if all(not I.reduce(xx**8) for xx in targets):
                break
            top = [I.reduce(v) for m, v in C.items() if m[i] == k and I.reduce(v)]
            if not top:
                continue
            T = PolynomialRing(A, "t")
            t = T.gen()
            J = I
            points = [(0, 1, 0), (0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1)]
            for count, row in enumerate(points):
                z = list(row)
                z.insert(i, t)
                p = sum(
                    I.reduce(v) * prod(z0**n for z0, n in zip(z, m))
                    for m, v in C.items()
                )
                if p.degree() < k:
                    continue
                disc = p.discriminant()
                if not disc:
                    continue
                eqs = prod(u for u, n in disc.factor())
                J = A.ideal(list(J.groebner_basis()) + [eqs])
                if all(not J.reduce(xx**8) for xx in targets) or all(
                    not J.reduce(xx**8) for xx in top
                ):
                    print("PASS", l, "abcd"[i], k, "at point", count + 1, flush=True)
                    break
            else:
                print(J.groebner_basis(), flush=True)
                raise ValueError((l, i, k))
            I = A.ideal(list(I.groebner_basis()) + top)
    if l < 10:
        # absolute irreducibility witnessed by degree one and coprime coefficients
        deg = max(j for j, z in enumerate(F.parent().gens()[:4]) if N.degree(z))
        z = F.parent().gen(deg)
        assert N.degree(z) == 1 and N.derivative(z).gcd(N.subs({z: 0})).is_constant()
        quot = [F.parent().ideal([N]).reduce(o).dict() for o in O]
        ms = sorted(set().union(*(set(d) for d in quot)))
        assert matrix(
            QQ, len(quot), len(ms), lambda i, j: quot[i].get(ms[j], 0)
        ).rank() == len(O)
        g = A.ideal(list(C.values()))
        assert all(not g.reduce(v) for v in targets + [r])
    else:
        g = A.ideal(list(C.values()))
        assert g.dimension() == -1
        B, Z = coeffs(N)
        assert B.ideal(list(Z.values())).dimension() == -1


def evaluate(w):
    # Ordinary differentiation of the elementary symmetric functions.
    K = w.base_ring()
    t = PolynomialRing(K, "t").gen()
    s = prod(1 + z * z * t for z in w)
    J = matrix(K, 5, len(w), lambda i, j: 2 * w[j] * (s // (1 + w[j] ** 2 * t))[i])
    y = [s[i] for i in range(1, 6)] + [0]

    # The primitive integral bases and their derivatives reduce mod p.
    def yK(p):
        assert all(c.denominator() == 1 for c in p.coefficients())
        return sum(
            K(c) * prod(v**n for v, n in zip(y, m)) for m, c in p.dict().items()
        )

    @lru_cache(None)
    def evalgrad(f):
        return yK(f), vector(K, [yK(f.derivative(z)) for z in VARS[:5]]) * J

    return evalgrad


def reject(l, k, w, vals):
    K = w.base_ring()
    p = 4 * l - 4
    P = prod(w)
    (J,) = split(l)[1]
    j, dj = vals(J)
    f = P * j
    df = P * dj + vector(K, [f / z for z in w])
    T = 4 * f**2 * df.dot_product(df)
    if not T:
        return
    E = split(l + k)[0]
    C = split(p + k)[1]
    V = split(p + 2 * k)[0]
    de = [vals(g)[1] for g in E]
    L = [-2 * f**2 * df.dot_product(v) for v in de] + [P * vals(g)[0] for g in C]
    out = [vals(g)[0] for g in V]
    if k % (l - 1) == 0:
        out.append(f ** (4 + 2 * k // (l - 1)))
    for i, j in combinations_with_replacement(range(len(L)), 2):
        value = L[i] * L[j] / T
        if j < len(de):
            value -= f**2 * de[i].dot_product(de[j])
        out.append(value)
    return out


def audit():
    K = GF(65537)
    rng = Random(29561)
    points = []
    for _ in range(30):
        w = vector(K, [rng.randrange(1, 60000) for j in range(5)])
        points.append((w, evaluate(w), evaluate(w[:4])))
    for l in range(4, 40, 2):
        for basis in split(l):
            rows = [[vals(g)[0] for g in basis] for _, _, vals in points]
            assert matrix(K, rows).rank() == len(basis)
        if split(l)[0]:
            assert l <= 32
    print("PASS two-zero restrictions")
    for l in (6, 10):
        ranks = []
        for k in range(2, 40 - l, 2):
            rows = [reject(l, k, w, vals) for w, vals, _ in points]
            rows = [v for v in rows if v is not None]
            M = matrix(K, rows)
            assert rows and M.rank() == len(rows[0])
            ranks.append(M.rank())
        print("PASS axial stationary evaluations", l, ranks)


def audit_sextic(prime):
    K = GF(prime)
    S = PolynomialRing(K, "b,d,v,x,y,z")
    b, d, v, x, y, z = S.gens()
    J = S.zero()
    H = [f for f in harmonics(22) if not f.subs({h: 0})]
    assert len(H) == 3
    for w, f in zip([x, y, z], H):
        for m, t in f.dict().items():
            if m[0] or m[2] or m[4]:
                continue
            assert m[5] % 2 == 1
            J += K(t) * w * b ** m[1] * d ** m[3] * v ** ((m[5] - 1) // 2)
    L = J.coefficient({b: 1, v: 1})
    assert L
    assert (
        matrix(
            K,
            3,
            3,
            lambda i, j: J.monomial_coefficient(
                [b**4, b**2 * d, d**2][i] * [x, y, z][j]
            ),
        ).rank()
        == 3
    )
    T = PolynomialRing(S, "t")
    t = T.gen()
    p = t**3 + b * t**2 + d * t + v
    W = (
        J
        + 2 * v * J.derivative(v)
        - 2 * t * J.derivative(b)
        - 2 * t * (b + t) * J.derivative(d)
    )
    C = ((-2) * (t * t + b * t + d) * W**4) % p
    F = sum((C * t**i % p)[i] for i in range(3))
    assert F.coefficient({v: 6}) == -96 * L**4
    assert F.subs({v: 0}) == -2 * d * J.subs({v: 0}) ** 4
    A = PolynomialRing(K, "x,y,z")
    phi = S.hom([0, 0, 0, *A.gens()], A)
    B = PolynomialRing(A, "u")
    ell = phi(L)
    equations = []
    for j, k in ((0, 1), (1, 1), (1, 2)):
        G = F.subs({b: j, d: k})
        g = B([phi(G.coefficient({v: i})) for i in range(7)])
        a0 = g.discriminant()
        assert a0
        n = 0
        while not a0 % ell:
            a0 = a0 // ell
            n += 1
        assert n == (8 if j == 0 else 7)
        assert a0.degree() == (32 if j == 0 else 33)
        equations.append(a0)
    I = A.ideal(equations)
    assert I.dimension() == 0
    print("PASS paired-root sextic", prime, flush=True)


if __name__ == "__main__":
    for l in [4, 6, 8, 10]:
        exclusions(l, *form(l, False))
    exclusions(10, *form(10, True))
    # Pure odd degree 6. At h=0 the odd Q_20/h remains squarefree
    # and nonzero at e=0.
    assert split(6)[1] == [1]
    (O,) = split(20)[1]
    z = O
    for t in VARS[:5]:
        z = z.gcd(O.derivative(t))
    assert z.is_constant() and O.subs({e: 0})
    audit()
    for prime in [32003, 1009]:
        audit_sextic(prime)
