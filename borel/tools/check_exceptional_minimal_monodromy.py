"""Exact weight and sectional checks for the E6, E7 minuscule inverse maps."""
from sage.all import (
    CartanMatrix,
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    matrix,
    vector,
    diagonal_matrix,
    prod,
    Polyhedron,
    identity_matrix,
    gcd,
)


def weights(n):
    A = matrix(ZZ, CartanMatrix(["E", n]))
    todo = [identity_matrix(ZZ, n).row(0 if n == 6 else 6)]
    done = set()
    while todo:
        w = todo.pop()
        if tuple(w) not in done:
            done.add(tuple(w))
            todo.extend(w - w[i] * A.row(i) for i in range(n))
    assert len(done) == {6: 27, 7: 56}[n]
    W = matrix(ZZ, sorted(done))
    assert W.row_module().index_in(ZZ**n) == 1
    return W, A


def section(n, W, A):
    p = 1009
    F = GF(p)
    R = PolynomialRing(F, "x")
    x = R.gen()
    sample, fold, r = {
        6: ([19, 23, 551, 127, 258, 604], [268, 38, 1, 150, 679, 601], 870),
        7: ([41, 986, 685, 80, 783, 572, 587], [520, 220, 39, 89, 445, 429, 72], 973),
    }[n]
    roots = [tuple(identity_matrix(ZZ, n).row(0))]
    todo = list(roots)
    while todo:
        a = vector(todo.pop())
        for i, pairing in enumerate(A * a):
            b = list(a)
            b[i] -= pairing
            if tuple(b) not in roots:
                roots.append(tuple(b))
                todo.append(tuple(b))
    assert (
        matrix(
            [[a[i] * a[j] for i in range(n) for j in range(i, n)] for a in roots]
        ).rank()
        == n * (n + 1) // 2
    )
    assert all(abs(k) <= 1 for k in W.column(0))

    def H(t):
        terms = [prod(F(a) ** b for a, b in zip(t, w)) * x ** (1 + w[0]) for w in W]
        return W.transpose() * diagonal_matrix(terms) * W, terms

    J = H(sample)[0].det()
    assert J.degree() == 2 * n and J[0] and J.is_irreducible()
    B, terms = H(fold)
    assert not B.det()(r) and B.det().derivative()(r)
    B = B.apply_map(lambda f: f(r), R=F)
    assert B.rank() == n - 1
    v = B.right_kernel().basis()[0]
    cube = sum(c(r) * a**3 for c, a in zip(terms, W * v)) / r
    assert cube
    print(n, "irreducible degree", J.degree(), "kernel", v, "cubic", cube, flush=True)


def facets(n, W, A):
    P = Polyhedron(vertices=W.rows(), base_ring=QQ)
    cross = {}
    simplex = {}
    for h in P.inequalities():
        normal = (-h.A()).change_ring(QQ)
        normal = normal * normal.denominator()
        normal = vector(ZZ, normal / gcd(normal))
        w = W * normal
        B = matrix(ZZ, [row for row, a in zip(W, w) if a == max(w)])
        if B.nrows() == n:
            assert max(w) == (1 if n == 6 else 3) and abs(B.det()) == 3
            simplex[tuple(normal)] = B
            continue
        assert max(w) == (2 if n == 6 else 1) and B.nrows() == 2 * (n - 1)
        m = sum(B.rows()) / B.nrows()
        e = [r - m for r in B if tuple(r - m) > tuple(m - r)]
        assert len(e) == n - 1 and sorted(
            tuple(m + x * v) for v in e for x in (-1, 1)
        ) == sorted(map(tuple, B))
        Q = matrix(QQ, e + [m])
        assert Q.det()
        coords = W * Q.inverse()
        L = matrix(ZZ, [v - B.row(0) for v in B]).row_module()
        assert L.index_in(L.saturation()) == n - 5
        spin = [v for v in coords if v[-1] == (QQ(-1) / 2 if n == 6 else 0)]
        assert len(spin) == 2 ** (n - 2)
        assert all(abs(2 * a) == 1 for v in spin for a in v[:-1])
        assert len({prod(2 * a for a in v[:-1]) for v in spin}) == 1
        if n == 6:
            assert list(coords.rows()).count(vector([0] * 5 + [-2])) == 1
        else:
            assert sorted(map(tuple, coords)) == sorted(tuple(-v) for v in coords)
            assert normal * A * normal == 2
        cross[tuple(normal)] = Q
    assert (len(simplex), len(cross)) == ((72, 27) if n == 6 else (576, 126))
    first = min(cross)
    todo = [vector(ZZ, first)]
    orbit = set()
    while todo:
        v = todo.pop()
        if tuple(v) not in orbit:
            orbit.add(tuple(v))
            for i, a in enumerate(A * v):
                b = list(v)
                b[i] -= a
                todo.append(vector(ZZ, b))
    assert orbit == set(cross)
    if n == 6:
        assert tuple(-a for a in first) not in cross
    return cross


def separate(n, cross):
    p = 1000003
    F = GF(p)
    chosen = min(cross)
    B, y = {
        6: (
            [1000001, 640505, 552750, 252832, 331369, 775826],
            [861882, 508596, 799243, 274331, 555957],
        ),
        7: (
            [1000001, 748533, 289012, 396164, 680262, 60943, 548416],
            [339564, 993909, 158177, 383453, 60817, 64086],
        ),
    }[n]
    B = vector(F, B)
    y = vector(F, y)
    direction = matrix(F, cross[chosen]) * B
    b = direction[:-1]
    assert all(y) and all(b) and direction[-1] == 1
    assert sum(y) == 0 and all(v * v + w * w == 1 for v, w in zip(y, b))
    admitted = []
    for normal, Q in cross.items():
        u = matrix(F, Q) * B
        real = {F.zero()}
        imag = {F.zero()}
        for t in u[:-1]:
            r = u[-1] ** 2 - t**2
            if r.is_square():
                a = r.sqrt()
                real = {v + sg * a for v in real for sg in (-1, 1)}
            else:
                a = (-r).sqrt()
                imag = {v + sg * a for v in imag for sg in (-1, 1)}
        if 0 in real and 0 in imag:
            admitted.append(normal)
    assert chosen in admitted
    assert len(admitted) == (1 if n == 6 else 2)
    if n == 7:
        assert tuple(-a for a in chosen) in admitted
    print(n, "separating covector", B, "admitted normals", admitted, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in [6, 7]:
        W, A = weights(n)
        section(n, W, A)
        separate(n, facets(n, W, A))
