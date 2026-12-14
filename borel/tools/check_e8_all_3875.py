"""Integral face checks and half-spin normal for the E8 representation of dimension 3875."""
from math import comb
from sympy import Matrix, Symbol, gcd, diff, expand

N = range(8)
C = Matrix(
    [
        [
            2 * (i == j)
            - (
                tuple(sorted([i, j]))
                in ((0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3))
            )
            for j in N
        ]
        for i in N
    ]
)
A = C.inv()


def orbit(v, I=N):
    Q = [v]
    S = {v}
    for x in Q:
        for i in I:
            y = list(x)
            y[i] -= sum(C[i, k] * x[k] for k in N)
            t = tuple(y)
            if t not in S:
                Q.append(t)
                S.add(t)
    return S


def gram(S):
    L = Matrix(list(S))
    P = L * C * L.T
    return {p for p in P}


def faces():
    v = tuple(A.col(0))
    assert v == (4, 5, 7, 10, 8, 6, 4, 2)
    O = orbit(v)
    assert len(O) == 2160
    levi = lambda n: {w for w in O if w[n:] == v[n:]}
    assert [len(levi(k)) for k in (7, 6, 5)] == [126, 27, 10]
    assert gram(levi(6)) == gram(levi(5)) == {2, 3, 4}
    # All proper retained diagrams up to Weyl conjugacy of the exposing vector.
    entries = {}
    for bits in range(255):
        T = [i for i in N if bits & (1 << i)]
        S = {w for w in O if all(w[i] == v[i] for i in N if i not in T)}
        r = Matrix(list(S)).rank()
        entries[r - 1, len(S)] = True
        if r < len(S):
            assert S == levi(r - 1)
        else:
            assert r == len(S)
    assert {p for p in entries if p[0] + 1 < p[1]} == {(7, 126), (6, 27), (5, 10)}
    print("E8 face dimensions and vertex counts", sorted(entries))
    # The first layer of the prospective early-vertex cancellation.
    R = orbit((1, 0, 0, 0, 0, 0, 0, 0))
    L = {w for w in R if w[0] == 1}
    assert len(L) == 64
    shapes = set()
    for bits in range(1, 128):
        T = [i + 1 for i in range(7) if bits & (1 << i)]
        S = {w for w in L if all(w[i] == 0 for i in T)}
        r = Matrix(list(S)).rank()
        if r < len(S):
            assert (r, len(S)) in {(5, 8), (6, 16), (7, 32)}
            if r == 7:
                assert T == [7] and v[7] < v[0]
        shapes.add((r - 1, len(S)))
    print("Half-spin proper faces", sorted(shapes))


def normal():
    z = Symbol("z")
    F = sum(comb(7, j) * z ** (14 - 2 * j) for j in range(0, 8, 2))
    T = sum(8 * comb(5, j - 1) * z ** (14 - 2 * j) for j in (2, 4, 6))
    D = lambda f: expand(z * diff(f, z) - 7 * f)
    p = 7 * z**12 + 27 * z**8 + 5 * z**4 + 25
    assert (
        expand(D(D(F)) - 7 * z * z * p) == 0
        and gcd(p, F * D(F) * T * D(T) * D(D(D(F)))) == 1
    )
    print("All 12 axial roots are ordinary and give dominant normals.")


def degree():
    D = 240 * 56 * 80 // 2
    n = 10316160 - D
    b = 8 * 10316160 - 2 * D
    k = 21312 - 56 * 80
    poles = {2: 240 * k, 3: D, 5: 17280}
    assert sum(i * p for i, p in poles.items()) == n == 9778560
    g = 1 + (b - 2 * n + sum((i - 1) * p for i, p in poles.items())) // 2
    assert (b, g) == (81454080, 33540481)
    print("Pole distribution", poles, "reduced branch", b, "line genus", g)


if __name__ == "__main__":
    normal()
    degree()
    faces()
