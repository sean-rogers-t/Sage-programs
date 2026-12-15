"""Axial certificates for the reduced E8 branch bound. Run in Sage."""
from functools import lru_cache
from itertools import combinations
from math import prod
from sage.all import CartanMatrix, QQ, PolynomialRing, LaurentPolynomialRing, matrix

E = CartanMatrix("E8")
B = E.inverse()
I = range(8)
R = LaurentPolynomialRing(QQ, "z")
z = R.gen()
P = PolynomialRing(QQ, "x")


def clear(f):
    return P(f.polynomial_construction()[0].list())


# Enumerate W_J orbits of a coweight along a separating ray.
@lru_cache(None)
def orbit(A, j):
    dim = len(A)
    h = tuple(
        int(t)
        for t in matrix(QQ, A).inverse().row(j)
        * matrix(QQ, A).inverse().row(j).denominator()
    )
    M = tuple(tuple(int(a == b) for a in range(dim)) for b in range(dim))

    def reflect(w, j):
        x = list(w)
        x[j] -= sum(a * b for a, b in zip(w, A[j]))
        return tuple(x)

    L = [(1, h, M)]
    seen = {h}
    for s, b, m in L:
        for k in range(dim):
            y = reflect(b, k)
            if y not in seen:
                seen.add(y)
                L.append((-s, y, tuple(reflect(w, k) for w in m)))
    return L


@lru_cache(None)
def components(A, j):
    R = set(range(len(A))) - {j}
    out = []
    while R:
        t = next(i for i in R if sum(A[i][k] == -1 for k in R) <= 1)
        U = [t]
        R.remove(t)
        for i in U:
            V = [a for a in R if A[i][a] == -1]
            assert len(V) <= 1
            U.extend(V)
            R.difference_update(V)
        out.append(tuple(U))
    return tuple(out)


@lru_cache(None)
def levi(v):
    n = len(v) + 1
    t = [sum(v[i:]) for i in range(n)]
    w = prod(a - b for a, b in combinations(t, 2)) // prod(
        a - b for a, b in combinations(range(n, 0, -1), 2)
    )
    assert w
    return w, 2 * (n * sum(a * a for a in t) - sum(t) ** 2) - n * n * (n * n - 1) // 6


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


@lru_cache(None)
def totals(A, j, u):
    d = tuple(a + 1 for a in u)
    T = components(A, j)
    S = [R.zero() for i in range(1 + len(T))]
    for sign, b, m in orbit(A, j):
        w = tuple(dot(d, x) for x in m)
        l = [levi(tuple(w[i] for i in t)) for t in T]
        v = sign * prod(c for c, k in l) * z ** dot(b, d)
        S[0] += v
        for i, (c, k) in enumerate(l):
            S[1 + i] += k * v
    return tuple(S)


def D(f):
    return z * f.derivative()


def one(d, i, j, g):
    i, j, g = i - 1, j - 1, g - 1
    T = tuple(v for v in I if v not in (i, j))
    A = tuple(tuple(int(E[k, l]) for k in T) for l in T)
    v = tuple(d[k] for k in T)
    b = T.index(g)
    f, *M = totals(A, b, v)
    r, *W = totals(A, b, (0,) * 6)
    A0 = D(f) * r - f * D(r)
    H = clear(A0)
    J = H // H.gcd(H.derivative())
    for h in [r, f, D(A0)] + [u * r - w * f for u, w in zip(M, W)]:
        J = J // J.gcd(clear(h))

    def first(k):
        L = tuple(-int(E[k, t]) for t in T)
        F = f * totals(A, b, L)[0]
        if not d[k]:
            F -= r * totals(A, b, tuple(a + c for a, c in zip(v, L)))[0]
        return F

    X = first(i)
    Y = first(j)
    a, c = dot(d, B.row(i)), dot(d, B.row(j))
    Q = a * D(X) * Y * r + c * D(Y) * X * r - 2 * (a + c) * D(r) * X * Y
    for h in X, Y, Q:
        J = J // J.gcd(clear(h))
    return J.degree(), len(orbit(A, b))


def check():
    for i, j, g, w, key in [
        (1, 2, 7, [(7, m) for m in range(1, 7)] + [(78, 1)], 21),
        (2, 8, 6, [(6, 1), (1, 2)], 21),
        (1, 2, 7, [(8, m) for m in range(2, 31)], 21),
        (1, 8, 2, [(2, m) for m in range(1, 11)], 32),
    ]:
        L = []
        for a, m in w:
            d = tuple(m * int(str(k + 1) in str(a)) for k in I)
            n, o = one(d, i, j, g)
            assert n > 0 and o == key
            L.append(n)
        print(i, j, g, L)


if __name__ == "__main__":
    check()
