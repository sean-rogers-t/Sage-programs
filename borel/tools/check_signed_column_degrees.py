"""Boundary node counts, degrees and independent rational line checks.

Run from borel with sage -python tools/check_signed_column_degrees.py.
The optional --full computes characteristic polynomials directly over QQ.
The --table mode prints Jacobi counts up to the requested rank instead.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial

from sage.all import GF, QQ, PolynomialRing, Partitions, matrix, prod

from check_signed_symmetric_audit import characteristic, standard


def moment(poly):
    return sum(c * comb(i, i // 2) for i, c in enumerate(poly.list()) if not i % 2)


def nullity(typ, a, b, d, scheme):
    X = PolynomialRing(QQ, "X").gen()
    weight = {"B": 2 + X, "C": 4 - X * X, "D": 1}[typ]
    weight *= (2 - X)**a * (2 + X)**b * (X - int(typ == "B"))
    if not d:
        return int(moment(weight) == 0)
    h = len(d)
    D = tuple(di - 1 for di in d)
    box = lambda bounds: product(*(range(z + 1) for z in bounds))
    coeffs = []
    for j in range(h + 1):
        s = {}
        for e in box(D):
            k = sum(D) - sum(e)
            c = (-1)**sum(e) * prod(comb(di, ei) for di, ei in zip(D, e)) * moment(weight * X**(k+j))
            if c:
                s[e] = c
        coeffs.append(s)
    if scheme:
        P = PolynomialRing(QQ, h, names="r")
        eq = [sum(c * prod(x**i for x, i in zip(P.gens(), e)) for e, c in s.items()) for s in coeffs]
        return P.ideal(eq).vector_space_dimension()
    M = tuple((h+1)*z-1 for z in D)
    idx = {e: i for i, e in enumerate(box(M))}
    shifts = list(box([m-d0 for m, d0 in zip(M, D)]))
    A = matrix(QQ, len(idx), len(shifts) * len(coeffs), sparse=True)
    for j, s in enumerate(coeffs):
        for l, v in enumerate(shifts):
            for e, c in s.items():
                A[idx[tuple(x+y for x, y in zip(e, v))], j*len(shifts)+l] = c
    return len(idx) - A.rank()


@lru_cache(None)
def nodes(typ, m, scheme=True):
    total = 0
    for a in range(m+1):
        for b in range(m+1-a):
            for d in Partitions(m-a-b, min_part=2):
                labels = factorial(m) // (
                    factorial(a) * factorial(b) * prod(factorial(z) for z in d)
                    * prod(factorial(z) for z in Counter(d).values())
                )
                total += nullity(typ, a, b, tuple(d), scheme) * labels * 2**(m-a-b)
    return total


def degrees(typ, n, k):
    assert n-k in (0, 1) and (k < n or typ != "D")
    V = 2**n * sum((-1)**j * comb(n, j) * (k-j)**n for j in range(k+1))
    if k == n:
        return V, n*V//(1 + int(typ != "B"))
    loss = [0] + [2**s * comb(n, s) * nodes(typ, n-s) for s in range(1, n-1)]
    N = V - sum(loss)
    norm = n*N + (n-2)*loss[1] + sum((n-s)*loss[s] for s in range(2, n-1))
    assert typ == "B" or not norm % 2
    return N, norm // (1 + int(typ != "B"))


def exterior(typ, xs, k):
    # Direct signed weight generation, independent of Jacobi moments.
    R = xs[0].parent()
    c = [R.one()] + [R.zero()] * k
    for u in xs:
        c = [c[j] + (u*c[j-1] if j else 0) + (c[j-2] if j > 1 else 0) for j in range(k+1)]
    return c[k] + (c[k-1] if typ == "B" else 0) - (c[k-2] if typ == "C" and k > 1 else 0)


def hessian(phi, xs):
    R = phi.parent()
    q = [phi.derivative(a) for a in xs]
    return matrix(R, [[int(i == j)*a*d+(a*a-4)*d.derivative(t) for j, t in enumerate(xs)]
                      for i, (a, d) in enumerate(zip(xs, q))]).det()


def direct_nodes(typ, m):
    R = PolynomialRing(QQ, m, names="x")
    xs = R.gens()
    phi = exterior(typ, xs, m-1)
    H = hessian(phi, xs)
    Q = [phi.derivative(x) for x in xs]
    # The next coefficient in a reciprocal escaping coordinate.
    S = PolynomialRing(QQ, m+1, names="x")
    next_f = exterior(typ, S.gens(), m).subs({S.gen(m): 0})
    next_f = S.hom(list(xs)+[R.zero()], R)(next_f)
    total = 0
    for a in range(m+1):
        for b in range(m+1-a):
            pins = [-2]*a + [2]*b
            eq = [x-c for x,c in zip(xs, pins)] + Q[a+b:] + [phi]
            I = R.ideal(eq)
            count = I.vector_space_dimension()
            assert count >= 0
            if count:
                for bad in [H, next_f] + [x*x-4 for x in xs[a+b:]]:
                    assert R.ideal(eq+[bad]).is_one()
            total += comb(m, a) * comb(m-a, b) * 2**(m-a-b) * count
    return total


def line_check(typ, k, full):
    n = 3
    N, deg = degrees(typ, n, k)
    P = PolynomialRing(QQ, names=("x", "y", "z", "s"))
    xs = P.gens()[:n]
    s = P.gen(n)
    f = exterior(typ, xs, k)
    line = (1+2*s, 2-3*s, 3+11*s)
    eq = [(x*x-4)*f.derivative(x)**2-h*h for x,h in zip(xs,line)]
    assert P.ideal(eq+[s-7]).vector_space_dimension() == N
    I = P.ideal(eq+[hessian(f, xs)])
    G = list(I.groebner_basis())
    size = deg * (1 + int(typ != "B"))
    standard(G, size)
    # For types C,D the two different x and -x guarantee the upper bound.
    if typ != "B":
        assert P.ideal(eq+[hessian(f, xs)]+list(xs)).is_one()
    p = 65537
    assert all(g.lc() == 1 and g.denominator() % p for g in G)
    R = P.change_ring(GF(p))
    a = characteristic([R(g) for g in G], size)
    u = a.parent().gen()
    assert a.gcd((1+2*u)*(2-3*u)*(3+11*u)) == 1
    assert (a//a.gcd(a.derivative())).degree() == deg
    if full:
        A = characteristic(G, size)
        assert A.change_ring(GF(p)) == a
        assert (A//A.gcd(A.derivative())).degree() == deg
    print(typ, n, k, "QQ fiber", N, "critical length", size, "distinct line parameters", deg, flush=True)


def rank_four_check(typ):
    P = PolynomialRing(QQ, 4, names="x")
    xs = P.gens()
    f = exterior(typ, xs, 3)
    eq = [(x*x-4)*f.derivative(x)**2-h*h for x,h in zip(xs,[11,13,17,23])]
    I = P.ideal(eq)
    N, _ = degrees(typ, 4, 3)
    standard(list(I.groebner_basis(algorithm="libsingular:std")), N)
    print(typ, 4, 3, "QQ fiber", N, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--table", type=int)
    args = parser.parse_args()
    if args.table:
        for n in range(3, args.table+1):
            for typ in "BCD":
                print(typ, n, "nodes", nodes(typ,n-1), "degrees", degrees(typ,n,n-1), flush=True)
    else:
        for typ in "BCD":
            for m in range(2, 6):
                z = nodes(typ, m)
                assert z == nodes(typ, m, False) == direct_nodes(typ, m)
                print(typ, m, "nodes", z, flush=True)
            line_check(typ, 2, args.full)
            if typ != "D":
                line_check(typ, 3, args.full)
            rank_four_check(typ)
