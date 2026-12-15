"""Independent Sage replay of the homogeneous and adjunction root inputs.

Uses Sage roots, truncated products for the Taylor coefficients, a different
prime, direct determinants over a polynomial ring and independent test points.
"""
from random import Random
from sage.all import (CartanType, GF, QQ, ZZ, PowerSeriesRing, PolynomialRing,
                      RootSystem, matrix, vector, prod)

k = GF(65519)
R = PolynomialRing(k, "u")
u = R.gen()
S = PowerSeriesRing(k, "s", default_prec=4)
s = S.gen()


def jets(B, z):
    # Multiply the linear factors first. Return value and first two
    # derivatives of the reciprocal via f * denominator = 1.
    r = len(z)
    a = k.one()
    d = vector(k, r)
    h = matrix(k, r)
    for b in B:
        c = b*z
        h = c*h + d.column()*b.row() + b.column()*d.row()
        d = c*d + a*b
        a *= c
    f = 1/a
    g = -f*d/a
    return f, g, -(f*h+g.column()*d.row()+d.column()*g.row())/a


def cube(B, z, n):
    return 1/prod((b*z+(b*n)*s).add_bigoh(4) for b in B)


def roots(t):
    L = RootSystem(t).root_lattice()
    rr = [vector(ZZ, b.to_vector()) for b in L.roots()]
    return matrix(QQ, CartanType(t).cartan_matrix()), rr


def orbit(A, v):
    todo = [v]
    seen = set()
    while todo:
        w = todo.pop()
        if tuple(w) in seen:
            continue
        seen.add(tuple(w))
        assert len(seen) <= 1000
        for i, a in enumerate(A*w):
            b = vector(QQ, list(w))
            b[i] -= a
            todo.append(b)
    return seen


def axis(t, A, rr):
    # Coroot coordinates relative to the simple coroots are obtained
    # by enumerating roots of the dual diagram with Sage.
    C = RootSystem(CartanType(t).dual()).root_lattice()
    hh = [vector(ZZ, b.to_vector()) for b in C.positive_roots()]
    r = A.nrows()
    high = max((b for b in rr if min(b) >= 0), key=sum)
    # Match via Weyl words to track the coroot without conventions
    # about long versus short normalization.
    j = 0
    root = vector(QQ, [int(i == j) for i in range(r)])
    dual = vector(QQ, list(root))
    while min(A*root) < 0:
        i = next(i for i,a in enumerate(A*root) if a < 0)
        root[i] -= (A*root)[i]
        dual[i] -= (A.transpose()*dual)[i]
    assert root == high and dual in hh
    assert matrix(QQ, [b for b in rr if dual*(A*b) == 0]).rank() == r-1
    assert 1 in [dual*(A*b) for b in rr]
    expected = {"E6": [0,5], "E7": [6], "E8": [], "F4": [3]}[t]
    assert [i for i,a in enumerate(dual) if a == 1] == expected
    if t in ("E6", "E7"):
        i = expected[0]
        q = 3 if t == "E6" else 2
        assert {q*v[i] for v in orbit(A,A.inverse().column(i))} == (
            {4,1,-2} if q == 3 else {3,1,-1,-3})
    if t == "F4":
        weights = orbit(A,A.inverse().column(3))
        assert len(weights) == 24 and weights <= set(map(tuple,rr))
        assert {1,2} <= {(A*vector(QQ, b))[3] for b in weights}
        assert matrix(QQ,[b for b in rr if (A*b)[3] == 0]).rank() == 3
        # Ordered perpendicular long pairs form one orbit.
        a = vector(QQ,[1,0,0,0])
        long = orbit(A,a)
        target = len(long)*sum((A*vector(QQ,b))[0] == 0 for b in long)
        pending = [(a,next(vector(QQ,b) for b in long if (A*vector(QQ,b))[0] == 0))]
        seen = set()
        while pending:
            v,w = pending.pop()
            key = tuple(v),tuple(w)
            if key in seen:
                continue
            seen.add(key)
            for i in range(4):
                b,c = vector(QQ,list(v)),vector(QQ,list(w))
                b[i] -= (A*v)[i]
                c[i] -= (A*w)[i]
                pending.append((b,c))
        assert len(seen) == target


def test(t, A, rr, i):
    r = A.nrows()
    rng = Random(9123+53*i+r)
    def reflect(B, j):
        out = []
        for b in B:
            v = vector(k, list(b))
            v[j] -= vector(k, A.row(j))*b
            out.append(v)
        return out
    B = [vector(k,b) for b in rr if b[i]>0]
    C = reflect(B,i)
    v = vector(k,A.inverse().column(i))
    w = reflect([v],i)[0]
    need = {'r', 'r-1', 'transposition', 'plus', 'minus', 'cubic', 'first'}
    if t == "F4" and i in [1,2]:
        need.add('square')
    for _ in range(250):
        z = vector(k, [rng.randrange(k.order()) for j in range(r)])
        if any(vector(k,b)*z == 0 for b in rr):
            continue
        f,g,H = jets(B,z)
        a,b,K = jets(C,z)
        p = (H.change_ring(R)+u*K.change_ring(R)).det()
        if not H.det() or not K.det() or not p.discriminant():
            continue
        degrees = sorted(h.degree() for h,e in p.factor())
        assert sum(degrees) == r
        if degrees == [r]:
            need.discard('r')
        if degrees == [1,r-1]:
            need.discard('r-1')
        if [d for d in degrees if d%2 == 0] == [2]:
            need.discard('transposition')
        need.discard('plus' if p.discriminant().is_square() else 'minus')
        if 'cubic' in need:
            for c,_ in p.roots():
                n, = (H+c*K).right_kernel().basis()
                if (cube(B,z,n)+c*cube(C,z,n))[3]:
                    need.discard('cubic')
        if 'first' in need and matrix(k,[g,b]).rank() == 2:
            # Differentiate (H+eps * Hess(l f))^{-1}
            #              (g+eps * grad(l f)) directly.
            def correction(v, f, g, H):
                G = (v*z)*g+f*v
                T = (v*z)*H+g.column()*v.row()+v.column()*g.row()
                return H.solve_right(G-T*H.solve_right(g))
            h = correction(v,f,g,H)-correction(w,a,b,K)
            if matrix(k,[z,h]).rank() == 2:
                need.discard('first')
        if 'square' in need:
            D = reflect(C,3-i)
            E = reflect(D,i)
            if H.det()*jets(E,z)[2].det() != K.det()*jets(D,z)[2].det():
                need.discard('square')
        if not need:
            return
    raise AssertionError((t,i,need))


if __name__ == "__main__":
    for t in ("F4","E6","E7","E8"):
        A, rr = roots(t)
        axis(t,A,rr)
        for i in range(A.nrows()):
            test(t,A,rr,i)
        print(t, "axis and all homogeneous pencil checks passed", flush=True)

