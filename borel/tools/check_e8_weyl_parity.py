"""Odd generic fold count via the D7-fixed circle of E8, in characteristic zero.

Run with sage -python. With eight optional nonnegative Bourbaki labels
this tries a sufficient test. Failure to find a witness is inconclusive.
The reduction prime witnesses a characteristic-zero simple separated fold.
"""
from functools import lru_cache
from itertools import product
import sys

from sage.all import CartanMatrix, GF, QQ, ZZ, PolynomialRing, RootSystem, prod

R = PolynomialRing(QQ, "z")
z = R.gen()
C = CartanMatrix("E8")
B = C.inverse()
roots = tuple(tuple(int(x) for x in r.to_vector())
              for r in RootSystem("E8").root_lattice().positive_roots())
assert len(roots) == 120
ones = (1,)*8


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


@lru_cache(None)
def orbit():
    """Coefficients in the coroot basis. D7 omits Bourbaki 1."""
    a = tuple(int(x) for x in B.row(0))
    assert dot(a,(1,0,0,0,0,0,0,0)) == 4
    rows = [tuple(int(x) for x in row) for row in C]
    todo = [a]
    seen = {a}
    data = []
    while todo:
        u = todo.pop()
        h = tuple(dot(row,u) for row in rows)
        zero = []
        sign = 1
        for root in roots:
            v = dot(root,h)
            if v == 0:
                zero.append(root)
            elif v < 0:
                sign *= -1
        assert len(zero) == 42
        data.append((u, sign, zero))
        for i, k in enumerate(h):
            t = u[:i]+(u[i]-k,)+u[i+1:]
            if t not in seen:
                seen.add(t)
                todo.append(t)
    assert len(data) == 2160
    return a, data


def norm(x):
    return sum(B[i,j]*x[i]*x[j] for i,j in product(range(8), repeat=2))


def alternant(x):
    a, data = orbit()
    h = dot(a,x)
    c = [0]*(2*h+1)
    for u, sign, rr in data:
        i = h+dot(u,x)
        c[i] += sign*prod(dot(b,x) for b in rr)
    # Scale by the common D7 denominator. Its transverse Casimir constant
    # cancels in the quotient. Keep the projected norm, with no rounding.
    den = prod(sum(b) for b in roots if not b[0])
    assert all(v % den == 0 for v in c)
    p = R([v//den for v in c])
    n = norm(x)
    p2 = R([v*(n-QQ((i-h)**2)/4)/91 for i,v in enumerate(p)])
    return h,p,p2


@lru_cache(None)
def base():
    return alternant(ones)


def restriction(labels):
    x = tuple(i+1 for i in labels)
    a,b,c = alternant(x)
    d,e,f = base()
    n = a-d
    # Return z^n times the character and its normalized transverse second jet.
    p, rem = b.quo_rem(e)
    assert rem == 0
    t, rem = (c-p*f).quo_rem(e)
    assert rem == 0
    assert p.degree() == 2*n and p[0] != 0 and p == p.reverse()
    assert p(1) == prod(QQ(dot(root,x))/sum(root) for root in roots)
    assert p == p.change_ring(ZZ).change_ring(QQ)
    assert t == t.reverse(2*n)
    assert 4*t(1) == sum((i-n)**2*v for i,v in enumerate(p))
    return n,p,t


def certificate(labels, verbose=False):
    n,p,t = restriction(labels)
    assert n > 0
    f = z*p.derivative()-n*p
    g = z*f.derivative()-n*f
    for prime in (1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1061, 1063,
                  1069, 1087, 1091, 1093, 1097, 1103, 1123, 1151, 1163, 1181):
        k = GF(prime)
        if any(k(q.denominator()) == 0 for q in t):
            continue
        F,G,T = (v.change_ring(k) for v in (f,g,t))
        if G[0] == 0 or G.degree() != 2*n:
            continue
        Z = G.parent().gen()
        # No factorization over number fields. A single simple residue plus
        # this gcd over the full algebraic closure suffices.
        for a,m in G.roots():
            if m!=1 or not T(a) or not F(a):
                continue
            v = F(a)/a**n
            if G.gcd(F-v*Z**n).monic() == Z-a:
                result = (tuple(labels), int(n), prime, int(a), int(v), int(T(a)/a**n))
                if verbose:
                    print("labels, height, prime, point, value, transverse =",result,flush=True)
                return result
    raise ValueError("test inconclusive for %s" % (labels,))


if __name__ == "__main__":
    if len(sys.argv)>1:
        labels = tuple(int(i) for i in sys.argv[1:])
        if len(labels)!=8 or min(labels)<0 or not any(labels):
            raise ValueError("supply eight nonnegative Bourbaki labels, not all zero")
        certificate(labels,True)
    else:
        for labels in [(2,2,2,2,5,2,2,2), (1,2,3,4,5,6,7,8),
                       (1,1,1,1,1,1,1,1), (0,0,0,0,0,0,0,1)]:
            certificate(labels,True)
