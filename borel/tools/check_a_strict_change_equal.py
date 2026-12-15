"""Exact controls for A_STRICT_CHANGE_PAIR.md and A_STRICT_CHANGE_EQUAL.md."""

from functools import lru_cache
from itertools import permutations
from math import comb, gcd

import sympy as s


def cramer():
    # Check signed identities with three independent nonlinear columns.
    x = s.symbols("x0:3")
    mat = s.Matrix.hstack(*[
        s.Matrix(tuple((1 if (i+1)%3 == j else 0) +
                       (u**2 if i == j else 0) for j in range(3)))
        for i, u in enumerate(x)
    ])
    det = s.expand(mat.det())
    numer = mat.adjugate()*mat.applyfunc(lambda u: sum(u.diff(v) for v in x))
    for i, j, k in permutations(range(3)):
        a, b, c = x[i], x[j], x[k]
        p = s.expand(det.diff(a)*det.diff(b)-det*det.diff(a, b))
        assert s.expand(p-numer[i, j]*numer[j, i]) == 0
        # Differentiate p/det**2 = -d_ij log(det) explicitly.
        pi = s.expand(det*p.diff(a)-2*p*det.diff(a))
        pj = s.expand(det*p.diff(b)-2*p*det.diff(b))
        pij = s.expand(det*pi.diff(b)-3*pi*det.diff(b))
        assert s.expand(p*pij-pi*pj-2*p**3) == 0
        r = numer[i, j]
        assert s.expand(det*r.diff(c)-r*det.diff(c)+numer[i, k]*numer[k, j]) == 0
        assert s.expand(numer[j, i].diff(b)) == 0
    print("all ordered pairs, exact nonlinear determinant tests passed")


@lru_cache(None)
def jet(i, j, k):
    # x^i y^j z^k and its derivative restricted to z=-x-y.
    p = {}
    d = i+j+k
    for h in range(k+1):
        p[i+h] = (-1)**k * comb(k, h)
    for h in range(k):
        p[d+1+i+h] = (-1)**(k-1) * k * comb(k-1, h)
    return p


def full_rank(support):
    # Integer elimination only, allowing all coefficients over C.
    pivots = {}
    for exponent in support:
        p = jet(*exponent).copy()
        while p:
            j = min(p)
            if j not in pivots:
                pivots[j] = p
                break
            q = pivots[j]
            g = gcd(p[j], q[j])
            left, right = q[j]//g, p[j]//g
            p = {k: c*left for k, c in p.items()}
            for k, c in q.items():
                p[k] = p.get(k, 0)-c*right
                if p[k] == 0:
                    del p[k]
        else:
            return False
    return True


def triples():
    counts = [0, 0]
    # The chosen orientation fixes the xz exponent a of x and yz
    # exponent c of z. Swapping x,y covers the opposite orientation.
    for d in range(4, 17):
        for a in range(1, d):
            for c in range(1, d):
                basis = [(d, 0, 0), (0, d, 0), (0, 0, d),
                         (a, 0, d-a), (0, d-c, c)]
                if a+c < d:
                    basis.append((a, d-a-c, c))
                for e in range(d):
                    # e=0 allows both low mixed terms, otherwise xy
                    # crosses and we forget even its orientation.
                    pair = [(d-1, 1, 0), (1, d-1, 0)] if e == 0 else [(e, d-e, 0)]
                    assert full_rank(basis+pair), (d, a, c, e)
                    counts[int(e > 0)] += 1
    # Relax the support to detect x^2*(x+y+z)^2.
    assert not full_rank([(4,0,0), (2,2,0), (2,0,2),
                          (3,1,0), (3,0,1), (2,1,1)])
    print("triple supports d=4..16, no double plane, low/cross", counts)


if __name__ == "__main__":
    cramer()
    triples()
