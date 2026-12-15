"""Exact independent controls for A_STRICT_LIFT_ENDS.md.

Run with Python 3 and SymPy.  Uses complete homogeneous recurrences,
characteristic-zero resultants and angular equations on actual signs.
"""

from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

import sympy as s


def mul(x, y):
    a, b, c = x
    d, e, f = y
    return (a*d, a*e+b*d, a*f+b*e+c*d)


@lru_cache(None)
def signed_permutations(n):
    return tuple((p, (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2)))
                 for p in permutations(range(n)))


def jet(parts, letters, direction):
    # Schur polynomial via Jacobi-Trudi in Q[t]/(t^3).
    n = len(parts)
    h = [(1, 0, 0)] + [(0, 0, 0)]*(max(parts)+n)
    for x, u in zip(letters, direction):
        for j in range(1, len(h)):
            h[j] = tuple(a+b for a, b in zip(h[j], mul(h[j-1], (x, u, 0))))
    ans = (0, 0, 0)
    for perm, sign in signed_permutations(n):
        term = (sign, 0, 0)
        for i, j in enumerate(perm):
            idx = parts[i]+j-i
            if idx < 0:
                term = (0, 0, 0)
                break
            term = mul(term, h[idx])
        ans = tuple(a+b for a, b in zip(ans, term))
    return ans


def large_collision():
    for d in (4, 10, 16):
        parts = (d+3, d+2, d+1, d)
        hess = s.zeros(4)
        dim = (1, 1, 1, -1, -1)
        def value(indices):
            a, b, c = jet(parts, dim, [int(i in indices) for i in range(5)])
            assert a == b == 0
            return c
        for i in range(4):
            hess[i, i] = 2*value({i})
        for i, j in combinations(range(4), 2):
            hess[i,j] = hess[j,i] = (value({i,j}) - hess[i,i]/2 - hess[j,j]/2)
        assert hess.det() != 0
        assert jet(parts, (1, 1, 1, 1, -1), [0]*5)[0] != 0
        # A proper 2+2 cluster plus a generic outside letter is smooth.
        assert jet(parts, (1, 1, -1, -1, 3), (1,0,0,0,0))[1] != 0
    print("Opposite 3+2 Hessians, singleton and proper 2+2 tests passed.")


def schur_coefficient(parts, letters, k):
    # Branch off the last letter by horizontal strips. Integer
    # evaluations are enough for the stated interpolation bound.
    small = parts+(0,)
    total = 0
    for sub in product(*(range(small[i+1], a+1) for i, a in enumerate(parts))):
        if sum(parts)-sum(sub) == k:
            total += jet(sub, letters, [0]*len(letters))[0]
    return total


def threshold():
    parts = (8, 7, 6, 5, 4)
    for a in (2, 3):
        b = 4-a
        ratio = None
        # Individual degrees at most 8 on the character side, at most
        # 5+1+(a-1)+(b-1)=8 after clearing the Laurent determinant.
        for y in product(range(2, 11), repeat=b):
            xs = (1,)*a+(-1,)+y
            observed = schur_coefficient(parts, xs, 5)
            predicted = prod(xs)**5*prod(v*(1+v)**(a-1) for v in y)
            predicted *= prod(u+v for u, v in combinations(y, 2))
            if ratio is None:
                ratio = s.Rational(observed, predicted)
                assert ratio
            assert observed == ratio*predicted
    # Same-power terms strictly below the threshold vanish.
    for k in range(5):
        assert schur_coefficient(parts, (1,1,-1,2,3), k) == 0

    u, v = s.symbols("u v")
    R = u*v*(1+u)*(1+v)*(u+v)
    f, g = u*R.diff(u)-7, v*R.diff(v)-11
    J = s.Poly(s.cancel(s.resultant(f, g, v)/u**3), u)
    assert J.degree() == 11 and J.eval(0) and J.gcd(J.diff()).degree() == 0
    # The only common zero of the cubic leading coefficients is zero.
    assert s.Poly(f, v).LC() == u+2*u**2
    assert s.Poly(g, v).LC() == 3*u+3*u**2
    R = u*(1+u)**2
    P = s.Poly(u*R.diff(u)-7, u)
    assert P.degree() == 3 and P.gcd(P.diff()).degree() == 0
    print("Small-end threshold coefficient identities and degrees 11, 3 passed.")


def two_by_three():
    # Direct angular inverse for K_{3,2}. Pin one negative at 0 and
    # call the other z. Set w_i=z/(p_i-z) on the positive positions.
    z, a, b, c = s.symbols("z a b c")
    polys = [w*w+(2-x*z)*w-x*z for x, w in zip((2, 3, 5), (a, b, c))]
    F = a+b+c+7*z
    for w, P in zip((a, b, c), polys):
        F = s.resultant(P, F, w)
    G = s.Poly(s.cancel(F/z), z)
    assert G.eval(0) and G.degree() == 7 and G.gcd(G.diff()).degree() == 0
    small = 5*3+10*5*G.degree()
    large = 10
    correction = 30*11+40*3
    assert (small, small+correction) == (365, 815)
    assert (small-large) % 6 == (small+correction-large) % 6 == 1
    print("Direct bipartite angular inversion gives 7 solutions and full mod-six rows.")


def confluent():
    # Barycentric weights computed in integer arithmetic after clearing
    # factorial denominators. Check the full coalescence identity.
    x = s.symbols("x")
    for k in range(2, 8):
        n = 2**k+2
        m = n-1
        d = (n*n-5*n+2)//2
        for gap in (d, d+n):
            C = gap+1
            w = m*(m-1)//2 + m*gap
            assert w % n == 0 and n*C >= w and gap % 2 == 0
            J = [0]+[C+2*i for i in range(m-1)]
            B = {j: s.Rational(1, prod(j-t for t in J if t != j)) for j in J}
            assert sum(B.values()) == 0
            for i in range(m-1):
                j = C+2*i
                assert j*B[j]*(2**(m-2))*factorial(m-2) == (
                    (-1)**(m-2-i)*comb(m-2, i))
        if k == 2:
            poly = sum(x**j*c for j, c in B.items())
            assert s.gcd(s.cancel(poly/(x-1)**(m-1)),
                         s.cancel(poly/(x-1)**(m-1)).diff(x)) == 1
    print("Confluent end derivatives passed through SL130.")


if __name__ == "__main__":
    large_collision()
    threshold()
    two_by_three()
    confluent()
