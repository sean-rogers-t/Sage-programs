"""Exact controls for both residual type A pencils in E6 supports 13 and 24.

The proof note gives recurrence orders, so the 18 equalities in each
row certify the moments and the pole formula for every n >= 2.  The
calculation uses two independent character evaluations, branching and
Jacobi-Trudi.  Run with ordinary Python 3.8+.
"""

from fractions import Fraction as F
from itertools import product
from math import comb, prod


def add(*summands):
    # Multiplicity sequences are in increasing order of the singled
    # letter. Trailing zero coefficients carry no information.
    out = [0] * max(map(len, summands), default=0)
    for p in summands:
        for i, a in enumerate(p):
            out[i] += a
    while out and not out[-1]:
        out.pop()
    return out


def mul(*factors):
    out = [1]
    for p in factors:
        if isinstance(p, int):
            p = [p]
        tmp = [0] * (len(out)+len(p)-1)
        for i, a in enumerate(out):
            for j, b in enumerate(p):
                tmp[i+j] += a*b
        out = tmp
    return out


def schur(m, n, blue):
    # h_k(y,1,...,1) on GL_m.
    def h(k):
        return [comb(k-j+m-2, m-2) for j in range(k+1)]

    if m == 5:
        if not blue:
            return add(mul(h(n), h(n)), mul(-1, h(n-1), h(n+1)))
        return add(mul(h(n+1), h(n), h(1)), mul(-1, h(n+1), h(n+1)),
                   mul(-1, h(n+2), h(n-1), h(1)), mul(h(n+3), h(n-1)))
    if not blue:
        return mul(comb(n+2, 2), h(n))
    return add(mul(comb(n+3, 2), h(1), h(n)),
               mul(n*(n+2)-comb(n+3, 2), h(n+1)))


def dim(lam):
    return prod(1+F(x-y, j-i) for i, x in enumerate(lam)
                for j, y in enumerate(lam) if i < j)


def branching(lam):
    # GL_m -> GL_1 x GL_(m-1) by interlacing.
    out = [0]*(sum(lam)+1)
    for mu in product(*(range(b, a+1) for a, b in zip(lam, lam[1:]))):
        out[sum(lam)-sum(mu)] += dim(mu)
    assert sum(out) == dim(lam)
    return add(out)


def branch_sum(m, n, blue):
    if m == 5:
        return branching([n+blue, n, int(blue), 0, 0])
    if not blue:
        return mul(int(dim([n, 0, 0])), branching([n, 0, 0]))
    p, q = [n+1, 0, 0], [n, 1, 0]
    return add(mul(int(dim(p)), branching(q)), mul(int(dim(q)), branching(p)))


def data(m, n, blue):
    if m == 5 and not blue:
        r = F(2*n+5, 7)
        c = F(3*(n+2)*(n+3)**2*(n+5), 625)
        f = 25*n*n+15*n-16
        g = 4*(5*n+4)
    if m == 5 and blue:
        r = F(6*(n+1)*(n+6), 7*(3*n+13))
        c = F(n+2, 625)
        f = 200*n**5+3020*n**4+15567*n**3+32020*n**2+21433*n-240
        g = 4*(15*n**4+177*n**3+725*n**2+1023*n+60)
    if m == 3 and not blue:
        r = F(2*n+3, 5)
        c = F((n+1)**2*(n+2)*(n+3), 9)
        f = 3*n-2
        g = 2
    if m == 3 and blue:
        r = F((n+4)*(4*n+1), 5*(2*n+5))
        c = F((n+1)*(n+2), 18)
        f = 15*n**3+98*n**2+133*n-30
        g = 2*(2*n**2+10*n+15)
    return r, c, f, g


def moment(m, d, p, k, y=1):
    return sum(a*(m*j-d)**k*y**j for j, a in enumerate(p))


def check(m, blue):
    a = 2 if m == 5 else 1
    y = F(-a, m-a)
    base = schur(m, 1, False)
    assert moment(m, a, base, 3) == moment(m, a, base, 2) > 0
    assert moment(m, a, base, 2, y) == 0
    for n in range(2, 20):
        d = a*(n+blue)
        p = schur(m, n, blue)
        assert branch_sum(m, n, blue) == p
        r, c, f, g = data(m, n, blue)
        assert moment(m, d, p, 3) == r*moment(m, d, p, 2)
        assert moment(m, d, p, 2, y) == c*(f+y**n*g)
        assert r > 1 and c > 0 and f > g > 0
    print("m =", m, "blue" if blue else "red", "18 exact values at", y)


if __name__ == "__main__":
    for m, blue in product([3, 5], [False, True]):
        check(m, blue)
