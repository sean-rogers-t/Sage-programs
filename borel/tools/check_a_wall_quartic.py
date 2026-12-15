"""Independent rectangular check via the dual Jacobi-Trudi formula.

No floating-point samples. Start with six ordinary letters and the
staircase (3,2,1). At three +1 and three -1 the alternant has shifted
powers 0,1,2,4,6,8. Compute the entire quartic and differentiate it
before identifying the two centered planes.
"""
from itertools import combinations
import sympy as sp


def main():
    z, x1, x2, y1, y2, b1, b2, c, s = sp.symbols("z x1 x2 y1 y2 b1 b2 c s")
    x, y = (x1, x2, -x1-x2), (y1, y2, -y1-y2)
    u = sum(a*a for a in x)
    w = sum(a*a for a in y)
    tr = sum(a**3 for a in x) - sum(a**3 for a in y)
    F = z**4-z*z*(u+w)/4-z*tr/6+(u-w)**2/24

    # Encode e_j as series by subsets of moving letters. The inner
    # coefficient is the elementary symmetric function of the unused
    # base signs. Linear paths suffice since orders 0 through 3 vanish.
    inc = tuple(a+z for a in x) + y
    sign = (1, 1, 1, -1, -1, -1)
    e = {}
    for j in range(-1, 6):
        for k in range(5):
            total = 0
            if j >= k:
                for J in combinations(range(6), k):
                    other = [i for i in range(6) if i not in J]
                    coeff = sum(sp.prod(sign[i] for i in H)
                                for H in combinations(other, j-k))
                    total += coeff*sp.prod(sign[i]*inc[i] for i in J)
            e[j, k] = sp.expand(total)

    # det [[e3,e4,e5],[e1,e2,e3],[0,1,e1]]
    for d in range(5):
        poly = sp.expand(sum(e[3, i]*e[2, j]*e[1, d-i-j]
                             - e[4, i]*e[1, j]*e[1, d-i-j]
                             for i in range(d+1) for j in range(d-i+1))
                         + sum(e[5, i]*e[1, d-i]-e[3, i]*e[3, d-i]
                               for i in range(d+1)))
        if d < 4:
            assert poly == 0
    lead = poly.coeff(z, 4)
    assert lead and sp.expand(poly-lead*F) == 0

    # The z^2 coefficient works for any centered y independent of z,
    # so an isometry B of the centered plane need not be parametrized.
    norm = b1*b1+b2*b2+(b1+b2)**2
    for var, coord in zip((x1, x2), x):
        grad = sp.diff(poly, var)/lead
        moved = grad.subs({y1: c+z*b1, y2: s+z*b2})
        check = sp.expand(moved).coeff(z, 2)+(sp.Rational(1, 2)+norm/6)*(coord-x[2])
        assert sp.expand(check) == 0
    print("s321 on six letters, full quartic scale", lead,
          "and both z^2 coefficients verified")


if __name__ == "__main__":
    main()
