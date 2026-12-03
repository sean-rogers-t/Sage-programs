"""Exact meridian and Riemann--Hurwitz certificates for SL3 and SL4.
Run with Sage's Python. Neither computation identifies arithmetic Frobenius
groups; all the permutation statements below concern geometric monodromy.
"""

from math import comb
from sage.all import QQ, PolynomialRing


def check(direction):
    n = len(direction)
    assert sum(direction) == 0 and len({a*a for a in direction}) == n
    # u is the coordinate on the rational base of the multiquadratic curve.
    U = PolynomialRing(QQ, "u")
    u = U.gen()
    X = PolynomialRing(U, "x")
    x = X.gen()
    M = x
    for a in direction:
        # Write M(x+z)=E(x,z²)+z O(x,z²) and take its norm for z²=a²+4u.
        E = X.zero()
        O = X.zero()
        h = a*a + 4*u
        for j, coeff in enumerate(M.list()):
            for k in range(j+1):
                term = coeff*comb(j,k)*x**(j-k)*h**(k//2)
                if k%2:
                    O += term
                else:
                    E += term
        M=E*E-h*O*O
    A = PolynomialRing(QQ, "t")
    t = A.gen()
    B = PolynomialRing(A,"v")
    v = B.gen()
    norm=B.zero()
    for j, coeff in enumerate(M.list()):
        for i, value in enumerate(coeff.list()):
            if value:
                norm+=value*(2*t)**j*v**(i+j)
    assert norm.valuation()==2
    eq=norm//(v**2)
    d = 2**n-2
    assert eq.degree()==d
    disc=eq.discriminant()
    assert disc
    simple=[(p,e) for p,e in disc.factor() if e==1 and p!=t]
    simple_count=sum(p.degree() for p,e in simple)
    zero_contribution=0
    if n%2==0:
        from itertools import combinations
        for I in combinations(range(n),n//2):
            assert 2*sum(direction[i]**2 for i in I)!=sum(a*a for a in direction)
        zero_contribution=comb(n,n//2)
    total=(n+1)*2**(n-1)-4
    assert simple_count+zero_contribution==total
    print(f"SL_{n}: degree {d}, {simple_count} simple nonzero geometric branch values, "
          f"{zero_contribution} ramification at t=0; total {total}.")


if __name__ == "__main__":
    check((1,2,-3))
    check((1,3,7,-11))

