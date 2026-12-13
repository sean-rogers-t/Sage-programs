"""Exact tests for F4_FREQUENCY_AUDIT.  No bound is used in its proof."""

from itertools import combinations
from math import gcd
import sympy as s


def euclidean_gcd_checks():
    z = s.Symbol("z")
    polys = {}
    for a, b in combinations(range(1, 32), 2):
        # Derive directly by eliminating the common slope from two
        # exponential sine rows, independently of the proof formula.
        first = a*(z**a+1)*(z**b-1)
        second = b*(z**b+1)*(z**a-1)
        F = s.Poly(second-first, z, domain=s.ZZ)
        assert F == s.Poly((b-a)*(z**(a+b)-1)-(a+b)*(z**b-z**a), z, domain=s.ZZ)
        assert F.diff((z, 3)).eval(1) == a*b*(b*b-a*a)
        if a % 2 and b % 2:
            assert -F.diff().eval(-1) == 2*(b*b-a*a)
        polys[a, b] = F.primitive()[1]
    trials = 0
    for a, b, c in combinations(range(1, 32), 3):
        g = gcd(gcd(a, b), c)
        both = all((k//g) % 2 for k in (a, b, c))
        want = s.Poly((z**g-1)**3*(z**g+1 if both else 1), z, domain=s.ZZ)
        for left, right in combinations(((a, b), (a, c), (b, c)), 2):
            assert polys[left].gcd(polys[right]) == want
            trials += 1
    print("Integer polynomial gcd tests for all three shared indices:", trials)


def differential_and_norm():
    x = s.Symbol("x", positive=True)
    # Test the concavity argument with t=x^2 and scale one.
    d = s.diff(x*s.coth(x), x)/(2*x)
    second = s.diff(d, x)/(2*x)
    numerator = 2*x**2*s.cosh(x)-x*s.sinh(x)-s.cosh(x)*s.sinh(x)**2
    assert s.simplify((4*x**3*s.sinh(x)**3*second-numerator).rewrite(s.exp)) == 0
    j = s.Symbol("j")
    P = 2*(2*j)*(2*j-1)-2*j
    assert s.expand((9*P - P.subs(j, j+1) + 2).subs(j, j+3)).as_poly(j).all_coeffs()[-1] > 0
    assert all(c > 0 for c in s.Poly((9*P - P.subs(j, j+1) + 2).subs(j, j+3),j).all_coeffs())
    for i in range(4):
        v = 4*P.subs(j, i)-(9**i-1)
        assert v == 0 if i < 3 else v < 0
    m, l, U, V = s.symbols("m l U V")
    C, D = (m+l)*U + m-l, (m-l)*U + m+l
    assert s.expand(V*D-C-m*(U+1)*(V-1)+l*(V+1)*(U-1)) == 0
    print("Concavity numerator, coefficient induction and two-power norm identity verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    differential_and_norm()
    euclidean_gcd_checks()
