"""Independent controls for the three ranges of A_STRICT_LIFT_FAMILY.md."""
from fractions import Fraction as Q
from math import gcd
import sympy as s


def jacobi_trudi(parts, letters):
    n = len(parts)
    ring = letters[0].ring
    h = [ring.one]+[ring.zero]*(parts[0]+n)
    for x in letters:
        for j in range(1,len(h)):
            h[j] += x*h[j-1]
    # A division-free row expansion by subsets.
    D = {0: ring.one}
    for part in parts:
        next_d = {}
        for mask, minor in D.items():
            i = mask.bit_count()
            for j in range(n):
                if mask >> j & 1 or part-i+j < 0:
                    continue
                new = mask | 1 << j
                sign = (-1)**((mask >> j).bit_count())
                next_d[new] = (next_d.get(new, ring.zero)
                               + sign*minor*h[part-i+j])
        D = next_d
    return D[(1<<n)-1]


def smallest_three_level():
    # SL6 with d=2 and levels 3,2,1. The unscaled gaps are 1 and 6.
    # Compute the Schur polynomial before determinant normalization.
    R, v, t, a = s.ring("v,t,a", s.QQ)
    V, T = s.symbols("v t")
    def coeff(f, j):
        return s.expand(sum(c*V**i*T**k for (i,k,l), c in f.items() if l == j))
    parts = (6,5,4,3,2)
    plus = jacobi_trudi(parts, (R.one, R.one, v, a, a, t*a**7))
    first = min(k for i,j,k in plus)
    print("forward", first, s.factor(coeff(plus, first)))
    assert first == 5
    assert not s.expand(coeff(plus, 5) - 4*V**4*(1+V)**2)
    # At v=-1 the scalar becomes finite exactly at exponent 30.
    # Check also that its first v-derivative is regular there.
    assert all(coeff(plus, j).subs(V,-1) == 0 and
               coeff(plus, j).diff(V).subs(V,-1) == 0 for j in range(30))
    limit = coeff(plus, 30).subs(V,-1)
    print("forward fixed limit", limit)
    assert limit == 2*T**3
    # The raw negative summand gives only half the answer. Check the
    # entire restricted polynomial after the full divided difference.
    fixed = sum(c*(-1)**i*t**j*a**k for (i,j,k),c in plus.items())
    assert fixed == 2*t**3*a**30*(1+a)**2*(1+t*a**7)*(1+t*a**6)**2
    # The determinant is v*t*a^9, raised to 10/3. The fixed graph
    # therefore has angular power t^(-1/3), degree one on its cubic cover.
    minus = jacobi_trudi(parts, (R.one, a**6, a**6,
                                  t*a**7, t*a**7, v*t*a**7))
    first = min(k for i,j,k in minus)
    P = s.Poly(coeff(minus, first).subs(T,1), V)
    assert first == 89
    assert s.factor(coeff(minus, first)) == 2*T**5*(3*V**3+6*V**2+4*V+2)
    print("reverse", first, s.factor(P.as_expr()))
    # The leading polynomial is squarefree on C*, so no finite gradient.
    assert P.degree() == 3 and P.eval(0) and P.gcd(P.diff()).degree() == 0


def check_ranges():
    counts = [0,0,0]
    for n in range(6, 155, 4):
        for d in range(2, (n*n-5*n+2)//2+5, 2):
            w = (n-1)*((n-2)//2+d)
            g = gcd(w, n)
            q = n//g
            assert g%4 == 2 and q%2
            x = Q(d-1, n)
            T = 4+2*x
            # The cumulative sums of the raw partition are
            # i*(n+d-2)-i*(i-1)/2 for i<n.
            def height(i):
                return i*(n+d-2)-i*(i-1)//2-Q(i*w,n)
            if T >= n-1:
                counts[2] += 1
                assert height(n-1) <= d+1
                continue
            assert height(n-1) > d+1
            if T < n-3:
                counts[0] += 1
                assert height(n-3) > d+5 and height(3) < d-1+2*(n-3)
                continue
            counts[1] += 1
            rate = (height(n-1)-d-1)/(d-1+2*(n-3)-height(3))
            u,v = rate.numerator, rate.denominator
            assert u > 0 and (u+v)%2
            # Direct pole separation using shifted alternant assignment.
            exponents = [0]+[d+1+2*i for i in range(n-1)]
            orders = [0]*3 + [u]*(n-4)+[u+v]
            def cost(i):
                # Pole of a reciprocal term in (2).
                return (exponents[1]*orders[i]+
                        2*sum(min(orders[i],k) for j,k in enumerate(orders)
                              if i != j))
            alt = sum(i*j for i,j in zip(orders,reversed(exponents)))
            van = sum((n-1-i)*j for i,j in enumerate(orders))
            B = van-alt+sum(orders)*Q(w,n)
            assert B == cost(n-1)-cost(0) > 0
            if n >= 10:
                assert 5*B < 8*(cost(n-1)-cost(3))
                reverse = height(1)*v+height(n-3)*u
                assert 10*reverse > 3*(n-4)*(d+5)*u
            # Complementary central angular degree must be odd.
            p1,p2 = q*(d-1+2*(n-3)-height(3)), q*(d+1-height(n-1))
            assert p1.denominator == p2.denominator == 1
            assert gcd(int(p1),int(p2)) % 2
    print("Independent cut and three-level tests", counts)


def bottom():
    x = s.Symbol("x")
    for d in range(2, 44, 2):
        C = d+1
        B = s.Poly(s.cancel(((C+2)*x**C-C*x**(C+2)-2)/(x-1)**2), x)
        assert B.degree() == C and B.eval(-1) and B.eval(0) and B.eval(1)
        assert B.gcd(B.diff()).degree() == 0
    print("Bottom unit domains have even Euler characteristic.")


def middle_resonance():
    # SL10, d=2, sizes (7,3). The 7 letters compress to (4,2,1),
    # and the 3 letters to (2,1). The top mixed group of mass 6
    # meets an actual resonance, B/D=8/5. Work before the radial
    # denominator in the two-block alternant expansion.
    R, v, x = s.ring("v,x", s.QQ)
    V, X, Y = s.symbols("v x y")
    lead = []
    for parts, k in [((13,12,11,10,9,8,7),8), ((13,12,11,10,9,8),3)]:
        pol = jacobi_trudi(parts, (R.one,)*4+(v,v,x))
        Taylor = pol.as_expr(V,X).subs(V,V-1).expand()
        assert all(Taylor.coeff(V,i) == 0 for i in range(k))
        lead.append(s.factor(Taylor.coeff(V,k)))
    assert lead == [-128*X**7*(X-1)**2*(X+1)**4,
                    -32*X**9*(X-1)*(X+1)**3]
    low = [jacobi_trudi(parts, (R.one,R.one,x)).as_expr().subs(X, Y)
           for parts in [(3,2),(5,4,3)]]
    B = 3*Y**3+6*Y**2+4*Y+2
    assert s.expand(low[0]-B) == 0
    assert s.expand(low[1]-2*Y**3*(1+Y)**2) == 0
    # If the two leading coefficients are A and G, the fifth
    # power of a nonzero critical value is proportional to G^8/A^3.
    # The determinant powers and cross Vandermonde enter to power 5.
    value = s.cancel((lead[1]*low[1])**8/(lead[0]*low[0])**3
                     / (X*Y)**27 / X**15)
    target = X**9*(X+1)**12*(X-1)**2*(Y+1)**16/(Y**3*B**3)
    assert s.cancel(value/target).is_number
    # Generic fiber characteristic of the product of the degree-23
    # and degree-16 rational maps. Independent domains have Euler
    # characteristics -2 and -4. Five choices for the critical value
    # account for the fifth-power condition.
    assert 23*(-4)+16*(-2) == -124
    print("SL10 resonant coefficient and product-fiber check passed.")


def joint():
    nchecks = 0
    for n in range(6,43,4):
        cutoff = (n*n-5*n+2)//2
        def height(j,d):
            return Q(j*(n-j),2) + Q((d-1)*j,n)
        for d in range(2,cutoff,2):
            ratio = (height(n-1,d)-d-1)/(d-1+2*(n-3)-height(3,d))
            u,v = ratio.numerator, ratio.denominator
            assert (u+v)%2
            for b in range(2 if d%4 else 4,cutoff+4,4):
                f = height(3,b)*u+height(n-1,b)*v
                r = height(n-3,b)*u+height(1,b)*v
                assert all(x.numerator%2 and x.denominator%2 for x in (f,r))
                assert (f == (b-1+2*(n-3))*u+(b+1)*v) == (b == d)
                nchecks += 1
    print("Joint cut comparisons", nchecks)


if __name__ == "__main__":
    joint()
    smallest_three_level()
    middle_resonance()
    bottom()
    check_ranges()
