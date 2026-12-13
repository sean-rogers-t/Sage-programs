"""Exact numerical ingredients in the effective simple-vertex theorem."""
from math import factorial, gcd, lcm
import sympy as s
from check_simple_vertex_basis import orbit_test
from check_wall_geometry import diagram


def small():
    x, z = s.symbols('x z')
    for n, answer in [(3, (z-4)**2), (5, (z-7)**2*(z*z-11*z+34)**2)]:
        W = sum((i-j)**2*x**(i+j-1) for i in range(n) for j in range(i))
        S = sum(x**i for i in range(n))
        r = s.resultant(W, S*S-n*z*S+n*n, x)
        assert s.Poly(r,z).monic() == s.Poly(answer,z,domain=s.QQ)
    c = s.sqrt(5)/2
    assert s.chebyshevt(7,c)>7*c
    # u >= log golden ratio > 1/3 (also follows from cosh(1/3)
    # <= 1/(1-1/18) < c). Hence u*tanh(nu) >= tanh(u)/3 > 1/7.
    assert s.sqrt(5)/15>1/s.Integer(7)
    for h in [5,6]:
        u = s.cos(2*s.pi/h)
        assert 2*u/(1+u)*s.Rational(13,2)>2


def bounds(r):
    C = diagram("E"+str(r))
    A = s.Matrix(C).inv()
    hmin = {6:s.Rational(88,3),7:s.Rational(115,2),8:s.Integer(142)}[r]
    start = s.Integer(60) if r==6 else hmin
    T = start*(1-1/hmin)
    # Raise to a common denominator to avoid floating-point comparisons.
    assert (3*factorial(r)*(54*start/(13*r))**r/7)**T.q < 2**((T-5)*T.q)
    assert (1-1/hmin)/2 > r/start  # log(2)>1/2
    heights, ratios = [], []
    tested = 0
    all_labels = set(range(r))
    for mask in range(1,2**r):
        I = [i for i in range(r) if mask >> i & 1]
        if not orbit_test(C, all_labels-set(I)):
            continue
        h = [sum(A[i,j] for i in I) for j in I]
        heights.append(sum(h))
        ratios.extend(sum(A[:,j])/hj for j,hj in zip(I,h))
        if r != 6:
            continue

        def visit(labels,rem):
            i = len(labels)
            if i == len(I):
                yield labels
                return
            for a in range(1,int(rem/h[i])+1):
                yield from visit(labels+[a],rem-a*h[i])

        for d in visit([],60):
            w = A[:,I]*s.Matrix(d)
            H = sum(w[i] for i in I)
            assert H<=60
            q = lcm(*[int(y.q) for y in w])
            g = gcd(*[int(q*y) for y in w])
            f = 1+int(q==1 and w[0]==w[5] and w[2]==w[4])
            T = f*(q*H-g)
            assert q*factorial(r)*(2*sum(w)/r)**r < 7*2**(T-5)
            tested += 1
    assert min(heights)==hmin
    assert max(ratios)<=s.Rational(27,13)
    assert len(heights)=={6:12,7:17,8:22}[r]
    print(r, len(heights), min(heights), max(ratios), tested)


if __name__ == "__main__":
    small()
    for r in [6,7,8]:
        bounds(r)

