"""Independent symbolic audits of F4_POLAR_REVIEW, §§16–27. Python 3 + SymPy."""
from itertools import combinations, product

from sympy import (Matrix, Poly, Rational, diff, expand, factor, hessian, symbols)
from audit_f4_polar_jets import XYZ, x, y, z, a, b, c, P3, P6, equal

def laplacian(f):
    return sum(f.diff(v, 2) for v in XYZ)


def jets():
    four = x*y*(x*x-y*y)
    for f in (four, four*z, four*(x*x+y*y-10*z*z),
              (x*x-y*y)*(x*x+y*y-6*z*z),
              x*(a*y*(y*y-x*x)+b*z*(z*z-x*x)),
              x*(a*y*(x*x-3*z*z)+b*z*(x*x-3*y*y)),
              a*x*y*(y*y-x*x)+b*(y*z*(z*z-y*y)+z*x*(x*x-z*z))):
        equal(laplacian(f), 0)
    # First-change powers: nonzero first coefficients at aligned two-base limits.
    K = symbols("K1 K2 K3")
    vand = (K[1]-K[0])*(K[2]-K[0])*(K[2]-K[1])
    row = lambda power: [k**power for k in K]
    equal(Matrix([row(0), row(1), row(3)]).det(), vand*sum(K))
    equal(Matrix([row(0), row(1), row(2)]).det(), vand)
    H = a*y*(x*x-y*y)+b*(x*x-3*y*y)
    ev = {x:0, y:-b/a}
    assert hessian(H, (x,y)).subs(ev) == Matrix.zeros(2)
    equal(diff(H,x).subs(ev), 0)
    equal(diff(H,y).subs(ev), 3*b*b/a)
    p = y*(x*x-y*y)
    q = x*y*(x+y)
    for g in (p, q):
        D = hessian(g,(x,y)).det()
        assert D.subs({x:1,y:0}) < 0
        assert hessian(D, (x,y)).det() > 0
    print("Harmonic initial forms, base shifts and transverse cubic ratios passed")


def contractions():
    D = lambda h: (hessian(h, XYZ)/2).det()
    equal(D(a*y*(y*y-x*x)+b*z*(z*z-x*x)),
          -3*a*b*(x*x*(a*z+b*y)+3*y*z*(a*y+b*z)))
    equal(D(y*(x*x-3*z*z)+z*(x*x-3*y*y)),
          -3*(y+z)*(x*x+3*y*y+3*y*z+3*z*z))
    equal(D(x*(y*y+y*z+z*z-x*x)), -3*x*(3*x*x+y*y+y*z+z*z)/4)
    equal(D(x*(x*x+3*y*z)), -27*x*(x*x-y*z)/4)
    equal(D((x+y)*(x*x+y*y-6*z*z)), -12*(x+y)*(x*x+4*x*y+y*y+6*z*z))
    t = symbols("t")
    G = (t*t-4)*z*(x*x+x*y+y*y)+3*t*x*y*(x+y)+3*t*t*z**3
    equal(D(x*y*(x+y)+t*z*(z*z-x*x-x*y-y*y)), 3*t*G/4)
    on = Poly(G.subs(x,-c*z), y,z)
    equal(on.coeff_monomial(y*y*z), t*t-4-3*t*c)
    equal(on.coeff_monomial(z**3), (t*t-4)*c*c+3*t*t)
    equal((t*t-4-3*t*c).subs(t,-c**3), (c*c-1)*(c*c+2)**2)
    # The elliptic conic determinant on the quartic wall.
    H = x*y*(x*x+y*y-10*z*z)
    equal(diff(H,x), y*(3*x*x+y*y-10*z*z))
    M = hessian(H,XYZ)
    equal(M[0,0]*M[2,2]-M[0,2]**2, -40*y*y*(3*x*x+10*z*z))
    equal(M[0,1]*M[2,2]-M[0,2]*M[1,2], -20*x*y*(3*x*x+3*y*y+10*z*z))
    print("Restricted Hessians and projective cubic/quartic tests passed")


def regular_targets():
    # All possible intersection lines are orthogonal to a second root
    # if also perpendicular to the target annihilating the radial root.
    # Work with twice the Euclidean coordinates everywhere.
    roots = {r for r in product(range(-2,3), repeat=4) if sum(i*i for i in r) in (4,8)}
    dot = lambda u,v: sum(a*b for a,b in zip(u,v))
    for e,E in (
        ((2,0,0,0), ((0,2,0,0),(0,0,2,0),(0,0,0,2))),
        ((2,2,0,0), ((1,-1,0,0),(0,0,1,1),(0,0,1,-1))),
    ):
        assert e in roots
        assert all(dot(e,w)==0 for w in E)
        for q in product((-1,0,1),repeat=3):
            if not any(q):
                continue
            t = tuple(sum(c*r[j] for c,r in zip(q,E)) for j in range(4))
            # A nonradial root in span(e,t) suffices.
            assert any(dot(r,t) and dot(e,e)*dot(t,t)*dot(r,r) ==
                       dot(r,t)**2*dot(e,e)+dot(r,e)**2*dot(t,t) for r in roots)
    print("Every signed angular axis, pair, diagonal gives an extra root")

def heights():
    weights = ((2,3,2,1),(3,6,4,2),(4,8,6,3),(2,4,3,2))
    for end in (0,3):
        for k in range(2,5):
            for active in combinations(range(4),k):
                cols = [sum(weights[i][j] for i in active) for j in active]
                bound = min(Rational(c,weights[end][j]) for j,c in zip(active,cols))
                assert bound > 1
                if end == 0 and active in ((2,3),(0,2,3),(1,2,3)):
                    assert bound > 2
                if end == 3 and active in ((0,2),(1,2),(0,1,2)):
                    assert bound > 2
                if k == 3 and end not in active:
                    assert bound >= (6 if end == 0 else 4)
                    if end == 3:
                        assert [6*weights[end][j]-c for j,c in zip(active,cols)] == [3,7,6]
                        assert [5*weights[end][j]-c for j,c in zip(active,cols)] == [1,3,3]
    A = [sum(col) for col in zip(*weights)]
    assert [v-3*w for v,w in zip(A,weights[0])] == [5,12,9,5]
    assert [v-3*w for v,w in zip(A,weights[3])] == [5,9,6,2]
    print("Active coefficients, height gaps and both possible ties passed")


def pencil():
    J = Matrix([x*(y*y-z*z), y*(z*z-x*x), z*(x*x-y*y)]).jacobian(XYZ)
    assert expand(J.det()) in (expand(3*P6), expand(-3*P6))
    p,q,t,h,k = symbols("p q t h k")
    # Check divisibility by an all-nonzero linear form.
    res = P3.subs({a:-1/p,b:-1/q,c:1,z:-p*x-q*y})
    equal(p*q*res, -x*y*(p*x*(p*p-q*q-1)+q*y*(p*p-q*q+1)))
    H1 = Matrix.diag(1,-1,0)
    H2 = Matrix([[a,b,h],[b,-a-c,k],[h,k,c]])
    det = Poly((H1+t*H2).det(), t)
    equal(det.coeff_monomial(t), -c)
    equal(det.coeff_monomial(t**2).subs(c,0), h*h-k*k)
    for sign in (-1,1):
        equal(det.coeff_monomial(t**3).subs({c:0,k:sign*h}), 2*sign*b*h*h)
    print("Cosine-center critical locus and real cubic Hessian pencil passed")


if __name__ == "__main__":
    jets()
    contractions()
    regular_targets()
    heights()
    pencil()
