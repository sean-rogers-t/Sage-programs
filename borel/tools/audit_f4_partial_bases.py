"""Exact identities and independent polynomial tests for F4_PARTIAL_BASES.md.

Python 3 and SymPy suffice.  The local model tests are independent finite-field
length checks.  The deformation proof in the note is in characteristic zero.
"""
from itertools import product, combinations
import sympy as s


def sign_data():
    # Enumerate F4 on the Euclidean frame without any project code.
    roots = s.Matrix([(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1),
                      (1, -1, -1, -1)]).T
    roots[:, 3] /= 2
    coroots = s.Matrix.hstack(*(2*a/a.dot(a) for a in roots.columnspace()))
    weights = coroots.T.inv()
    gens = [s.ImmutableMatrix(s.eye(4)-a*b.T) for a, b in
            zip(roots.columnspace(), coroots.columnspace())]
    queue = [s.ImmutableMatrix(s.eye(4))]
    seen = set(queue)
    for w in queue:
        for g in gens:
            v = g*w
            if v not in seen:
                seen.add(v)
                queue.append(v)
    assert len(queue) == 1152
    # Reduced conditions in the note are row-lattice membership.
    B = s.Matrix([[0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]])
    C = s.Matrix([[1, -1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1]])
    for name, proj, omitted, pair, axis in (
        ("B3", B, 3, (2, 2, 2, 2), (2, 2, 1, 1)),
        ("C3", C, 0, (2, 2, 1, 1), (1, 1, 1, 1)),
    ):
        K = proj*weights
        assert K == (s.Matrix([[2,2,1,0],[0,2,1,0],[0,0,1,0]]) if name=="B3"
                     else s.Matrix([[0,1,1,1],[0,1,1,0],[0,1,0,0]]))
        assert proj*(gens[omitted]-s.eye(4))*weights == (
            s.ones(3, 1)*s.eye(4)[omitted, :])
        blocks = {s.ImmutableMatrix(proj*w*weights) for w in queue}
        singles, doubles = set(), set()
        for A in blocks:
            rows = A.tolist()
            singles.update(map(tuple, rows))
            for a, b in combinations(rows, 2):
                for delta in (1, -1):
                    doubles.add(tuple(x+delta*y for x, y in zip(a, b)))
        assert all(not n % q for row in singles for n, q in zip(row, axis))
        assert all(not n % q for row in doubles for n, q in zip(row, pair))
        print(f"{name} | {len(singles)} single, {len(doubles)} paired rows"
              " | all parity tests passed")
    M = roots.inv()*weights
    b = {"12":4, "13":2, "14":10, "23":1, "24":5, "34":1,
         "123":1, "124":3, "134":2, "234":1, "1234":1}
    for key, gauss in b.items():
        I = [int(i)-1 for i in key]
        h = [gauss*sum(M[i,j] for i in I) for j in I]
        assert sum(h) >= 14
        if key in ("123", "234"):
            assert h == ([9,17,12] if key=="123" else [18,13,7])
            assert min(h)*3+sum(h) > 56
        if key=="1234":
            assert h==[11,21,15,8] and sum(h)==55
            assert sum(h)+min(h)>56
    print("degree comparisons | all 11 supports")


def model_length(F):
    """Length at all affine stationary points of a polynomial model."""
    x, y, z = s.symbols("x y z")
    G = s.groebner([F.diff(t) for t in (x, y, z)], x, y, z,
                   modulus=1009, order="grevlex")
    E = [f.LM(order=G.order).exponents for f in G.polys]
    if (0, 0, 0) in E:
        return 0
    assert G.is_zero_dimensional
    m = [min(e[i] for e in E if sum(e)==e[i]) for i in range(3)]
    return sum(not any(all(a>=b for a,b in zip(u,e)) for e in E)
               for u in product(*(range(j) for j in m)))


def jets():
    x, y, z, a, b, c, d = s.symbols("x y z a b c d")
    lap = lambda F: s.expand(sum(F.diff(t, 2) for t in (x, y, z)))
    D = lambda F: F.diff(x)+2*F.diff(y)+3*F.diff(z)
    P = x*y*(x**2-y**2)
    P3 = a*P.diff(x)+b*P.diff(y)
    assert s.expand(P3.subs({x:a, y:-b})+2*a*b*(a*a+b*b)) == 0
    assert model_length(D(P)+(y+2*x)*z**3)==14
    C = x*(a*x*x+b*y*y+c*z*z)
    assert s.expand(s.hessian(C,(x,y,z)).det()-
                    8*b*c*x*(3*a*x*x-b*y*y-c*z*z))==0
    # Use basis A, B', DA for the double projected base.
    R1 = (x, 0, -x**3/6)
    R2 = (a, y, -a*y*y/2)
    R3 = (a, z, -a*z*z/2)
    assert s.expand(s.Matrix([R1,R2,R3]).det()+a*x*(z-y)*(x*x+3*y*z)/6)==0
    quartics = [x*(a*y*(y*y-x*x)+b*z*(z*z-x*x)), x*(z-y)*(x*x+3*z*y)]
    assert all(lap(q)==0 for q in quartics)
    for q in quartics:
        # A generic direction taken independently for these two models.
        Q = q.subs({a:1,b:2})
        assert model_length(Q.diff(x)+4*Q.diff(y)+7*Q.diff(z))==8
    print("one and two zero jets | determinant, quartics, weighted length 14")
    # Compute lengths of the explicitly perturbed polar models. Use
    # a generic direction, no local winding calculation, and a finite
    # field unrelated to the coefficient comparisons in the proof.
    for i, H in enumerate((P, P*z, P*(x*x+y*y-10*z*z))):
        assert lap(H)==0
        Q = D(H)
        for linear in (True, False):
            tests = (1,2,3) if linear else ((1,) if i==0 else (0,1,2))
            lengths = []
            for t in tests:
                expected = ((i+2)**2-4)*(i+2)+(4*(t-1) if linear
                                           else 6*t-2*i-4)
                val = model_length(Q+(z**t if linear else z**t*(x-2*y)))
                assert val==expected, (i,linear,t,val,expected)
                lengths.append(val)
            print("transverse model s=%d | %s orders %s | lengths %s" %
                  (i, "linear" if linear else "cosine", tests, lengths))


def orders():
    x,y,t,h = s.symbols("x y t h")
    # Independent determinant of the four moment conditions.
    K = s.Matrix(s.symbols("k1:4"))
    D = s.diag(*K)
    one = s.ones(3, 1)
    bracket = lambda A,B,C: s.Matrix.hstack(A,B,C).det()
    assert s.expand(bracket(one,K,D**2*(x*one+y*K))
                    -(x+y*sum(K))*bracket(one,K,D**2*one))==0
    f = (h-t**(-s.Rational(1,2)))**(-2)
    assert s.simplify(f.diff(t,2)-3*h/(2*s.sqrt(t)*(h*s.sqrt(t)-1)**4))==0
    # The equal-label test R0(0).
    for ks in ((5,3,1), (3,2,1)):
        v = s.Matrix(ks)
        R = bracket(v,v.applyfunc(lambda a:a**3),
                    s.Matrix([s.sin(a*x) for a in ks]))
        goal = s.sin(x)**5 if ks[0]==5 else s.sin(x)*(1-s.cos(x))**2
        r0 = R.subs(x,s.pi/2)
        assert r0 and s.trigsimp(s.expand_trig(R-r0*goal))==0
    # Polar split into two independent single-letter cubics.
    a,b,r,c = s.symbols("a b r c")
    p = x*y*(x*x-y*y)
    plus,minus=x+s.I*y,x-s.I*y
    assert s.expand((plus**4-minus**4)/(8*s.I)-p)==0
    assert s.expand((plus**2+minus**2)/2-x*x+y*y)==0
    cubic = r*(a*p.diff(x)+b*p.diff(y))+c*(a*x-b*y)
    split = ((a+s.I*b)*(r*plus**3/(2*s.I)+c*plus/2)
             +(a-s.I*b)*(-r*minus**3/(2*s.I)+c*minus/2))
    assert s.expand(cubic-split)==0
    # The radial second derivative used in the persistence case.
    assert (t**4*(3-2*t*t)).diff(t,2).subs(t,1)==-24
    for i,expected in enumerate(((8,26), (23,21), (56,52))):
        old = ((i+2)**2-4)*(i+2)
        m = max(4*(t-1) for t in range(1,4))
        n = max(6*t-2*i-4 for t in (range(1,6) if not i else range(3)))
        assert (old+m,old+n)==expected
    print("sine orders | moment, curvature, equal-label and degree bounds")


if __name__=="__main__":
    sign_data()
    jets()
    orders()
