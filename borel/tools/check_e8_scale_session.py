"""Companion checks for E8_SCALE_SESSION.md and E8_D7_EDGE_SESSION.md.

Python and SymPy. No Sage or cached root tables needed. The analytic
arguments about specialization, growth and signs remain separate proofs.
"""
from collections import Counter
from itertools import combinations, product
from math import factorial, prod
import sympy as s


def roots():
    # Reconstruct E8 in orthonormal vector coordinates, not by root
    # recursion in the Cartan matrix. Bourbaki ordered simple columns.
    I = s.eye(8)
    basis = [I[:,j] for j in range(8)]
    R = [a*basis[i]+b*basis[j] for i,j in combinations(range(8),2)
         for a,b in product((-1,1),repeat=2)]
    half = [s.Matrix(v)/2 for v in product((-1,1), repeat=8) if prod(v)==1]
    R += half
    M = s.Matrix.hstack(s.Matrix([1,-1,-1,-1,-1,-1,-1,1])/2,
                        basis[0]+basis[1],
                        *[basis[i+1]-basis[i] for i in range(6)])
    assert abs(M.det()) == 1
    coeff = [M.inv()*v for v in R]
    assert all(all(i.is_integer for i in c) and min(c)*max(c)>=0 for c in coeff)
    pos = [(r,c) for r,c in zip(R,coeff) if min(c)>=0]
    assert len(pos)==120
    proj = Counter((c[0],c[-1]) for _,c in pos)
    assert proj[(0,0)]==30
    # All triality differences needed to force connected fixed plane.
    changes = {tuple(2*u[k] if k in (i,j) else 0 for k in range(8))
               for u in half for i,j in combinations(range(6),2)}
    assert changes == {tuple(r) for r,c in zip(R,coeff) if c[0]==c[-1]==0}
    # Orthogonal plane projection coefficients computed both ways.
    for v,c in zip(R,coeff):
        assert c[0]==2*v[7] and c[-1]==v[6]+v[7]
    for key,count in [((1,0),32), ((0,1),12)]:
        vectors = s.Matrix([list(r[:6]) for r,c in pos if (c[0],c[-1])==key])
        assert vectors.rows==count
        assert s.ones(1,count)*vectors == s.zeros(1,6)
        gram = vectors.T*vectors
        assert gram == gram[0,0]*s.eye(6) and gram[0,0]>0
    assert {a:n for (a,b),n in proj.items() if b==0} == {0:30,1:32,2:1}
    assert {b:n for (a,b),n in proj.items() if a==0} == {0:30,1:12}
    # Independent first Taylor coefficient via the factored Weyl
    # denominator at rho. The odd root power sum counts opposite
    # terms once, canceled by the one root of exponent two.
    denom = prod(sum(c) for _,c in pos if c[-1]==0 and c[0]>0)
    assert factorial(33)/denom == 70715340
    assert 70715340 % 11
    y = s.Symbol("y")
    for radial in (0,1):
        exponents = [c[1-radial] for c,n in proj.items() if c[radial]==0
                     for _ in range(n) if c[1-radial]>0]
        drift = sum(a*(y**a+1)/(y**a-1) for a in exponents)
        second = s.factor(y*drift.diff(y))
        if radial==1:
            assert s.simplify(second + 8*y*(8*y**2+17*y+8)/(y**2-1)**2)==0
        else:
            assert s.simplify(second+24*y/(y-1)**2)==0
    print("240 E8 vectors, D6 plane, drift, Weyl denominator coefficient verified")


def vector_edge():
    v = [tuple(2*t for t in a) for a in combinations(range(10),7)]
    v += [tuple(2*t+1 for t in a) for a in combinations(range(10),7)]
    v += [tuple(4*t for t in range(7)),tuple(4*t+2 for t in range(7))]
    y = s.Symbol("y")
    for q in v:
        # y is a positive real parameter for the absolute angular
        # square root. Laurent coefficients encode the negative sign.
        c = [(-1)**(t//2)/s.Integer(prod(t*t-u*u for u in q if u!=t)) for t in q]
        N = s.Poly.from_dict(
            {(k,):sum(a for a,t in zip(c,q) if t+q[-1]==k) +
                   (-1)**q[0]*sum(a for a,t in zip(c,q) if q[-1]-t==k)
             for k in range(2*q[-1]+1)},y,domain=s.QQ)
        h = N
        d = N
        m = 0
        for j in range(13):
            if d.eval(1)==0 and j==m:
                m+=1
            d = d.diff()
            if j<4:
                h = h.gcd(d)
        if q[0]%2:
            assert m==1
        elif len({a%4 for a in q})==1:
            assert m==12
        else:
            assert m<=4
        assert h.count_roots(0,s.oo)==int(m>=5)
    # Fifth derivative comparison by explicit differentiation.
    t,z = s.symbols("t z", positive=True)
    f = (s.exp(z)-s.exp(-z))/2
    for _ in range(5):
        f=f.diff(z)/(2*z)
    P = sum(s.binomial(4,j)*(2*z)**j*factorial(8-j) for j in range(5))/(16*24)
    assert s.simplify(64*z**9*f-(s.exp(z)*P.subs(z,-z)+s.exp(-z)*P))==0
    print(len(v),"signed D7 vector-axis gcd checks and fifth derivative verified")


def moving_frame():
    # Spatial character derivative for a generic exponential monomial.
    # Freeze scales and normal for spatial derivatives, move them only
    # in the Euler derivatives. Arbitrary functions keep this symbolic.
    t,U,Z,d,b,h,j,k = s.symbols("t U Z d b h j k", positive=True)
    a = s.Function("a")(t)
    c = s.Function("c")(t)
    delta=t**b
    G=t**(d+h)*s.exp(j*(a+delta*U)+k*delta*Z)
    def dot(f):
        return t*f.diff(t)
    def M(f):
        return dot(f)-d*f-b*(U*f.diff(U)+Z*f.diff(Z))-dot(a)*f.diff(U)/delta
    S=h*G
    K=(j-c*h)*G
    assert s.simplify(M(G)-S)==0
    assert s.simplify(M(K)+dot(c)*S-h*K)==0
    assert s.simplify(M(M(K))+dot(dot(c))*S+2*dot(c)*h*S-h**2*K)==0
    # At the pin angular differentiation of a radial eigenfunction,
    # divided by its radius, raises the radial dimension by two.
    f=s.Function("f")(U)
    g=f.diff(U)/U
    assert s.simplify(g.diff(U,2)+4*g.diff(U)/U-
                      (f.diff(U,2)+2*g).diff(U)/U)==0
    print("moving radial derivatives and angular wall identity verified")


def harmonic():
    # Test a genuine nonlinear intermediate reduction using the radial
    # D6 quartic harmonic and harmonic extension of its gradient norm.
    z=s.symbols("z1:7")
    U=s.Symbol("U")
    def lap(f):
        a=[f.diff(x) for x in z]
        total=sum(y.diff(x) for x,y in zip(z,a))
        for i,j in combinations(range(6),2):
            # Sum/difference reflection terms. Exact polynomial division.
            total+=4*s.div(z[i]*a[i]-z[j]*a[j],z[i]**2-z[j]**2,*z)[0]
            assert s.rem(z[i]*a[i]-z[j]*a[j],z[i]**2-z[j]**2,*z)==0
        return s.expand(total)
    r=sum(x*x for x in z)
    assert lap(r)==132
    p=sum(x**4 for x in z)
    k=s.cancel(lap(p)/lap(r**2))
    H=s.expand(p-k*r**2)
    assert H and lap(H)==0
    norm=s.expand(sum(H.diff(x)**2 for x in z))
    terms=[norm]
    for _ in range(3):
        terms.append(lap(terms[-1]))
    assert terms[-1].is_Rational and terms[-1]>0
    assert terms[1]==s.expand(2*sum(H.diff(x,y)**2 for x in z for y in z)
                              +4*sum(sum(s.cancel((H.diff(z[i])+sgn*H.diff(z[j]))/
                                                  (z[i]+sgn*z[j]))**2
                                         for sgn in (-1,1))
                                    for i,j in combinations(range(6),2)))
    ext=sum((-1)**j*U**(2*j)*p/factorial(2*j) for j,p in enumerate(terms))
    assert s.expand(lap(ext)+ext.diff(U,2))==0
    L=ext+U**2-norm
    assert s.expand(L).coeff(U,0)==s.expand(L).coeff(U,1)==0
    assert s.expand(L).coeff(U,6)!=0
    print("weighted D6 Laplacian, gradient identity and nontrivial repeated model verified")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    roots()
    vector_edge()
    moving_frame()
    harmonic()

