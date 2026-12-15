"""Exact checks for the unpinned signed determinant and tie argument in F4."""

from itertools import product
import sympy as s


def zero(v):
    assert s.cancel(v) == 0, v


def jets():
    X, Y, Z, a, b, c = s.symbols("X Y Z a b c")
    for j in (2, 3):
        f = s.Matrix([[1, k*x, (1 if j == 2 else k)*x**j]
                      for x, k in zip((X, Y, Z), (a, b, c))]).det()
        assert sum(f.diff(x, 2) for x in (X,Y,Z)).expand() == 0
        # The only possible non-axial singularities on a repeated-row line.
        g = s.cancel(f.subs(b,a)/(X-Y)).subs({X:1,Y:1})
        e = a*(1+Z**2)-2*c*Z if j==2 else a*(c*(Z**3-3*Z)+2*a)
        assert s.expand(g-e)==0 or s.expand(g+e)==0
        discr = s.discriminant(g,Z)
        want = 4*(c*c-a*a) if j==2 else 108*a**4*c**2*(c*c-a*a)
        zero(discr-want)
        # Equal-squares sign changes reduce to an exact Vandermonde.
        V=(X-Y)*(Y-Z)*(Z-X)
        zero(f.subs({a:1,b:1,c:1})-V*(1 if j==2 else X+Y+Z))
        if j == 2:
            H=s.hessian(f, (X,Y,Z))/2
            h=s.Poly(H.det(),X,Y,Z)
            coef=h.coeff_monomial(X**3)
            zero(coef**2-a**2*(b*b-c*c)**2)
            coef=h.coeff_monomial(X*Y**2)
            assert s.expand(coef**2-a**2*(a*a+b*b-2*c*c)**2)==0
    # §7, first extra term along a diagonal after normalizing first column.
    T,u,v=s.symbols("T u v")
    h=X-X**2*a
    assert s.series(h.subs(X,T+a*T*T),T,0,3).removeO()==T
    raw=(-X**2/2-(a+u)*X**3/6)/(1+a*X+v*X**2)
    jet=s.series(raw.subs(X,T+a*T*T),T,0,4).removeO()
    zero(jet+T**2/2+(2*a/3+u/6)*T**3)
    print("Harmonic jets, singular restrictions, triple directions and split jet passed")


def trigonometric():
    K=s.symbols("k1:4")
    B=s.symbols("b1:4")
    # Work in the exact Laurent algebra of three exponential phases.
    I=s.I
    Si=s.Matrix([[ (t-1/t)/(2*I) for t in B ]])
    Co=s.Matrix([[ (t+1/t)/2 for t in B ]])
    D1=Si.col_join(Co).col_join(Co*s.diag(*K)).det()
    D2=Si.col_join(Co).col_join(-Si*s.diag(*K)).det()
    d=[sum(K)-2*k for k in K]
    co=[K[(i+1)%3]-K[(i+2)%3] for i in range(3)]
    E=[s.prod(B)/z**2 for z in B]
    for h, rhs in ((D1,sum(c*(z-1/z)/(2*I) for z,c in zip(E,co))),
                   (D2,sum(c*(z+1/z)/2 for z,c in zip(E,co)))):
        q=s.cancel(h/rhs)
        assert not q.free_symbols and q!=0
    for i in range(3):
        zero(d[(i+1)%3]**2-d[(i+2)%3]**2+4*K[i]*co[i])
    print("Line derivatives from independent Laurent exponentials passed")


def arrangements():
    X,Y,Z,M,l,t=s.symbols("X Y Z M l t")
    roots=[X,Y,Z,X-Y,X+Y,Y-Z,Y+Z,Z-X,Z+X]
    from itertools import combinations
    axes=set()
    for r,h in combinations(roots,2):
        a,b=[s.Matrix([z.diff(x) for x in (X,Y,Z)]) for z in (r,h)]
        p=a.cross(b)
        axes.add(tuple(p/next(v for v in p if v)))
    assert len(axes)==13
    assert all(set(p)<={0,1,-1} for p in axes)
    P=s.prod(roots)
    zero(sum(P.diff(x,2) for x in (X,Y,Z)))
    zero(M*(M-1)-t*l*(l-1)-(M-1)*(M-t*l)-t*l*(M-l))
    # Leading growth tied to the shifted wall when d4=0.
    for i,j,k in product((1,2),repeat=3):
        A=9*i+17*j+12*k
        a=2*i+4*j+3*k
        assert 6*a-A==3*i+7*j+6*k>=16
        assert 5*a-A==i+3*j+3*k>=7
    print("13 angular intersections, harmonic product and weighted trace identity passed")


if __name__ == "__main__":
    jets()
    trigonometric()
    arrangements()
