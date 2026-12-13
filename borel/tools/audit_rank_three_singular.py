"""Independent checks for the rank-three signed singular label proofs.

Run via sage -python. Uses rational identities and two finite-field certificates.
"""
from itertools import combinations
from sage.all import (QQ, ZZ, GF, PolynomialRing, matrix, prod, prime_range)
from audit_bc3_singular_vertices import R, x,y,z, char, coords, J, S
from audit_bc3_regular import result


def projective():
    # A rational normal instead of the complex specialization. A4 on
    # four roots forbids a root-of-unity ratio between distinct roots.
    V = [x,y,z]
    b = [1,2,-3]
    Q = x*x+y*y+z*z+x*y+x*z+y*z
    D = lambda f:sum(c*t*f.derivative(t) for c,t in zip(b,V))
    P = D(Q)
    H = matrix([[P.derivative(t).derivative(u) for t in V] for u in V])
    for i in (1,2,3):
        for a in combinations(range(3),i):
            assert H.matrix_from_rows_and_columns(a,a).det()
    g = [t*P.derivative(t) for t in V]
    I = R.ideal([x-1,g[0]-g[1],g[1]-g[2]])
    basis = list(I.normal_basis())
    assert len(basis)==4
    def M(f):
        return matrix([[I.reduce(f*a).monomial_coefficient(c)
                       for c in basis] for a in basis])
    diff = lambda f:x*f.derivative(x)-y*f.derivative(y)
    assert M(x*y*z).det() and M(g[0]).det()
    assert M(matrix([[t*u.derivative(t) for t in V] for u in g]).det()).det()
    assert M(D(D(P))).det() and M(diff(diff(Q))).det()
    q = (M((x*y*z)**2)*M(g[0])**(-3)).charpoly()
    print("C last projective scale polynomial",q)
    for p,target in [(11,[1,3]),(19,[4])]:
        f = q.change_ring(GF(p))
        assert f.is_squarefree() and sorted(t.degree() for t,m in f.factor())==target


def c_double():
    # Full weights, then primitive content in x and one unchanged-degree
    # modular irreducible specialization. Gives irreducibility over QQ.
    f = coords(char(2,0,0,2),(2,2,2),lambda i,j,k:(i,j,k))
    j = J(f,(2,2,2))
    assert j.degree()==32
    g = R.zero()
    for i in range(j.degree(x)+1):
        g = g.gcd(j.coefficient({x:i}))
    assert g.is_constant()
    p = 1009
    T = PolynomialRing(GF(p),"u")
    u = T.gen()
    for i in range(1,501):
        b,c = i,i*i+3
        h = sum(T(GF(p)(v))*u**a*T(b)**d*T(c)**e for (a,d,e),v in j.dict().items())
        if h.degree()==j.degree(x) and h.is_irreducible():
            print("C last double",p,b,c,h.degree())
            return
    raise AssertionError("No specialization")


def delayed_face():
    # Interpolate the all-r obstruction by exact untruncated characters.
    # V=x,Z=y denote inversion invariants. z is the expansion variable.
    # y in the output denotes the slope d.
    U = [R.one(),x]
    for _ in range(31):
        U.append(x*U[-1]-U[-2])
    for r in range(2,31,2):
        f,rem = (U[r+2]*U[r-1](x=y)-U[r-1]*U[r+2](x=y)).quo_rem(x-y)
        assert not rem
        # First take actual derivatives in the invariant coordinates.
        # Only after this multiply by a common power and specialize.
        def sub(g):
            return 2*(-1)**(r//2-1)*sum(c*y**b*z**(r+1-a+b)
                           for (a,b,_),c in g.dict().items() if r+1-a+b<=10)
        G,X,Y,XX,XY,YY = map(sub,(f,f.derivative(x),f.derivative(y),
                 f.derivative(x,2),f.derivative(x,y),f.derivative(y,2)))
        # (x²-4)=a/z² and (Z²-4)=b.
        a,b = 1-4*z*z,(y*z)**2-4
        F = ((a*(G*XX-X*X)+z*G*X)*(b*(G*YY-Y*Y)+y*z*G*Y)
             -a*b*(G*XY-X*Y)**2)
        assert F.coefficient({z:6})==4*y*r**3*(r*y*y-18)
        even = sum(c*(QQ(18)/r)**(j//2)
                   for (_,j,k),c in F.dict().items() if k==8 and not j%2)
        assert even == -QQ(r*r)/3*(-84*18**2-192*18*r+768*18-432)
    print("Adjacent last delayed face passed at all 15 interpolation nodes.")


def middle(l,k):
    W = char(l,0,k,0)
    # Chart X,Y,w with X=t3/t2, Y=t3/t1, w=1/t3.
    f = coords(W,(k,k,0),lambda i,j,m:(j,i,i+j+m))
    assert f(y=0,z=0)==S(k,x)
    L = x if l==1 else x*(1+x)
    T = S(k-1,x)
    U = S(k-2,x)
    assert f.coefficient({y:1,z:0})==T
    assert f.coefficient({y:0,z:l})==L*T
    assert f.coefficient({y:1,z:l})==(1+x)*S(l-1,x)*T
    assert f.coefficient({y:2,z:0})==U
    assert f.coefficient({y:0,z:2*l})==(x*(1+x)*T if l==1 else x*x*S(2,x)*U)
    if l==2:
        # Check the difficult weighted vertex with t=z+z^(-1)
        # by constructing the full logarithmic determinant from weights.
        h = J(f,(k,k,2*k))
        # Log-coordinate determinant unchanged by the unimodular chart.
        # x_edge=Y/w, y_edge=X/w, z_edge=w, w=1/z_vertex.
        # Use gaussian i, z_vertex=i*(1+t), t_vertex=2i*t+...
        from sage.all import QuadraticField
        K = QuadraticField(-1,'i')
        i = K.gen()
        T = R.change_ring(K)
        q,d,t = T.gens()
        # d has weight 2. Ordinary degree truncation first bounds storage.
        from sage.all import binomial
        E = T.zero()
        for (a,b,c),v in h.dict().items():
            if a+b>4: continue
            n = a+b-c
            E += v*(q-d/2)**a*(q+d/2)**b*i**n*sum(
                       binomial(n,j)*t**j for j in range(5-a-b))
        E = T({e:v for e,v in E.dict().items() if e[0]+2*e[1]+e[2]<=4})
        assert E==4*k*k*d*d+4*q*q*2*i*t*(k*k*2*i*t-(4*k*k+8*k-2)*q)
    print("Middle edge and vertex",l,k)


def degrees():
    for k in range(1,33):
        for t in ('B','C'):
            m = result(t,0,0,k)['effective_degree']
            N = m if k%2 else 2*m
            assert N==(12*k**3-6*k*(2*k-1)*(k%2) if t=='B' else 48*k**3)
            p = result(t,0,k,0)['effective_degree']
            assert 2*p==(80*k**3 if t=='B' else 40*k**3-6*(4*k-2)*(k%2))
    print("128 independent polar degree controls passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    projective()
    c_double()
    delayed_face()
    for l in (1,2):
        for k in range(2,6):
            middle(l,k)
    degrees()
