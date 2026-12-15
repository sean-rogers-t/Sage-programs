"""Rational edge and vertex certificates for BC3_LAST_NODE.md."""

from itertools import combinations

from sage.all import QQ, QuadraticField, PolynomialRing, matrix, prod


def shifted(typ,k,R):
    x,y,z = R.gens()
    h = 1 if typ=="B" else 2
    p = h*(k+1)
    pairs = list(combinations(R.gens(),2))
    den = prod(b-a for a,b in pairs)*prod(1-t**h for t in R.gens())*prod(1-a*b for a,b in pairs)
    num = matrix(R,[[1-t**(p+4), t-t**(p+3), t*t-t**(p+2)] for t in R.gens()]).det()
    f,rem = num.quo_rem(den)
    assert not rem
    a = QQ(h*k)/2
    def D(x,g):
        return x*g.derivative(x)-a*g
    j = matrix(R,[[D(x,D(y,f)) for x in R.gens()] for y in R.gens()]).det()
    return f,j


def determinants():
    R = PolynomialRing(QQ,names=("x","y","z"))
    x,y,z = R.gens()
    Q = x*x+y*y+z*z+x*y+x*z+y*z
    A = matrix(R,[[t*(u*Q.derivative(u)).derivative(t) for t in R.gens()] for u in R.gens()])
    E = sum(A.adjugate().list())
    assert R.ideal(E.gradient()).dimension()==0
    for typ in "BC":
        for k in range(1,6):
            f,j = shifted(typ,k,R)
            h = 1 if typ=="B" else 2
            S = sum(x**(h*l) for l in range(k+1))
            T = (1+x if typ=="B" else x)*sum(x**(h*l) for l in range(k))
            assert f(x,0,0)==S and f.derivative(y)(x,0,0)==T
            R2 = (x*x+h-1)*S - x**(h*(k+1)-2)*sum(x**i for i in range(0,4,h))
            assert f.derivative(y,2)(x,0,0)-f.derivative(y).derivative(z)(x,0,0)==R2
            a = QQ(h*k)/2
            W = S*x*(x*S.derivative(x)).derivative(x)-(x*S.derivative(x))**2
            assert j.derivative(y)(x,0,0)==a*a*W*T
            expected = a*a*(x*y+x*z+y*z if typ=="B" else E)
            assert sum(j.monomial_coefficient(m)*m for m in expected.monomials())==expected
            if typ=="B" and k%2:
                j,rem = j.quo_rem((1+x)*(1+y)*(1+z))
                assert not rem
            # C k=2 is used as an exact rational factor certificate.
            factors = list(j.factor())
            assert len(factors)==1 and factors[0][1]==1
    print("Vertex smoothness, full shifted determinant expansions and QQ factors passed.")


def edge_resultants():
    R = PolynomialRing(QQ,names=("c","d","p"))
    c,d,p = R.gens()
    quad = d*d-p*p*(c*c-1)-1
    f = (p*c-d)*(d-c)
    g = p*(c*c-1)-c*d+1
    B = c*(f+(p-1)*g)+(p-1)*(c*c-1)*(p*c-d)
    C = f+2*(p-1)*g
    assert quad.resultant(B,d)==(c*c-1)*(p-1)**2*(c*c*p*p-9*c*c-p*p+1)
    assert quad.resultant(C,d)==-(c*c-1)*(p-3)**2*(p-1)**2
    print("All-parameter edge resultants passed.")


def c_vertex():
    K = QuadraticField(-1,"i")
    i = K.gen()
    R = PolynomialRing(K,names=("x","y","z"))
    X = R.gens()
    x,y,z = X
    Q = x*x+y*y+z*z+x*y+x*z+y*z
    def D(v,g):
        return sum(c*t*g.derivative(t) for c,t in zip(v,X))
    b = (1,2*i,-1-2*i)
    f = D(b,Q)
    H = matrix(K,[[f.derivative(t).derivative(u).constant_coefficient() for t in X] for u in X])
    for j in (1,2,3):
        for subset in combinations(range(3),j):
            assert H.matrix_from_rows_and_columns(subset,subset).det()
    g = [t*f.derivative(t) for t in X]
    eq = [x-1,g[0]-g[1],g[1]-g[2]]
    I = R.ideal(eq)
    assert I.vector_space_dimension()==4
    w = (1,-1,0)
    J = matrix(R,[[t*h.derivative(t) for t in X] for h in g]).det()
    for bad in (x*y*z,g[0],J,D(w,D(w,Q)),D(b,D(b,f))):
        assert R.ideal(eq+[bad]).is_one()

    # Multiplication by (xyz)^2/(D_x f)^3 on the four projective solutions.
    basis = (R.one(),y,z,z*z)
    def multiplication(a):
        rows = []
        for u in basis:
            reduced = I.reduce(a*u)
            row = [reduced.monomial_coefficient(v) for v in basis]
            assert sum(c*v for c,v in zip(row,basis))==reduced
            rows.append(row)
        return matrix(K,rows)
    assert multiplication(R.one()).is_one()
    M = multiplication((x*y*z)**2) * multiplication(g[0])**(-3)
    # Distinct products of all four values with all four conjugates
    # imply distinct squared absolute values without numeric comparisons.
    p = M.tensor_product(M.conjugate()).charpoly()
    assert p.degree()==16 and p[0] and p.gcd(p.derivative())==1
    print("C quadratic vertex: four simple projective solutions, transverse folds and distinct moduli.")


def direct_inverses():
    R = PolynomialRing(QQ,names=("x","y","z"))
    X = R.gens()
    f = prod(X)+sum(X)
    target = (3,5,17)
    eq = [(x-2)*prod(y+2 for y in X if y!=x)*(f+2*(x+2)*f.derivative(x))**2-4*b*b
          for x,b in zip(X,target)]
    assert R.ideal(eq).vector_space_dimension()==117
    f,_ = shifted("C",2,R)
    def s(x,j):
        return [1,x,x*x-2][j]
    g = sum(c*prod(s(x,2-i) for x,i in zip(X,e)) for e,c in f.dict().items() if max(e)<=2)
    eq = [(x*x-4)*g.derivative(x)**2-b*b for x,b in zip(X,target)]
    assert R.ideal(eq).vector_space_dimension()==384
    print("Direct rational inverse lengths passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    determinants()
    edge_resultants()
    c_vertex()
    direct_inverses()
