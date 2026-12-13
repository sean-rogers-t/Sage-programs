"""Integer weight convolution vs direct elimination and hidden opposite poles."""
from itertools import product
from math import gcd
from sage.all import ZZ, QQ, PolynomialRing, LaurentPolynomialRing, matrix

T = LaurentPolynomialRing(ZZ, names=("x","y"))
x,y = T.gens()
S = PolynomialRing(QQ,names=("A","B","Z"))
A,B,Z = S.gens()


def recover(f,g,bound):
    # Independent integer convolution, computed as dot products on Laurent
    # coefficient arrays. No projective degree or direction is supplied.
    p,q = x*f.derivative(x),y*f.derivative(y)
    exp = []
    col = []
    for b in range(bound+1):
        for i in range(b+1):
            for j in range(b-i+1):
                k=b-i-j
                exp.append(A**i*B**j*Z**k)
                col.append((p**i*q**j*g**k).dict())
        rows=sorted(set().union(*(c.keys() for c in col)))
        M=matrix(ZZ,[[c.get(a,0) for a in rows] for c in col])
        K=M*M.transpose()
        ker=K.right_kernel().basis()
        if ker:
            assert len(ker)==1
            R=sum(ZZ(v)*h for v,h in zip(ker[0],exp))
            assert not R(p,q,g)
            return R
        assert K.det()>0
    raise AssertionError("missing relation")


def same(F,G):
    assert F and G and F*G.lc()==G*F.lc(), (F,G)


def ends(F):
    d=F.degree(Z)
    return d,sum(
        c*A**i*B**j for (i,j,k),c in F.dict().items() if k==d),F(A,B,0)


def examples():
    # Adjoint SL3 in root coordinates. The six edge polynomials of its
    # hexagon are binomials on primitive segments. Full volume is six.
    f=2+x+1/x+y+1/y+x*y+1/(x*y)
    assert recover(f,f,6).degree(Z)==6
    m,a,c=ends(recover(f,x*x*y,12))
    assert m==6 and a.is_constant() and c==a
    # Defining Sp4. A single vector letter repeats twice.
    f=x+1/x+y+1/y
    assert recover(f,f,4).degree(Z)==4
    same(recover(f,x,4),Z**2-A*Z-1)
    # Positive controls with a double angular zero on one or both ends.
    # Independently eliminate y+1/y using A; square y-1/y using B.
    f=x*(y+2+1/y)+2*(y+1/y)/x
    R=recover(f,x,8)
    same(R,B**2*Z**2*(Z**2-2)**2-(Z**2+2)**2*
         (Z**2*(A-2*Z)**2-4*(Z**2-2)**2))
    d,a,c=ends(R)
    assert d==recover(f,f,8).degree(Z)==7 and a.degree(A)==1 and A*c==16*a
    f=(x+1/x)*(y+2+1/y)
    R=recover(f,x,8)
    same(R,B**2*Z*(Z**2-1)**2-(Z**2+1)**2*(Z*A**2-4*A*(Z**2-1)))
    d,a,c=ends(R)
    assert d==recover(f,f,8).degree(Z)==6 and a.degree(A)==1 and c==-a
    print("SL3 adjoint, Sp4 defining, one pole, two cancelling poles passed")


def line_test():
    # Exhaust all unoriented primitive normals in the 6-dimensional box.
    v=2
    b=2*v*v+2
    roots=set()
    for a in product(range(-v,v+1),repeat=6):
        if gcd(*a)!=1 or next(i for i in a if i)<0:
            continue
        r=sum(t*b**i for i,t in enumerate(a))
        s=sum(t*b**(6*i) for i,t in enumerate(a))
        assert r*s
        z=QQ(r)/s
        assert z not in roots
        roots.add(z)
    print(len(roots),"distinct rational comparison points")


if __name__=="__main__":
    examples()
    line_test()

