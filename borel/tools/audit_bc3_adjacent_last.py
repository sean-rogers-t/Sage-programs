"""Exact calculus and independent Hessian tests for both adjacent BC3 families.

Run with sage -python. Polynomial series use ordinary, unscaled angular
variables until after differentiation.
"""
from sage.all import (QQ, PolynomialRing, WeylCharacterRing, matrix,
                      vector, prod, GF, ZZ, CyclotomicField)
from random import Random


def delayed():
    R=PolynomialRing(QQ,names=('r','d','u','z'))
    r,d,u,z=R.gens()
    def cut(f,n):
        return R({k:v for k,v in f.dict().items() if k[2]+k[3]<=n})
    # First two Chebyshev layers at infinity and first three at zero.
    g=cut(((1-(r+1)*z**2+r*(r-1)*z**4/2)*
           (u-(r*r-4)*u**3/24+(r*r-4)*(r*r-16)*u**5/1920)*r
           -2*z**3*(1-(r-2)*z**2)*(1-((r+3)**2-1)*u**2/8))
          *(1+u*z+u**2*z**2),5)
    D=lambda f:z*f.derivative(z)
    E=lambda f:f.derivative(u)
    a=1-4*z*z
    b=u*u-4
    A=cut(a*(g*D(D(g))-D(g)**2)-4*z*z*g*(D(g)-(r+1)*g),6)
    B=cut(b*(g*E(E(g))-E(g)**2)+u*g*E(g),6)
    C=cut(g*D(E(g))-D(g)*E(g),6)
    f=cut(A*B-a*b*C*C,6).subs({u:d*z})
    assert f.coefficient({z:4})==4*d*r**3*(r*d*d-18)
    even=R({k:v for k,v in f.coefficient({z:6}).dict().items() if k[1]%2==0})
    val=sum(v*r**k[0]*(18/r)**(k[1]//2) for k,v in even.dict().items())
    assert val==-r*r*(-84*18**2-192*18*r+768*18-432)/3
    print("C2 mixed face obstruction verified")


def exchanged():
    for l,xi in [(1,CyclotomicField(3)(-1)),(2,CyclotomicField(3).gen())]:
        R=PolynomialRing(xi.parent(),names=('b','c'))
        b,c=R.gens()
        for fixed in (False,True):
            k=l*(R.one() if fixed else c)/2
            L=b+k
            U=(2*L+k)/l
            s=-b/(1-xi)
            t=-(l+1)/(1-xi)
            d=-b*(b+2)*xi/(1-xi)**2
            z=-U**2*s/(L**2*t)
            v=(-4*U**2/xi+4*fixed*(-1 if l==1 else xi**2)*L**2*z**2
               -(U-L)**2*z/xi-(U*s-L*t*z)**2/d)
            if l==1:
                p=(16*b**5+58*b**4+85*b**3+28*b*b-16*b-8 if fixed else
                   b**4+12*b**3-16*b**2+(2*b**3+20*b**2-16*b)*c+(b**2+8*b-4)*c**2)
            else:
                p=(16*b**5+80*b**4+132*b**3-141*b**2-489*b-288 if fixed else
                   (b**2+29*b-96)*c**2+24*b*(b-8)*c-96*b**2)
            a=v/p
            # Factors stripped from the numerator and denominator are
            # linear forms with coefficients on a common positive ray.
            for poly in [a.numerator(),a.denominator()]:
                assert poly
                for h,e in poly.factor():
                    assert h.degree()==1 and all(QQ(w/h.lc())>0 for w in h.coefficients())
    for b in range(6,22,3):
        assert not ZZ((24*b*(b-8))**2+384*b*b*(b*b+29*b-96)).is_square()
    print("Four exchanged-edge obstruction polynomials verified")


def jac(typ,labels):
    l=1 if typ=='B' else 2
    ring=WeylCharacterRing(typ+'3',style="coroots")
    lam=sum(j*ring.fundamental_weights()[i+1] for i,j in enumerate(labels))
    R=PolynomialRing(QQ,names=('x','y','z'))
    M=matrix(R,3,3)
    for mu,m in ring(lam).weight_multiplicities().items():
        diff=vector(QQ,lam)-vector(QQ,mu)
        root=[ZZ(diff[0]),ZZ(sum(diff[:2])),ZZ(sum(diff)/l)]
        v=vector(QQ,mu)
        M+=m*prod(t**j for t,j in zip(R.gens(),root))*matrix(R,v.column()*v.row())
    J=M.det()
    if l==1 and labels[-1]%2:
        x,y,z=R.gens()
        J,rem=J.quo_rem((1+z)*(1+y*z)*(1+x*y*z))
        assert not rem
    if typ=='C' and labels[2]==0 and labels[0]%2 and labels[1]%2:
        x,y,z=R.gens()
        J,rem=J.quo_rem(prod(1+v for v in (x,y,x*y,x*y*y*z,x*y*z,y*z)))
        assert not rem
    return J


def cert(typ,labels):
    J=jac(typ,labels)
    # e1+e2 pairs with simple roots as (0,1,0).
    p=1009
    F=GF(p)
    S=PolynomialRing(F,'X')
    start=min(k[1] for k in J.dict())
    width=J.degree(J.parent().gen(1))-start
    coeff=[(k[0],k[1]-start,k[2],F(c)) for k,c in J.dict().items()]
    dx,_,dz=J.degrees()
    rng=Random(113)
    irr=sm=None
    for _ in range(3000):
        u,v=rng.randrange(1,p),rng.randrange(1,p)
        X=[F(u)**i for i in range(dx+1)]
        Z=[F(v)**i for i in range(dz+1)]
        a=[F(0)]*(width+1)
        for i,j,k,c in coeff:
            a[j]+=X[i]*Z[k]*c
        f=S(a)
        if irr is None and f.degree()==width and f[0] and f.is_irreducible():
            irr=(u,v)
        if sm is None:
            sm=next(((u,v,int(z)) for z,n in f.roots() if z and n==1),None)
        if irr and sm:
            break
    assert irr and sm,(typ,labels)
    print(typ,labels,'width',width,'section',irr,'simple point',sm,flush=True)


if __name__=='__main__':
    delayed()
    exchanged()
    for typ in ['B','C']:
        for b,c in [(1,1),(1,2),(2,1),(2,2),(3,1),(3,2),(4,3)]:
            cert(typ,(0,b,c))
        for a,b in [(1,1),(1,2),(2,1),(2,2),(3,3),(3,2)]:
            cert(typ,(a,b,0))
