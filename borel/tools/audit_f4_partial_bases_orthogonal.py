"""Symbolic checks for §§10–13 of F4_PARTIAL_BASES.md.

Run using Python 3 with SymPy. No representation-parameter cutoff.
"""
from itertools import product, combinations
from math import gcd
import sympy as s


def signed_angle():
    # Pair elimination, all sign choices, and coefficient bound.
    r,m,n,a,b,k,t,e,p,q=s.symbols("R m n a b k t e p q")
    for u,v in product((1,-1),repeat=2):
        P = s.resultant(a*(r-m)-u*(r+m),b*(r-n)-v*(r+n),r)
        assert s.expand(P).coeff(a,1).coeff(b,1) in (n-m,m-n)
        w = u*(r+m)/(r-m)
        assert s.cancel(v*((m+n)*w+u*(m-n))/((m-n)*w+u*(m+n))-
                        v*(r+n)/(r-n))==0
    # Three-frequency valuation inequalities.  The explicit upper
    # envelopes replace log2(B) by B/2 on B>=4.
    B=s.symbols("B", positive=True, integer=True)
    for beta,shift in ((4,1),(3,2)):
        F=(2*B-beta)*(B+shift+1+B/2)
        assert F.subs(B,4)<=2**(4+shift)
        assert all(c>=0 for c in s.Poly(
            s.expand((2*F-F.subs(B,B+1)).subs(B,B+4)), B).all_coeffs())
    # Signed Möbius fractions reconstructed from the sine-square tests.
    for sign in (1,-1):
        sin1 = -2*sign*t*k/(k*k+t*t)
        cos1 = sign*(k*k-t*t)/(k*k+t*t)
        assert s.cancel(cos1+s.I*sin1-sign*(k-s.I*t)/(k+s.I*t))==0
        sin2 = 2*sign*t*k/(k*k+t*t)
        cos2 = sign-t*sin2/k
        assert s.cancel(cos2+s.I*sin2-sign*(k+s.I*t)/(k-s.I*t))==0
    print("signed arithmetic | pair elimination, height, half-angle identities")


def heights():
    M=s.Matrix([[2,3,2,1],[3,6,4,2],[4,8,6,3],[2,4,3,2]])
    expected={"13":(4,s.Rational(8,3)), "23":(4,s.Rational(10,3)),
              "123":(4,4), "234":(1,6)}
    for group,(omitted,bound) in expected.items():
        I=[int(j)-1 for j in group]
        a=[M[omitted-1,j] for j in I]
        b=[sum(M[i,j] for i in I) for j in I]
        assert min(q/p for p,q in zip(a,b))==bound
        print("support "+group+" | projected height bound "+str(bound))
    # For C3 a potential exception has 3n2+2n3+n4<=32.
    # Thus n2,n3,n4<=32 individually. The test is exhaustive.
    cases=set()
    for first,second,third in product(range(1,33),repeat=3):
        if 3*first+2*second+third>32:
            continue
        G=gcd(first,second,third)
        if G<3:
            continue
        K=((first+second+third)//G,(first+second)//G,first//G)
        good=any(len({(r-s0)*k % 2 for k in K})==1
                 for r,s0 in combinations(range(1,G),2))
        if good:
            cases.add(K)
    assert cases=={(5,3,1),(3,2,1),(4,2,1),(5,2,1),(4,3,1)}
    x=s.symbols("x")
    for K in sorted(cases):
        R=s.Matrix([[k,k**3,s.chebyshevu(k-1,x)] for k in K]).det()
        H=s.Poly(s.gcd(R,s.diff(R,x)),x).sqf_part()
        assert not s.rem(x*x-1,H.as_expr(),x)
        print("reduced C3",K,s.factor(R))
    # B3 n3 <= 26+9 if 2a*-1 <= 52, and likewise for n1,n2.
    for i,j,k in product(range(1,36),repeat=3):
        if 2*i+4*j+3*k > 35:
            continue
        G=gcd(2*i,2*j,k)
        if G<4:
            continue
        K=((2*i+2*j+k)//G,(2*j+k)//G,k//G)
        assert not any(len({(r-s0)*d % 2 for d in K})==1
                       for r,s0 in combinations(range(1,G//2+1),2))
    print("B3 | no low-height parallel pair")


def polars():
    x,y,z,a,b,c,r=s.symbols("x y z a b c r")
    # Compare the asserted isolated lengths with weighted Hilbert series.
    rows=(((1,1,1),3,1),((1,1,1),4,8),((3,3,2),9,2),
          ((2,2,1),6,3),((3,3,2),12,14))
    for weights,h,mu in rows:
        D=h-max(weights)
        H=s.prod((1-z**(D-j))/(1-z**j) for j in weights)
        assert s.limit(H,z,1)==mu
    # No special linear factor m_1 x + m_2 y + m_3 z of quartic (3)
    # when all coordinates are nonzero.
    for u,v in product((1,-1),repeat=2):
        brackets=a*y**3+b*z**3-(u*y+v*z)**2*(a*y+b*z)
        A=s.Matrix([s.expand(brackets).coeff(y,t).coeff(z,3-t)
                    for t in (1,2)]).jacobian([a,b])
        assert A.det()!=0
    # Hessian cancellation forces X=±Y. At each possibility the two
    # transverse gradients and the z-row give coefficient s+4.
    P=x*y*(x*x-y*y)
    Q=x*x-y*y
    for sign in (1,-1):
        H=s.hessian(P+c*Q,(x,y)).subs(y,sign*x)
        c0=s.solve(H[0,0],c)[0]
        assert H.subs(c,c0)==s.zeros(2)
        G=s.Matrix([P.diff(t) for t in (x,y)]).subs(y,sign*x)
        G2=s.Matrix([c0*Q.diff(t) for t in (x,y)]).subs(y,sign*x)
        assert G2==-3*G and G[0] in (2*x**3,-2*x**3)
        assert (r*G-2*(G+G2)-(r+4)*G).applyfunc(s.expand)==s.zeros(2,1)
    # Triple-contact interpolation and fourth root P0.
    t=s.symbols("t")
    F=b*b*t*t*(t-a)**2+(c*t+r)**2-t*t
    assert s.expand(F).coeff(t,3)==-2*a*b*b
    print("weighted lengths | projected factors | two-scale Hessian and gradient")


def adjacent_checks():
    # Independent low-height check for the one-wall configuration.
    z=s.symbols("z")
    for name,height,counts in (("B3",(2,4,3),(5,4)),
                               ("C3",(1,2,3),(31,8))):
        total=kept=0
        for d in product(range(1,14),repeat=3):
            if sum(i*j for i,j in zip(d,height))>13:
                continue
            total+=1
            n,l,m=(e+1 for e in d)
            K=(2*(n+l)+m,2*l+m,m) if name=="B3" else (n+l+m,l+m,m)
            g=gcd(*K)
            if g==1:
                continue
            kept+=1
            k=[j//g for j in K]
            R=s.Matrix([[a,a**3,s.chebyshevu(a-1,z)] for a in k]).det()
            H=s.Poly(s.gcd(R,R.diff(z)),z).sqf_part()
            assert not s.rem(z*z-1,H.as_expr(),z)
        assert (total,kept)==counts
        print(name,"| one wall:",total,"low triples +",kept,"gcd tests")
    # First-shift differential and orthogonal scale constraints.
    A,a=s.symbols("A a")
    delta=(a-1)/(A-1)
    assert s.cancel((1-delta)*(A-1)-(A-a))==0
    x,y,z,u,v,t,p,r=s.symbols("x y z u v t p r")
    vec=s.Matrix([x*(y*y-z*z),y*(z*z-x*x),z*(x*x-y*y)])
    P6=(x*x-y*y)*(y*y-z*z)*(z*z-x*x)
    assert s.factor(vec.jacobian([x,y,z]).det()/P6) in (-3,3)
    V=s.expand((a*vec[0]+a*vec[1]+t*vec[2]+p*(x*x-y*y)).subs(
        {x:(u+v)/2,y:(u-v)/2}))
    assert s.expand(V-v*(-a*(u*u-v*v)/4-a*z*z+t*u*z+p*u))==0
    H=s.hessian(V,(u,v,z))
    assert s.factor(H.extract([0,2],[0,2]).det())==s.factor(v*v*(a*a-t*t))
    # Cubic and quadratic tie in the divided one-wall model.
    L=(p-r)**2-8*z*z*(p+r)+16*z**4+a*(p-r)+t*z
    w=4*z*z+t/(16*z)
    U=L+2*p*L.diff(p)
    numer=s.cancel(U.subs({p:w,r:0})*256*z**2)
    assert s.expand(numer-48*a*t*z-3072*a*z**4-5*t**2-512*t*z**3)==0
    for sign in (1,-1):
        K=(x*x-4*z*z)**2+sign*a*x*x+t*z
        D=s.hessian(K,(x,z)).det()
        assert s.expand(D.subs(x*x,4*z*z-sign*a/2)-
                        64*sign*a*(4*z*z-sign*a/2))==0
    print("adjacent checks | first shift, ties, orthogonal Hessians")


if __name__=="__main__":
    signed_angle()
    heights()
    polars()
    adjacent_checks()
