"""Independent rational checks for BC3_MIDDLE_NODE.md."""

from itertools import combinations
import argparse

from sage.all import QQ, PolynomialRing, matrix, prod


def character(typ,k,R):
    X=R.gens()
    T=[R.one(),X[0]+int(typ=="B")]
    for _ in range(k+1):
        T.append(X[0]*T[-1]-T[-2])
    G=matrix(R,[[T[e](t,X[1],X[2]) for e in (0,k+1,k+2)] for t in X]).det()
    f,r=G.quo_rem(prod(y-x for x,y in combinations(X,2)))
    assert not r
    return f


def hessian(f,R):
    return matrix(R,[[x*f.derivative(x)*int(x==y)+(x*x-4)*f.derivative(x).derivative(y)
                      for y in R.gens()] for x in R.gens()]).det()


def shifted(poly,k,R):
    x,y,t=R.gens()
    return sum(c*x**(k-i)*y**(k-j)*(1+x*x)**i*(1+y*y)**j*t**l
               for (i,j,l),c in poly.dict().items())


def actual(full=False):
    R=PolynomialRing(QQ,names=("x","y","t"))
    x,y,t=R.gens()
    for typ in "BC":
        h=1 if typ=="B" else 2
        for k in range(2,6):
            f=character(typ,k,R)
            j=hessian(f,R)
            assert len(list(j.factor()))==1 and list(j.factor())[0][1]==1
            g=shifted(f,k,R)
            A=t+2-h
            B=t*A
            C=A*A+1
            model=1+A*(x+y)+B*(x*x+y*y)+C*x*y
            assert all(e[0]+e[1]>=3 for e in (g-model).dict())
            J=shifted(j,3*k,R)
            initial=k*k*(A*t*(x+y)**2-(t*t-4)*(x-y)**2)
            assert all(e[0]+e[1]>=3 for e in (J-initial).dict())
            if typ=="C":
                check_corner(J,k,R)
            # Substitute the moving-edge chart with w=t in this script.
            K=R.fraction_field()
            E=R(g(K(y*t),K(x*t),K(t)+1/K(t)))
            S=sum(x**i for i in range(k+1))
            T=S-x**k
            L=x if typ=="B" else x*(1+x)
            V=x*(1+x)*T if typ=="B" else x*x*(1+x+x*x)*(T-x**(k-1))
            mixed=(1+x)*(L//x)*T
            model=S+T*y+L*T*t**h+(T-x**(k-1))*y*y+mixed*y*t**h+V*t**(2*h)
            assert all(h*e[1]+e[2]>2*h for e in (E-model).dict())
            if k==2 or (full and k==3 and typ=="C"):
                eq=[(X*X-4)*f.derivative(X)**2-v*v for X,v in zip(R.gens(),(3,5,17))]
                assert R.ideal(eq).vector_space_dimension()==(320 if k==2 else 1020)
    print("Full Weyl expansions, determinant factors and inverse lengths passed.")


def check_corner(J,k,R):
    x,y,t=R.gens()
    # At x=q+p/2,y=q-p/2 weight q and t one, p two.
    q,p=x,y
    model=4*k*k*p*p+4*q*q*t*(k*k*t-(4*k*k+8*k-2)*q)
    f=J(q+p/2,q-p/2,t)-model
    assert all(e[0]+2*e[1]+e[2]>4 for e in f.dict())


def corner_uniform():
    # Use the degree-three reciprocal expansion over Q(k).
    R=PolynomialRing(PolynomialRing(QQ,"k").fraction_field(),names=("x","y","t"))
    x,y,t=R.gens()
    k=R.base_ring().gen()
    S=lambda a:1+t*a+(t*t-1)*a*a+(t**3-2*t)*a**3
    f=(1+x*x)*(1+y*y)*(1+x*y)*S(x)*S(y)
    f=sum(c*x**i*y**j*t**l for (i,j,l),c in f.dict().items() if i+j<=3)
    D=lambda x,g:x*g.derivative(x)-k*g
    J=matrix(R,[
        [D(x,D(x,f)),D(x,D(y,f)),D(x,f.derivative(t))],
        [D(y,D(x,f)),D(y,D(y,f)),D(y,f.derivative(t))],
        [(t*t-4)*D(x,f.derivative(t)),(t*t-4)*D(y,f.derivative(t)),
         (t*t-4)*f.derivative(t,2)+t*f.derivative(t)]
    ]).det()
    check_corner(J,k,R)


def edge_resultants():
    R=PolynomialRing(QQ,names=("c","d","p"))
    c,d,p=R.gens()
    f=(p*c-d)*(d-c)
    g=p*(c*c-1)-c*d+1
    quad=d*d-p*p*(c*c-1)-1
    assert quad.resultant(f+3*(p-1)*g,d)==-4*(c*c-1)*(p-2)**2*(p-1)**2
    h=c*(f+2*(p-1)*g)+(p-1)*(c*c-1)*(p*c-d)
    assert quad.resultant(h,d)==-(c*c-1)*(p-1)**2*(-8*c*c*p+16*c*c+p*p-1)
    print("Symbolic corner coefficient and edge resultants passed.")


def vertex_jets():
    # Check B support and C rank lifting at exact complex normal directions,
    # as rational functions of arbitrary k. The B comparison uses t=1,
    # c^2=2 and s^2=-3. In C use t=0,c=2,s^2=-4.
    from sage.all import CyclotomicField
    K=CyclotomicField(24)
    i=K.gen()**6
    U=PolynomialRing(K,"k").fraction_field()
    k=U.gen()
    for typ in "BC":
        R=PolynomialRing(U,names=("x","y","z","e","a","b","h"))
        x,y,z,e,a,b,h=R.gens()
        if typ=="B":
            t,c=1,K.gen()**3+K.gen()**(-3)
            s=K.gen()**4-K.gen()**(-4)
            assert c*c==2 and s*s==-3
        else:
            t,c,s=0,K(2),2*i
        # z is the local logarithm. Truncate its exponential beyond order 4.
        T=t+s*z+t*z*z/2+s*z**3/6+t*z**4/24
        A=T+int(typ=="B")
        f=1+(x+y)*A+(x*x+y*y)*T*A+x*y*(A*A+1)
        def normal(g):
            return (e*g-(1+e/(2*k))*x*g.derivative(x)
                    +(1-e/(2*k))*y*g.derivative(y)+c*g.derivative(z))
        g=normal(f)
        L=k/(2*k-1)
        X=L/(t+int(typ=="B")-c*s)
        Y=-L/(t+int(typ=="B")+c*s)
        at=lambda q:q(e*X,e*Y,0,e,a,b,h)
        for q in (x*g.derivative(x)-k*g,y*g.derivative(y)-k*g,g.derivative(z)):
            assert not at(q).coefficient({e:1})
        assert at(normal(normal(g))).coefficient({e:1})
        D=lambda q:x*q.derivative(x)-y*q.derivative(y)
        if typ=="B":
            assert at(g).coefficient({e:2})
            assert at(D(D(f))).coefficient({e:1})
        else:
            assert X==Y
            H=s*c*(3*L-1/(2*L))/(c*c-1)
            a0=H*X/(c*s)
            at2=lambda q:q(e*X+e*e*a0,e*Y-e*e*a0,e*H/s,e,a,b,h)
            for q in (x*g.derivative(x)-k*g,y*g.derivative(y)-k*g,g.derivative(z)):
                assert not at2(q).coefficient({e:2})
            assert at2(D(D(f))).coefficient({e:2})==2*H*X
    print("Independent log-coordinate normal jets passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    corner_uniform()
    edge_resultants()
    vertex_jets()
    parser=argparse.ArgumentParser()
    parser.add_argument("--full",action="store_true")
    actual(parser.parse_args().full)
