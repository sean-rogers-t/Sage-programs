"""Independent E7 regular compact proof audit. Run with Sage and assertions."""

from fractions import Fraction
from itertools import product, combinations
from math import comb,factorial

from sage.all import (
    AA, CartanMatrix, QQ, ZZ, PolynomialRing, RootSystem, WeylCharacterRing,
    block_matrix, diagonal_matrix, identity_matrix, matrix, vector,
)


def lattice():
    # Coordinates are v_1,...,v_6,r, so the last metric coefficient is 1/2.
    I=identity_matrix(QQ,7)
    E=diagonal_matrix(QQ,[1]*6+[QQ(1)/2])
    d=[I[i]-I[i+1] for i in range(5)]+[I[4]+I[5]]
    h=vector(QQ,[-1,1,1,1,1,1,2])/2
    B=matrix(d+[h])
    G=B*E*B.transpose()
    assert G.det()==2
    W=G.inverse()*B
    eta=vector(QQ,[1]*6+[0])/2
    a=2*I[6]
    q=lambda v:v*B.inverse()
    p=lambda v:v*W.inverse()
    odd=lambda v:int(q(v).denominator()==2)
    assert q(a).denominator()==1 and p(eta).denominator()==1 and odd(eta)
    assert all(p(I[i]+I[6]).denominator()==1 and odd(I[i]+I[6]) for i in range(6))
    assert matrix(ZZ,[p(v) for v in d]).elementary_divisors()==[1]*5+[2]
    # Check every geometric root and primitive circle, including half roots.
    half=[vector(QQ,list(y)+[2])/2 for y in product((-1,1),repeat=6)
          if y.count(-1)%2]
    roots=[I[i]+s*I[j] for i,j in combinations(range(6),2) for s in (-1,1)]+half+[a]
    assert len(roots)==63
    assert all(q(v).denominator()==1 and v*E*v==2 for v in roots)
    assert all(v*E*a in ZZ for v in W.rows()) and h*E*a==1
    flip=lambda J:diagonal_matrix(QQ,[-1 if i in J else 1 for i in range(7)])
    def perm(pairs):
        g=identity_matrix(QQ,7)
        for i,j in pairs:
            g.swap_rows(i,j)
        return g
    all_even=[flip([i,j]) for i,j in combinations(range(6),2)]
    S=[flip(range(4)),flip([4,5]),perm([(0,1),(2,3)]),perm([(0,2),(1,3)]),perm([(4,5)])]
    assert all(g*h0==h0*g and g*g==I for g in S for h0 in S)
    Q=matrix(ZZ,[q(v*(g-I)) for g in all_even for v in B.rows()])
    assert Q.rank()==6 and Q.elementary_divisors()[:6]==[1]*6
    assert Q.row_module()==matrix(ZZ,[q(v) for v in d]).row_module()
    # Every possible sign character of the five generators. Compare the
    # integral equations on the torus with the simultaneous eigenspaces.
    tiny=[vector(QQ,list(y)+[0])/2 for y in product((-1,1),repeat=6)
          if not y.count(-1)%2]
    assert all(p(v).denominator()==1 and odd(v) for v in tiny)
    active=0
    for signs in product((1,-1),repeat=5):
        M=matrix(ZZ,[p(v*(g-c*I)) for g,c in zip(S,signs) for v in W.rows()])
        rhs=vector(ZZ,[int(c<0)*odd(v) for c in signs for v in W.rows()])
        D,U,V=M.smith_form()
        assert U*M*V==D
        if min(signs)==1:
            assert M.rank()==6
            print("Whole paired fixed subgroup elementary divisors",M.elementary_divisors()[:6])
        else:
            assert any(b%2 for b in (U*rhs)[M.rank():])
        L=matrix([r for g,c in zip(S,signs) for r in (g-c*I).rows()]).right_kernel()
        if L.dimension():
            active+=1
            assert L.dimension()==1
            w=L.basis()[0]
            if w[6]:
                assert matrix([w,a]).rank()==1
            else:
                assert any(v*E*w==0 for v in tiny)
    assert active==7
    # Independently enumerate all possible compact frame modifications.
    for start in [v[:6]*2 for v in half]:
        def frame(b):
            return [vector(QQ,[a*x for a,x in zip(b,[i,i,j,j,i*j,i*j])]+[2])/2
                    for i,j in product((-1,1),repeat=2)]
        F=frame(start)
        F2=frame([-start[0],*start[1:4],-start[4],start[5]])
        for T in [F,F2]:
            assert all(v in half for v in T)
            assert sum(T)==2*a and matrix(T)*E*matrix(T).transpose()==2*identity_matrix(4)
        for signs in [(-1,1),(1,-1)]:
            b=signs[:1]*4+signs[1:]*2
            def ratio(u,v):
                r=1
                for j in range(6):
                    if int(u[j]-v[j])%2:
                        r*=b[j]
                return r
            assert all(ratio(v,F[0])==1 for v in F)
            assert all(ratio(v,F[0])==-1 for v in F2)
    print("Root lattice, all semilinear order lines, 31 impossible twists and all frames passed.",flush=True)


def inequalities():
    exact=lambda x:QQ(Fraction(x))
    R=PolynomialRing(QQ,"x")
    x=R.gen()
    def positive(f,l,h):
        assert f(l)>0 and f(h)>0
        assert all(not l<=a<=h for a in f.roots(AA,multiplicities=False))
    a,b,c,d=map(exact,("2.925","14.38","90.51","839"))
    f=lambda y:y-a*y**3/6+b*y**5/120-exact("0.87")*c*y**7/5040+d*y**9/725760
    g=x-x**3/6+x**5/120-exact("0.87")*x**7/5040+x**9/725760
    t=sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(13))
    positive((g-t)//x**7,0,7)
    assert all(v>0 for v in (g(x+7)-1).list())
    positive(-(1-a*x*x/2+b*x**4/24-c*x**6/720+d*x**8/40320),exact("1.06"),exact("1.5"))
    positive(exact("0.60")-f(x),exact("1.5"),exact("1.94"))
    assert 1-exact("2.956")/6+exact("13.92")/120-exact("97.09")/5040>exact("0.60")
    assert a-exact("1.06")**2*b/6>0
    v=exact("1.94")/3
    assert exact("1.08")/(3*(v-v**3/6+v**5/120-v**7/5040))<exact("0.60")
    assert all(exact("1.08")**2*k*k/(9*2**k)<exact("0.60")**2 for k in range(1,5))
    print("Peak and tail inequalities passed by exact root isolation.")


def moments():
    # Independent interpolation using weight multiplicities alone together
    # with the denominator. Work directly in translated Dynkin coordinates.
    A=RootSystem("E7").ambient_space()
    w=A.fundamental_weights()
    W=WeylCharacterRing("E7",style="coroots")
    B=W.fundamental_weights()
    h=w[1]
    R=PolynomialRing(QQ,"t")
    t=R.gen()
    den=R.one()
    for v in A.positive_roots():
        s=h.scalar(v)/2
        den=(den*sum((s*t)**(2*j)/factorial(2*j+1) for j in range(6))).truncate(11)
    data=[]
    for i in range(8):
        x=tuple(1+int(i==j+1) for j in range(7))
        if not i:
            data.append((x,den))
            continue
        weights=W(B[i]).weight_multiplicities()
        m={}
        for v,c in weights.items():
            a=v.scalar(h)
            m[a]=m.get(a,0)+c
        assert all(m[-a]==c for a,c in m.items())
        P=sum(sum(c*a**(2*j) for a,c in m.items())*t**(2*j)/factorial(2*j)
              for j in range(6))/sum(m.values())
        data.append((x,R(den*P)))
    S=PolynomialRing(QQ,7,"x")
    X=vector(S.gens())
    Q=X*(CartanMatrix("E7").inverse()*X)
    linear=[sum(X[i]*r.scalar(w[i+1]) for i in range(7)) for r in A.positive_roots()]
    shifted=[a+2 for a in X]
    moments=[S.one()]
    ends=[None,None,("2.925","2.956"),("13.92","14.38"),("90.51","97.09"),("0","839")]
    for j in range(1,6):
        basis=[Q**j]+[Q**(j-k)*sum(l**(2*k) for l in linear) for k in range(3,j+1)]
        D=matrix(QQ,[[f(*x) for f in basis] for x,g in data])
        assert D.rank()==len(basis)
        c=D.solve_right(vector([g[2*j]*factorial(2*j) for x,g in data]))
        A0=sum(a*b for a,b in zip(c,basis))
        raw=A0(*shifted)-sum(comb(2*j,2*k)*moments[k]*den[2*(j-k)]*factorial(2*(j-k))
                             for k in range(j))
        moments.append(raw)
        if j==1:
            assert raw.constant_coefficient()==9 and all(v>0 for v in raw.coefficients())
            continue
        q=(moments[1]**j).dict()
        assert len(q)==comb(7+2*j,7)
        ratios=[raw[a]/b for a,b in q.items()]
        lo,hi=[QQ(Fraction(v)) for v in ends[j]]
        assert lo<=min(ratios)<=max(ratios)<=hi
        print(2*j,min(ratios),max(ratios),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    lattice()
    inequalities()
    moments()
