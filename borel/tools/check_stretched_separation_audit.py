"""Independent transfer, angular and compact parity checks.

Run from borel with PYTHONPATH=src:tools and Sage. No network or cached data.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial

from sage.all import (
    AA, CartanMatrix, PolynomialRing, QQ, RootSystem,
    WeylGroup, matrix, prod, vector,
)


def compact():
    exact=lambda t:QQ(Fraction(t))
    # Check uniform even-moment bounds for the compact E8 argument. Rebuild
    # invariant interpolation using only the zero and adjoint inputs.
    C = CartanMatrix("E8")
    M = C.inverse()
    A = RootSystem("E8").ambient_space()
    rr = list(A.positive_roots())
    assert len(rr)==120 and all(int(2*r.to_vector()[7])>=0 for r in rr)
    O = PolynomialRing(QQ,8,"x")
    X = vector(O.gens())
    Q = X*(M*X)
    # Use fundamental-weight pairings, independently of root enumeration
    # in any previous moment checker.
    w = A.fundamental_weights()
    S8 = sum(sum(X[i]*r.scalar(w[i+1]) for i in range(8))**8 for r in rr)
    q4 = (Q**4).dict()
    assert set(S8.dict()) <= set(q4) and all(c>0 for c in q4.values())
    values = [S8[e]/q for e,q in q4.items()]
    lo,hi = min(values),max(values)
    assert (lo,hi)==(QQ(57)/4,QQ(39)/2)
    assert min(sum(row) for row in M)==29 and min(M.diagonal())>=2
    assert all(t>0 for row in M for t in row)
    rho=(1,)*8
    adj=(1,)*7+(2,)
    assert Q(*rho)==620
    x=[int(2*r.to_vector()[7]) for r in rr]
    R=PolynomialRing(QQ,"z")
    z=R.gen()
    den=R.one()
    for a in x:
        den=(den*sum((QQ(a)/2*z)**(2*j)/factorial(2*j+1)
                     for j in range(6))).truncate(12)
    raw=[QQ(1)]+[QQ(2*sum(a**(2*j) for a in x))/248 for j in range(1,6)]
    adj_series=den*sum(m*z**(2*j)/factorial(2*j) for j,m in enumerate(raw))
    b=[den[2*j]*factorial(2*j) for j in range(6)]

    def verify_positive(f,left,right):
        f=R(f)
        assert f(left)>0 and f(right)>0
        assert all(not (left<u<right) for u in f.roots(AA,multiplicities=False))

    ends=[]
    for u in [lo,hi]:
        P=[R.one()]
        for j in range(1,6):
            a=b[j]/Q(*rho)**j
            d=adj_series[2*j]*factorial(2*j)/Q(*adj)**j
            if j<4:
                assert a==d
                c=a
            else:
                ua=S8(*rho)/Q(*rho)**4
                ud=S8(*adj)/Q(*adj)**4
                c=a+(d-a)*(u-ua)/(ud-ua)
            p=c*(62*(1+z))**j-sum(
                comb(2*j,2*k)*P[k]*b[j-k]*(z/10)**(j-k) for k in range(j))
            P.append(p)
        ends.append(P)
    # Split off the single smallest translated weight, evaluated exactly.
    special=[R.one()]
    for j in range(1,6):
        special.append(R((2**(2*j)*b[j]-sum(
            comb(2*j,2*k)*special[k]*30**k*b[j-k] for k in range(j)))/30**j))
    for P in ends+[special]:
        assert P[1]==1
        for j,l,h in [(2,"2.959","2.977"),(3,"14.40","14.65"),
                      (4,"96.89","100.10"),(5,"0","873")]:
            right=QQ(620)/(4*620+4*29+2-620)
            verify_positive(P[j]-exact(l),0,right)
            verify_positive(exact(h)-P[j],0,right)
    # Axis maximum and tails, by exact real roots instead of Bernstein.
    a,b,c,d = map(exact,("2.959","14.65","96.89","873"))
    verify_positive(-(1-a*z**2/2+b*z**4/24-c*z**6/720+d*z**8/40320),
                    exact("1.06"),exact("1.5"))
    verify_positive(exact("0.60")-(z-a*z**3/6+b*z**5/120-c*z**7/5040+d*z**9/362880),
                    exact("1.5"),exact("1.88"))
    verify_positive(exact("1.08")-z*z/3+z**4/30-z**6/840,0,exact("2.5"))
    assert 1-exact("2.977")/6+exact("14.40")/120-exact("100.10")/5040>exact("0.60")
    assert a-exact("1.06")**2*b/6>0
    assert exact("1.08")/(exact("1.88")-exact("1.88")**3/180)<exact("0.60")
    print("Independent compact E8 moment and analytic inequalities passed.",flush=True)


def weights(typ,highest):
    A=CartanMatrix(typ)
    d={tuple(highest):1}
    for i in WeylGroup(typ).long_element().reduced_word():
        j=int(i)-1
        r=list(map(int,A.column(j)))
        out=Counter()
        for v,b in d.items():
            for k in range(min(0,v[j]+1),max(0,v[j]+1)):
                out[tuple(x-k*y for x,y in zip(v,r))]+=b if v[j]>=0 else -b
        d={v:b for v,b in out.items() if b}
    assert min(d.values())>0
    return d


def strings():
    # Compare full weight dictionaries, including dual stretches. The
    # transformed simple roots have lengths prescribed by m_i.
    for typ in ["B3","C3"]:
        A=CartanMatrix(typ)
        V=RootSystem(typ).ambient_space()
        w=V.fundamental_weights()
        roots=V.simple_roots()
        short=[int(roots[i+1].scalar(roots[i+1])<max(
            r.scalar(r) for r in roots.values())) for i in range(3)]
        for dual in (False,True):
            m=[2*(1+s*dual) for s in short]
            other=({"B3":"C3","C3":"B3"}[typ] if dual else typ)
            for j in range(3):
                nu=[int(i==j) for i in range(3)]
                top=[a*(1+b)-1 for a,b in zip(m,nu)]
                base=weights(other,nu)
                d=Counter({tuple(a*(1+b)-1 for a,b in zip(m,v)):c
                           for v,c in base.items()})
                for r in V.positive_roots():
                    p=2+2*int(dual and r.scalar(r)<max(
                        t.scalar(t) for t in roots.values()))
                    v0=[int(2*r.scalar(roots[i+1])/roots[i+1].scalar(roots[i+1]))
                        for i in range(3)]
                    new=Counter()
                    for v,b in d.items():
                        for k in range(p):
                            new[tuple(x-k*y for x,y in zip(v,v0))]+=b
                    d=new
                assert d==weights(typ,top)
                # Verify the first-lowering vertex kernel and cubic
                # directly in the source simple-root frame.
                a=A.inverse()*vector(top)
                H=sum(a)
                b=vector([a[1],a[2],-a[1]*(a[0]+a[2])/a[2]])
                assert a*b==0 and all(b)
                x=[a[i]/((H-1)*b[i]) for i in range(3)]
                acc=vector(a)
                cubic=0
                for i in range(3):
                    v=tuple(t-u for t,u in zip(top,A.column(i)))
                    assert d[v]==1
                    c=A.inverse()*vector(v)
                    acc+=x[i]*(c*b)*c
                    cubic+=x[i]*(c*b)**3
                assert not acc and cubic and cubic==-sum(a[i]*b[i]**2 for i in range(3))/(H-1)
    print("Direct ordinary and dual stretch Laurent identities and vertex cubic passed.")


def diagrams():
    # Enumerate every proper connected induced subdiagram. Detect trivalent
    # arms directly, recording the actual mark for the exceptional D7 gap.
    found=Counter()
    for n in (6,7,8):
        A=CartanMatrix("E"+str(n))
        for k in range(1,n):
            for J in combinations(range(n),k):
                if 3 not in J:
                    continue
                N={j:[i for i in J if A[i,j]<0] for j in J}
                if len(N[3])!=3 or sum(map(len,N.values()))!=2*(k-1):
                    continue
                arms=[]
                for u in N[3]:
                    path=[3,u]
                    while len(N[path[-1]])==2:
                        path.append(next(i for i in N[path[-1]] if i!=path[-2]))
                    arms.append(path[1:])
                sizes=sorted(map(len,arms))
                if sizes[1]==2:
                    assert k in (6,7) and J==tuple(range(k))
                    found["E",n,k]+=1
                else:
                    assert sizes[:2]==[1,1] and k<=7
                    if k>=6:
                        assert sorted(L[0]+1 for L in arms if len(L)==1)==[2,3]
                        if k==7:
                            assert max(arms,key=len)[0]+1==5
                        found["D",n,k]+=1
    assert found==Counter({("D",7,6):1,("E",7,6):1,
                           ("D",8,6):1,("D",8,7):1,("E",8,6):1,("E",8,7):1})
    from check_signed_column_recursion import cores
    assert [c for c in cores("D",3,6) if c[3]]==[(1,1,(2,2),2,2)]
    # The first nonzero curvature of the D6 spin-product correction at
    # balanced pins also follows from subtracting exterior five.
    R=PolynomialRing(QQ,"z")
    z=R.gen()
    assert (2*z*(1+z)**2*(1-z*z)**4)[5]==4
    print("All exceptional D/E subdiagram positions and lower D7 cores passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    diagrams()
    strings()
    compact()
