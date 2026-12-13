"""Mixed orbital moment bounds and strict ordering of normalized peaks."""
from sage.all import QQ, CartanMatrix, PolynomialRing, matrix, vector
import audit_e7_axis_moments as e7
import audit_e8_axis_moments as e8
from check_e6_axis_moments import denominator_and_rows


def moments(n,y):
    if n==8:
        b,c=e8.coefficients(5)
        return [e8.e8.dot(c[j],e8.basis(j,y)) for j in range(1,6)]
    if n==7:
        c=e7.independent(5)
        return [e7.dot(c[j],e7.basis(j,y)) for j in range(1,6)]
    rows,roots,w=denominator_and_rows()
    X=vector(y+(y[2],y[0]))
    Q=X*(CartanMatrix("E6").inverse()*X)
    linears=[sum(X[i]*w[i+1].scalar(r) for i in range(6)) for r in roots]
    angular={k:sum(l**(2*k) for l in linears) for k in (3,4)}
    p=[]
    for j in range(1,6):
        basis=[Q**j]+[Q**(j-k)*angular[k] for k in (3,4) if k<=j]
        B=matrix(QQ,[[f(*v) for f in basis] for v,_ in rows])
        c=B.solve_right(vector([p[j] for _,p in rows]))
        p.append(sum(a*f for a,f in zip(c,basis)))
    return p


def ratios(n):
    r=4 if n==6 else n
    y=PolynomialRing(QQ,names=tuple('x%d'%j for j in range(r))).gens()
    C=CartanMatrix("E%d"%n)
    dirs=[C.row(j) for j in range(r)]
    if n==6:
        dirs=[(C.row(j)+C.row({0:5,2:4}.get(j,j)))[:4] for j in range(r)]
    p=moments(n,y)
    v=p[0]
    for j in range(2,6):
        lo,hi=[],[]
        for direction in dirs:
            deriv=lambda f: sum(d*f.derivative(x) for d,x in zip(direction,y))
            a=deriv(p[j-1]).dict()
            b=(j*(2*j-1)*v**(j-1)*deriv(v)).dict()
            assert set(a)<=set(b) and min(b.values())>0
            q=[a.get(k,0)/d for k,d in b.items()]
            lo.append(min(q))
            hi.append(max(q))
        print(n,j,min(lo),max(hi),float(min(lo)),float(max(hi)),flush=True)
        if j==2: assert min(lo)>=QQ(975)/1000
        if j==3: assert max(hi)<=QQ(293)/100
        if j==4: assert min(lo)>=QQ(1243)/100
        if j==5: assert max(hi)<=97


def estimates():
    from audit_e8_peak import positive,t,q
    from math import comb
    from itertools import product
    positive(q('.64')-(t-q('2.875')*t**3/6+q('14.65')*t**5/120
                       -q('81.32')*t**7/5040+873*t**9/362880),0,'1.08')
    A=PolynomialRing(QQ,names=('x','y','z'))
    x,y,z=A.gens()
    d=y/3
    r=(q(15)/16)**2+(1-(q(15)/16)**2)*z
    for block in range(4):
        s=q('1.08')*(x+block)/4
        w=s*s*(r+d)
        for D in (0,q('1.03')*d*s*s):
            L=2+D-(4+D)*q('.975')*w/2+(6+D)*q('2.93')*w**2/24
            L+=-(8+D)*q('12.43')*w**3/720+(10+D)*97*w**4/40320
            f=q('1.2')*(1-d*s*s/2)-s*L
            deg=f.degrees()
            co=f.dict()
            for j,n in enumerate(deg):
                nxt={}
                for a,v in co.items():
                    for k in range(a[j],n+1):
                        b=tuple(a[:j])+(k,)+tuple(a[j+1:])
                        nxt[b]=nxt.get(b,0)+v*comb(k,a[j])/comb(n,a[j])
                co=nxt
            assert all(co.get(k,0)>0 for k in product(*(range(n+1) for n in deg)))
    print("PASS compact height inequalities on the entire parameter box")


if __name__=='__main__':
    estimates()
    for n in (6,7,8):
        ratios(n)
