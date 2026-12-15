"""F4 phase rectangles and chords, exact certificates."""
import sympy as S
import warnings
from functools import reduce
from math import prod
from check_wall_geometry import diagram,refl
from check_wall_homogeneous import rootset
from check_wall_field_chord import p, moment, det, dot, combine, poly, test, kernel, cubic

A=diagram("F4")
R=sorted(b for b in rootset(A) if min(b)>=0)
assert len(R)==24

def act(u,word):
    for i in word:
        u=refl(u,A,i)
    return u

def B(I,word):
    return [act(b,word) for b in R if any(b[i] for i in I)]

def mirror(I,i,j,k):
    def cut(u):return u[:k]+u[k+1:]
    e=tuple(int(a==k) for a in range(4))
    Bs=[]
    for word in [[i],[i,j]]:
        b=B(I,word)
        assert e in b or tuple(-x for x in e) in b
        Bs.append([cut(u) for u in b if any(cut(u))])
        assert len(Bs[-1])+1==len(b)
    return Bs,[cut([int(a==j) for a in range(4)])]

def jets(I,words,y):
    tau=S.Matrix(A).inv()[:,list(I)]
    T=[[list(map(int,act(list(tau[:,j]),w))) for j in range(2)] for w in words]
    J=[]
    for w,t in zip(words,T):
        H=moment(B(I,w),y)[2]
        assert det(H)
        V=S.Matrix(H).inv().applyfunc(lambda x:int(x.p)*pow(int(x.q),-1,p)%p)
        J.append(V*S.Matrix(t).T)
    assert any(det((j-J[0]).row_join(S.Matrix(y))[list(rows),:].tolist())
               for j in J[1:] for rows in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)])
    return T


def rect(I,y):
    i,j=I
    words=[[],[i],[j],[i,j]]
    bs=[B(I,w) for w in words]
    a=[pow(prod(dot(b,y) for b in b0),-1,p) for b0 in bs]
    moments=[moment(b0,y) for b0 in bs]
    M=[S.Matrix(H)*c for (_,_,H),c in zip(moments,a)]
    x,z=S.symbols("x z")
    f=S.Poly((M[0]+x*M[1]+z*M[2]+x*z*M[3]).applyfunc(lambda t:S.Poly(t,x,z,modulus=p).as_expr()).det(),x,z,modulus=p)
    for u in (x,z):
        edge=f.eval(u,0)
        assert edge.degree()==4 and edge.nth(0)
        assert any(e==1 for t,e in edge.factor_list()[1])
    assert f.nth(4,4)
    T=jets(I,words,y)
    h=f
    if I!=(0,3):
        assert (a[0]*a[3]-a[1]*a[2])%p
        g=S.Poly(a[0]+x*a[1]+z*a[2]+x*z*a[3],x,z,modulus=p)
        h=f.exquo(g)
        rows=[]
        for l,e in S.Poly(S.resultant(g.as_expr(),h.as_expr(),z),x,modulus=p).factor_list()[1]:
            if e!=1 or l.degree()!=1:continue
            X=-int(l.monic().nth(0))%p
            u=g.eval(x,X)
            if u.degree()!=1 or not X:continue
            Z=-int(u.monic().nth(0))%p
            if not Z or h.eval({x:X,z:Z}):continue
            if not int(g.diff(x).eval({x:X,z:Z})*h.diff(z).eval({x:X,z:Z})-
                       g.diff(z).eval({x:X,z:Z})*h.diff(x).eval({x:X,z:Z}))%p:continue
            V=[1,X,Z,X*Z]
            n=kernel(sum((v*m for m,v in zip(M,V)),S.zeros(4)).tolist())
            if not n:continue
            rows.append([sum(c*v*dot(n,t[k])*dot(n,b) for c,v,t,(_,b,_) in zip(a,V,T,moments))%p for k in range(2)])
        assert any(det([u,v]) for u in rows for v in rows)
    assert reduce(lambda a,b:a.gcd(b),[S.Poly(h.as_expr().coeff(z,j),x,modulus=p) for j in range(5)]).degree()==0
    irr=good=smooth=False
    for c in range(1,95):
        g=h.eval(x,c)
        if g.degree()!=h.degree(z) or not g.is_sqf: continue
        fac=g.factor_list()[1]
        irr |= len(fac)==1
        for t,e in fac:
            if t.degree()!=1:continue
            d=-int(t.monic().nth(0))
            if not d:continue
            smooth=True
            values=[a[0],a[1]*c,a[2]*d,a[3]*c*d]
            n=kernel(sum((m*s for m,s in zip(M,[1,c,d,c*d])),S.zeros(4)).tolist())
            if n and f.diff(z).eval({x:c,z:d}) and sum(cubic(W,n)*v for v,(W,_,_) in zip(values,moments))%p:
                good=True
        if irr and good and smooth:break
    assert irr and smooth and good,(irr,smooth,good)
    print("rectangle",I,flush=True)


if __name__=="__main__":
    warnings.simplefilter("ignore",category=DeprecationWarning)
    for I,y in [((0,3),[2,3,5,7]),((0,2),[183,15,118,16]),((1,3),[50,141,178,1])]:
        rect(I,y)
