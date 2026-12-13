"""Exact rank-three face divisibility test and curvature identity in F4."""
from sage.all import GF, PolynomialRing, ZZ, matrix, QQ
from functools import lru_cache

@lru_cache(None)
def char(d,e,B,left=0,right=0):
    R=PolynomialRing(ZZ,names=('u','v','w'))
    A=[[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]]
    I=range(3) if B else range(1,4)
    a=[left,d,e,right]
    def alt(l):
        q={(0,0,0):1}
        todo=list(q)
        while todo:
            v=todo.pop()
            for j,i in enumerate(I):
                w=list(v)
                w[j]+=l[i]+1-sum(A[i][k]*s for k,s in zip(I,v))
                w=tuple(w)
                if w not in q:
                    todo.append(w)
                    q[w]=-q[v]
                assert q[w]==-q[v]
        assert len(q)==48
        return R(q)
    f,r=alt(a).quo_rem(alt([0]*4))
    assert not r and f[0,0,0]==1 and min(f.coefficients())==1
    return f.dict()


def test(d,e,B,p,c,left=0,right=0,raw=False):
    R=PolynomialRing(GF(p),'t')
    S=R.base_ring()
    h=[S(j) for j in c]
    f=char(d,e,B,left,right)
    n=max(sum(v) for v in f)
    m=[[[S.zero()]*(n+1) for _ in range(4)] for _ in range(4)]
    for v,k in f.items():
        a=k*h[0]**v[0]*h[1]**v[1]*h[2]**v[2]
        g=sum(v)
        b=(1,)+tuple(v)
        for i in range(4):
            for j in range(4):
                m[i][j][g]+=a*b[i]*b[j]
    G=matrix(R,4,4,lambda i,j:R(m[i][j])).det()
    G=G.shift(-int(G.valuation()))
    bits=1
    for fac,n in G.factor():
        for _ in range(n):
            bits |= bits << int(fac.degree())
    if raw:return bits
    return lambda i,j:(bits >> ((10*i+6*j) if B else (9*i+8*j)))&1


def curvature():
    R=PolynomialRing(QQ,names=('v','n','b'))
    v,n,b=R.gens()
    x=(1-n*v)/(v*v-n*v)
    Y=v+1/v
    delta=((n*v-1)/(v+1)-b+b*(1/(v+1)-1)
           +(3*b-n+1)*(x+2*x*x)/(2*(1+x+x*x)))
    a=2*n-4*b
    c=9*b*n-6*b-5*n*n+n-2
    e=(-3*n*n+12*n+1)*b+3*n**3-n*n+3*n-1
    den=2*(v+1)*(3*n*n*v*v-3*n*v**3-3*n*v+v**4+v*v+1)
    assert delta*den==(v-1)*v*v*(a*Y*Y+c*Y+e)
    assert min((c*c-4*a*e)(v,n+2,b+3*(n+2)+1).coefficients())>0
    for j,y,k in [(3,4,30),(5,7,63)]:
        assert (a*y*y+c*y+e)(v,j,b)==k*b


def main():
    cases=0
    for d in range(1,5):
        for e in range(1,7):
            choices={(i,j) for i in range(3+(d if d==1 else 0))
                     for j in range(5+e)
                     if 3*i+2*j>3*d+2*e and 4*i+3*j>4*d+3*e}
            if not choices:continue
            cases+=1
            for p,c in [(1009,[2,3,7]),(1013,[5,11,13]),(1019,[7,13,53]),(1021,[37,43,9]),(1031,[41,17,72])]:
                for B in (True,False):
                    if not choices:break
                    keep=test(d,e,B,p,c)
                    choices={(i,j) for i,j in choices if keep(i,j)}
            assert not choices, (d,e,choices)
    assert cases==24
    curvature()
    print("F4 middle face, 24 exclusions and curvature identities passed.")


if __name__=="__main__":
    main()


