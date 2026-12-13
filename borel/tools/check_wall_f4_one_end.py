"""Finite step of the F4 single missing end proof."""
from sage.all import QQ, PolynomialRing, ZZ
from functools import lru_cache
from itertools import product
R=PolynomialRing(QQ,'x')
x=R.gen()
S=lambda d: R([1]*(d+1))
D=lambda f: x*f.derivative()


@lru_cache(None)
def curvature(n):
    f=S(n-1)
    return (f*D(D(f))-D(f)**2)//x


def curv(n,b,a,c):
    W=curvature(n)
    f=S(n-1)
    L=S(2)
    M=S(1)
    H=(D(f)-b*f)*L*M+2*a*f*D(L)*M+c*f*L*D(M)
    return W.gcd(H).degree()


def small(t,m,N,a):
    if N%2==0:return False
    z=R.cyclotomic_polynomial(t)
    L=S(m)
    G=L*L if m==1 else 1+x*x+x**4
    # multiply (5) by L^2*(x^(mN)-1)*a*(N-1)
    f=(x**(m*(N+1))-1)*L*a*(N-1)-(x**(m*N)-1)*(
        2*G*a*((N+1)**2-3)+2*(N+2)*(N-1)*L*L)
    return not f%z


def widths(short,u,v,w):
    if short:return 3*u+2*v+w,4*u+3*v+2*w
    return 2*u+3*v+2*w,3*u+4*v+2*w


def bounds(short,u,v,w):
    # short denotes B short. A paired long in this case.
    N,n,M=u+1,v+1,w+1
    i=(1 if u%2==0 else 0) if short else (2 if u%3==0 else 0)
    k=2*int(M%2==0)
    if not short:return i,2+2*int(n%2==0),k
    a=3*u+2*v+w
    b=8*u+6*v+3*w
    c=4*u+3*v+2*w
    j=2+2*int(n%2==0)+4*int(n%3==0)
    if n%3==0 and M%3==0:k+=4
    for t,h in zip(range(4,8),[2,4,2,6]):
        if n%t==0 and M%t and small(t,2,N,a):j+=2*h
    # at most six curvature zeros
    if any(a<=b for a,b in zip(widths(short,i,j+6,k),widths(short,u,v,w))):
        return i,j+6,k
    return i,j+curv(n,b,a,c),k


def cases(short):
    # crude bounds i<=2, j<=6+2+2+4+28=42, k<=6
    top=widths(short,2,42 if short else 4,6)
    assert all(any(x>=y for x,y in zip(widths(short,*v),top))
               for v in [(60,0,0),(0,55,0),(0,0,100)])
    for u in range(1,60):
        for v in range(1,55):
            for w in range(1,100):
                target=widths(short,u,v,w)
                if max(a-b for a,b in zip(target,top))>=0:break
                i,j,k=bounds(short,u,v,w)
                if max(a-b for a,b in zip(target,widths(short,i,j,k)))>=0:continue
                cand={q for q in product(range(i+1),range(j+1),range(k+1))
                      if all(a<b for a,b in zip(target,widths(short,*q)))}
                assert cand
                yield (u,v,w),cand


from check_wall_f4_middle import test


def verify(short,u,v,w,cand):
    left,d,e,right=(0,u,v,w) if short else (w,v,u,0)
    for p,c in [(1009,[2,3,7]),(1013,[5,11,13]),(1019,[7,13,53]),(1021,[37,43,9]),(1031,[41,17,72])]:
        for B in [not short,short]:
            if not cand:return
            bits=test(d,e,B,p,c,left,right,True)
            def keep(i,j,k):
                l,h,g,r=(0,i,j,k) if short else (k,j,i,0)
                deg=(6*l+10*h+6*g) if B else (9*h+8*g+5*r)
                return bits>>deg&1
            cand={q for q in cand if keep(*q)}
    return cand


def full(p,c):
    from sage.all import GF,matrix
    A=matrix(ZZ,[[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])
    b=[6,12,17,9]
    T=PolynomialRing(GF(p),'t')
    def jet(l):
        q={(0,0,0,0):1}
        todo=list(q)
        while todo:
            v=todo.pop()
            for i in range(4):
                w=list(v)
                w[i]+=l[i]+1-sum(A[i,k]*v[k] for k in range(4))
                w=tuple(w)
                if w not in q:
                    todo.append(w)
                    q[w]=-q[v]
                assert q[w]==-q[v]
        assert len(q)==1152
        n=max(sum(v) for v in q)
        m=[[[0]*(n+1) for _ in range(5)] for _ in range(5)]
        for v,k in q.items():
            for u,r in zip(c,v):
                k=k*pow(u,int(r),p)%p
            vv=v+(1,)
            for i in range(5):
                for j in range(5):
                    m[i][j][sum(v)]+=int(k*vv[i]*vv[j])
        return matrix(T,5,5,lambda i,j:T(m[i][j]))
    V=jet([0,1,1,1])
    D=jet([0]*4)
    f,r=V[4,4].quo_rem(D[4,4])
    assert not r
    g=[]
    for i in range(4):
        z,r=(V[i,4]-f*D[i,4]).quo_rem(D[4,4])
        assert not r
        g.append(z)
    def second(i,j):
        h,r=(V[i,j]-f*D[i,j]-g[i]*D[j,4]-g[j]*D[i,4]).quo_rem(D[4,4])
        assert not r
        return h-b[i]*g[j]-b[j]*g[i]+b[i]*b[j]*f
    J=matrix(T,4,4,second).det()
    J=J.shift(-int(J.valuation()))
    bits=1
    for fac,n in J.factor():
        for _ in range(n):
            bits |= bits << int(fac.degree())
    return [(bits>>(2*(3*15+k*8)))&1 for k in (1,2)]



if __name__=="__main__":
    for short in [False,True]:
        q=list(cases(short))
        counts=len(q),sum(len(c) for _,c in q)
        assert counts==((24,158) if short else (15,55))
        for t,c in q:
            tail=verify(short,*t,c)
            if tail:
                assert short and t==(1,1,1)
                assert tail<={(0,3,1),(0,3,2)}
    assert full(1021,[2,3,7,13])==[0,0]
    print("F4 one missing end, 39 weight triples and last full determinant passed.")

