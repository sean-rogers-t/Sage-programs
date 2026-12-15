"""Independent finite controls for the sign equations via Freudenthal's formula.

Use ordinary Python and SymPy. Work over the integers for multiplicities
and over a finite field for the comparison of leading log Hessians.
"""
from functools import lru_cache
from itertools import permutations
from math import comb
import sympy as S
from check_f4_mixed_upper_sign import h, hook, plus, scale

p = 1009


def freudenthal(k, d, N, bound, *, lam=None, charged=1):
    m=2//k
    C = [[2,-1,0,0],[-1,2,-m,0],[0,-k,2,-1],[0,0,-1,2]]
    lengths=(k,k,m,m)
    if lam is None:
        lam=(d,N-1,0,0)
    shifted=tuple(v+1 for v in lam)
    a,b=map(int,list(S.Matrix(C).inv()*S.Matrix(lam))[:2])
    @lru_cache(None)
    def cartan(x):
        return tuple(sum(c*t for c,t in zip(row,x)) for row in C)
    def dot(x,y):
        return sum(a*b*c for a,b,c in zip(x,y,lengths))
    roots={tuple(int(i==j) for i in range(4)) for j in range(4)}
    todo=list(roots)
    while todo:
        r=todo.pop()
        for i,u in enumerate(cartan(r)):
            v=r[:i]+(r[i]-u,)+r[i+1:]
            if min(v)>=0 and v not in roots:
                roots.add(v)
                todo.append(v)
    assert len(roots)==24
    answer={(0,0,0,0):1}
    layer=set(answer)
    while layer:
        new={x[:i]+(x[i]+1,)+x[i+1:] for x in layer for i in range(4)
             if i!=charged or x[charged]<bound}
        layer=set()
        for x in new:
            den=2*dot(x,shifted)-dot(x,cartan(x))
            if den<=0:
                continue
            num=0
            for r in roots:
                y=tuple(u-v for u,v in zip(x,r))
                while min(y)>=0:
                    if y in answer:
                        num+=2*(dot(r,lam)-dot(r,cartan(y)))*answer[y]
                    y=tuple(u-v for u,v in zip(y,r))
            assert num>=0 and num%den==0
            if num:
                answer[x]=num//den
                layer.add(x)
    return a,b,answer


def det2(A):
    return (A[0][0]*A[1][1]-A[1][0]*A[0][1])%p


def control(k,d,N):
    n=d+1
    m=2//k
    delayed=not N%2
    s=N+m*delayed
    forced=d%2 and k==1 and delayed
    higher=not d%2 and k==1 and N==2
    e0=[(1,4 if not d%2 else 6)]
    if d%2 and s>3 and not forced:
        e0.append((s-2,2*s))
    if higher:
        e0.append((3,6))
    a,b,W=freudenthal(k,d,N,max(j for i,j in e0))

    def value(X,Y,w,e,nmax):
        Z=pow(X*Y,-1,p)
        def angular(i,j,l):
            return pow(X,i,p)*pow(Y,j,p)*pow(Z,l,p)%p
        def jet(A):
            g=[0,0]
            H=[[0,0],[0,0]]
            for (i,j,l),coef in A.items():
                v=[i-l,j-l]
                c=int(coef)*angular(i,j,l)
                for r in range(2):
                    g[r]+=c*v[r]
                    for t in range(2):
                        H[r][t]+=c*v[r]*v[t]
            return g,H
        # x = -(1+w y^e), with log derivatives performed before substitution.
        H=[[[0]*(nmax+1) for _ in range(4)] for _ in range(4)]
        for (i,j,l,r),multiplicity in W.items():
            A=k*j-l
            B=l-r
            v=(i-a,j-b,A-r,B-r)
            u=angular(A,B,r)*multiplicity*(-1)**i
            for step in range(1+min(i,(nmax-j)//e)):
                c=u*comb(i,step)*pow(w,step,p)%p
                for row in range(4):
                    for col in range(4):
                        H[row][col][j+e*step]+=c*v[row]*v[col]
        J=[0]*(nmax+1)
        for perm in permutations(range(4)):
            sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
            product=[sign]+[0]*nmax
            for row,col in enumerate(perm):
                f=H[row][col]
                product=[sum(f[j]*product[i-j] for j in range(i+1))%p for i in range(nmax+1)]
            J=[(x+y)%p for x,y in zip(J,product)]
        assert not any(J[:-1]),(k,d,N,e,J)
        g,L=jet(h(k))
        _,C=jet(h(2*k) if k==1 else plus(h(4),scale(hook(4),-1)))
        _,R=jet(h(2*k))
        if d%2:
            beta=n*pow(2,-1,p)%p
            pivot=-b*b*beta*beta
            _,P=jet(h(k*N) if not delayed else hook(k*s))
            M=[[(int(e==1)*beta*w*w*L[i][j]
                 -w*(beta*C[i][j]-int(N==2)*(beta+1)*R[i][j])
                 +int(not forced and s==nmax//2)*(-1)**(1+delayed)*P[i][j])%p
                for j in range(2)] for i in range(2)]
            pred=det2(M)
        else:
            cc=4*pow(d*(d+2),-1,p)%p
            pivot=b*b*pow(cc,-1,p)
            if e==1:
                M=[[(-w*L[i][j]+C[i][j]-int(N==2)*R[i][j]-cc*g[i]*g[j])%p
                    for j in range(2)] for i in range(2)]
                pred=det2(M)
            else:
                assert higher and e==3
                _,Q=jet({tuple(-t for t in z):1 for z in h(2)})
                v=(g[1],-g[0])
                pred=-cc*sum(v[i]*v[j]*(Q[i][j]-w*L[i][j]) for i in range(2) for j in range(2))
        assert (J[-1]-pivot*pred)%p==0,(k,d,N,e,J[-1],pivot*pred%p)
    for e,nmax in e0:
        for X,Y,w in [(2,3,5),(19,23,41)]:
            value(X,Y,w,e,nmax)
    print('Matched k,d,N =',k,d,N,'scales',e0,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k in (1,2):
        for d,N in [(2,2),(2,3),(1,2),(1,3),(1,4),(1,5),(3,2)]:
            control(k,d,N)
