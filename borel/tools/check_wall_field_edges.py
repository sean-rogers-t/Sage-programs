"""Exact modular checks for universal gradient pencils and vertex Hessian gcd."""
from math import prod
from itertools import count
import random
import sympy as S
from check_wall_field_pencil import cartan_E,pos

P = 1000003
M = 23


def det(H):
    H=[row[:] for row in H]
    ans=1
    for j in range(len(H)):
        if not H[j][j]:
            a=next((a for a in range(j+1,len(H)) if H[a][j]),None)
            if a is None:
                return 0
            H[j],H[a]=H[a],H[j]
            ans=-ans
        ans=ans*H[j][j]%P
        inv=pow(H[j][j],-1,P)
        for k in range(j+1,len(H)):
            v=H[k][j]*inv%P
            H[k][j+1:]=[(a-v*b)%P for a,b in zip(H[k][j+1:],H[j][j+1:])]
    return ans


def prepare(A,R,v):
    """v in fundamental coordinates, return vertex and active roots in simple coordinates."""
    w=tuple(int(a.p)*pow(int(a.q),-1,P)%P for a in A.inv()*v)
    B=[]
    for b in R:
        c=(v.T*b)[0]
        if c:
            B.append(tuple(int(a)*int(S.sign(c)) for a in b))
    return w,B


def hess(data,x):
    w,B=data
    r=len(w)
    g=[M*a%P for a in w]
    H=[[0]*r for _ in w]
    den=1
    clear=1
    for b in B:
        u=prod(pow(a,e,P) for a,e in zip(x,b))%P
        if u==1:
            return None
        den=den*(1-u)%P
        if b[0]<0:
            # x_0^{-b_0} times 1-u clears negative exponent.
            clear=clear*pow(x[0],-b[0],P)%P
        v=u*pow(1-u,-1,P)%P
        t=v*(1+v)%P
        for j,a in enumerate(b):
            if a:
                g[j]=(g[j]-a*v)%P
                for k,c in enumerate(b):
                    H[j][k]=(H[j][k]+a*c*t)%P
    for j in range(r):
        for k in range(r):
            H[j][k]=(H[j][k]+g[j]*g[k])%P
    return H,(den*clear)**2%P,g


def interpolate(samples):
    """Incremental Newton interpolation in increasing powers."""
    ans=[]
    f=[1]
    def val(a,x):
        v=0
        for y in reversed(a):
            v=(v*x+y)%P
        return v
    for x,y in samples:
        c=(y-val(ans,x))*pow(val(f,x),-1,P)%P
        ans=[(u+c*v)%P for u,v in zip(ans+[0],f)]
        f=[(u-x*v)%P for u,v in zip([0]+f,f+[0])]
    return S.Poly.from_list(ans[::-1], S.Symbol("z"),modulus=P)


def pencil(A,R,i):
    r=A.rows
    v=S.eye(r)[:,i]
    e,f=[prepare(A,R,u) for u in (v,v-A[:,i])]
    rng=random.Random(9000+100*r+i)
    first=None
    odd=None
    for t in count():
        assert t<300
        x=[rng.randrange(1,P) for _ in v]
        a,b=hess(e,x),hess(f,x)
        if a is None or b is None:
            continue
        H=a[0]
        K=b[0]
        def lin(z):
            return [[(u+z*v)%P for u,v in zip(h,k)] for h,k in zip(H,K)]
        g=interpolate((z,det(lin(z))) for z in range(r+1))
        if g.degree()!=r or not g.eval(0):
            continue
        disc=int(g.discriminant())
        if not disc:
            continue
        if first is None and g.is_irreducible:
            # Angular gradients are independent, as are their inverse-Hessian
            # transforms. Cramer's rule keeps the check in the prime field.
            def solve(T,y):
                return [det([u[:j]+[a]+u[j+1:] for u,a in zip(T,y)])
                        for j in range(r)]
            def independent(y,z):
                return any((a*d-b*c)%P for a,b in zip(y,z) for c,d in zip(y,z))
            assert independent(a[2],b[2])
            assert independent(solve(H,a[2]),solve(K,b[2]))
            first=t
        # An r-cycle has sign (-1)^(r-1).
        if pow(disc,(P-1)//2,P)==((-1)**r)%P:
            odd=t
        if first is not None and odd is not None:
            return first,odd


def gcd(A,R,i):
    r=A.rows
    v=S.eye(r)[:,i]
    if i==0:
        v-=A[:,i]
    x=[2,3,5,7,11,13,17,19][1:r]
    old=None
    j=next(j for j in range(1,r) if v[j])
    for w in (v,v-v[j]*A[:,j]):
        data=prepare(A,R,w)
        B=data[1]
        d=2*sum(abs(b[0]) for b in B)
        assert S.Matrix([b for b in B if b[0]==0]).rank()==r-1
        assert (A.inv()*w)[0]!=0
        a=[]
        for u in count(2):
            res=hess(data,[u,*x])
            if res is not None:
                H,c,_=res
                a.append((u,c*det(H)%P))
                if len(a)==d+1:
                    break
        g=interpolate(a)
        assert g.degree()==d and g.eval(0)
        old=g if old is None else old.gcd(g)
    return old.degree()


if __name__=="__main__":
    assert S.isprime(P)
    for r in [6,7,8]:
        A=cartan_E(r)
        R=pos(A)
        for i in range(r):
            pair=pencil(A,R,i)
            assert gcd(A,R,i)==0
            print(f"E{r} node {i+1}, irreducible and opposite parity trials {pair}, gcd 1",flush=True)

