"""Adjacent chord certificates."""
from itertools import combinations
from random import Random
import warnings
import sympy as S
from sympy.utilities.exceptions import SymPyDeprecationWarning
from check_wall_field_two import radicals
from check_wall_field_pencil import cartan_E

p = 257


def det(A):
    A = [[x%p for x in row] for row in A]
    d=1
    for j,row in enumerate(A):
        if not row[j]:
            k=next((k for k in range(j+1,len(A)) if A[k][j]),None)
            if k is None:
                return 0
            A[j],A[k]=A[k],A[j]
            row=A[j]
            d=-d
        d=d*row[j]%p
        u=pow(row[j],-1,p)
        for a in A[j+1:]:
            t=u*a[j]%p
            if t:a[j:]=[(v-t*w)%p for v,w in zip(a[j:],row[j:])]
    return d


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))%p


def combine(A,z,B):
    return [[(a+z*b)%p for a,b in zip(u,v)] for u,v in zip(A,B)]


def moment(B,y):
    W=[]
    for b in B:
        u=pow(dot(b,y),-1,p)
        W.append([u*t%p for t in b])
    cols=list(zip(*W))
    g=[-sum(c)%p for c in cols]
    H=[[(a*b+dot(u,v))%p for v,b in zip(cols,g)] for u,a in zip(cols,g)]
    return W,g,H


def kernel(A):
    n=len(A)
    assert det(A)==0
    for j in range(n):
        v=[(-1)**(j+k)*det([row[:k]+row[k+1:] for row in A[:j]+A[j+1:]])
           for k in range(n)]
        if any(v):return v
    return None


def cubic(W,n):
    l=[dot(n,w) for w in W]
    a=sum(l)
    return -(a**3+3*a*sum(t*t for t in l)+2*sum(t**3 for t in l))%p


def poly(A,B):
    n=len(A)
    z=S.Symbol("z")
    # Newton interpolation in falling factorials.
    vals=[det(combine(A,j,B)) for j in range(n+1)]
    m=S.Poly(1,z,modulus=p)
    f=S.Poly(0,z,modulus=p)
    for j in range(n+1):
        f=f.add(m.mul_ground(vals[0]))
        m=(m*S.Poly(z-j,z,modulus=p)).mul_ground(pow(j+1,-1,p))
        vals=[(b-a)%p for a,b in zip(vals,vals[1:])]
    assert f.get_modulus()==p
    assert all((int(f.eval(j))-det(combine(A,j,B)))%p==0 for j in (0,1,n+1))
    return f


def find(A,i,j,k):
    B=[]
    for word in [[i],[i,j]]:
        v=radicals(A,i,j,word)
        assert tuple(int(q==k) for q in range(A.rows)) in v
        B.append([b[:k]+b[k+1:] for b in v if not(sum(b)==1 and b[k])])
    J=j-int(j>k)
    return test(B,[[int(q==J) for q in range(A.rows-1)]],1000*A.rows+100*i+10*j+k)


def test(B,shifts,seed,limit=18000):
    found={}
    rng=Random(seed)
    r=len(shifts[0])
    crossings=[]
    for trial in range(limit):
        y=[rng.randrange(1,p) for _ in range(r)]
        try:
            (W,g,H),(V,h,K)=[moment(b,y) for b in B]
        except ValueError:
            continue
        d,e=det(H),det(K)
        if not d and e and "zero" not in found:
            n=kernel(H)
            if n and dot(n,[dot(n,row) for row in K]) and cubic(W,n):
                found["zero"]=trial
        if not d or not e:continue
        T=combine(H,-1,K)
        if not det(T) and len(crossings)<len(shifts):
            n=kernel(T)
            if n and dot(n,[dot(n,row) for row in K]) and (cubic(W,n)-cubic(V,n))%p:
                u=[a+dot(g,n)*b for a,b in zip(n,y)]
                row=[dot(w,u) for w in shifts]
                if any(row) and (not crossings or det(crossings+[row])):
                    crossings.append(row)
                    found.setdefault("cross",[]).append(trial)
        if all(key in found for key in ("r","r-1","swap","cube")):
            if len(found)==6 and len(crossings)==len(shifts):break
            continue
        f=poly(H,K)
        if not f.is_sqf or not f.eval(-1): continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SymPyDeprecationWarning)
            fac=f.factor_list()[1]
        typ=sorted(t.degree() for t,e in fac)
        if typ==[r]:
            found["r"]=trial
        if typ==[1,r-1]:
            found["r-1"]=trial
            z=-int(next(t.monic().nth(0) for t,e in fac if t.degree()==1))
            n=kernel(combine(H,z,K))
            if (cubic(W,n)+z*cubic(V,n))%p:
                found["cube"]=trial
        if [x for x in typ if not x%2]==[2]:
            found["swap"]=trial
    if len(crossings)!=len(shifts):
        found.pop("cross",None)
    return found


if __name__=="__main__":
    import sys
    assert S.isprime(p)
    for r in map(int,sys.argv[1:] or [6,7,8]):
        A=cartan_E(r)
        for i,j in combinations(range(r),2):
            if A[i,j]!=-1:continue
            choices=[(a,b,k) for a,b in [(i,j),(j,i)] for k in range(r) if k!=b and A[a,k]==-1]
            for a,b,k in choices:
                ans=find(A,a,b,k)
                print(r,a+1,b+1,k+1,ans,flush=True)
                if len(ans)==6:break
            assert len(ans)==6

