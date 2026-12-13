"""Independent growing node pairs, homogeneous phase triangles."""
from functools import lru_cache
from itertools import combinations
import random
import warnings
import sympy as S
from sympy.utilities.exceptions import SymPyDeprecationWarning
from check_wall_field_pencil import cartan_E,pos
from check_wall_field_edges import det,interpolate,P


def path(A,i,j):
    q=[[i]]
    while q:
        p=q.pop()
        if p[-1]==j:
            return p
        q.extend(p+[k] for k in range(A.rows) if A[p[-1],k]==-1 and k not in p)


def triangle(A,i,j):
    p=path(A,i,j)
    swap=p+p[-2::-1]
    return [[],[i],swap]


@lru_cache(None)
def roots(r):
    return [tuple(map(int,b)) for b in pos(cartan_E(r))]


def radicals(A,i,j,word):
    v=S.eye(A.rows)[:,i]+S.eye(A.rows)[:,j]
    for k in word:
        v-=v[k]*A[:,k]
    v=tuple(map(int,v))
    return [b for b in roots(A.rows) if sum(a*c for a,c in zip(b,v))]


def hom(R,y):
    r=len(y)
    G=[0]*r
    H=[[0]*r for _ in G]
    for b in R:
        s=pow(sum(a*c for a,c in zip(b,y)),-1,P)
        B=[q*s%P for q in b]
        for j,a in enumerate(B):
            if a:
                G[j]=(G[j]+a)%P
                for k,c in enumerate(B):
                    H[j][k]=(H[j][k]+a*c)%P
    return [[(h+G[j]*G[k])%P for k,h in enumerate(row)] for j,row in enumerate(H)]


def check_shift(A,i,j,words,y,mat):
    T=A.inv()[:,[i,j]]
    values=[]
    for word,H in zip(words,mat):
        W=T.copy()
        for k in word:
            W[k,:]-=(A[k,:]*W)
        B=W.applyfunc(lambda x:int(x.p)*pow(int(x.q),-1,P)%P)
        values.append(S.Matrix(H).inv_mod(P)*B)
    D=S.Matrix.vstack(values[1]-values[0],values[2]-values[0])
    E=D.row_join(S.diag(S.Matrix(y),S.Matrix(y)))
    return any(det(E[list(rows),:].applyfunc(lambda x:int(x)%P).tolist())
               for rows in combinations(range(E.rows),4))


def cubic(B,y,n):
    v=[sum(int(a)*b for a,b in zip(n,r))*pow(sum(a*b for a,b in zip(y,r)),-1,P)%P
       for r in B]
    a=sum(v)
    return (a**3+3*a*sum(x*x for x in v)+2*sum(x**3 for x in v))%P


def test(A,i,j,words,R,seed):
    rng=random.Random(seed)
    r=len(R[0][0])
    seen={}
    y0=[rng.randrange(1,P) for _ in range(r)]
    M,N,L=[hom(B,y0) for B in R]
    if not check_shift(A,i,j,words,y0,[M,N,L]):
        return None
    for trial in range(150):
        u=rng.randrange(1,P)
        def lin(z):
            return [[(a+u*b+z*c)%P for a,b,c in zip(x,y,w)]
                    for x,y,w in zip(M,N,L)]
        if not trial and not det(lin(-u-1)):
            # z1+z2+z3 always singular is fatal.
            break
        g=interpolate((z,det(lin(z))) for z in range(r+1))
        if g.degree()!=r or not g.eval(0) or not g.is_sqf:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SymPyDeprecationWarning)
            factors=g.factor_list()[1]
        typ=sorted(p.degree() for p,e in factors)
        if typ==[r]:
            seen["r"]=trial
        if typ==[1,r-1]:
            z=int(-next(p.monic().nth(0) for p,e in factors if p.degree()==1))%P
            H=lin(z)
            assert det(H)==0
            for j in range(r):
                n=[(-1)**(j+k)*det([row[:k]+row[k+1:] for row in H[:j]+H[j+1:]])
                   for k in range(r)]
                if any(n):
                    break
            assert any(n)
            assert all(sum(a*b for a,b in zip(n,row))%P==0 for row in H)
            assert sum(a*cubic(B,y0,n) for a,B in zip([1,u,z],R))%P
            seen["r-1"]=trial
        if [x for x in typ if x%2==0]==[2]:
            seen["swap"]=trial
        if len(seen)==3:
            return seen
    return None


def find(r,i,j):
    A=cartan_E(r)
    for a,b in [(i,j),(j,i)]:
        words=triangle(A,a,b)
        R=[radicals(A,i,j,w) for w in words]
        if len(set(map(tuple,R)))!=3:
            continue
        result=test(A,i,j,words,R,700*r+31*i+j)
        if result:
            return a+1,result
    return None


if __name__=="__main__":
    assert S.isprime(P)
    for r in (6,7,8):
        for i,j in combinations(range(r),2):
            witness=find(r,i,j)
            assert witness is not None,(r,i+1,j+1)
            print(r,i+1,j+1,witness,flush=True)

