"""Certify mirror crossings for all E triples containing at least one diagram end.

Use ordinary Python with SymPy. Optional integer arguments select ranks.
Use --discover to repeat the longer witness search from scratch.
Node numbers and option numbers in the saved trial table are zero-based.
"""
from itertools import combinations
from collections import Counter
from random import Random
import warnings,sys
import sympy as S
from check_wall_field_chord import moment,det,kernel,poly,cubic,dot,p,combine
from check_wall_field_two import path,roots
from check_wall_field_pencil import cartan_E
warnings.filterwarnings("ignore",category=S.utilities.exceptions.SymPyDeprecationWarning)


def candidates(r,I):
    A=cartan_E(r)
    for i,j in combinations(I,2):
        q=path(A,i,j)
        if set(q[1:-1])&set(I):
            continue
        if len(q)>2:
            # The extra word gives the highest regular term removed by the pole.
            yield (i,j),q,[q[:0:-1],q[:-1]],[q[:-2]+q[:0:-1]]
        else:
            for a,b in [(i,j),(j,i)]:
                for k in range(r):
                    if k not in I and A[a,k]==-1:
                        yield (i,j),[k],[[a],[a,b]],[[],[b]]


def project_data(r,I,option):
    (i,j),pole,words,extra=option
    A=cartan_E(r)
    k=next(x for x in I if x not in (i,j))
    K=k-int(k>pole[0])
    alpha=tuple(int(q in pole) for q in range(r))
    rows=[q for q in range(r) if q!=pole[0]]
    def restrict(v):
        return [v[q]-v[pole[0]]*alpha[q] for q in rows]
    B=[];W=[]
    for word in words+extra:
        v=[int(q in I) for q in range(r)]
        T=A.inv()[:,[i,j]]
        for q in word:
            v=[a-v[q]*int(b) for a,b in zip(v,A[:,q])]
            T[q,:]-=A[q,:]*T
        R=[b for b in roots(r) if sum(a*c for a,c in zip(b,v))]
        if len(B)<2:
            R.remove(alpha)
        assert alpha not in R
        R=list(map(restrict,R))
        assert all(any(b) for b in R)
        B.append(R)
        W.append(S.Matrix.hstack(*(S.Matrix(restrict(T[:,q])) for q in range(2))))
    return B,W,K


def rank_test(r,I):
    # First correction of C^{-1}G modulo the common identity direction.
    A=cartan_E(r)
    rng=Random(381)
    for _ in range(20):
        y=[rng.randrange(1,p) for _ in range(r)]
        L=[]
        try:
            for i in [-1,*I]:
                T=A.inv()[:,list(I)]
                v=[int(j in I) for j in range(r)]
                if i>=0:
                    T[i,:]-=A[i,:]*T
                    v=[a-int(b) for a,b in zip(v,A[:,i])]
                B=[b for b in roots(r) if sum(a*c for a,c in zip(b,v))]
                H=S.Matrix(moment(B,y)[2])
                L.append(H.inv_mod(p)*red(T))
        except ValueError:
            continue
        D=S.Matrix.vstack(*(V-L[0] for V in L[1:])).row_join(
            S.diag(*([S.Matrix(y)]*len(I))))
        if len(S.polys.matrices.DomainMatrix.from_Matrix(D).convert_to(S.GF(p)).rref()[1])==2*len(I):
            return
    raise AssertionError("inverse gradient rank")


def linear_factor(B):
    def count(R):
        return Counter(tuple(S.Rational(a,next(v for v in b if v)) for a in b) for b in R)
    c=count(B[0])
    c.subtract(count(B[1]))
    return any(abs(a)==1 for a in c.values())


def red(T):
    return T.applyfunc(lambda x:int(x.p)*pow(int(x.q),-1,p)%p)


def gram(W):
    V=list(zip(*W))
    return [[dot(a,b) for b in V] for a in V]


def sub(A,k):
    return [row[:k]+row[k+1:] for row in A[:k]+A[k+1:]]


def vec(a,x,b):
    return [(u+x*v)%p for u,v in zip(a,b)]


def matvec(A,b):
    return [dot(row,b) for row in A]


def quadratic(A,b):
    return dot(matvec(A,b),b)


def crossing(terms,y,C,k,T,B,tuned):
    (W,g,H),(V,h,L)=terms
    N=len(W)+1
    c=kernel(C)
    if c is None:return
    n=c[:k]+[0]+c[k:]
    if not H[k][k] or not g[k]:return
    if not (sum(dot(w,n)**3 for w in W)-sum(dot(w,n)**3 for w in V))%p:return
    # Orthogonalize the second extra kernel vector against the
    # tangential part of the scalar kernel line.
    u=[int(j==k) for j in range(len(y))]
    a=vec(u,g[k]*pow(N,-1,p),y)
    if not quadratic(H,a):return
    D=combine(H,-1,L)
    assert not any(matvec(D,a))
    q=vec(n,dot(g,n)*pow(N,-1,p),y)
    assert not any(matvec(D,q))
    q=vec(q,-dot(matvec(H,q),a)*pow(quadratic(H,a),-1,p),a)
    if not quadratic(H,q) or not (cubic(W,q)-cubic(V,q))%p:return
    rows=[[dot(t,vec(q,dot(g,q),y)) for t in T]]
    if not tuned:
        try:
            regular=[moment(b,y)[1] for b in B[2:]]
        except ValueError:
            return
        assert all(z[k]==g[k] for z in regular)
        if not any((dot(z,n)-dot(g,n))%p for z in regular):return
        rows += [[dot(t,z) for t in T] for z in [y,n]]
    if all(any(row) for row in rows):return rows


def test_modular(data,trials,tuned,isotropic=False):
    B,W0,k=data
    T=W0[0]-W0[1]
    d=T.rank()
    assert d in (1,2) and not any(T[k,:])
    if d==1:assert T[:,0]==T[:,1]
    T=red(T[:,list(T.rref()[1])]).T.tolist()
    r=len(T[0])
    found={}
    rows=[]
    for trial in trials:
        rng=Random(trial)
        y=[rng.randrange(1,p) for _ in range(r)]
        try:
            terms=[moment(b,y) for b in B[:2]]
            (W,g,H),(V,h,K)=terms
        except ValueError:
            continue
        D=gram(W);E=gram(V)
        L=combine(D,-1,E)
        assert not any(L[k]) and g[k]==h[k]
        if not det(K):continue
        if not det(H):
            n=kernel(H)
            if n and quadratic(K,n) and cubic(W,n):
                found.setdefault("zero",trial)
            continue
        C=sub(L,k)
        if isotropic and det(C) and len(rows)<d and g[k]:
            # The projection of Euler off the scalar line has zero norm.
            # Test smoothness using the k derivative of N*D_kk-g_k^2.
            N=len(W)+1
            if (N*D[k][k]-g[k]**2)%p==0 and (
                    N*sum(b[k]**3 for b in W)+g[k]*D[k][k])%p:
                assert H[k][k]
                u=[[dot(t,y) for t in T]]
                if any(u[0]) and (not rows or det([u[0],rows[0][0]])):
                    rows.append(u)
                    found["cross"+str(len(rows))]=trial
        if not isotropic and not det(C) and len(rows)<d:
            u=crossing(terms,y,C,k,T,B,tuned)
            if u and (not rows or all(det([v,w]) for v in u for w in rows[0])):
                rows.append(u)
                found["cross"+str(len(rows))]=trial
        if len(found)==4+d:
            break
        if all(x in found for x in ("r","r-1","swap")):continue
        f=poly(H,K)
        z=f.gens[0]
        f=f.exquo(S.Poly(z+1,z,modulus=p))
        if f.degree()!=r-1 or not f.is_sqf or not f.eval(-1):continue
        fac=f.factor_list()[1]
        typ=sorted(t.degree() for t,e in fac)
        if typ==[r-1]:
            found.setdefault("r",trial)
        if typ==[1,r-2]:
            u=-int(next(t.monic().nth(0) for t,e in fac if t.degree()==1))
            n=kernel(combine(H,u,K))
            if (cubic(W,n)+u*cubic(V,n))%p:
                found.setdefault("r-1",trial)
        if [x for x in typ if not x%2]==[2]:
            found.setdefault("swap",trial)
    return sorted(set(found.values())) if len(found)==4+d else None


def tune(r,I,option,data):
    # Longer paths. Put b=1, a>0, make T(y)=0.
    if len(option[1])<3:return False
    from sympy.polys.fields import field
    K,a=field("a",S.QQ)
    B,W,k=data
    assert len(B)==3
    def positive(v):
        return bool(v) and all(len({c>0 for c in P.values()})==1
                               for P in (v.numer,v.denom))
    def scalar(x,y):
        return sum(a*b for a,b in zip(x,y))
    def solve(M,q):
        M=[row[:]+[v] for row,v in zip(M,q)]
        det0=K.one
        for i in range(len(q)):
            j=next((j for j in range(i,len(q)) if M[j][i]),None)
            if j is None:return None
            M[i],M[j]=M[j],M[i]
            det0*=M[i][i]
            M[i]=[x/M[i][i] for x in M[i]]
            for j in range(len(q)):
                if j!=i and M[j][i]:
                    M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
        if not positive(det0):return None
        return [row[-1] for row in M]
    def delta(j):
        D=W[j]-W[0]
        assert all(t.q==1 for t in D)
        return [int(u)*a+int(v) for u,v in D.tolist()]
    T=[-x for x in delta(1)]
    V=delta(2)
    assert not T[k] and not V[k]
    q=option[1]
    y=[(i+5)*(r+2)*(a+1) for i in range(r)]
    y[q[0]]=a
    y[q[-1]]=a**0
    for i,z in enumerate(q[2:-1]):y[z]=(i+3)*(a+1)
    y[q[1]]=-sum(y[z] for z in q if z!=q[1])
    y.pop(q[0])
    assert not scalar(T,y)
    def norm(R):
        out=[]
        for d in R:
            w=scalar(d,y)
            assert positive(w)
            if d[k]:assert d[k]>0 and sum(w.numer.values())*sum(w.denom.values())>0
            out.append(tuple(x/w for x in d))
        return Counter(out)
    P,Q,R=map(norm,B)
    Q.subtract(P)
    R.subtract(P)
    rows=[i for i in range(r-1) if i!=k]
    C=[[-sum(n*u[i]*u[j] for u,n in Q.items() if n) for j in rows]
       for i in rows]
    H=[-sum(n*u[i] for u,n in R.items() if n) for i in rows]
    assert all(sum(n*u[k]*u[j] for u,n in Q.items() if n)==0 for j in rows)
    X=solve(C,[T[i] for i in rows])
    if X is None:return False
    return positive(scalar(H,X)-scalar(V,y))


def plausible(data):
    B,W,k=data
    rng=Random(917)
    for _ in range(6):
        y=[rng.randrange(1,p) for _ in B[0][0]]
        try:
            H,K=[gram(moment(b,y)[0]) for b in B[:2]]
        except ValueError:continue
        if det(sub(combine(H,-1,K),k)):return True
    return False



WITNESSES={
(6, 0, 2, 3):[(0, False, [0, 4, 10, 33, 340])],
(6, 0, 2, 4):[(1, False, [0, 8, 9, 297, 373, 697])],
(6, 0, 3, 4):[(1, False, [0, 2, 4, 25, 76])],
(6, 1, 2, 3):[(1, False, [0, 1, 6, 329, 393])],
(6, 1, 2, 4):[(2, True, [0, 1, 6, 68, 257, 740])],
(6, 1, 3, 4):[(1, False, [0, 1, 8, 168, 274])],
(6, 2, 3, 5):[(0, False, [0, 1, 2, 24, 960])],
(6, 2, 4, 5):[(0, False, [0, 1, 2, 172, 220, 320])],
(6, 3, 4, 5):[(0, False, [2, 4, 6, 53, 686])],
(7, 0, 2, 3):[(0, False, [0, 2, 7, 426, 683])],
(7, 0, 2, 4):[(1, False, [0, 11, 17, 178, 248, 331])],
(7, 0, 2, 5):[(1, False, [0, 1, 5, 66, 204, 410])],
(7, 0, 3, 4):[(1, False, [1, 5, 10, 135, 553])],
(7, 0, 3, 5):[(1, True, [0, 2, 9, 20, 114, 640])],
(7, 0, 4, 5):[(1, False, [0, 4, 8, 149, 367])],
(7, 1, 2, 3):[(1, False, [1, 4, 6, 168, 231])],
(7, 1, 2, 4):[(2, True, [1, 2, 4, 71, 206, 285])],
(7, 1, 2, 5):[(2, True, [1, 2, 4, 364, 475, 537])],
(7, 1, 3, 4):[(1, False, [0, 2, 12, 33, 951])],
(7, 1, 3, 5):[(2, True, [0, 4, 5, 67, 78, 697])],
(7, 1, 4, 5):[(1, False, [0, 2, 13, 183, 959])],
(7, 2, 3, 6):[(0, False, [0, 1, 4, 54, 303])],
(7, 2, 4, 6):[(0, False, [0, 2, 5, 16, 22, 756])],
(7, 2, 5, 6):[(0, False, [1, 2, 9, 469, 808, 949])],
(7, 3, 4, 6):[(0, False, [2, 4, 6, 60, 727])],
(7, 3, 5, 6):[(0, True, [0, 2, 6, 39, 132, 279])],
(7, 4, 5, 6):[(0, False, [0, 2, 7, 184, 225])],
(8, 0, 2, 3):[(0, False, [0, 8, 10, 1088, 1197])],
(8, 0, 2, 4):[(1, False, [0, 4, 10, 393, 491, 556])],
(8, 0, 2, 5):[(1, False, [4, 5, 20, 196, 451, 555])],
(8, 0, 2, 6):[(1, False, [2, 16, 17, 224, 256, 264])],
(8, 0, 3, 4):[(1, False, [0, 4, 11, 55, 910])],
(8, 0, 3, 5):[(1, True, [2, 7, 14, 20, 613, 628])],
(8, 0, 3, 6):[(1, True, [2, 4, 28, 183, 228, 659])],
(8, 0, 4, 5):[(1, False, [2, 5, 9, 24, 54])],
(8, 0, 4, 6):[(1, True, [1, 2, 5, 319, 515, 881])],
(8, 0, 5, 6):[(1, False, [3, 6, 9, 61, 1365])],
(8, 1, 2, 3):[(1, False, [1, 4, 5, 468, 828])],
(8, 1, 2, 4):[(2, True, [1, 6, 38, 46, 169, 375])],
(8, 1, 2, 5):[(2, True, [2, 4, 6, 376, 418, 1057])],
(8, 1, 2, 6):[(2, True, [0, 5, 22, 43, 300, 540])],
(8, 1, 3, 4):[(1, False, [0, 1, 14, 145, 164])],
(8, 1, 3, 5):[(2, True, [1, 2, 38, 78, 210, 628])],
(8, 1, 3, 6):[(2, True, [1, 2, 10, 408, 799, 1108])],
(8, 1, 4, 5):[(1, False, [0, 4, 6, 335, 1045])],
(8, 1, 4, 6):[(1, True, [4, 6, 9, 392, 648, 738])],
(8, 1, 5, 6):[(1, False, [6, 8, 9, 194, 857])],
(8, 2, 3, 7):[(0, False, [0, 1, 6, 136, 627])],
(8, 2, 4, 7):[(0, False, [0, 11, 15, 66, 471, 562])],
(8, 2, 5, 7):[(0, False, [4, 17, 22, 107, 189, 253])],
(8, 2, 6, 7):[(0, False, [0, 1, 4, 209, 326, 383])],
(8, 3, 4, 7):[(0, False, [4, 9, 10, 305, 495])],
(8, 3, 5, 7):[(0, True, [9, 16, 17, 249, 472, 869])],
(8, 3, 6, 7):[(0, True, [1, 5, 6, 10, 205, 316])],
(8, 4, 5, 7):[(0, False, [0, 2, 8, 170, 410])],
(8, 4, 6, 7):[(0, True, [2, 4, 6, 23, 94, 112])],
(8, 5, 6, 7):[(0, False, [0, 3, 8, 59, 968])],
(6, 0, 1, 2):[(0, False, [1, 2, 6, 168, 1108]), (1, False, [0, 5, 6, 257, 326, 649])],
(6, 0, 1, 3):[(0, True, [0, 6, 10, 771, 843, 1287]), (1, False, [1, 6, 10, 33, 95])],
(6, 0, 1, 4):[(1, True, [0, 1, 5, 56, 338, 406]), (2, False, [0, 1, 2, 120, 297, 697])],
(6, 0, 1, 5):[(0, False, [0, 1, 7, 239, 1114, 2269]), (1, True, [1, 2, 20, 59, 484, 485])],
(6, 0, 2, 5):[(0, False, [2, 4, 15, 22, 631]), (1, False, [0, 1, 5, 159, 303, 351])],
(6, 0, 3, 5):[(0, True, [0, 1, 2, 232, 233, 1647]), (1, True, [0, 1, 2, 20, 462, 640])],
(6, 0, 4, 5):[(0, False, [0, 5, 8, 11, 179, 733]), (1, False, [0, 1, 5, 302, 457])],
(6, 1, 2, 5):[(0, False, [0, 2, 5, 327, 488, 688]), (2, True, [0, 2, 11, 25, 51, 277])],
(6, 1, 3, 5):[(0, False, [0, 2, 9, 50, 115]), (2, True, [1, 4, 7, 78, 485, 697])],
(6, 1, 4, 5):[(0, False, [0, 2, 7, 213, 481, 1341]), (1, False, [0, 1, 2, 53, 71])],
(7, 0, 1, 2):[(0, False, [0, 2, 19, 331, 699]), (1, False, [0, 4, 5, 9, 62, 351])],
(7, 0, 1, 3):[(0, True, [2, 12, 13, 114, 115, 135]), (1, False, [1, 4, 5, 175, 683])],
(7, 0, 1, 4):[(1, True, [0, 2, 5, 9, 67, 70]), (2, False, [0, 4, 7, 178, 248, 415])],
(7, 0, 1, 5):[(1, True, [1, 8, 9, 138, 216, 287]), (2, False, [0, 1, 8, 66, 77, 204])],
(7, 0, 1, 6):[(0, False, [2, 7, 9, 62, 537, 611]), (1, True, [0, 1, 14, 25, 513, 532])],
(7, 0, 2, 6):[(0, False, [0, 4, 6, 873, 2944]), (1, False, [0, 1, 18, 35, 250, 1035])],
(7, 0, 3, 6):[(0, True, [4, 6, 8, 115, 468, 1000]), (1, True, [0, 4, 5, 43, 208, 261])],
(7, 0, 4, 6):[(0, False, [0, 2, 5, 54, 555, 877]), (1, True, [1, 2, 8, 251, 319, 881])],
(7, 0, 5, 6):[(0, False, [0, 4, 6, 51, 240, 258]), (1, False, [0, 4, 9, 333, 818])],
(7, 1, 2, 6):[(0, False, [1, 4, 12, 106, 113, 253]), (2, True, [1, 4, 5, 51, 228, 347])],
(7, 1, 3, 6):[(0, False, [1, 2, 5, 121, 160]), (2, True, [1, 2, 6, 13, 203, 267])],
(7, 1, 4, 6):[(0, False, [1, 11, 19, 403, 417, 1427]), (1, True, [2, 5, 27, 105, 392, 419])],
(7, 1, 5, 6):[(0, False, [0, 2, 6, 442, 985, 1027]), (1, False, [4, 6, 9, 16, 48])],
(8, 0, 1, 2):[(0, False, [0, 2, 19, 212, 518]), (1, False, [0, 4, 19, 45, 490, 506])],
(8, 0, 1, 3):[(0, True, [0, 4, 7, 176, 431, 1784]), (1, False, [0, 4, 14, 206, 1088])],
(8, 0, 1, 4):[(1, True, [2, 9, 12, 389, 1054, 1168]), (2, False, [0, 2, 4, 194, 393, 491])],
(8, 0, 1, 5):[(1, True, [1, 9, 29, 160, 546, 649]), (2, False, [2, 9, 25, 55, 196, 555])],
(8, 0, 1, 6):[(1, True, [1, 7, 16, 158, 252, 312]), (2, False, [0, 6, 13, 224, 256, 897])],
(8, 0, 1, 7):[(0, False, [4, 6, 7, 80, 117, 146]), (1, True, [0, 9, 19, 20, 907, 1941])],
(8, 0, 2, 7):[(0, False, [0, 5, 18, 235, 333]), (1, False, [0, 4, 11, 160, 175, 357])],
(8, 0, 3, 7):[(0, True, [0, 1, 8, 259, 1195, 1280]), (1, True, [0, 2, 7, 75, 274, 646])],
(8, 0, 4, 7):[(0, False, [1, 2, 5, 17, 471, 619]), (1, True, [2, 4, 15, 288, 350, 674])],
(8, 0, 5, 7):[(0, False, [1, 5, 13, 706, 1159, 1231]), (1, True, [5, 6, 9, 228, 235, 543])],
(8, 0, 6, 7):[(0, False, [1, 5, 12, 336, 451, 486]), (1, False, [4, 6, 18, 25, 107])],
(8, 1, 2, 7):[(0, False, [4, 11, 12, 284, 365, 401]), (2, True, [0, 4, 12, 114, 201, 603])],
(8, 1, 3, 7):[(0, False, [0, 4, 10, 31, 272]), (2, True, [0, 2, 45, 46, 133, 486])],
(8, 1, 4, 7):[(0, False, [0, 1, 8, 201, 277, 437]), (1, True, [0, 1, 2, 7, 162, 319])],
(8, 1, 5, 7):[(0, False, [4, 14, 29, 737, 1082, 1524]), (1, True, [1, 7, 10, 298, 486, 527])],
(8, 1, 6, 7):[(0, False, [0, 4, 12, 272, 345, 485]), (1, False, [2, 16, 17, 463, 504])],
}


def certify(r,I):
    rank_test(r,I)
    ends={0,1,r-1}
    need=min(2,len(set(I)&ends))
    options=list(candidates(r,I))
    found={}
    if "--discover" in sys.argv:
        tests=[(j,None,range(7000)) for j in range(len(options))]
    else:
        tests=WITNESSES[(r,*I)]
    for j,tuned,trials in tests:
        option=options[j]
        edge=option[0]
        if need==1 and set(edge)&ends:continue
        if edge in found:continue
        data=project_data(r,I,option)
        if not plausible(data) or not linear_factor(data[0]):continue
        if tuned is None:
            tuned=tune(r,I,option,data)
        if tuned:assert tune(r,I,option,data)
        result=test_modular(data,trials,tuned,(r,*I)==(6,1,2,4))
        if result is not None:
            found[edge]=(j,tuned,result)
            if len(found)==need:break
    assert len(found)==need,(r,I,found)
    return list(found.values())


if __name__=="__main__":
    assert S.isprime(p)
    for r in list(map(int,[v for v in sys.argv[1:] if not v.startswith("--")])) or [6,7,8]:
        for I in combinations(range(r),3):
            if len(set(I)&{0,1,r-1})<1:continue
            print((r,*I),":",certify(r,I),",",sep="",flush=True)
