"""Exact middle-face residual determinant tests. Run with sage -python."""
from functools import lru_cache
from itertools import product
from sage.all import GF, PolynomialRing, ZZ, matrix, vector

if not __debug__:
    raise RuntimeError("Use assertions.")

C = matrix(ZZ, [[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])


def exact(t,b):
    a,r = t.quo_rem(b)
    assert not r
    return a


@lru_cache(16)
def moments(lam,B,p,c):
    C0 = C[:3,:3] if B else C[1:,1:]
    signs = {(0,0,0):1}
    todo = list(signs)
    while todo:
        v = todo.pop()
        for i in range(3):
            w = list(v)
            w[i] += lam[i]+1-sum(C0[i,j]*v[j] for j in range(3))
            w = tuple(w)
            if w not in signs:
                todo.append(w)
                signs[w] = -signs[v]
            assert signs[w] == -signs[v]
    assert len(signs) == 48
    R = PolynomialRing(GF(p),'t')
    n = max(map(sum,signs))
    m = [[[0]*(n+1) for _ in range(4)] for _ in range(4)]
    for v,k in signs.items():
        for a,e in zip(c,v):
            k = k*pow(a,int(e),p)%p
        vv = v+(1,)
        h = sum(v)
        for i in range(4):
            for j in range(i+1):
                m[i][j][h] += int(k*vv[i]*vv[j])
    return matrix(R,4,4,lambda i,j:R(m[max(i,j)][min(i,j)]))


def border(lam,B,p,c):
    A = moments(lam,B,p,c)
    D = moments((0,0,0),B,p,c)
    f = exact(A[3,3],D[3,3])
    g = [exact(A[i,3]-f*D[i,3],D[3,3]) for i in range(3)]
    def entry(i,j):
        if j==3 or i==3:
            return (g+[f])[min(i,j)]
        return exact(A[i,j]-f*D[i,j]-g[i]*D[j,3]-g[j]*D[i,3],D[3,3])
    J = matrix(D.base_ring(),4,4,entry).det()
    assert J
    return J.shift(-int(J.valuation()))


def pair(q,B,p,c):
    x = vector(ZZ,2*(C[:3,:3] if B else C[1:,1:]).inverse()*vector(q))
    z = 1
    for a,b in zip(c,x):
        z = z*pow(a,int(b),p)%p
    return (int(sum(x)),z)


def test(d,e,cand,B,p,c):
    def face(d,e):
        return (0,d,e) if B else (d,e,0)
    J = border(face(d,e),B,p,c)
    req = {q:pair(face(*q),B,p,c) for q in cand}
    cap = max(k for k,val in req.values())
    options = {(0,1)}
    for f,n in J.factor():
        g = int(f.degree())
        if g > cap:
            continue
        k = int(f.leading_coefficient()/f[0])
        for _ in range(n):
            options |= {(v+g,w*k%p) for v,w in options if v+g <= cap}
    return {q for q in cand if req[q] in options}


def choices(d,e):
    I = [0,1,2] if d==1 else [0]
    J = [0] if e>=7 else ([0,2,4] if e==2 else [0,e])
    return set(product(I,J))-{(0,0)}


if __name__=='__main__':
    count = [0]*4
    for d,e in product(range(1,13),repeat=2):
        cand = choices(d,e)
        if not cand:
            continue
        count[0] += 1
        count[1] += len(cand)
        for i,(B,p,c) in enumerate([(True,3061,(19,23,31)),(False,3109,(29,37,43))]):
            if cand:
                cand = test(d,e,cand,B,p,c)
            count[i+2] += len(cand)
        if cand:
            print(d,e,cand,flush=True)
    print(count)
    assert count == [78,122,19,0]
