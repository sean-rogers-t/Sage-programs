"""Necessary divisor tests for all remaining F4 weights. Run with sage -python."""
if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

from functools import lru_cache
from itertools import product
from sage.all import GF, ZZ, PolynomialRing, matrix, vector

C = matrix(ZZ, [[2,-1,0,0],[-1,2,-1,0],[0,-2,2,-1],[0,0,-1,2]])
H = C.inverse().change_ring(ZZ)
ZERO = (0,0,0,0)


def orient(h,u,v,w):
    return (u,v,0,w) if h==1 else (w,0,v,u)


def ends(w):
    a = H * vector(ZZ,w)
    return a[0],a[-1]


def bad(w,b):
    return all(y > x for x,y in zip(ends(w),ends(b)))


def cases():
    for h,three in product((1,2),(False,True)):
        ceiling = orient(h,2,2,0) if three else orient(h,4,3,0)
        for u,v,w in product(*(range(int(ends(ceiling)[0]//ends(orient(h,*e))[0])+1)
                               for e in [(1,0,0),(0,1,0),(0,0,1)])):
            if not u or not v or bool(w)!=three:
                continue
            lam = orient(h,u,v,w)
            if not bad(lam,ceiling):
                continue
            if three:
                cap = orient(h,2*(u%2),h if v%2 else 1,0)
            else:
                cap = orient(h,2+2*(u%2),h+1 if v%2==0 else 2*(h-1),0)
            forced = (0,0,2,2) if lam[2]%2 and lam[3]%2 else ZERO
            assert all(a<=b<=c for a,b,c in zip(forced,cap,ceiling))
            if not bad(lam,cap):
                continue
            cand = {q for q in product(*(range(a,b+1) for a,b in zip(forced,cap)))
                    if bad(lam,q) and q!=forced}
            yield lam, forced, cand


@lru_cache(None)
def alternant(w):
    signs = {ZERO:1}
    todo = [ZERO]
    while todo:
        v = todo.pop()
        for i in range(4):
            t = list(v)
            t[i] += w[i]+1-sum(C[i,j]*v[j] for j in range(4))
            t = tuple(t)
            if t not in signs:
                signs[t] = -signs[v]
                todo.append(t)
            assert signs[t] == -signs[v]
    assert len(signs)==1152
    return signs


@lru_cache(None)
def moment(w,p,c):
    signs = alternant(w)
    R = PolynomialRing(GF(p),'t')
    n = max(sum(v) for v in signs)
    M = [[[0]*(n+1) for _ in range(5)] for _ in range(5)]
    for v,k in signs.items():
        for a,r in zip(c,v):
            k = k*pow(a,int(r),p)%p
        vv = v+(1,)
        d = sum(v)
        for i in range(5):
            for j in range(i+1):
                M[i][j][d] += int(k*vv[i]*vv[j])
    return matrix(R,5,5,lambda i,j:R(M[max(i,j)][min(i,j)]))


def exact(a,b):
    q,r = a.quo_rem(b)
    assert not r
    return q


def jac(w,p,c):
    A = moment(w,p,c)
    D = moment(ZERO,p,c)
    b = H*vector(w)
    f = exact(A[4,4],D[4,4])
    g = [exact(A[i,4]-f*D[i,4],D[4,4]) for i in range(4)]
    def entry(i,j):
        a = exact(A[i,j]-f*D[i,j]-g[i]*D[j,4]-g[j]*D[i,4],D[4,4])
        return a-b[i]*g[j]-b[j]*g[i]+b[i]*b[j]*f
    J = matrix(D.base_ring(),4,4,entry).det()
    assert J
    return J.shift(-int(J.valuation()))


def short_roots():
    orbit = {(0,0,0,1)}
    todo = list(orbit)
    while todo:
        v = todo.pop()
        for i in range(4):
            u = list(v)
            u[i] -= sum(C[i,j]*v[j] for j in range(4))
            t = tuple(u)
            if t not in orbit:
                orbit.add(t)
                todo.append(t)
    positive = [v for v in orbit if min(v)>=0]
    assert len(positive)==12
    assert sum((vector(v) for v in positive)) == H*vector((0,0,2,2))
    return positive


def check(lam,forced,cand,p,c):
    assert all(0 < x < p for x in H*vector(lam))
    J = jac(lam,p,c)
    if forced != ZERO:
        t = J.parent().gen()
        for v in short_roots():
            h = 1
            for a,b in zip(c,v):
                h = h*pow(a,int(b),p)%p
            J = exact(J,(1+h*t**sum(v))**2)
    bits = 1
    for g,n in J.factor():
        for j in range(n):
            bits |= bits << int(g.degree())
    return {q for q in cand if bits >> int(2*sum(H*(vector(q)-vector(forced)))) & 1}


if __name__=='__main__':
    batch = list(cases())
    assert {t[0] for t in batch if not t[2]} == {(1,0,1,1)}
    assert (len(batch),sum(len(t[2]) for t in batch)) == (14,31)
    print('Before specialization',len(batch),sum(len(t[2]) for t in batch),flush=True)
    for w,b,q in batch:
        print(''.join(map(str,w)),len(q),end=' -> ')
        for p,c in [(1009,(2,3,7,11)),(1013,(7,11,19,23)),(1019,(17,19,33,41)),
                    (1021,(3,7,31,71))]:
            if not q:
                break
            q = check(w,b,q,p,c)
            print((p,len(q)),end=' ')
        print()
        assert not q, (w,q)
    print('No extra residual vectors violating both end bounds')
