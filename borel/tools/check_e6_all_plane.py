"""Finite rank test for the E6 determinant on a plane. Python 3 + NumPy.

Coordinates are simple-coroot diagonal entries in the minuscule representation.
The fixed-seed inputs only choose a witness. Every rank assertion is exact.
"""
import itertools
import random
import numpy as np
from check_e6_all_lie_review import WEIGHTS, ROOTS, COEFF, simple, C

p = 1009
random_source = random.Random(7654321)


def rank_reduce(a):
    a = a.copy() % p
    r = 0
    for j in range(a.shape[1]):
        nz = np.flatnonzero(a[r:,j])
        if not len(nz):
            continue
        i = nz[0] + r
        a[[i,r]] = a[[r,i]]
        b = a[r] * pow(int(a[r,j]), -1, p) % p
        a = (a - a[:,j,None]*b[None,:]) % p
        a[r] = b
        r += 1
        if r == len(a):
            break
    return r, a


W = np.array(WEIGHTS, dtype=np.int64)
D = [2,5,6,8,9,12]


def monomials(d):
    return [a for a in itertools.product(*(range(d//e+1) for e in D))
            if sum(e*k for e,k in zip(D,a)) == d and a[4] == 0]


def basis():
    h = [np.diag(W[:,i]) for i in range(6)]
    roots = {}
    for i in range(6):
        x = np.zeros((27,27),dtype=np.int64)
        for j,v in enumerate(WEIGHTS):
            if v[i] == -1:
                x[WEIGHTS.index(simple(i,v)),j] = 1
        roots[C[i]] = x
    for i in range(6):
        for j in range(6):
            e, f = roots[C[i]], roots[C[j]].T
            assert np.all(e@f - f@e == (i == j)*h[i])
            assert np.all(h[i]@f - f@h[i] == -C[i][j]*f)
            if i != j:
                y = f.T
                for _ in range(1-C[i][j]):
                    y = e@y - y@e
                assert not np.any(y)
    for r in sorted(ROOTS[:36],key=lambda v:sum(COEFF[v])):
        if r in roots:
            continue
        for t in C:
            a = tuple(i-j for i,j in zip(r,t))
            if a in roots:
                e,f = roots[t],roots[a]
                roots[r] = e@f - f@e
                break
        assert np.max(np.abs(roots[r])) == 1
    g = np.array(h+list(roots.values())+[x.T for x in roots.values()])
    assert len(g)==78 and rank_reduce(g.reshape(78,-1))[0]==78
    return g


def product(vals):
    v = 1
    for t in vals:
        v = v*int(t)%p
    return v


def invariant_check():
    # A nonzero Jacobian witness for the six basic moments.
    h = np.array([1,2,4,8,16,32],dtype=np.int64)
    t = W@h
    jac = np.array([[pow(int(x),d-1,p)*d%p for x in t] for d in D])@W
    assert rank_reduce(jac)[0] == 6
    # Verify an ordinary triple flat by integer equalities. The other
    # 24 weights restrict to 12 opposite pairs on this flat.
    u,v,_ = next((u,v,w) for u,v,w in itertools.combinations(W,3)
                 if not np.any(u+v+w))
    i,j = next((i,j) for i,j in itertools.combinations(range(6),2)
               if u[i]*v[j] != u[j]*v[i])
    d = u[i]*v[j]-u[j]*v[i]
    def in_span(x):
        x = np.asarray(x,dtype=np.int64)
        return np.array_equal(d*x,(x[i]*v[j]-x[j]*v[i])*u+
                              (u[i]*x[j]-u[j]*x[i])*v)
    assert all(not in_span(a) for a in ROOTS)
    rest = [a for a in W if not in_span(a)]
    assert len(rest) == 24
    while rest:
        a = rest.pop()
        rest.pop(next(i for i,b in enumerate(rest) if in_span(a+b)))


def normal_form():
    # P = c * (M9^3 + M5 A M9^2 + M5^2 B M9 + M5^3 C).
    cols = [(k,a) for k in range(4) for a in monomials(4*k)]
    rows = []
    for _ in range(90):
        t = W @ [random_source.randrange(p) for i in range(6)] % p
        v = [sum(pow(int(x),d,p) for x in t)%p for d in D]
        rows.append([product([pow(v[4],3-k,p),pow(v[1],k,p)] +
                             [pow(x,e,p) for x,e in zip(v,a)]) for k,a in cols]+[product(t)])
    r,rr = rank_reduce(np.array(rows))
    assert r==len(cols) and np.array_equal(rr[:r,:r],np.eye(r,dtype=np.int64))
    coeff = rr[:r,-1]*pow(int(rr[0,-1]),-1,p)%p
    for k in (2,3):
        assert any(c and a[D.index(4*k)] == 1 for (j,a),c in zip(cols,coeff) if j==k)
    return [[(int(c),a) for (j,a),c in zip(cols,coeff) if j==k]
            for k in (1,2,3)]


def multiply(x,y):
    a,u = x
    b,v = y
    return int(a)*int(b)%p,(a*v+b*u)%p


def scale(x,c):
    return x[0]*c%p,x[1]*c%p


def add(x,y):
    return (x[0]+y[0])%p,(x[1]+y[1])%p


def evaluate(M, G, forms):
    t = np.eye(27,dtype=np.int64)
    vals = []
    for i in range(1,13):
        u = t@M%p
        if i in D:
            vals.append((int(np.trace(u)%p),i*(G@t.T.flatten())%p))
        t = u
    def ev(poly):
        ans = scale(vals[0],0)
        for c,a in poly:
            term = c,np.zeros(78,dtype=np.int64)
            for val,j in zip(vals,a):
                for _ in range(j):
                    term = multiply(term,val)
            ans = add(ans,term)
        return ans
    a,b,c = map(ev,forms)
    t = scale(a,-pow(3,-1,p))
    sq = multiply(t,t)
    x8 = add(b,scale(sq,-3))
    x12 = add(add(c,multiply(t,b)),scale(multiply(t,sq),-2))
    return vals[1],vals[4],x8,x12


def plane_terms(d):
    return [(i,j) for i in range(d+1) for j in range(d+1-i)]


def run():
    invariant_check()
    g = basis()
    forms = normal_form()
    h = np.array([[random_source.randrange(p) for _ in g] for i in range(3)])
    # Quotient derivative by independent changes of representative
    # of M9 mod M5, and of X8, X12 mod (M5,M9).
    blocks = [[],[],[],[]]
    for x,y in plane_terms(12):
        u = np.array([1,x,y])
        mat = ((u@h) @ g.reshape(78,-1) % p).reshape(27,27)
        vals = evaluate(mat,g.reshape(78,-1),forms)
        a,b = vals[0][0],vals[1][0]
        def mult(t,d):
            return [t*pow(x,i,p)*pow(y,j,p)%p for i,j in plane_terms(d)]
        for k,(_,v) in enumerate(vals):
            blocks[k].append(list(np.outer(u,v).flatten())+
                             mult(a*(k==1),4)+mult(a*(k==2),3)+
                             mult(a*(k==3),7)+mult(b*(k==3),3))
    J = np.vstack(blocks)
    r = rank_reduce(J)[0]
    extra = rank_reduce(J[:,234:])[0]
    print("prime",p,"rank",r,"additional rank",extra,"projection rank",r-extra)
    assert r==212 and extra==71


if __name__=="__main__":
    run()
