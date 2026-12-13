"""Exact root orbits and arithmetic checks for WALL_FIELD_PHASE.md."""
from math import prod
import sympy as S


def cartan_E(r):
    A = 2 * S.eye(r)
    for i,j in [(1,3),(2,4)]+[(k,k+1) for k in range(3,r)]:
        A[i-1,j-1] = A[j-1,i-1] = -1
    return A


def pos(A):
    r = A.rows
    e = [S.eye(r)[:,j] for j in range(r)]
    V = set()
    to_do = e[:]
    while to_do:
        beta = to_do.pop()
        if tuple(beta) in V:
            continue
        V.add(tuple(beta))
        for a,j in zip(A*beta,range(r)):
            if a < 0:
                to_do.append(beta - a*e[j])
    return list(map(S.Matrix, sorted(V)))


def check_pairs(A, roots):
    """Verify transitivity on ordered pairs of inner product zero or -1."""
    roots = roots + [-b for b in roots]
    index = {tuple(b):i for i,b in enumerate(roots)}
    refl = [[index[tuple(b-(A*b)[j]*S.eye(A.rows)[:,j])] for b in roots]
            for j in range(A.rows)]
    M = S.Matrix.hstack(*roots)
    gram = M.T*A*M
    for value in [0,-1]:
        pairs = {(i,j) for i in range(len(roots))
                 for j in range(len(roots)) if gram[i,j]==value}
        stack = [pairs.pop()]
        while stack:
            i,j = stack.pop()
            for s in refl:
                a = (s[i],s[j])
                if a in pairs:
                    pairs.remove(a)
                    stack.append(a)
        assert not pairs


def pole(A, roots, i, m, coords, red=lambda x: x):
    r = A.rows
    I = [j for j in range(r) if i!=j]
    d = (m*A.inv()[:,i])[I,:]
    L = (m+S.Integer(1))/2
    L1 = S.zeros(r-1,1)
    L2 = S.zeros(r-1)
    A2 = S.zeros(r-1)
    for beta in roots:
        if not beta[i] or sum(beta)==1:
            continue
        c = (A*beta)[i]/2
        b = beta[I,:]
        x = prod(a**e for a,e in zip(coords,b))
        v = red(x/(1-x))
        t = v*(1+v)
        d -= v*b
        A2 += t*b*b.T
        L -= c*v
        L1 += c*t*b
        L2 -= c*t*(1+2*v)*b*b.T
    d = d.applyfunc(red)
    A2 = (A2+d*d.T).applyfunc(red)
    B2 = (L*A2+d*L1.T+L1*d.T+L2).applyfunc(red)
    M = S.Matrix([[S.Matrix([[2]]),-d.T],[-d,A2]])
    N = S.diag(0,B2)
    V = S.Matrix([-1,*d])
    return [T.applyfunc(red) for T in [M,N,V]]


def red_mod(p):
    def f(x):
        a,b = map(int,S.fraction(x))
        return S.Integer(a*pow(b,-1,p)%p)
    return f


def test(r, i, m, coords=(2,3,5,7,11,13,17), p=1000000007):
    assert S.isprime(p)
    A = cartan_E(r)
    roots = pos(A)
    assert len(roots)=={6:36,7:63,8:120}[r]
    red = red_mod(p)
    M,N,V = pole(A,roots,i,m,coords,red)
    U = (M.inv_mod(p)*N).applyfunc(red)
    rows = [V.T]
    for j in range(1,r):
        rows.append((rows[-1]*U).applyfunc(red))
    d = red(S.Matrix.vstack(*rows).det())
    g = U.charpoly().as_poly().set_modulus(p)
    assert d and g.discriminant()
    return d,int(g.discriminant())


if __name__=="__main__":
    for rank in [6,7,8]:
        A = cartan_E(rank)
        check_pairs(A,pos(A))
        print(f"E{rank} pair orbits verified")
        for i in range(rank):
            print(rank,i+1,test(rank,i,23))

