"""Exact checks for WEYL_LINE_GENUS.md. Run sage -python.

No subgroup or character database is used. Generate reflections from
the Cartan matrix and check ordered pair orbits, Coxeter wall data,
all residual root-system counts and independent parabolic genera.
"""
from collections import Counter
from itertools import combinations
from math import isqrt

from sage.all import (QQ, ZZ, CartanMatrix, cyclotomic_polynomial,
                      identity_matrix, matrix, prod, vector)


def datum(r):
    C = CartanMatrix("E"+str(r))
    I = identity_matrix(QQ, r)
    refl = [I-I.column(i).column()*C.row(i).row() for i in range(r)]
    return C, refl, prod(refl)


def orbit(u, generators):
    seen, stack = {tuple(u)}, [u]
    while stack:
        v = stack.pop()
        for s in generators:
            w = s*v
            if tuple(w) not in seen:
                seen.add(tuple(w))
                stack.append(w)
    return [vector(QQ, x) for x in sorted(seen)]


def pos(u):
    return tuple(u) if tuple(u)>tuple(-u) else tuple(-u)


def regular_test(r, h, A, C, c):
    f = cyclotomic_polynomial(h)
    char = c.charpoly()
    assert char == (f*{6: cyclotomic_polynomial(3),
                       7: cyclotomic_polynomial(2), 8: 1}[r])
    # If one rational root killed one primitive eigenline, it
    # would kill the entire primitive summand under conjugation.
    U = f(c).right_kernel().basis_matrix()
    assert all(any(U*C*a) for a in A)
    assert A[0]*C*c*A[0]==-1


def pair_test(r, h, roots, C, refl):
    n = len(roots)
    idx = {tuple(u):i for i,u in enumerate(roots)}
    perms = [[idx[pos(s*u)] for u in roots] for s in refl]
    todo = set((i,j) for i in range(n) for j in range(n))
    lengths = []
    while todo:
        stack = [todo.pop()]
        size = 0
        while stack:
            i,j = stack.pop()
            size += 1
            for g in perms:
                t = (g[i],g[j])
                if t in todo:
                    todo.remove(t)
                    stack.append(t)
        lengths.append(size)
    assert len(lengths) == 3
    A = matrix(QQ,[[int(abs(u*C*v)==1) for v in roots] for u in roots])
    table = {6: [(20,1),(2,20),(-4,15)],
             7: [(32,1),(4,27),(-4,35)],
             8: [(56,1),(8,35),(-4,84)]}
    assert sorted(A.charpoly().roots()) == sorted(table[r])
    k, theta = 2*h-4, max(a for a,b in table[r] if b>1)
    assert sum(A.row(0))==k
    d0 = min(b for a,b in table[r] if b>1)+1
    g0 = {6:2,7:3,8:3}[r]
    for m in range(2,{6:26,7:58,8:128}[r],2):
        p = QQ(m)/(r*h)
        bound = d0*((r-4-QQ(m)/h)/2+(1-QQ(theta)/k)*p*(1-p))
        assert bound > 2*g0-2
    print("E"+str(r), "ordered pair orbit lengths", sorted(lengths),
          "degree lower bound",d0)


def types(n, first=''):
    yield ()
    for k in range(1,n+1):
        for letter, lo in (('A',1), ('D',4), ('E',6)):
            name = letter+str(k)
            if k>=lo and name>=first:
                for tail in types(n-k,name):
                    yield (name,)+tail


def count(name):
    n = int(name[1])
    return {'A':n*(n+1), 'D':2*n*(n-1),
            'E':{6:72,7:126,8:240}.get(n)}[name[0]]


def residual(r):
    ans = []
    for typ in types(r):
        if sum(map(count, typ)) < {6:26,7:58,8:128}[r]:
            continue
        if typ == ("E"+str(r),):
            continue
        if sum(int(n[1]) for n in typ) == r:
            determinant = prod(CartanMatrix(n).det() for n in typ)
            if (9-r)*isqrt(determinant//(9-r))**2!=determinant:
                continue
        ans.append("+".join(typ))
    expected = {6: ["A1+D4","A1+A5","A2+D4","A5","D5"],
                7: ["A1+D6","D6","E6"], 8:["A1+E7"]}
    assert sorted(ans)==sorted(expected[r]), ans
    print("  residual",sorted(ans))


def cycles(c, vectors):
    unseen = set(map(tuple,vectors))
    sizes = []
    while unseen:
        x = vector(QQ,next(iter(unseen)))
        size = 0
        while tuple(x) in unseen:
            unseen.remove(tuple(x))
            x = c*x
            size += 1
        sizes.append(size)
    return Counter(sizes)


def independent_parabolics(r, roots, C, refl, c):
    for i in range(r):
        v = C.inverse().column(i)
        V = orbit(v, refl)
        d = len(V)
        f = sum(1 for x in V if refl[0]*x==x)
        cyc = cycles(c,V)
        twog = 2+r*(d-f)//2-d-sum(cyc.values())
        assert twog%2==0 and twog//2>{6:2,7:3,8:3}[r]
        print("  node",i+1,"orbit",d,"genus",twog//2,"Coxeter",dict(cyc))


def e6_data(roots, C, refl, c):
    U = matrix(QQ,[(1,0,0,0,1,0),(0,0,1,0,0,1)])
    assert not any(any(v) for v in ((c*c+c+identity_matrix(QQ,6))*U.transpose()).rows())
    cnt = Counter(pos(U*C*a) for a in roots)
    assert cnt=={(0,0):12,(2,-1):8,(1,-2):8,(1,1):8}
    # Two examples on the plane and all standard maximal-stabilizer candidates.
    probes = [C.inverse().column(i) for i in range(6)]+[U.row(0)]
    probes += [C.inverse()*(identity_matrix(QQ,6).column(i)+
                            2*identity_matrix(QQ,6).column(j))
               for i,j in combinations(range(6),2)]
    M = c*c+c+identity_matrix(QQ,6)
    data = set()
    for v in probes:
        if all(x in ZZ for x in v):
            continue
        V = orbit(v, refl)
        n = len(V)
        m = sum(1 for x in V if not any(M*x))
        assert (n-5*m)%12 == 0
        d = (n-5*m)//12
        assert d==1 if n==27 else d>=18
        assert m==0 or (n,m) in ((27,3),(270,6))
        data.add((n,m,d))
    print("  E6 orbit, plane count, moving degree samples",sorted(data))


def main():
    for r,h in [(6,12),(7,18),(8,30)]:
        C,s,c = datum(r)
        roots = [u for u in orbit(identity_matrix(QQ,r).row(0),s)
                 if tuple(u)==pos(u)]
        assert 2*len(roots)==r*h
        regular_test(r,h,roots,C,c)
        pair_test(r,h,roots,C,s)
        residual(r)
        independent_parabolics(r,roots,C,s,c)
        if r==6:
            e6_data(roots,C,s,c)


if __name__ == "__main__":
    main()
