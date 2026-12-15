"""Exact checks for STRETCHED_HESSIAN_SEPARATION and its exceptional application.

All rings are characteristic zero. Sage is required.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations

from sage.all import (
    CartanMatrix, PolynomialRing, QQ, WeylCharacterRing, WeylGroup,
    jacobian, matrix, prod, vector,
)


def scalar_check():
    R = PolynomialRing(QQ, names=("a", "d", "e"))
    a, d, e = R.gens()
    c = (1+d-d*a)*(1+e-e/a)
    f = R(a*c*(1+1/(1+d-d*a)-a*(1+1/(1+e-e/a))))
    q = d*(e+2)*a**2-(2*d*e+d+e+2)*a+e*(d+2)
    # The factor a clears the remaining reciprocal.
    assert f == (a-1)*q
    assert q.discriminant(a) == -(d+e+2)*(4*d*e-d-e-2)


def fundamental_gram(n, full, selected=None):
    t = "E"+str(n)
    dim = ([27,78,351,2925,351,27] if n == 6 else
           [133,912,8645,365750,27664,1539,56])
    R = PolynomialRing(QQ, n, "x")
    A = CartanMatrix(t)
    M = A.inverse()
    A = [tuple(map(int, row)) for row in A]
    w0 = WeylGroup(t).long_element().reduced_word()

    def unit(i):
        return tuple(int(i == j) for j in range(n))

    @lru_cache(None)
    def weights(i):
        # Demazure operators on monomials in the fundamental weight basis.
        d = {unit(i): 1}
        for a in w0:
            j = a-1
            c = Counter()
            for v,b in d.items():
                for k in range(min(0,v[j]+1), max(0,v[j]+1)):
                    u = tuple(x-k*y for x,y in zip(v,A[j]))
                    c[u] += b if v[j] >= 0 else -b
            d = {v:b for v,b in c.items() if b}
        assert min(d.values()) > 0 and sum(d.values()) == dim[i]
        return d

    @lru_cache(None)
    def tensor(v,i):
        # Fold every shifted term of chi_v times fundamental character i.
        c = Counter()
        for w,b in weights(i).items():
            z = tuple(a+d+1 for a,d in zip(v,w))
            while 0 not in z:
                if min(z) > 0:
                    c[tuple(a-1 for a in z)] += b
                    break
                j = z.index(min(z))
                z = tuple(a-z[j]*d for a,d in zip(z,A[j]))
                b = -b
        assert min(c.values()) >= 0
        return {u:d for u,d in c.items() if d}

    @lru_cache(None)
    def character(v):
        if not sum(v):
            return R.one()
        i = min((j for j,b in enumerate(v) if b), key=dim.__getitem__)
        u = tuple(a-b for a,b in zip(v,unit(i)))
        d = tensor(u,i).copy()
        assert d.pop(v) == 1
        return R.gen(i)*character(u)-sum(b*character(z) for z,b in d.items())

    @lru_cache(None)
    def cas(v):
        return sum(a*(b+2)*M[i,j] for i,a in enumerate(v)
                   for j,b in enumerate(v))

    @lru_cache(None)
    def entry(i,j):
        if dim[i] > dim[j]:
            return entry(j,i)
        c = tensor(unit(j),i)
        assert sum(d*character(v) for v,d in c.items()) == R.gen(i)*R.gen(j)
        return sum(d*character(v)*(cas(v)-cas(unit(i))-cas(unit(j)))/2
                   for v,d in c.items())

    rows = range(n) if n == 6 or full else (0,2)
    G = {i:[entry(i,j) for j in range(n)] for i in rows}
    # Direct log derivatives at rational torus positions, bypassing tensor
    # products, Casimir and every quotient-coordinate expansion.
    for u in (tuple(map(QQ, (2,3,5,7,11,13,17)[:n])),
              tuple(map(QQ, (1,2,-1,3,1,-2,1)[:n]))):
        values = []
        derivatives = []
        for i in range(n):
            coeffs = [(w,b*prod(x**a for x,a in zip(u,w)))
                      for w,b in weights(i).items()]
            values.append(sum(b for _,b in coeffs))
            derivatives.append([sum(w[j]*b for w,b in coeffs) for j in range(n)])
        D = matrix(QQ,derivatives)
        gram = D*M*D.transpose()
        for i in rows:
            assert all(f(*values) == gram[i,j] for j,f in enumerate(G[i]))
    if n == 6:
        # Separate Sage fundamental-weight calculation via its character ring.
        W = WeylCharacterRing(t,style="coroots")
        roots = W.simple_roots()
        for i in range(n):
            d = W(W.fundamental_weights()[i+1]).weight_multiplicities()
            assert weights(i) == {tuple(int(w.scalar(roots[j+1])) for j in range(n)): b
                                  for w,b in d.items()}

    dims = [0,-1,0,2,0,0] if n == 6 else [-1,1,-1,1,1,1,1]
    for i in rows:
        if selected is not None and i not in selected:
            continue
        I = R.ideal(G[i]+[R.gen(i)])
        assert I.dimension() == dims[i]
        print(t, "node", i+1, "singular quotient dimension", dims[i], flush=True)
        if n == 7 and i == 6:
            a,b,c,d,e,f,h = R.gens()
            assert I == R.ideal([b,e,h,6*a+f+15,3*c+5*f-30,
                                 12*d-5*(f*f+6*f-51)])
        if n != 6 or dims[i] < 0:
            continue
        J = jacobian(G[i],R.gens())
        if dims[i] == 0:
            assert I+R.ideal([(J**j).trace() for j in range(1,4)]) == R.ideal(1)
        else:
            A0 = (J*matrix([G[j] for j in range(n)])).apply_map(I.reduce)
            assert A0 == A0.transpose()
            tests = [[(0,),(1,),(2,)],[(0,1),(0,2)],[(0,1,2)]]
            for order,idx in enumerate(tests,1):
                B = I+R.ideal([A0.matrix_from_rows_and_columns(L,L).det() for L in idx])
                assert B.dimension() == order-2
            print("E6 singular surface principal-minor bounds passed.")
    return G,weights,tensor,character


def e7_hyperplanes():
    A = CartanMatrix("E7")
    M = A.inverse()
    start = vector(QQ,[0]*6+[1])
    orbit = {tuple(start)}
    todo = list(orbit)
    while todo:
        v = vector(QQ,todo.pop())
        for j,a in enumerate(v):
            u = tuple(v-a*A.row(j))
            if u not in orbit:
                orbit.add(u)
                todo.append(u)
    assert len(orbit) == 56
    for v in orbit:
        c = M*vector(QQ,v)
        for b in c:
            h = sum(c)
            if h+b == 0:
                assert h != 0
            else:
                m = h/(h+b)
                assert m < 2 or m.denominator() != 1
    print("All E7 stretched weights avoid every E6 face span.")


def signed_faces():
    from check_signed_column_recursion import cores
    for typ,rmax in [("B",3),("C",3),("D",7)]:
        bad = []
        for r in range(2,rmax+1):
            for k in range(1,r+1 if typ != "D" else r-1):
                ell = r-k
                if ell and any(c[3] >= r-s for s in range(ell+1,r)
                               for c in cores(typ,ell,s)):
                    bad.append((r,k))
        assert bad == ([(5,3),(7,4)] if typ == "D" else [])
    assert [c for c in cores("D",2,4) if c[3]] == [(1,1,(2,),1,1)]
    R = PolynomialRing(QQ,5,"x")
    x = R.gens()
    f = sum(prod(L) for L in combinations(x,3))+4*sum(x)
    at = lambda g:g(2,-2,0,0,x[4])
    assert not at(f) and all(not at(f.derivative(u)) for u in x[2:])
    assert [at(f.derivative(u)) for u in x[:2]] == [4-2*x[4],4+2*x[4]]
    assert at(f.derivative(x[2]).derivative(x[3])) == x[4]
    print("Signed-face gap tests and D5 passive Hessian passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full",action="store_true",
                        help="also compute singular quotient dimensions for all E7 inputs")
    args = parser.parse_args()
    scalar_check()
    e7_hyperplanes()
    signed_faces()
    fundamental_gram(6,args.full)
    fundamental_gram(7,args.full)
