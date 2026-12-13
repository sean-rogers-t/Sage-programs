"""Exact characteristic-zero cubic block tests for STRETCHED_CUBIC_SEPARATION."""

from itertools import combinations, product, permutations
from sage.all import QQ, PolynomialRing, matrix, prod, vector


def arrangement_test():
    R = PolynomialRing(QQ,names=("x","y","z","k","q"))
    x,y,z,k,q = R.gens()
    X = (x,y,z)
    B = matrix(R,[[k,z,y],[z,k,x],[y,x,k]])
    U = vector(R,[k*x+y*z,k*y+x*z,k*z+x*y])
    assert B.det() == k**3-k*(x*x+y*y+z*z)+2*x*y*z
    assert len(list(B.det().factor())) == 1
    assert R.ideal(B.minors(2)).dimension() == 2  # extra variable q is free
    roots = [(i,j,s) for i,j in combinations(range(3),2) for s in (-1,1)]

    def images(S):
        for p in permutations(range(3)):
            for a in product((-1,1),repeat=3):
                yield frozenset((*sorted([p[i],p[j]]),s*a[i]*a[j]) for i,j,s in S)

    todo = {frozenset(S) for d in range(1,7) for S in combinations(roots,d)}
    sizes = []
    while todo:
        S = min(todo,key=lambda s:(len(s),sorted(s)))
        images0 = set(images(S))
        assert images0 <= todo
        sizes.append(len(images0))
        todo -= images0
        P = prod(X[i]+s*X[j] for i,j,s in S)
        D = vector(R,[P.derivative(u) for u in X])
        H = matrix(R,[[a.derivative(u) for u in X] for a in D])
        I = R.ideal(list(P*U+D)+[q*P-1])
        # Multiply rows by P. Grad log P = -U at the tested point.
        A = P*B+H+D.column()*U.row()
        M = A+D.column()*U.row()
        projection = matrix(R,[[D[i]*A[j,t]-D[j]*A[i,t] for t in range(3)]
                               for i,j in combinations(range(3),2)])
        assert I.dimension() == 1
        assert (I+R.ideal(projection.minors(2))).dimension() <= 0
        assert (I+R.ideal(M.list())).dimension() == -1
        # Independent full matrix rank-one test, retaining that exceptional rank.
        assert (I+R.ideal(M.minors(2))).dimension() <= 0
        # A second calculation retains original rational equations after
        # clearing denominators, without using U to lower polynomial degrees.
        A2 = P**2*B+P*H-D.column()*D.row()
        M2 = A2-D.column()*D.row()
        Q2 = matrix(R,[[D[i]*A2[j,t]-D[j]*A2[i,t] for t in range(3)]
                       for i,j in combinations(range(3),2)])
        assert all(not I.reduce(p) for p in (M2-P*M).list())
        assert all(not I.reduce(p) for p in (Q2-P*projection).list())
    assert len(sizes) == 10 and sum(sizes) == 63
    print("All 63 nonempty arrangements passed, grouped in ten signed symmetry orbits.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    arrangement_test()
