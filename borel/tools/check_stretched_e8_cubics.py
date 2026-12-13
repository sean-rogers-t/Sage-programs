"""Gram and root certificates for STRETCHED_E8_CUBICS.md."""

from functools import lru_cache
from itertools import combinations

from sage.all import (
    CartanMatrix, CyclotomicField, QQ, RootSystem, jacobian, matrix, vector,
)
from check_stretched_exceptional import fundamental_gram


def run():
    G,weights,tensor,character = fundamental_gram(7,True)
    G = matrix([G[i] for i in range(7)])
    R = G.base_ring()
    x = R.gens()
    C = CartanMatrix("E7")
    M = C.inverse()
    roots = RootSystem("E7").ambient_space()
    simple = roots.simple_roots()
    rr = [vector(QQ,[r.scalar(simple[i+1]) for i in range(7)]) for r in roots.roots()]
    affine = -max(rr,key=lambda v:sum(M*v))
    e = lambda i:tuple(int(i==j) for j in range(7))
    for k,node,order,count in [(6,3,3,2),(4,4,5,4),(2,2,2,1)]:
        i = k-1
        J = jacobian(G.row(i),x)
        I = R.ideal(list(G.row(i))+[x[i],J.trace(),(J**2).trace()])
        assert I.dimension() == 0
        Z = I+R.ideal((J*G).list())
        assert Z.vector_space_dimension() == count
        # First coefficient from the minuscule tensor product.
        D = tensor(e(i),6).copy()
        assert D.pop(tuple(a+b for a,b in zip(e(i),e(6)))) == 1
        inward = sum(b*character(u) for u,b in D.items())
        K = CyclotomicField(2*order)
        rad = M.column(node-1)
        phase = lambda v:K.gen()**int(2*sum(a*b for a,b in zip(rad,v)))
        pos = [sum(b*phase(v) for v,b in weights(j).items()) for j in range(7)]
        # Galois and center images. E7 has nontrivial central labels 2,5,7.
        points = set()
        for emb in K.embeddings(K):
            for s in (-1,1):
                p = tuple(emb(v)*(s if j in (1,4,6) else 1) for j,v in enumerate(pos))
                assert all(not f(*p) for f in Z.gens())
                assert inward(*p)
                points.add(p)
        assert len(points) == count

        # Compute the stabilizer and the required Taylor tensors directly.
        pin = [v for v in rr if phase(v)==1]
        lines = [affine]+[C.row(j) for j in range(7)]
        blocks = {6:[[0,1],[2,4,5,6,7]],4:[[1,3],[2],[5,6,7]],
                  2:[[0,1,3,4,5,6,7]]}[k]
        assert len(pin) == sum(len(L)*(len(L)+1) for L in blocks)
        for L in blocks:
            for u in range(len(L)):
                r = vector(QQ,[0]*7)
                for j in L[u:]:
                    r += lines[j]
                    assert r in pin
        data = [(v,b*phase(v)) for v,b in weights(i).items()]
        a = [M*v for v in lines]
        if k==4:
            a.append(rad)
        a = [tuple(int(2*d) for d in r) for r in a]
        projected = [([sum(c*d for c,d in zip(v,r)) for r in a],b) for v,b in data]

        @lru_cache(None)
        def moment(*idx):
            return sum(b*product(x[j] for j in idx) for x,b in projected)

        # By root symmetry, invariant jets are determined on one line of
        # each block for the quadratic and an adjacent pair for each cubic.
        for L in blocks:
            j = L[0]
            assert not moment(j,j)
            if len(L)>=2:
                assert moment(j,j,L[1])
            if k==4:
                assert moment(j,j,8)
        if k==4:
            assert not moment(8) and not moment(8,8) and moment(8,8,8)
        print("E7 node",k,"residual quotient points",count,"representative",pos,
              "first inward",inward(*pos),flush=True)


def product(xs):
    y=1
    for a in xs:
        y*=a
    return y


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
