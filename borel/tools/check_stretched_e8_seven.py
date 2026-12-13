"""Independent root, character and graph checks for STRETCHED_E8_SEVEN."""

from collections import Counter
from itertools import combinations
from sage.all import (
    QQ, ZZ, WeylCharacterRing, RootSystem, PolynomialRing, prod, vector,
)


def roots():
    # Start directly from Sage's E8 ambient root list.
    A = RootSystem("E8").ambient_space()
    roots0 = [vector(QQ,r.to_vector()) for r in A.roots()]
    h = vector(QQ,[QQ(1)/2]*8)
    assert h in roots0
    levi = {tuple(v) for v in roots0 if not v*h}
    inward = {tuple(v-h/2) for v in roots0 if v*h == 1}
    subsets = lambda d:{tuple(QQ(int(j in p))-QQ(d)/8 for j in range(8))
                         for p in combinations(range(8),d)}
    diff = {tuple(int(j==i)-int(j==k) for j in range(8))
            for i in range(8) for k in range(8) if i!=k}
    assert levi == diff | subsets(4)
    assert inward == subsets(2) | subsets(6)
    print("The two E8 root levels give precisely the required A7 restrictions.")


def characters():
    W = WeylCharacterRing("E7",style="coroots")
    h = W.fundamental_weights()
    assert W(h[7]).symmetric_power(2) == W(2*h[7])+W(h[1])
    # Also compute the full first two E8 radial layers by Demazure operators.
    # Truncate by the omitted root using linear differences from the vertex.
    from sage.all import CartanMatrix, WeylGroup
    A = CartanMatrix("E8")
    d = {tuple(int(i==6) for i in range(8)):1}
    roots0 = [tuple(map(int,row)) for row in A]
    for i in WeylGroup("E8").long_element().reduced_word():
        j = int(i)-1
        c = Counter()
        for v,b in d.items():
            for k in range(min(0,v[j]+1),max(0,v[j]+1)):
                w = tuple(a-k*u for a,u in zip(v,roots0[j]))
                c[w] += b if v[j]>=0 else -b
        d = {v:b for v,b in c.items() if b}
    radial = tuple(map(int,A.inverse().row(7)))
    actual = Counter()
    for v,b in d.items():
        if sum(a*u for a,u in zip(v,radial)) == radial[6]-1:
            actual[v[:7]] += b
    expected = (W(h[7])**2-W(2*h[7])).weight_multiplicities()
    rr = W.simple_roots()
    assert actual == {tuple(int(w.scalar(rr[i+1])) for i in range(7)):b
                      for w,b in expected.items()}
    print("Full E8 first inward layer and E7 symmetric square passed.")


def expansions():
    K = QQ.extension(PolynomialRing(QQ,"j").gen()**2+1,"i")
    i = K.gen()
    R = PolynomialRing(K,"a")
    a = R.fraction_field().gen()
    b = i/a
    t = [a]*4+[b]*4
    e = lambda t,k:sum(prod(p) for p in combinations(t,k))
    assert e(t,2)+e([1/x for x in t],2)==0
    assert sum(t)*sum(1/x for x in t)-1+e(t,4) == -((a*a+b*b)/(a*b))**2-3
    h = sum((int(0 in p)-int(1 in p))**2*
            (prod(t[j] for j in p)+prod(1/t[j] for j in p))
            for p in combinations(range(8),2))
    assert h == 4*(a*a-b*b)
    R = PolynomialRing(QQ,7,"x")
    x = list(R.gens())+[-sum(R.gens())]
    assert sum((u+v)**3 for u,v in combinations(x,2)) == 4*sum(u**3 for u in x)
    assert (-56)//2-(-7)==-21
    print("The pinned expansions and scalar inward coefficient passed.")


def partitions(n):
    if n==0:
        yield []
        return
    for p in partitions(n-1):
        for j in range(1+max(p,default=-1)+1):
            yield p+[j]


def graphs():
    counts=[]
    for c in partitions(8):
        u = Counter(c[:4])
        v = Counter(c[4:])
        pairs = [(i,j) for i,j in combinations(range(8),2) if c[i]!=c[j]]
        p = sum(i<4<=j for i,j in pairs)
        assert 2*(2*p-len(pairs)) == sum((u[k]-v[k])**2 for k in set(c))
        assert not pairs or len(pairs)!=3*p
        counts.append(len(pairs))
    assert len(counts)==4140
    print("All eight-position set partitions passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    roots()
    characters()
    expansions()
    graphs()
