"""Count the full critical fiber at one ordinary Sp4 and Sp6 branch target mod 101."""

from itertools import product
from math import prod
from sage.all import GF, PolynomialRing


def check(n):
    p = 101
    field = GF(p)
    ring = PolynomialRing(field, n, names="x", order="degrevlex")
    x = ring.gens()
    T = sum(x)
    h = [2*u**2+T*u-4 for u in x]
    w2 = [u**2-4 for u in x]
    J = prod(h) + sum(w2[i]*prod(h[j] for j in range(n) if i!=j) for i in range(n))
    values = [w2[i]*(T+x[i])**2 for i in range(n)]
    gradient = [J.derivative(u) for u in x]
    for point in product(range(1,p), repeat=n):
        t=sum(point)%p
        diagonal=[(2*u*u+t*u-4)%p for u in point]
        if any(v==0 for v in diagonal):
            continue
        targets=[((u*u-4)*(t+u)**2)%p for u in point]
        if 0 in targets or len(set(targets))<n:
            continue
        if (1+sum((u*u-4)*pow(v,-1,p) for u,v in zip(point,diagonal)))%p:
            continue
        if not any(g(*point) for g in gradient):
            continue
        ideal=ring.ideal([J]+[v-c for v,c in zip(values,targets)])
        dimension=ideal.vector_space_dimension()
        if dimension==2:
            print(f"C_{n}: x={point}, squared targets={targets}; "
                  f"critical fiber length {dimension}, gradient nonzero in F101.")
            return
    raise AssertionError("no single fold found")


if __name__ == "__main__":
    check(2)
    check(3)
