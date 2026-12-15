"""Polar degrees of S_{a,b} by the collision recurrence. Python 3, SymPy for nodes."""

from collections import Counter
from functools import lru_cache
from math import comb, factorial, prod
from fractions import Fraction


@lru_cache(None)
def parts(a, b):
    """Labeled partitions by number of blocks and sizes of mixed blocks."""
    if a+b == 0:
        return {(0, ()): 1}
    counts = Counter()
    for i in range(int(a > 0), a+1):
        for j in range(int(a == 0), b+1):
            if a:
                n = comb(a-1, i-1)*comb(b, j)
            else:
                n = comb(b-1, j-1)
            block = (tuple(sorted((i, j))),) if i*j else ()
            for (p, mix), count in parts(a-i, b-j).items():
                counts[(p+1, tuple(sorted(mix+block)))] += n*count
    return dict(counts)


def smooth(dim, e):
    return (1-(1-e)**(dim+1))//e if dim >= 0 else 0


@lru_cache(None)
def stirling(n, j):
    if j < 0 or j > n:
        return 0
    if n == 0:
        return 1
    return stirling(n-1, j-1)-(n-1)*stirling(n-1, j)


@lru_cache(None)
def coeff(p, e):
    proj = sum(stirling(p,j)*smooth(j-2, e) for j in range(2,p+1))
    affine = sum(stirling(p,j)*(1-e)**(j-2) for j in range(2,p+1))
    return proj, affine


@lru_cache(None)
def correction(mix):
    if not mix:
        return 0
    if len(mix) == 1:
        a,b = mix[0]
        if a == 1:
            return 0
        return (a-1)*(b-1)*polar(a,b)[0]-1
    r = [a*b for a,b in mix]
    d = [a+b-1 for a,b in mix]
    scale = prod(d)*(sum(Fraction(x,y) for x,y in zip(r,d))-1)
    assert scale.denominator == 1
    milnor = (-1)**(len(mix)-1)*int(scale)*prod(polar(a,b)[1] for a,b in mix)
    if len(mix) == 2:
        for j,(a,b) in enumerate(mix):
            if a == 1:
                milnor += r[1-j]*polar(*mix[1-j])[2]
    return milnor-1


@lru_cache(None)
def polar(a,b):
    """Returns U, B, A, delta and the graph coefficient."""
    if a > b:
        return polar(b,a)
    n, e = a+b-2, (a-1)*(b-1)
    U = smooth(n, e) if e else n+1
    delta = (e-1)**n if e else 0
    A, omit, graph = 0, 0, 0
    for (p,mix), count in parts(a,b).items():
        if not mix:
            graph += count*(-1)**(p-1)*factorial(p-1)
        if p == 1:
            continue
        chi = count*(-1)**(p-2)*factorial(p-2)
        if not mix:
            A += chi
        elif len(mix) == 1 and mix[0][0] == 1:
            omit += chi
        if e:
            weight = count*correction(mix)
            if weight:
                proj, aff = coeff(p,e)
                U += weight*proj
                delta += (-1)**n*weight*aff
    assert delta >= 0, (a,b,U,delta)
    return U, U-omit, A, delta, abs(graph)


def ends(m):
    pos = neg = 0
    for a in range(1,m):
        b = m-a
        U, B, A, delta, graph = polar(a,b)
        pos += comb(m,a)*(a*b-1)*graph
        neg += comb(m,a)*((a-1)*(b-1)-1)*delta
    assert pos % 2 == neg % 2 == 0
    return pos//2, neg//2


def cubic_nodes():
    import sympy as s
    from itertools import combinations, permutations
    x = s.symbols("x:5")
    F = sum(prod(t) for t in combinations(x[:4], 3)) + x[4]**2*sum(x[:4])
    points = {p+(1,) for p in permutations((1,1,-1,-1))}
    points |= {p+(0,) for p in permutations((1,0,0,0))}
    assert len(points) == 10
    H = s.hessian(F, x)
    for p in points:
        values = dict(zip(x,p))
        assert all(F.diff(a).subs(values) == 0 for a in x)
        i = p.index(1)
        assert H.minor_submatrix(i,i).subs(values).det() != 0
    assert polar(2,4)[3] == 16-len(points)
    assert polar(2,2)[3] == 0 and polar(2,3)[3] == 1
    print("Cubic checked by ten independent node Hessians.")


@lru_cache(None)
def chambers(l):
    if l == 1:
        return 1
    return sum(comb(l,i)*polar(i,l-i)[4] for i in range(1,l))//2


def threshold(m):
    def degree(a,b):
        return sum(comb(b,j)*(j*(a+b)-j*(j+1)//2)*chambers(j)*chambers(b-j+1)
                   for j in range(1,b+1))
    return sum(comb(m,a+1)*(a*a-1)*degree(a,m-a-1) for a in range(2,m-1))


if __name__ == "__main__":
    cubic_nodes()
    for m in range(3,18):
        pos,neg = ends(m)
        print(m+1, [polar(a,m-a)[3] for a in range(1,m//2+1)], pos, neg,
              (pos-neg)%(m+1))
        assert pos % 2 and not neg % 2
        if (m+1) % 4 in (2,3):
            assert threshold(m) % 2 == 0
    assert ends(5) == (365,10) and threshold(5) == 450
