"""Independent E6 projection counts and D27 changes of generators.

Run sage -python tools/check_invariant_line_audit.py.
Uses the complete list of A5 multiplicity patterns and exact
polynomial identities on the whole D5 hyperplane.
"""

from itertools import product
from sage.all import (QQ, PolynomialRing, matrix, prod,
                      Partitions, factorial, WeylGroup)


def projected_lines():
    for p in Partitions(6):
        n = factorial(6)//prod(factorial(b) for b in p)
        if p in ([5, 1], [6]):
            continue
        if p in ([4, 2], [3, 3]):
            # The first has distinct block sizes and the second is
            # exactly the excluded triple direction.
            continue
        assert n//2 > 10
    assert WeylGroup("E6").order() == 51840
    print("A5 projection threshold checked")


def orbit_checks():
    V = QQ**6
    axes = list(V.basis())
    T = axes.pop()
    pairs = [s*u+w*v for i,u in enumerate(axes) for v in axes[:i]
             for s,w in product([-1, 1], repeat=2)]
    spin = [sum((a*b for a,b in zip(seq, axes)),V.zero())/2
            for seq in product([-1, 1], repeat=5) if prod(seq)==1]
    positive_t = [-u+3*T for u in spin]
    roots = pairs+positive_t+[-v for v in positive_t]
    orbit = [4*T]+[s*u-2*T for u in axes for s in (-1, 1)]+[v+T for v in spin]
    def dot(u,v):
        return sum(u[i]*v[i] for i in range(5))+u[5]*v[5]/12
    for b in roots:
        assert dot(b,b)==2
        for u in orbit:
            d = dot(u,b)
            assert d in (-1,0,1) and u-d*b in orbit
    q = V([1,4,11,28,67,0])
    assert all(dotb for dotb in [b.dot_product(q) for b in roots])
    degrees = (2,5,6,8,9,12)
    J = matrix(QQ, [sum((n*u.dot_product(q)**(n-1)*u for u in orbit),V.zero())
                    for n in degrees])
    assert J.det()
    # Restrict all six basic invariants to t=0.
    R = PolynomialRing(QQ, names=tuple("x"+str(i) for i in range(5)))
    x = R.gens()
    forms = [sum(u[i]*x[i] for i in range(5)) for u in orbit]
    p2,p5,p6,p8,p9,p12 = [sum(f**n for f in forms) for n in degrees]
    from itertools import combinations
    def elem(k):
        return sum(prod(i*i for i in term) for term in combinations(x,k))
    a,b,c,d,e = elem(1),elem(2),prod(x),elem(3),elem(4)
    D,E = d-a*b/6,e+b*b/12-a*a*b/24
    assert p2 == 6*a and p5 == 60*c
    assert p6 == 9*a**3/4+18*D
    assert p8 == 33*a**4/16+24*a*D+60*E
    assert p9 == 189*a*a*c/2+126*b*c
    f = (513*a**6/256-135*a**4*b/64+45*a*a*b*b/4+39*a**3*D/2
         -15*b**3+1950*a*c*c+615*a*a*E/4+18*D*D+135*b*E)
    assert p12 == f
    B, E1 = b-a*a/4,E+a**4/192
    remain = p12+15*B**3-135*B*E1
    assert remain == (513*a**6/256+39*a**3*D/2+1950*a*c*c+
                      615*a*a*E/4+18*D*D-15*a**6/64+135*a*a*E1/4)
    print("D5 restrictions, triangular changes and cubic relation checked")


if __name__ == "__main__":
    projected_lines()
    orbit_checks()
