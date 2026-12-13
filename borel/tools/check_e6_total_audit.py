"""Independent exact checks of the E6 total at lambda=rho+2(4 omega1+omega3).

Run sage -python tools/check_e6_total_audit.py in borel.
All projective-chart ideals here are computed over QQ.
"""
from collections import Counter
from itertools import combinations

from sage.all import Partitions, PolynomialRing, QQ, RootSystem


def smoothness():
    # Support has at most 5 actual letters. A one-variable repeated
    # specialization with multiplicity >=2 is nonzero at 1. For the
    # others set the first distinct value to 1. Check even if another
    # variable specializes to 0. With support 5 and five distinct
    # values use the coefficient argument in the note.
    tested = []
    for n in range(2, 6):
        for mu in Partitions(n):
            if len(mu) == 5:
                continue
            R = PolynomialRing(QQ, len(mu), "u")
            u = R.gens()
            h = [R.one()] + [R.zero()]*6
            for x, count in zip(u, mu):
                for _ in range(count):
                    for j in range(1,7):
                        h[j] += x*h[j-1]
            f = h[1]*h[5]-h[6]
            if len(mu) == 1:
                assert f(1) != 0
            else:
                ideal = R.ideal([f.derivative(x) for x in u] + [u[0]-1])
                assert list(ideal.groebner_basis()) == [1], mu
            tested.append(tuple(mu))
    print("Rational support and gradient chart checks:", tested)


def root_and_faces():
    # Highest weights in simple-root coordinates, and the central
    # generator represented by the chosen oriented wall.
    R = RootSystem(["E",6])
    P = R.weight_space()
    om = P.fundamental_weights()
    nu = 4*om[1]+om[3]
    lam = P.rho()+2*nu
    Ainv = R.cartan_type().cartan_matrix().inverse()
    def rootcoords(wt):
        return Ainv * wt.to_vector()
    for wt in [nu,lam]:
        assert all(x.denominator() == 1 for x in rootcoords(wt))
    assert any(x.denominator() == 3 for x in rootcoords(om[3]))
    assert P.weyl_group().long_element().action(om[3]) == -om[5]
    dyn = R.dynkin_diagram()
    for omit, a, chain, expected in [
        (3,1,[6,5,4,2],None),
        (5,6,[1,3,4,2],(5,1,0,0,0)),
    ]:
        assert all(not dyn.has_edge(a,j) for j in chain)
        assert all(dyn.has_edge(i,j) for i,j in zip(chain,chain[1:]))
        parts = tuple(sum(nu[i] for i in chain[k:]) for k in range(5))
        assert parts == (expected or (0,)*5)
        assert nu[a] == (4 if omit == 3 else 0)
    print("Root coefficients", rootcoords(lam), rootcoords(om[3]))

def signed_flats():
    edges = list(combinations(range(5), 2))
    baseline = 0
    residual = Counter()
    for mask in range(1 << len(edges)):
        # Active equations y_i=-y_j. Work directly on all graphs
        # and keep precisely the consistent transitively closed sets.
        adj = [[] for _ in range(5)]
        for k,(i,j) in enumerate(edges):
            if (mask >> k) & 1:
                adj[i].append(j)
                adj[j].append(i)
        signs = [0] * 5
        shape = []
        valid, mu = True, 1
        for root in range(5):
            if signs[root]:
                continue
            todo = [root]
            signs[root] = 1
            sizes = Counter()
            edge_sum = 0
            while todo:
                i = todo.pop()
                sizes[signs[i]] += 1
                edge_sum += len(adj[i])
                for j in adj[i]:
                    if signs[j] == signs[i]:
                        valid = False
                    if not signs[j]:
                        signs[j] = -signs[i]
                        todo.append(j)
            a,b = sorted((sizes[1], sizes[-1]))
            if edge_sum != 2*a*b:
                valid = False
            if valid and a == 2:
                mu *= 2**b-1
            shape.append(a+b)
        if not valid:
            continue
        edges_count = bin(mask).count('1')
        r = len(shape)
        if r == 1:
            baseline += edges_count*mu
        else:
            d = 6**(r-1) - shape.count(1)
            residual[tuple(sorted(shape,reverse=True))] += (
                (edges_count+1)*mu*2**(r-1)*d)
    n3 = baseline * (1 + 8)
    n5 = baseline + sum(residual.values())
    print("Baseline", baseline, "residual by shape", sorted(residual.items()))
    print("Omit 3", n3, "omit 5", n5, "difference", n5-n3)
    assert (n3,n5) == (3960,78206)
    assert (n5-n3)%3 == 2


if __name__ == "__main__":
    smoothness()
    root_and_faces()
    signed_flats()
