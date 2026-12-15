"""Exact controls for FIXED_EULER_ROTATIONS.md (Python 3, SymPy)."""

from math import prod

import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def check_e6():
    # Zero-based Bourbaki indices.
    edges = [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5)]
    C = 2 * s.eye(6)
    for i, j in edges:
        C[i, j] = C[j, i] = -1
    assert C.det() == 3
    lifts = 3 * C.inv()
    assert all(a.is_integer for a in lifts)
    active = [j for j in range(6) if any(x % 3 for x in lifts[:, j])]
    assert active == [0, 2, 4, 5]
    assert all(any(all((lifts[i, j] - m*lifts[i, 0]) % 3 == 0
                       for i in range(6)) for m in (1, 2)) for j in active)

    def reflection(i):
        return s.eye(6) - s.eye(6)[:, i] * C[i, :]

    for i, j in edges:
        w = reflection(i) * reflection(j)
        assert w**3 == s.eye(6)
        d = w - s.eye(6)
        assert all(d[k, :] == s.zeros(1, 6) for k in set(range(6)) - {i, j})
        smith = smith_normal_form(d, domain=s.ZZ)
        assert [abs(smith[k, k]) for k in range(6)] == [1, 1, 0, 0, 0, 0]
        assert any(w*lifts[:, h] == lifts[:, h] for h in active)

    independent = []
    pairs = []
    for mask in range(64):
        nodes = {i for i in range(6) if mask >> i & 1}
        sub = [(i, j) for i, j in edges if {i,j} <= nodes]
        if not sub:
            independent.append(nodes)
        if len(nodes) == 4 and len(sub) == 2 and set(sub[0]).isdisjoint(sub[1]):
            pairs.append(nodes)
    assert max(map(len, independent)) == 3
    assert pairs == [set(active)]
    print("All five parabolic A2 fixed tori are connected, with invariant center detectors.")


def check_cyclic_example():
    # Eliminate r on the angular proportionality curve.
    A, B, r, u = s.symbols("A B r u")
    a = (A+B)/3
    slopes = (A-a, B-a, -a)
    constraint = s.expand(prod(1 + r/3 + u*c for c in slopes)-1)
    linear, quadratic, cubic = [constraint.subs(r, 0).coeff(u, i) for i in (1,2,3)]
    assert linear == 0 and quadratic != 0 and cubic != 0
    assert constraint.diff(r).subs({r:0, u:0}) == 1

    # Independently compute the length of the x=0 cut by a Groebner basis.
    # g = yz*(psi-3). Invert yz with w.
    y, z, w, a, inv = s.symbols("y z w a inv")
    g = y*z*(y+z-3)+1
    dy = y*y*z-1
    prop = 3*dy-(y*z*z-1)
    # Put a=(psi-3)/D_y psi. Over beta=(1,3) the radial output is
    # x - h*a/b. Saturate to retain only the graph in this angular chart.
    elim = s.groebner([inv*dy*g-1,w*y*z-1,prop,dy*a-g],inv,w,a,z,y,domain=s.QQ)
    graph = [p for p in elim if not p.has(inv)]
    for b in range(1, 7):
        # x^h=b*(psi-3)^(b-1)*D_y psi is monic in x with nonzero
        # constant on a dense open, so specialize it directly at x=0.
        basis = s.groebner(graph + [g**(b-1)*dy],w,a,z,y,domain=s.QQ)
        LM = [p.LM().exponents for p in basis.polys]
        assert basis.is_zero_dimensional
        seen = set()
        todo = [(0,0,0,0)]
        while todo:
            m = todo.pop()
            if m in seen or any(all(i >= j for i,j in zip(m,l)) for l in LM):
                continue
            seen.add(m)
            todo.extend(tuple(v + int(k==j) for k,v in enumerate(m)) for j in range(4))
        assert len(seen) == 3*b-2 and len(seen)%3 == 1
    print("Angular graph lengths =", [3*b-2 for b in range(1,7)], "with fixed sum 1.")


if __name__ == "__main__":
    check_e6()
    check_cyclic_example()
