"""Checks for E6_ALL_BRANCH.md, from E6 simple roots. Run with Python and SymPy."""
from itertools import combinations, product
from math import prod

import sympy as s


nodes = set(range(1, 7))
edges = [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6)]
C = 2 * s.eye(6)
for i, j in edges:
    C[i-1, j-1] = C[j-1, i-1] = -1
D = C.inv()
opp = dict(enumerate([6, 2, 5, 4, 3, 1], 1))
assert C.det() == 3 and max(D) == 6
assert all(D[i-1, j-1] == D[opp[i]-1, opp[j]-1] for i in nodes for j in nodes)


def adj(i):
    return {j for j in nodes if C[i-1, j-1] == -1}


def roots():
    row = [s.eye(6)[:, i] for i in range(6)]
    for v in row:
        for i in range(6):
            w = v - (C * v)[i] * s.eye(6)[:, i]
            if w not in row:
                row.append(w)
    assert len(row) == 72
    return [r for r in row if sum(r) > 0]


def components(S):
    unused = nodes.difference(S)
    while unused:
        h = {min(unused)}
        while True:
            more = set().union(*map(adj, h)).intersection(unused).difference(h)
            if not more:
                break
            h.update(more)
        unused -= h
        if max(len(adj(i) & h) for i in h) == 3:
            assert h == {2, 3, 4, 5}
            yield (3, 4, 2, 5), 'D', {1: 1, 6: 4}
            continue
        chain = [min(i for i in h if len(adj(i) & h) <= 1)]
        while set(chain) != h:
            chain.append(next(iter((adj(chain[-1]) & h) - set(chain))))
        J = {i: chain.index(next(iter(adj(i) & h))) + 1 for i in S if adj(i) & h}
        yield tuple(chain), len(chain) + 1, J


def simple(arms):
    return (all(n != 'D' and len(J) == 1 and next(iter(J.values())) in (1, n-1)
                for h, n, J in arms)
            and len({next(iter(J)) for h, n, J in arms}) == len(arms))


def defining(arms):
    return all(n != 'D' and len(set(J.values())) == 1
               and next(iter(J.values())) in (1, n-1) for h, n, J in arms)


def model(n, k):
    # Coroot pairings, with A chains oriented so the first attachment is defining.
    if n == 'D':
        delta = s.Matrix([[1, -1, 0, 0], [0, 1, -1, 0],
                          [0, 0, 1, -1], [0, 0, 1, 1]])
        if k == 1:
            return {tuple(delta * (e * s.eye(4)[:, i])) for e in (-1, 1) for i in range(4)}
        assert k == 4
        return {tuple(delta * s.Matrix(e) / 2) for e in product((-1, 1), repeat=4)
                if prod(e) == 1}
    return {tuple(int(i+1 in I) - int(i in I) for i in range(n-1))
            for I in combinations(range(n), k)}


def verify_layers(S, arms, positive):
    first = [r for r in positive if sum(r[i-1] for i in S) == 1]
    for i in S:
        actual = [tuple((C*r)[a-1] for h, n, J in arms for a in h)
                  for r in first if r[i-1] == 1]
        target = [model(n, J[i]) if i in J else {(0,) * len(h)} for h, n, J in arms]
        assert set(actual) == {sum(choice, ()) for choice in product(*target)}
        assert len(actual) == prod(map(len, target))
    if len(S) == 2:
        i, j = S
        a, b = [D[i-1, l-1] for l in S], [D[j-1, l-1] for l in S]
        for h, n, J in arms:
            if len(J) < 2:
                continue
            if n == 'D':
                assert S == (1, 6)
                continue
            c_ratio = s.Rational(J[j]*(n-J[j]), J[i]*(n-J[i]))
            if c_ratio == 1:
                if S == (3, 5):
                    assert a == b[::-1] and a[0] != a[1]
                else:
                    assert a != b and (all(x <= y for x, y in zip(a, b))
                                       or all(x >= y for x, y in zip(a, b)))
            else:
                assert max(c_ratio, 1/c_ratio) in (s.Rational(3, 2), s.Rational(4, 3))


def lower_coeffs(S, arms):
    w = s.zeros(1, 6)
    for i in S:
        if not defining(arms):
            w[i-1] = 4
        else:
            w[i-1] = (1 + sum(i in J for h, n, J in arms)
                      - int(any(set(J) == {i} for h, n, J in arms)))
    return w * D


def small_weights(S, arms):
    w = lower_coeffs(S, arms)
    assert all(w[i-1] >= s.Rational(20, 3) for i in S)
    sizes = []
    for d in product(range(1, 7 - len(S)), repeat=len(S)):
        if sum(d) >= 6:
            continue
        l = s.Matrix([d[S.index(i)] if i in S else 0 for i in range(1, 7)])
        a = D * l
        if any(v.q != 1 for v in a):
            continue
        m = w.dot(l)
        t = 2 if all(l[i-1] == l[opp[i]-1] for i in nodes) else 1
        assert m.q == 1 and m >= 16
        assert 2200 * l.dot(a)**3 < 7 * 2**(t*(m-1)-5)
        sizes.append(int(m))
        for h, n, J in arms:
            if n != 'D':
                assert (sum(a[i-1]*J[i] for i in J) / n).q == 1
    return sizes


def check_A():
    # Axial first derivative and Hessian on the standard perpendicular summand.
    t, u = s.symbols("t u", nonzero=True)
    for n in (3, 4, 5):
        for k in range(1, n):
            x = [t, u, 1/u] + [1] * (n-3)
            e = sum(prod(row) for row in combinations(x, k))
            e0 = e.subs(u, 1)
            Dk = n-k+k*t
            assert not s.cancel(t*s.diff(e0, t)/e0 - s.Rational(k, n)
                                - k*(n-k)*(t-1)/(n*Dk))
            assert not s.diff(e, u).subs(u, 1)
            perp = s.diff(e, u, 2).subs(u, 1) / (2*e0)
            assert not s.cancel(perp - k*(n-k)*(Dk-1-t)/((n-1)*(n-2)*Dk))
    # The exterior square alone on five letters.
    points = [1, 1, 1, -2, -2]
    G = s.zeros(5, 1)
    H = s.zeros(5)
    val = 0
    for i, j in combinations(range(5), 2):
        w = s.eye(5)[:, i] + s.eye(5)[:, j] - s.ones(5, 1) * s.Rational(2, 5)
        c = points[i]*points[j]
        G += c*w
        H += c*w*w.T
        val += c
    assert val == -5 and prod(points) == 4 and not any(G) and H.rank() == 4


def check_D():
    V = [e*s.eye(4)[:, i] for e in (-1, 1) for i in range(4)]
    W = [s.Matrix(sig)/2 for sig in product((-1, 1), repeat=4) if prod(sig) == 1]
    R = s.eye(4) - s.ones(4, 4)/2
    assert R*R.T == s.eye(4)
    both = {tuple(2*R*w)+(sgn,) for sgn, T in [(-1, V), (1, W)] for w in T}
    assert both == {e for e in product((-1, 1), repeat=5) if prod(e) == 1}
    assert D[:, 0]+D[:, 5] == s.Matrix([2, 2, 3, 4, 3, 2])
    x, a, b = s.symbols("x a b", nonzero=True)
    t = x**2
    X = t + 1/t
    for T, m, h in [(V, (t-1/t)/(X+6), 2/(X+6)), (W, (t-1)/(2*(t+1)), s.Rational(1,4))]:
        p = sum(x**(2*v[0]) for v in T)
        assert not s.cancel(sum(v[0]*x**(2*v[0]) for v in T)/p - m)
        for j in range(1, 4):
            assert not s.cancel(sum(v[j]*x**(2*v[0]) for v in T))
            assert not s.cancel(sum(v[j]**2*x**(2*v[0]) for v in T)/p - h)
    crit = a*(t-1/t)/(X+6) + b*(t-1)/(2*(t+1))
    assert not s.cancel(crit*2*(t+1)*(X+6)/(t-1) - ((2*a+b)*X+4*a+6*b))


def main():
    positive = roots()
    found, count, short = {}, 0, []
    for r in range(2, 7):
        for S in combinations(sorted(nodes), r):
            arms = list(components(S))
            if simple(arms):
                continue
            count += 1
            verify_layers(S, arms, positive)
            short.extend(small_weights(S, arms))
            if tuple(sorted(opp[i] for i in S)) >= S:
                nm = ''.join(map(str, S))
                found[nm] = defining(arms)
                if found[nm] and all(n == 2 for h, n, J in arms):
                    assert (len({tuple(sorted(J)) for h, n, J in arms}) >= 2
                            or set(S).difference(*[set(J) for h, n, J in arms]))
    assert count == 45 and len(found) == 27
    mixed = {S for S in found if not found[S]}
    assert mixed == set('12 13 15 16 125 126 136 1236'.split())
    assert min(short) == 16
    assert 2200*6**3*6**6 < 7*2**34 and 7**6 < 2**6 * 6**6
    assert s.Rational(120**2, 3) * s.Rational(22, 7)**6 < 2200**2
    check_A()
    check_D()
    print("E6 nonsimple supports with >=2 labels:", count, "orbits:", len(found))
    print("Mixed:", sorted(mixed), "root-lattice inputs at sum <6:", len(short))
    print("Minimum certified slice size:", min(short), "all branch checks passed.")


if __name__ == "__main__":
    main()
