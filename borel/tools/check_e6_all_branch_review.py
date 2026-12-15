"""Cubic surface and chamber-simplex checks for E6 radial-slice monodromy.

Use the Picard lattice of the cubic surface for the roots, avoiding
the orbit-generation code.  Verify D4 triality, the index of the
half-spin chart and the small-input argument. Requires SymPy.
"""
from itertools import combinations, product
from math import gcd, prod

from sympy import Matrix, Rational, diag, eye, ones, zeros


# Negative of the intersection form, and a basis of simple roots in K^perp.
form = diag(-1, 1, 1, 1, 1, 1, 1)
H, *E = [eye(7)[:, i] for i in range(7)]
chain = [u - v for u, v in zip(E, E[1:])]
triples = [H - u - v - w for u, v, w in combinations(E, 3)]
basis = Matrix.hstack(*(chain[:1] + [triples[0]] + chain[1:]))
C = basis.T * form * basis
D = C.inv()
heights = ones(1, 6) * D
roots = ([u - v for u, v in combinations(E, 2)] + triples
         + [2*H - sum(E, zeros(7, 1))])
positive = [D * basis.T * form * v for v in roots]
assert C.det() == 3 and len({tuple(r) for r in positive}) == 36
assert all(v.dot(C*v) == 2 and all(x.is_Integer and x >= 0 for x in v)
           for v in positive)
assert tuple(heights) == (8, 11, 15, 21, 15, 8)

nodes = set(range(6))
adj = [{j for j in nodes if C[i, j] == -1} for i in range(6)]
opposition = (5, 1, 4, 3, 2, 0)


def first(S):
    return [r for r in positive if sum(r[i] for i in S) == 1]


def code(S):
    return ''.join(str(i + 1) for i in sorted(S))


def arms(S):
    left = nodes - S
    while left:
        w = {left.pop()}
        while True:
            more = set.union(*(adj[i] & left for i in w))
            if not more:
                break
            w.update(more)
            left -= more
        parents = {i for i in S if adj[i] & w}
        attached = set.union(*(adj[i] & w for i in parents))
        defining = len(attached) == 1 and len(adj[next(iter(attached))] & w) <= 1
        yield parents, defining


def row(S):
    data = list(arms(S))
    defining = all(ok for parents, ok in data)
    c = zeros(1, 6)
    for i in S:
        c[i] = (1 + sum(i in parents for parents, _ in data)
                - int(any({i} == parents for parents, _ in data))) if defining else 4
    return c * D, defining


def degree_bounds():
    assert Rational(51840, 3*prod(heights)) == Rational(2, 385)
    mixed, small = set(), set()
    cases = []
    total = 0
    for size in range(2, 7):
        for subset in combinations(sorted(nodes), size):
            S = set(subset)
            if len(first(S)) == 6:
                continue
            total += 1
            w, defining = row(S)
            assert all(32 * heights[i] <= 45 * w[i] for i in S)
            if code(S) > code(opposition[i] for i in S):
                continue
            if not defining:
                mixed.add(code(S))
            m0 = sum(w[i] for i in S)
            if m0 >= 28:
                continue
            small.add(code(S))
            # Vary only the entries fitting the available budget.
            limits = [range(1, 2+int((28-m0)/w[i])) for i in subset]
            for labels in product(*limits):
                v = zeros(6, 1)
                for i, value in zip(subset, labels):
                    v[i] = value
                m = w.dot(v)
                if m >= 28 or any(not a.is_Integer for a in D*v):
                    continue
                assert all(v[i] == v[opposition[i]] for i in nodes)
                cases.append((code(S), labels, int(m)))
    assert total == 45
    assert mixed == set('12 13 15 16 125 126 136 1236'.split())
    assert small == set('12 16 23 24 34 35'.split())
    assert sorted(cases) == [('16', (1, 1), 16), ('24', (1, 1), 23), ('35', (1, 1), 24)]
    for m, t in ((16, 2), (28, 1)):
        assert Rational(2, 385) * Rational(45*m, 32)**6 < 7 * 2**(t*(m-1)-5)
    assert 17**6 < 2 * 16**6 and 2**6 < 2**15
    print("45 supports, height bound 45/32 and small rows", cases)


def balanced():
    # The D4 simple roots place node 3 at the vector end and node 5
    # at an even half-spin end.  Compute 2 times the quotient matrix.
    B = eye(4)
    r, s, t, u = (B[:, j] for j in range(4))
    central = Matrix.hstack(t-u, r-s, s-t, t+u)
    assert central.T * central == C[1:5, 1:5]
    D4 = central.T.inv() * C[1:5, :]
    rho = 2*eye(4) - ones(4, 4)
    quotient = (rho * D4).col_join(Matrix([[-1, 0, 0, 0, 0, 1]]))
    assert all(a.is_Integer for a in quotient)
    nu = D[:, 0] + D[:, 5]
    assert tuple(nu) == (2, 2, 3, 4, 3, 2)
    assert quotient * nu == zeros(5, 1)
    assert all(len({int(c) % 2 for c in quotient[:, j]}) == 1 for j in nodes)
    minors = [int(quotient[:, list(idx)].det()) for idx in combinations(sorted(nodes), 5)]
    index = 0
    for d in minors:
        index = gcd(index, d)
    assert index == 16
    selected = first({0, 5})
    assert len(selected) == 16
    actual = {tuple(quotient*v) for v in selected}
    expected = {v for v in product([-1, 1], repeat=5) if prod(v) == 1}
    assert actual == expected
    print("Balanced 16 quotient, kernel, lattice index", index, "and all signed weights")


def unequal():
    # Traceless Hessian of log e_2 at the nonconstant stationary tuple.
    x = Matrix([1, 1, 1, -2, -2])
    s = sum(x)
    f = (s*s - x.dot(x))/2
    grad = diag(*x) * (s*ones(5, 1)-x)
    assert f == -5 and grad == -2*ones(5, 1)
    hess = (diag(*grad) + x*x.T - diag(*(y*y for y in x)))/f
    hess -= grad*grad.T/f**2
    block = Matrix.hstack(*(eye(5)[:, i] - eye(5)[:, 4] for i in range(4)))
    operator = (block.T * block).inv() * block.T * hess * block
    assert operator.eigenvals() == {Rational(3, 5): 2, Rational(6, 5): 1,
                                    Rational(-6, 5): 1}
    print("Unequal e_2 stationary tuple has logarithmic eigenvalues", operator.eigenvals())


if __name__ == "__main__":
    balanced()
    unequal()
    degree_bounds()
