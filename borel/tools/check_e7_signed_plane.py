"""Exact controls for E7_SIGNED_PLANE.md and E7_D6_EDGE.md.

Run python tools/check_e7_signed_plane.py. Standard library only.
Structural root checks are exhaustive. The numerical inputs to the
alternant and minor checks are exact sample controls, not a rank bound.
"""
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import combinations
from math import prod


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def mul(A, v):
    return tuple(dot(row, v) for row in A)


def det(M):
    m = [list(map(Q, r)) for r in M]
    a = Q(1)
    for i in range(len(m)):
        for j in range(i, len(m)):
            if m[j][i]:
                break
        else:
            return Q(0)
        if j != i:
            m[i], m[j] = m[j], m[i]
            a = -a
        a *= m[i][i]
        for j in range(i + 1, len(m)):
            c = m[j][i] / m[i][i]
            m[j] = [x - c * y for x, y in zip(m[j], m[i])]
    return a


def vand(X):
    return prod(b-a for a, b in combinations(X, 2))


def dd(X, Y):
    return sum(Q(y) / prod(x-z for z in X if z != x) for x, y in zip(X, Y))


# Dynkin indices in code start at 0. B=twice the inverse Cartan matrix.
edges = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7)]
A = [tuple(2 if i == j else -int((min(i, j), max(i, j)) in edges)
           for i in range(1, 8)) for j in range(1, 8)]
B = [(4,4,6,8,6,4,2), (4,7,8,12,9,6,3), (6,8,12,16,12,8,4),
     (8,12,16,24,18,12,6), (6,9,12,18,15,10,5),
     (4,6,8,12,10,8,4), (2,3,4,6,5,4,3)]
assert det(A) == 2
assert all(mul(B, row) == tuple(2*x for x in unit(7, i)) for i, row in enumerate(A))
assert all(x % 2 == 0 for i in (0,5) for x in B[i])
assert all(a <= b <= 2*a for a, b in zip(B[0], B[5]))
assert sum(B[0]) < sum(B[5]) < 2*sum(B[0])
assert (B[0][0], B[0][5], B[5][5]) == (4,4,8)  # plane Gram by inversion
om = [unit(7, i) for i in range(7)]
J = (1,2,3,4,6)


def refl(wt, i):
    return tuple(x - wt[i] * y for x, y in zip(wt, A[i]))


def act(wt, word):
    for i in word:
        wt = refl(wt, i)
    return wt


def orbit(start):
    words = {start: ()}
    queue = deque([start])
    while queue:
        t = queue.popleft()
        for i in range(7):
            v = refl(t, i)
            if v not in words:
                words[v] = words[t] + (i,)
                queue.append(v)
    return words


def rootvec(v):
    w = mul(B, v)
    assert all(x % 2 == 0 for x in w)
    return tuple(x // 2 for x in w)


roots = orbit(A[0])
assert len(roots) == 126 and om[0] in roots
pos = [rootvec(v) for v in roots if min(rootvec(v)) >= 0]
assert len(pos) == 63
proj = Counter((v[0], v[5]) for v in pos)
assert proj[0,0] == 13 and proj[1,0] == 8 and proj[0,1] == 16
assert proj[0,2] == 1
print("E7 positive root projections", sorted(proj.items()))

# The even D4 sign subgroup differences generate D4 already on roots.
# Its orthogonal projection in vector coordinates is determined by the
# four Dynkin pairings against e1-e2, e3-e4, e2-e3, e3+e4.
def d4(v):
    x3, x4 = Q(v[2] + v[4], 2), Q(v[4] - v[2], 2)
    x2 = v[3] + x3
    return (v[1] + x2, x2, x3, x4)


central = {d4(v) for v in roots if all(rootvec(v)[i] == 0 for i in (0,5,6))}
assert len(central) == 24
diffs = {tuple(2*x if i in pair else 0 for i, x in enumerate(d4(v)))
         for v in roots for pair in combinations(range(4), 2)}
assert central <= diffs
assert sub(refl(A[5], 6), A[5]) == A[6]
assert any(x % 2 for x in B[6]) and not any(d4(om[6]))
xi = tuple(x+y for x, y in zip(om[6], A[5]))
assert refl(xi, 6) == xi and any(x % 2 for x in mul(B, xi))

for k, size, expected in [(0,20,((-1,0),(1,1))), (5,30,((1,2),(0,-1)))]:
    nodes = J[:-1] + (0,) if k == 0 else J + (5,)
    t = (1,)*7
    w = []
    while any(t[i] > 0 for i in nodes):
        i = next(i for i in nodes if t[i] > 0)
        t = refl(t, i)
        w.append(i)
    assert len(w) == size
    def proj_w(i):
        v = rootvec(act(A[i], w))
        return v[0], v[5]
    assert all(proj_w(i) == (0,0) for i in J)
    assert tuple(proj_w(i) for i in (0,5)) == expected

# Check every Weyl coset indexed by inverse images of the omitted
# fundamental weight. The mod-two tests are invariant under left Levi
# action (zero class or half-integral D coordinates).
for k in (0,5):
    words = orbit(om[k])
    for v, word in words.items():
        n = rootvec(sub(om[k], v))
        if not word:
            assert not any(n)
            continue
        assert min(n) >= 0 and n[k] >= 1
        if k == 0 and n[0] == 1:
            m = act(om[0], reversed(word))
            assert (m[1] + m[2]) % 2 == 1  # D6 spin parity
        if k == 5:
            m = act(om[6], reversed(word))
            if not n[6]:
                assert all(m[i] % 2 == 0 for i in range(5))
            if sum(n) == n[5] + n[6] == 2 and n[5] == n[6] == 1:
                assert (m[1] + m[4]) % 2 == 1  # D5 spin parity
            if n == om[5]:
                m = act(om[5], reversed(word))
                assert (m[1] + m[4]) % 2 == 1
    print("Checked cosets at node", k+1, len(words))

# Reconstruct the projected character by the full E7 Weyl sum grouped
# ONLY by D4+A1, independently of either D5 or D6 angular formula.
base = tuple(a+b for a, b in zip(om[0], om[5]))
words = list(orbit(base).values())
assert len(words) == 7560
inner = [v for v in pos if not v[0] and not v[5]]
den = prod(sum(v) for v in inner)


def numerator(X):
    ans = Counter()
    for word in words:
        Y = act(X, reversed(word))
        dx = sub(X, Y)
        i, j = dot(B[0], dx)//2, dot(B[5], dx)//2
        dim, rem = divmod(prod(dot(v, Y) for v in inner), den)
        assert not rem
        ans[i,j] += (-1)**len(word) * dim
    return {k: v for k, v in ans.items() if v}


def denominator():
    p = {(0,0):1}
    for v in pos:
        if v[0] or v[5]:
            q = Counter(p)
            for (i, j), x in p.items():
                q[i+v[0],j+v[5]] -= x
            p = {k: x for k, x in q.items() if x}
    return p


def order(num, col, index):
    row = [(ij[1-col], x) for ij, x in num.items() if ij[col] == index]
    assert row
    return next(d for d in range(len(row))
                if sum(x * (-1)**j * j**d for j, x in row))


denom = denominator()
assert numerator((1,)*7) == denom
# D6 has one root of angular degree two, contributing a common
# simple zero of the confluent denominator at the negative pin.
assert order(denom, 0, 0) == 1 and order(denom, 1, 0) == 0
samples = [
    # shifted labels, D6 pin order, D5 pin order
    ((2,2,2,2,2,2,2), 16, 8),
    ((3,2,2,2,2,2,2), 16, None),
    ((2,2,2,2,2,2,3), 6, 8),
    ((2,2,2,2,2,3,2), None, 8),
    ((2,2,3,2,2,2,2), 2, None),
]
for X, m6, m5 in samples:
    p = numerator(X)
    assert p[0,0] > 0 and (0,1) not in p and (1,0) not in p
    if m6 is not None:
        assert order(p, 0, 0)-1 == m6
    if m5 is not None:
        assert order(p, 1, 0) == m5
    if m6 == 16 and X[0] % 2:
        assert order(p, 0, X[0])-1 == 2
        assert all(order(p, 0, i)-1 >= 2 for i in {i for i,j in p if i < 2*X[0]})
    if m5 == 8 and X != (2,)*7:
        k = X[5] if X[5] % 2 else X[5]+X[6]
        assert order(p, 1, k) == 1
        assert all(order(p, 1, j) >= 8 for j in {j for i,j in p if j < k})
    print("Shift", X, "pin orders D6, D5", order(p, 0, 0)-1, order(p, 1, 0))

# Check the positive-minor formulas in E7_D6_EDGE.md by direct exact
# hyperbolic derivatives at s=log 4 (both parity types). The kernels
# are signed separately when forming the actual alternant.
for half in (False, True):
    E = [Q(i) + Q(int(half),2) for i in (0,1,3,5,6,9)]
    X = [e**2 for e in E]
    c = [Q(1,prod(x-y for y in X if y != x)) for x in X]
    h = [e if half else Q(1) for e in E]
    signs = [(-1)**int(e) for e in E]
    def K(i,d):
        z = Q(2)**int(2*E[i])
        return E[i]**d * (z+(-1)**(d+int(half))/z) / (2*h[i])
    def M(I):
        return det([[K(i,d) for i in I] for d in range(len(I))])/vand([X[i] for i in I])
    ids = tuple(range(6))
    Y = [M(ids[:i]+ids[i+1:])/h[i] for i in ids]
    assert all(a>b>0 for a,b in zip(Y,Y[1:]))
    for J3 in combinations(ids,3):
        assert dd([X[i] for i in J3], [Y[i] for i in J3])>0
        I = tuple(i for i in ids if i not in J3)
        Z = [h[i] * M(I+(i,)) for i in J3]
        assert 0 < Z[0] < Z[1] < Z[2]
        lhs = dd([X[i] for i in J3], [signs[i]*z for i,z in zip(J3,Z)])
        mat = [[K(i,d) for i in I] + [sum(c[i]*signs[i]*h[i]*K(i,d) for i in ids)]
               for d in range(4)]
        assert lhs == det(mat)/vand([X[i] for i in I])
    f = [sum(c[i]*signs[i]*h[i]*K(i,d) for i in ids) for d in range(4)]
    mat = [[x**j for x in X] for j in range(4)]
    mat += [[signs[i]*h[i]*K(i,d) for i in ids] for d in range(2)]
    assert abs(det(mat)/vand(X)) == abs(f[0]*f[3]-f[1]*f[2])

# Check the fifth derivative used in the integral argument by formal
# recurrence, evaluating polynomials at enough points for their degree.
# After k derivatives in b^2 the numerator over 2^k b^(2k-1) evolves
# by p -> b*p'-(2k-1)p + b*partner, exchanging sinh and cosh.
a,b = [1],[0]  # after first derivative, cosh coefficient one
for k in range(1,5):
    def nxt(p,q):
        return [
            v + w for v,w in zip([(j-(2*k-1))*v for j,v in enumerate(p)]+[0],[0]+q)]
    a,b = nxt(a,b),nxt(b,a)
assert a[:5] == [105,0,45,0,1] and b[:5] == [0,-105,0,-10,0]
for t in range(5):
    assert sum((v+w)*t**j for j,(v,w) in enumerate(zip(a,b))) == (
        (t-2)**2*(t-3)**2 + 8*(t-2)**2 - 13*(t-2) + 11)
print("All E7 structural, alternant and minor checks passed.")
