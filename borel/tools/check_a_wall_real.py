"""Exact controls for A_WALL_REAL_REVIEW.

Schur branching extracts the lowering-letter jets without the Weyl
denominator argument. A truncated direct Cauchy moment calculation checks
the logarithmic Hessian. The last tests cover exceptional letter counts,
paired walls, and disconnected product levels in the orbital comparison.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, gcd, prod

import sympy as sp


def data(labels):
    """Return partition, active nodes per lowering letter, n times heights."""
    n = len(labels) + 1
    active = [i for i, d in enumerate(labels, 1) if d]
    left, right = active[0], active[-1]
    assert left < right and active == list(range(left, right + 1))
    shape = tuple(sum(labels[j:]) for j in range(n))
    groups = tuple(max(left, min(right, i)) for i in range(1, n))
    # With lambda_i = shape_i - |shape|/n, the left powers are
    # lambda_i and the right powers are -lambda_i. Interior powers
    # are simple-root coefficients, sums of initial coordinates.
    wt = tuple(n * t - sum(shape) for t in shape)
    ntimes = wt[:left] + tuple(sum(wt[:i]) for i in range(left + 1, right))
    ntimes += tuple(-t for t in wt[right:])
    assert len(groups) == len(ntimes) == n - 1 and min(ntimes) > 0
    return shape, groups, ntimes


@lru_cache(maxsize=256)
def interlacing(shape, low, high):
    """All horizontal-strip removals of low through high boxes."""
    ranges = [range(y, x + 1) for x, y in zip(shape, shape[1:])]
    n = sum(shape)
    return tuple((mu, size) for mu in product(*ranges)
                 if n - high <= (size := sum(mu)) <= n - low)


def schur_jet(labels, free, cap):
    """All monomials of transverse degree at most cap, including multiplicities.

    Removing all entries k leaves an interlacing shape mu. The number of
    entries k is |shape|-|mu| and the deficit at k-1 is known at that step.
    One bridge k=left+1 has no corresponding lowering letter.
    """
    top, groups, _ = data(labels)
    left, right = groups[0], groups[-1]
    prefix = [sum(top[:i]) for i in range(len(top) + 1)]

    @lru_cache(None)
    def rec(row, budget):
        k = len(row)
        if not k:
            return {(): 1}
        total = sum(row)
        output = Counter()
        low, high = 0, row[0]
        if k <= left and free != k - 1:
            low = max(low, top[k - 1] - budget)
        elif k >= right + 1 and free != k - 2:
            high = min(high, budget)
        elif (left + 1 < k <= right and free != k - 2) or (
                k == left + 1 and free >= left):
            high = min(high, budget + total - prefix[k - 1])
        for mu, size in interlacing(row, low, high):
            if k == left + 1:
                if free >= left and prefix[left] - size > budget:
                    continue
                output.update(rec(mu, budget))
                continue
            if k <= left:
                idx, e = k - 1, top[k - 1] - (total - size)
            elif k >= right + 1:
                idx, e = k - 2, total - size
            else:
                idx, e = k - 2, prefix[k - 1] - size
            assert e >= 0
            b = budget - (e if idx != free else 0)
            if b >= 0:
                for seq, m in rec(mu, b).items():
                    assert len(seq) == idx
                    output[seq + (e,)] += m
        return output

    out = rec(top, cap)
    rec.cache_clear()
    return out


def vanishing_block(labels, x):
    _, groups, heights = data(labels)
    i = groups[x]
    a = labels[i - 1] // 2
    assert labels[i - 1] == 2 * a and a >= 1
    slots = [j for j, h in enumerate(groups) if x != j and abs(i - h) <= 1]

    def q(j, k):
        if j == k:
            return 2
        if i in (groups[j], groups[k]):
            return 1
        return -int(groups[j] != groups[k])

    H = a * (a + 1)
    kappas = [a if groups[j] == i else 1 for j in slots]
    Q = sp.Matrix([[q(j, k) for k in slots] for j in slots])
    return H, slots, kappas, Q, [heights[j] for j in slots]


def test_jets(labels, x):
    _, groups, _ = data(labels)
    H, slots, kappas, Q, _ = vanishing_block(labels, x)
    jet = schur_jet(labels, x, 2)
    d = labels[groups[x] - 1]
    edge = Counter()
    layers = defaultdict(Counter)
    seconds = Counter()
    for v, m in jet.items():
        support = tuple(j for j, e in enumerate(v) if j != x for _ in range(e))
        k = v[x]
        if not support:
            edge[k] += m
        elif len(support) == 1:
            layers[support[0]][k] += m
        else:
            assert len(support) == 2
            seconds[support] += m * (-1) ** k
    assert edge == Counter(range(d + 1))
    moments = [sum(k**l * m * (-1) ** k for k, m in edge.items()) for l in (0, 1, 2)]
    assert moments[0] == 1 and moments[2] - moments[1] ** 2 == H
    for j in range(len(groups)):
        if j == x:
            continue
        row = layers[j]
        if groups[j] == groups[x]:
            expect = Counter(range(d))
        elif abs(groups[j] - groups[x]) == 1:
            expect = edge + Counter(range(1, d + 2))
        else:
            expect = edge
        assert row == expect, (labels, x, j, row, expect)
        val = sum(m * (-1) ** k for k, m in row.items())
        assert val == int(j not in slots)
        if j in slots:
            slope = -sum(k * m * (-1) ** k for k, m in row.items())
            assert slope == kappas[slots.index(j)]
    for i, j in enumerate(slots):
        for l, k in enumerate(slots):
            found = seconds[min(j, k), max(j, k)] * (1 + int(j == k))
            assert found == Q[i, l], (labels, x, j, k, found, Q[i, l])
    return len(slots) ** 2


def det_jet(labels, x, h, directions):
    """Expand det(sum (n*mu)(n*mu)^t*mult_mu*t^(mu-lambda)) directly.

    The key (i,j) denotes epsilon^i * delta^j. Scale ordinary transverse
    letters by delta in addition, as in the extraction of their product.
    """
    _, groups, heights = data(labels)
    r = len(groups)
    n = r + 1
    H, slots, kappas, Q, b = vanishing_block(labels, x)
    m = len(slots)
    regular = [j for j in range(r) if j != x and j not in slots]
    K = len(regular)
    L = K + 2 * (m - 1)
    entries = [[Counter() for _ in range(r)] for _ in range(r)]
    for v, mult in schur_jet(labels, x, L).items():
        e, d = sum(v) - v[x], sum(v[j] for j in regular)
        if d > K:
            continue
        mult *= prod(directions[j] ** v[j] for j in range(r) if j != x)
        row = tuple(a - n * p for a, p in zip(heights, v))
        for l in range(min(v[x], L - e) + 1):
            c = mult * comb(v[x], l) * h**l * (-1) ** (v[x] - l)
            for i in range(r):
                for j in range(r):
                    entries[i][j][e + l, d] += row[i] * row[j] * c
    partial = {0: {(0, 0): 1}}
    for i in range(r):
        out = defaultdict(Counter)
        for mask, poly in partial.items():
            for j in range(r):
                if mask & (1 << j):
                    continue
                next_poly = out[mask | (1 << j)]
                s = (-1) ** (mask >> j).bit_count()
                for (a, b0), value in poly.items():
                    if not value:
                        continue
                    for (c, d0), u in entries[i][j].items():
                        if u and a + c <= L and b0 + d0 <= K:
                            next_poly[a + c, b0 + d0] += s * value * u
        partial = out
    actual = partial[(1 << r) - 1]
    p = sp.Matrix([directions[j] for j in slots])
    k = sp.Matrix(kappas)
    diagonal = sp.diag(*list(p))
    B = sp.diag(*list(diagonal * (k * h + Q * p)))
    B += diagonal * (Q - k * k.T / H) * diagonal
    col = sp.Matrix(b)
    bordered = B.row_join(col).col_join(col.T.row_join(sp.zeros(1)))
    expected = -n ** (2 * r - 2) * H * bordered.det() * prod(directions[j] for j in regular)
    assert all(not v for ij, v in actual.items() if ij != (L, K))
    assert actual[L, K] == expected, (labels, x, h, actual[L, K], expected)
    return int(expected != 0)


def collision(labels):
    """Check distinct nonzero critical levels up to sign, retaining powers."""
    shape, _, heights = data(labels)
    n = len(shape)
    g = gcd(n, sum(shape))
    q = n // g
    A = tuple(j // g for j in heights)
    assert all(a * g == j for a, j in zip(A, heights))
    w, y = sp.symbols("w y")
    b = tuple((i + 2) ** 2 for i in range(n - 1))
    B = sp.Poly(
        sum(a * prod(w + b[j] for j in range(n - 1) if j != i)
            for i, a in enumerate(A)), w, domain="QQ"
    ).monic()
    P = sp.Poly(1, w, domain="QQ")
    for u, a in zip(b, A):
        P = (P * sp.Poly((w + u) ** (2 * a), w, domain="QQ")).rem(B)
    levels = sp.Poly(sp.resultant(B.as_expr(), y - P.as_expr(), w), y, domain="QQ")
    assert levels.degree() == n - 2 and levels.nth(0) and levels.is_sqf
    if labels == labels[::-1]:
        expected = 2 if n % 2 == 0 and labels[n // 2 - 1] % 2 else 1
        assert q == expected
    return q, gcd(*A)


def deletion_exception(a):
    """A shortened pure neighbor block of size 4H and one attached slot."""
    H = a * (a + 1)
    l = 4 * H
    # At all p_j = 1 the repeated block kills the sum vector.
    # Test coupling to a sibling and to an opposite neighbor.
    for q, k in [(1, a), (-1, 1)]:
        # Multiply each row by H times its kappa.
        repeated = 4 * H * sp.eye(l) - sp.ones(l)
        coupling = (q * H - k) * sp.ones(l, 1)
        augmented = repeated.row_join(coupling)
        corner = sp.Matrix([[-H * q * k + H * q * l + 4 * H - k * k]])
        augmented = augmented.col_join(coupling.T.row_join(corner))
        assert repeated * sp.ones(l, 1) == sp.zeros(l, 1)
        assert augmented.det(method="domain-ge") != 0
    return l


def fourth_resonance():
    """The terminal-pair obstruction via symmetric inverse series."""
    x, z, a, n = sp.symbols("x z a n")
    D = 1 - x + x**2 / 2
    g = -x * D.diff(x) / D
    phi = sp.cancel(a**2 * x * g.diff(x) / (a - g)**2)
    # Partners along the zero of the pure pair pencil are P(z), P(-z).
    coeff = [sp.factor(sp.series((x / phi)**i, x, 0, i).coeff(x, i - 1) / i)
             for i in range(1, 5)]
    assert coeff == [1, -2 / a, (3*a**2 + 10) / (2*a**2),
                     (2*a**3 - 11*a**2 - 14) / a**3]
    P = sum(c * z**i for i, c in enumerate(coeff, 1))
    Q = P.subs(z, -z)
    Y = sp.series(-Q / P - 1, z, 0, 4).removeO().expand()
    expected_y = 4*z/a + 8*z**2/a**2 + (-4 + 16/a + 24/a**3)*z**3
    assert sp.expand(Y - expected_y) == 0
    u = sp.series(a - g.subs(x, Q), z, 0, 4).removeO().expand()
    v = u.subs(z, -z)
    # Truncated series arithmetic: polynomial in z modulo z^4.
    def poly(f):
        return sp.Poly(sp.expand(f), z, domain="EX")

    modulus = poly(z**4)
    def mul(*args):
        out = poly(1)
        for b in args:
            out = (out * (b if isinstance(b, sp.Poly) else poly(b))).rem(modulus)
        return out

    # R(y)=sum_j(-y)^j=(1-y^(n+1))/(1+y) for odd n.
    # Differentiate the finite geometric identity before substituting y=1+Y.
    b = [sp.S.Zero]
    for i in range(1, 6):
        b.append(sp.expand((-sp.expand_func(sp.binomial(n + 1, i)) - b[-1]) / 2))
    geoms = []
    for _ in range(3):
        geoms.append(sum((mul(b[i], Y**i) for i in range(4)), poly(0)))
        b = [sp.expand(i * b[i] + (i + 1) * b[i+1]) for i in range(len(b)-1)]
    S = mul(u, u, n**2 - P * (n + 1)**2, geoms[0])
    S -= mul(2, u, u+v, n-P*(n + 1), geoms[1])
    S += mul(u+v, u+v, 1-P, geoms[2]) + mul(P, u, u, (n + 1)**2)
    lin = a * (n**2 - 1) * (a - 2 * (n + 2))
    assert not sp.cancel(S.nth(0))
    assert not sp.cancel(S.nth(1) - lin)
    assert not sp.cancel(S.nth(2) - 2*n*lin/a)
    value = sp.factor(S.nth(3).subs(a, 2 * (n+2)))
    target = (n+1)*(24*n**5 + 166*n**4 + 334*n**3 + 109*n**2 - 207*n - 84)/(3*(n+2))
    assert not sp.cancel(value - target)
    return value


if __name__ == "__main__":
    cases = []
    for n in range(5, 9):
        for l in range(1, n):
            for u in range(l + 1, n):
                if l == 1 and u == n - 1:
                    continue
                for i in range(l, u + 1):
                    for d in (2, 4, 6, 8):
                        ds = tuple(
                            d if j == i else 2 if l <= j <= u else 0
                            for j in range(1, n)
                        )
                        cases.append((ds, i - 1))
    cases.extend([
        ((0, 2, 2) + (0,) * 7, 1),      # 8 opposite-side slots and one sibling
        ((2, 2) + (0,) * 8, 0),         # 9 neighbor letters
        ((0, 0, 4, 2, 6, 0, 0), 0),    # nonsimple left letter
        ((0, 0, 4, 2, 6, 0, 0), 6),    # nonsimple right letter
    ])
    entries = sum(test_jets(labels, x) for labels, x in cases)
    print("Schur branching:", len(cases), "edge charts,", entries, "second entries")
    count, nonzero = 0, 0
    for ds in ((2, 2, 0, 0), (0, 2, 2, 0), (0, 4, 2, 2),
               (0, 2, 4, 0, 0), (2, 2, 2, 0, 0), (0, 2, 2, 2, 2, 0)):
        for x, d in enumerate(ds):
            if not d:
                continue
            for h in (-2, 0, 1):
                directions = tuple((j + 2) * (-1) ** (j + h) if h >= 0
                                   else j + 2 for j in range(len(ds)))
                nonzero += det_jet(ds, x, h, directions)
                count += 1
    print("moment determinant:", count, "checks,", nonzero, "nonzero initials")
    print("exceptional shortened lengths:", [deletion_exception(a) for a in (1, 2, 3)])
    for ds in ((2, 2, 0, 0), (0, 2, 2, 0), (0, 4, 4, 0), (0, 2, 2, 2, 0),
               (0, 2, 1, 2, 0), (0, 0, 2, 3, 2, 0, 0), (0, 2, 2, 5, 2, 2, 0),
               (2, 2, 2, 0, 0, 0, 0)):
        print("simple critical levels:", ds, "q, gcd(A) =", collision(ds))
    print("fourth-root obstruction:", fourth_resonance())
