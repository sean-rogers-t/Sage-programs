"""Second coefficient, last scalar and terminal A1 checks for E7.

Uses the independent angular Demazure implementation in the path review.
Run python -B tools/check_e7_all_scalars_review.py.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import sympy as sp
from check_e7_all_path_review import (
    nodes,
    N,
    zero,
    unit,
    supports,
    code,
    add,
    patch,
    blocks,
    representatives,
    angular,
    product_counts,
    order,
)


@lru_cache(None)
def path(i, j, prev=-1):
    if i == j:
        return (i,)
    for v in N[i] - {prev}:
        a = path(v, j, i)
        if a:
            return (i,) + a
    return ()


def combine(*terms):
    R = Counter()
    for a in terms:
        R.update(a)
    return Counter({u: c for u, c in R.items() if c})


def mul(*terms):
    A = Counter([zero])
    for term in terms:
        if isinstance(term, int):
            A = Counter({x: c * term for x, c in A.items()})
        elif isinstance(term, tuple):
            A = Counter({add(x, term): c for x, c in A.items()})
        else:
            A = product_counts(A, term)
    return A


def shift(R, d, j):
    if j is None:
        return d
    v = tuple(d[k] + int(k in R & N[j]) - 2 * int(k == j) for k in nodes)
    assert min(v) >= 0
    return v


def H(q, m):
    return Counter(patch(zero, q, i) for i in range(m + 1))


def alternant(M, p, t, j, m, a):
    # Genuine reduced orbit, tracking the raw defects irrespective of angles.
    n = {v: (t if v == p else m if v == j else 1) for v in M}
    orbit = {zero: 1}
    todo = [zero]
    while todo:
        e = todo.pop()
        for k in M:
            b = n[k] - e[k] + sum(e[l] for l in N[k])
            if b <= e[k] or (k == j and b > m + 1) or (k == p and b > a):
                continue
            f = patch(e, k, b)
            if f not in orbit:
                orbit[f] = -orbit[e]
                todo.append(f)
    out = {}
    for e, x in orbit.items():
        out.setdefault((e[p], e[j]), Counter())[patch(patch(e, j, 0), p, 0)] = x
    return out


def monomial(vertices):
    return tuple(int(i in vertices) for i in nodes)


@lru_cache(None)
def check_shared(R, p, j, q, t, m, corrected):
    """Verify all needed signs from the raw numerator on p,j and outgoing angles."""
    R = frozenset(R)
    r = N[p] & R
    bset = N[j] & R
    assert len(bset) <= 1
    b = next(iter(bset), None)
    assert bool(bset) == (p not in N[j])
    a = t + int(corrected)
    tau = 1 if corrected else -1
    raw = alternant(R | {p, j, q}, p, t, j, m, a)
    P = Counter()
    C = Counter()
    Cp = Counter()
    E = Counter()
    for l in r if corrected else [None]:
        x = unit[l] if corrected else zero
        d = shift(R, order(R, p, a), l)
        first = angular(R, d)
        P.update(mul(x, first))
        for h, out in [(m, C), (m + 1, Cp)]:
            e = order(R, j, h)
            out.update(mul(x, first, angular(R, e)))
            if b is not None and l != b:
                out.subtract(mul(x, angular(R, add(d, e))))
        if b is None:
            continue
        e = shift(R, order(R, j, m + 1), b)
        E.update(mul(x, unit[b], first, angular(R, e)))
        if l == b:
            # A single inactive reflection feeding BOTH rows. One angular
            # lowering, opposite sign to a disjoint double correction.
            E.update(mul(x, angular(R, add(d, order(R, j, m + 1)))))
        elif b not in N[p] and (l is None or l not in N[b]):
            E.subtract(mul(x, unit[b], angular(R, add(d, e))))
    assert C and Cp and min(C.values()) >= 0 and min(Cp.values()) >= 0
    assert min(E.values(), default=0) >= 0
    if b is not None:
        (D,) = (D for D in blocks(R) if b in D)
        (a0,) = D & N[p]
        lead = monomial(path(a0, b))
        for out in (C, Cp):
            assert out[lead] == 1
            assert all(
                all(t >= u for t, u in zip(z, lead)) for z, c in out.items() if c
            )
    else:
        assert C == Cp == P and not E
    assert raw[a, 0] == mul(tau, P, raw[0, 0])
    assert raw.get((a, m), Counter()) == combine(
        mul(tau, P, raw[0, m]), mul(tau, C, H(q, m), raw[0, 0])
    )
    assert raw.get((a, m + 1), Counter()) == combine(
        mul(tau, P, raw[0, m + 1]),
        mul(-tau, Cp, unit[q], H(q, m - 1), raw[0, 0]),
        mul(-tau, E, H(q, m + 1), raw[0, 0]),
    )
    return True


def direct(S, i, j, q, l):
    # Complete minimal representatives through the extra terminal power.
    caps = patch(zero, j, 3)
    W = representatives(S, i, caps)
    base = patch((zero,) * 7, j, unit[j])
    wanted = {(zero,) * 7: 1, base: -1, patch(base, q, add(unit[j], unit[q])): 1}
    if l != i:
        wanted[patch(base, l, add(unit[j], unit[l]))] = 1
    assert W == wanted


def diagrams():
    A = sp.Matrix(7, 7, lambda i, j: 2 * int(i == j) - int(j in N[int(i)])).inv()
    leaves = {v for v in nodes if len(N[v]) == 1}
    assert len(leaves) == 3 and len({next(iter(N[v])) for v in leaves}) == 3
    heights = set()
    terminal = Counter()
    digits = set()
    corrected = 0
    for S in supports:
        F0 = frozenset(v for v in S if N[v] <= S)
        for i in S:
            (B,) = (B for B in blocks(nodes - (S - {i})) if i in B)
            for j in S & leaves & N[i] if i in F0 else []:
                for k in S & leaves - {j}:
                    if len(path(i, k)) == 3 and path(i, k)[1] in S:
                        heights.add((j + 1, k + 1))
                        assert all(2 * A[k, u] > A[j, u] for u in nodes)
            for j in S - {i}:
                w = path(i, j)
                if len(N[j]) != 2:
                    continue
                (q,) = N[j] - {w[-2]}
                if q in S or q not in leaves:
                    continue
                active = tuple(x for x in w[1:] if x in S)
                if i in F0 and active[0] in F0:
                    assert len(N[i]) == 1
                if len(active) == 1:
                    terminal["direct internal" if w[-2] != i else "direct i"] += 1
                    direct(S, i, j, q, w[-2])
                    if w[-2] == i:
                        digits.add((i + 1, j + 1))
                        assert 3 * A[j, i] + 2 * A[j, j] > 4 * (3 + 2) and A[j, j] >= 4
                    continue
                p = active[-2]
                R = frozenset().union(
                    *(
                        D
                        for D in blocks(nodes - S)
                        if D & N[p] and p in path(i, next(iter(D)))
                    )
                )
                assert q not in R
                shared = p not in N[j]
                terminal["shared" if shared else "adjacent"] += 1
                if shared and len(active) > 2:
                    assert len(active) == 3 and active[0] in N[p]
                corr = i in F0 and len(active) == 2 and bool(R)
                if corr and shared:
                    corrected += 1
                for t, m in product((2, 3), (3, 5)):
                    check_shared(R, p, j, q, t, m, False)
                    if corr and t == 3:
                        check_shared(R, p, j, q, t, m, True)
    assert heights == {(1, 2), (2, 1)} and digits == {(4, 3), (5, 6)}
    print(
        "scalar height comparisons", sorted(heights), "direct terminal", sorted(digits)
    )
    print("terminals", terminal, "corrected shared possibilities", corrected)
    assert (
        terminal
        == {"direct internal": 40, "adjacent": 34, "shared": 24, "direct i": 20}
        and corrected == 12
    )
    assert check_shared.cache_info().currsize == 84
    print("distinct raw numerator tests", check_shared.cache_info().currsize)


def scalars():
    # Independent log derivative of the retained A2 identity.
    z, N0, m = sp.symbols("z N m", nonzero=True)
    y = (z - 1) / N0
    D = -1 + (m - N0) * y / 2 + m * (1 + z - z * (1 + y) / (1 + z))
    g = z + 1 / z
    assert (
        sp.cancel(
            2 * N0 * (1 + z) * D / z
            - (2 * N0 * m * (g + 1) - N0 * (g + 2) + m * (2 - g))
        )
        == 0
    )
    # Check the identity N_1 = R_0 D_1 after division by the claimed scale.
    a, C, Cp, E, L, g2 = sp.symbols("a C Cp E L g2")
    N1 = (
        2 * a * L * C * m * (m + 1)
        + a * a * Cp * (m * m - 1)
        - a * a * E * (m + 1) * (m + 3)
    )
    Dden = 8 * a * a * g2 + 4 * a * L * L
    R0 = C * (m + 1) * ((m + 1) ** 2 - 3) / (2 * L)
    formula = (Cp - (m + 1) * (m + 3) * E / (m * m - 1)) / (C * L)
    formula -= 4 * g2 / L**2 * ((m + 1) ** 2 - 3) / (m - 1) + 2 * (m + 2) / a
    assert sp.cancel((N1 - R0 * Dden) / (a * a * C * L * (m * m - 1)) - formula) == 0
    # Compute the odds and evens of the A1 terminal test from a rational
    # generating series with coefficients h_m(u,v).
    u, v, t, M = sp.symbols("u v t M")
    H = 1 / ((1 - t * u) * (1 - t * v))
    derivative = lambda h: sp.diff(h, u) * u - sp.diff(h, v) * v
    D1, D2 = derivative(H), derivative(derivative(H))
    val = lambda P: sp.cancel(P.subs({u: 1, v: -1}))
    assert sp.cancel(val(D1) - 2 * t / (1 - t * t) ** 2) == 0
    assert sp.cancel(val(D2) - 8 * t**2 / (1 - t * t) ** 3) == 0

    # Limit in a transverse direction instead of substituting raw zero over zero.
    lim = sp.cancel(sp.diff(D2, v).subs({u: 1, v: -1}))
    e = sp.Symbol("e")
    J = 1 / (1 - e)
    for _ in range(3):
        J = sp.cancel(sp.diff(J, e) * e + J)
    expected = t * (4 * J - 3 / (1 - e) ** 2).subs(e, t**2)
    assert sp.cancel((lim - lim.subs(t, -t)) / 2 - expected) == 0


if __name__ == "__main__":
    diagrams()
    scalars()
    print("PASS independent scalar and terminal checks")
