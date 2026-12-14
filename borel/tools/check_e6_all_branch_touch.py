"""Full E6 Weyl numerator checks of arrival coefficients and Hessian pencils.

Run from borel as sage -python tools/check_e6_all_branch_touch.py.
These are controls on E6_ALL_TOUCH.md and E6_ALL_BRIDGE.md, not a
replacement for the arguments with arbitrary shifted labels.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
from random import Random

import numpy as np

# Use a chain in the order 1,3,4,5,6 and the extra node 2 last.
nodes = tuple(range(6))
numbers = "134562"
N = [set() for _ in nodes]
C = 2 * np.eye(6, dtype="int64")
for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
    C[i, j] = C[j, i] = -1
    N[i].add(j)
    N[j].add(i)

P = 10009


def inv(x):
    assert int(x) % P
    return pow(int(x), -1, P)


def label(S):
    return "".join(sorted(numbers[j] for j in S))


def components(U):
    unseen = set(U)
    while unseen:
        T = {min(unseen)}
        while 1:
            rest = set.union(*(N[i] for i in T)) & unseen - T
            if not rest:
                break
            T.update(rest)
        unseen -= T
        yield T


def simple(S):
    parents = set()
    for T in components(set(nodes) - S):
        edge = [(i, j) for j in T for i in N[j] & S]
        if len(edge) != 1:
            return False
        i, j = edge[0]
        if i in parents or len(N[j] & T) > 1 or any(len(N[k] & T) > 2 for k in T):
            return False
        parents.add(i)
    return True


@lru_cache(None)
def path(i, j, old=None):
    if i == j:
        return (i,)
    for a in N[i] - {old}:
        v = path(a, j, i)
        if v:
            return (i,) + v
    return ()


def cases():
    for r in range(2, 6):
        for tpl in combinations(nodes, r):
            S = set(tpl)
            if simple(S):
                continue
            for i in sorted(S):
                if N[i] - S:
                    yield S, i, False
                elif (numbers[i] == "1" and label(S) in ("134", "1346", "12346")) or (
                    numbers[i] == "6" and label(S) in ("456", "1456", "12456")
                ):
                    yield S, i, True


def full_group():
    I = np.eye(6, dtype="int64")
    out = [np.zeros_like(C)]
    signs = [1]
    seen = {(0,) * 6}
    # D_w maps shifted labels to simple-root deficits. Left multiplication
    # by s_i changes row i by row i of I-C D_w. Record the sign along
    # a shortest word and use the regular rho orbit as the visited set.
    for ind, D in enumerate(out):
        E = I - C @ D
        for i, r in enumerate(E.sum(axis=1)):
            if r <= 0:
                continue
            Q = D.copy()
            Q[i] += E[i]
            key = tuple(Q.sum(axis=1))
            if key in seen:
                continue
            seen.add(key)
            out.append(Q)
            signs.append(-signs[ind])
    assert len(out) == 51840
    return np.array(out), np.array(signs, dtype="int64")


@lru_cache(None)
def sub(Diag):
    idx = [k for k in nodes if k not in Diag]
    A, B = GROUP
    if not idx:
        return A, B
    allowed = A[:, idx, :].sum(axis=(1, 2)) == 0
    return A[allowed], B[allowed]


def prior(weights, D):
    A, B = sub(D)
    E = A @ np.array(weights, dtype="int64")
    assert E.min() == 0
    return E, B


def terms(E, Z):
    u = np.ones(len(E), dtype="int64")
    for k, v in enumerate(Z):
        L = int(E[:, k].max())
        tab = np.array([pow(v, j, P) for j in range(L + 1)], dtype="int64")
        u = u * tab[E[:, k]] % P
    return u


def ev(A, Z, k=None):
    E, s = A
    coeff = s * terms(E, Z)
    if k is not None:
        coeff *= E[:, k]
    return int(coeff.sum()) % P


def solve(B, i, P0, bridge, rng):
    v = [1] * 6
    v[i] = P0
    L = prior(v, tuple(B))
    R = prior((1,) * 6, tuple(B))
    E, h = L
    for _ in range(60):
        z = [rng.randrange(2, P) for _ in nodes]
        z[i] = 1
        a = terms(E, z) * h
        polys = np.zeros(int(E[:, i].max()) + 1, dtype="int64")
        np.add.at(polys, E[:, i], a)
        vals = np.arange(2, P, dtype="int64")
        c = np.zeros_like(vals)
        for v in polys[::-1]:
            c = (vals * c + v) % P
        for x in vals[c == 0]:
            if int(x) == P - 1:
                continue
            z[i] = int(x)
            if bridge and pow(z[i], P0, P) != 1:
                continue
            y = ev(L, z, i)
            if y and ev(R, z):
                assert ev(L, z) == 0
                return z, y
    assert False, (B, i, P0)


def restrict_masks(E, w, t, i, r):
    active = [j for j in nodes if j != i and t[j] > 1]
    powers = E[:, active]
    hi = np.array([t[j] + int(j == r) for j in active])
    target = ((powers == 0) | (powers == hi)).all(axis=1)
    idx = target.nonzero()[0]
    mask = (powers[idx] > 0) @ np.array([1 << j for j in active])
    coeff = {}
    a = w[idx]
    for m in range(len(active) + 1):
        for k in set(mask):
            coeff[k, m] = int((a[mask == k]).sum()) * inv(factorial(m)) % P
        a = (a * E[idx, i]) % P
    return coeff


def displacement(terms, K):
    # Solve the full truncated alternant in square-zero variables, one for
    # each prescribed nonzero active exponent. Lower positive exponents are
    # >= the shifted label and hence can't split even at shifted label + 1.
    a = {0: 0}
    assert terms[0, 0] == 0
    first = inv(terms[0, 1])

    def phi(k):
        def rec(b, m):
            y = terms.get((b, m), 0)
            w = b
            while w:
                if w in a:
                    y += a[w] * rec(b - w, m + 1)
                w = (w - 1) & b
            return y

        return rec(k, 0)

    for n in range(1, len(K) + 1):
        for T in combinations(K, n):
            k = sum(1 << j for j in T)
            a[k] = -first * phi(k) % P
            assert phi(k) % P == 0
    return a


def hom(row, n):
    a = [1] + [0] * n
    for q in row:
        for j in range(1, n + 1):
            a[j] = (a[j] + q * a[j - 1]) % P
    return a[n]


def tails(E, U, z):
    out = {j: [] for j in E}
    for T in components(U):
        for j in E:
            if N[j] & T:
                row = [1]
                v = j
                while N[v] & T - {v}:
                    nexts = [w for w in N[v] & T if len(path(j, w)) > len(path(j, v))]
                    if not nexts:
                        break
                    assert len(nexts) == 1
                    v = nexts[0]
                    row.append(row[-1] * z[v] % P)
                assert len(row) == len(T) + 1
                out[j].append(tuple(row))
    return out


def geometry(S, i):
    E = S - {i}
    B = next(U for U in components(set(nodes) - E) if i in U)
    U = set(nodes) - B - E
    shared = set()
    for j in U:
        if len(N[j] & E) > 1:
            assert len(N[j] & E) == 2 and N[j] <= E
            shared.add(j)
    assert len(shared) <= 1
    return B, tuple(sorted(E)), U, shared


def check(S, i, bridge, t, rng, stats):
    B, E, U, shared = geometry(S, i)
    assert bridge == (len(B) == 1)
    z, H = solve(B, i, t[i], bridge, rng)
    assert ev(prior((1,) * 6, tuple(U)), z)
    arm = tails(E, U, z)
    t0 = [1] * 6
    t0[i] = t[i]

    def Cl(l, n, extra=False):
        a = t0.copy()
        a[l] += n
        if extra:
            a = [x - int(y) for x, y in zip(a, C[l])]
        assert min(a) >= 1
        return ev(prior(a, tuple(B)), z) * inv(H) % P

    J, sgn = prior(t, nodes)
    for j in E:
        z[j] = 1
    w = sgn * terms(J, z)
    assert all(np.all((J[:, j] == 0) | (J[:, j] >= t[j])) for j in E)
    main = displacement(restrict_masks(J, w, t, i, None), E)
    if bridge and pow(z[i], t[path(i, 2)[1]], P) == 1:
        # Shared A2 zero is the original x throughout the two-node face.
        j = path(i, 2)[1]
        for o in [(i, j), (j, i)]:
            e, f = prior(t, tuple(o))
            v = np.zeros(int(e[:, o[1]].max()) + 1, dtype="int64")
            np.add.at(
                v, e[:, o[1]], f * np.array([pow(z[i], int(a), P) for a in e[:, o[0]]])
            )
            assert all(x % P == 0 for x in v)
        stats["bridge shared"] += 1
        return
    stats["bridge red" if bridge else "touch"] += 1

    def ht(j, a):
        return prod(hom(x, a) for x in arm[j]) % P

    levels = {}
    extras = {}
    for j in E:
        P0 = path(i, j)
        root = next(k for k in P0 if k in E)
        l = P0[P0.index(root) - 1]
        route = tuple(k for k in P0 if k in E)
        terminal = not any(k != j and j in path(i, k) for k in E)
        ans = Cl(l, t[root])
        for k in route:
            ans = ans * ht(k, t[k]) % P
        if shared.intersection(P0):
            # The factor at the secondary leaf among a shared pair comes by
            # subtracting the simultaneous shift of the common A1.
            a, b = route[-2:]
            assert len(arm[b]) == 1 and arm[b][0] in arm[a]
            private = arm[a].copy()
            private.remove(arm[b][0])
            ans -= (
                Cl(l, t[root])
                * hom(arm[b][0], t[a] + t[b])
                * prod(hom(v, t[a]) for v in private)
            )
            stats["shared arrival"] += 1
        mask = sum(1 << v for v in route)
        assert main[mask] == ans % P, (label(S), i, t, j, route, main[mask], ans % P)
        levels[j] = ans % P
        stats["ordinary arrival"] += 1
        if shared or any(len(a) > 1 for a in arm.values()):
            continue
        if not terminal or len(arm[j]) != 1 or len(arm[j][0]) != 2:
            continue
        high = displacement(restrict_masks(J, w, t, i, j), E)
        n = t[j]
        y = arm[j][0][1]
        if len(route) > 1:
            c = Cl(l, t[root]) * prod(ht(u, t[u]) for u in route[:-1])
            g = 0
        else:
            c = Cl(l, n + 1)
            g = 0 if l == i else z[l] * Cl(l, n + 1, True)
        extras[j] = (ans * inv(ht(j, n)) % P, c, g)
        exp = -c * y * hom((1, y), n - 1) - g * hom((1, y), n + 1)
        assert high[mask] == exp % P, (label(S), i, t, j, route, high[mask], exp % P)
        stats["extra pair correction" if g else "pair correction"] += 1

    test_hessian(i, E, U, B, z, levels, shared, t, rng, stats, extras)


def invert(M):
    n = len(M)
    q = np.column_stack((M, np.eye(n, dtype="int64")))
    for k in range(n):
        j = next(t for t in range(k, n) if q[t, k] % P)
        q[[k, j]] = q[[j, k]]
        q[k] = q[k] * inv(q[k, k]) % P
        for j in range(n):
            if j != k:
                q[j] = (q[j] - q[j, k] * q[k]) % P
    assert np.array_equal((M @ q[:, n:]) % P, np.eye(n))
    return q[:, n:]


Ainv = invert(C)


def det0(M):
    q = M.copy()
    r = 1
    for k in range(len(q)):
        j = next((t for t in range(k, len(q)) if q[t, k] % P), None)
        if j is None:
            return 0
        if j != k:
            q[[k, j]] = q[[j, k]]
            r = -r
        r = (r * int(q[k, k])) % P
        q[k] = q[k] * inv(q[k, k]) % P
        for j in range(k + 1, len(q)):
            q[j] = (q[j] - q[j, k] * q[k]) % P
    return r


def detpoly(M):
    n = M.shape[0]
    terms = {0: np.array([1], dtype="int64")}
    for i in range(n):
        nxt = {}
        for m, v in terms.items():
            for j in range(n):
                if (m >> j) & 1:
                    continue
                key = m | (1 << j)
                pol = np.convolve(v, M[i, j])[: M.shape[2]]
                nxt[key] = nxt.get(key, 0) + (-1) ** bin(m >> (j + 1)).count("1") * pol
        terms = {m: p % P for m, p in nxt.items()}
    return terms[(1 << n) - 1]


def jets(spec, z, i, E, n):
    # Multiply each alternant term by all of its log-jet entries.
    exponents, sgn = spec
    deg = exponents[:, list(E)].sum(axis=1)
    take = deg <= n
    du = exponents[take]
    assert du.max() < 220
    factors = (terms(du, z) * sgn[take]) % P
    rows = np.column_stack((np.ones(len(du), dtype="int64"), du))
    a = np.zeros((n + 1, 1 + int(du[:, i].max()), 7, 7), dtype="int64")
    np.add.at(
        a,
        (deg[take], du[:, i]),
        factors[:, None, None] * rows[:, :, None] * rows[:, None, :],
    )
    return a % P


def subseries(series, powers):
    n = powers.shape[1]
    xx = np.zeros((n, 7, 7), dtype="int64")
    for j in range(n):
        xx[j:] += np.einsum(
            "vab,vk->kab", series[j], powers[: series.shape[1], : n - j]
        )
    return xx % P


def tangent(A, R, wpart, s, D, a, H):
    # Solve x=x_B r(epsilon) by the full Weyl numerator and denominator.
    top = max(A.shape[1], R.shape[1])
    pows = np.zeros((top, D + 1), dtype="int64")
    pows[:, 0] = 1
    exps = np.arange(top, dtype="int64")
    m = np.zeros((D + 1, top), dtype="int64")
    m[:, : A.shape[1]] = A[: D + 1, :, 0, 0]
    if D >= s - 1:
        m[s - 1 :, : R.shape[1]] -= wpart * R[: D + 2 - s, :, 0, 0]
    m %= P
    assert m[0].sum() % P == 0 and int(m[0] @ exps) % P == H
    r = np.zeros(D + 1, dtype="int64")
    r[0] = 1
    h = inv(H)
    for j in range(1, D + 1):
        # Log differentiation of r^b gives the known part before r_j.
        if j >= 2:
            k = np.arange(1, j, dtype="int64")
            pows[:, j] = (
                np.sum(
                    pows[:, j - 1 : 0 : -1] * r[1:j] * ((exps[:, None] + 1) * k - j),
                    axis=1,
                )
                % P
                * inv(j)
                % P
            )
        r[j] = (-h * int((m[: j + 1] * pows[:, j::-1].T).sum())) % P
        pows[:, j] = (pows[:, j] + r[j] * exps) % P
    AA = subseries(A, pows)
    RR = subseries(R, pows)
    if D >= s - 1:
        AA[s - 1 :] -= wpart * RR[: D + 2 - s]
    AA %= P
    assert not np.any(AA[:, 0, 0])
    # On A=wR, R*Df=DA-w DR and R*D^2 f is obtained by product rule.
    # Then differentiate the stripped highest monomial as well.
    L = np.zeros((6, 6, D + 1), dtype="int64")
    B = AA[:, 0, 1:]
    V = (RR[:, 0, 1:] + a[None, :] * RR[:, 0, 0, None]) % P
    for j in range(D + 1):
        L[:, :, j:] += RR[j, 0, 0] * np.moveaxis(AA[: D + 1 - j, 1:, 1:], 0, 2)
        L[:, :, j:] -= np.einsum("i,kj->ijk", B[j], V[: D + 1 - j])
        L[:, :, j:] -= np.einsum("j,ki->ijk", B[j], V[: D + 1 - j])
    if D >= s - 1:
        wRR = wpart * np.convolve(RR[:, 0, 0], RR[:, 0, 0])[: D + 2 - s] % P
        L[:, :, s - 1 :] += np.einsum("i,j,k->ijk", a, a, wRR)
    sec = detpoly(L % P)
    assert not np.any(sec[:D])
    return int(sec[D])


def products(groups, j, t, z):
    # Hessian of the degree-t character at j in actual root letters.
    def basis(k):
        return tuple(int(k == l) for l in nodes)

    def add(a, b):
        return tuple(v + w for v, w in zip(a, b))

    start = [tuple(v * t for v in basis(j))]
    for arm in groups:
        if not N[j] & arm:
            continue
        chain = sorted(arm, key=lambda k: len(path(j, k)))
        letters = [(0,) * 6]
        for k in chain:
            letters.append(add(letters[-1], basis(k)))
        seq = [
            tuple(sum(v) for v in zip(*row))
            for row in combinations_with_replacement(letters, t)
        ]
        start = [add(u, v) for u in start for v in seq]
    ex = np.array(start, dtype="int64")
    coeff = terms(ex, z)
    return int(coeff.sum()) % P, (ex.T @ (coeff[:, None] * ex)) % P


def test_hessian(i, E, U, B, z, levels, angles, t, rng, stats, extras):
    # Assign all exterior active roots the same degree one but independent units.
    unit = z.copy()
    for k in E:
        unit[k] = rng.randrange(2, P)
    costs = {}
    for k in set(E) | U:
        costs[k] = sum(t[j] for j in path(i, k) if j in E)
    scales = sorted(set(costs.values()))
    orders = {s: sum(min(s, n) for n in costs.values()) - s for s in scales}
    cut = max(orders.values())
    assert cut < 100
    A = jets(prior(t, nodes), unit, i, E, cut)
    R = jets(prior((1,) * 6, nodes), unit, i, E, cut)
    H = int(A[0, :, 0, 0] @ np.arange(A.shape[1])) % P
    b = H * inv(int(R[0, :, 0, 0].sum())) % P
    z0 = ev(prior((1,) * 6, tuple(B)), z)
    assert z0
    D = np.zeros((6, 6), dtype="int64")
    M = {s: np.zeros((6, 6), dtype="int64") for s in scales}
    groups = list(components(U))
    mult = {}
    for j in E:
        _, L = products(groups, j, 1, unit)
        near = N[j] & B
        ratios = [1 + int(k in near) for k in nodes]
        factor = ev(prior(ratios, tuple(B)), z) * inv(z0) % P
        mult[j] = factor
        D = (D + factor * L) % P
        route = [k for k in path(i, j) if k in E]
        coeff = levels[j] * prod(pow(unit[k], t[k], P) for k in route) % P
        s = costs[j]
        assert coeff, (i, E, j, z, t, levels)
        if angles.intersection(path(i, j)):
            M[s][j, j] = (M[s][j, j] + t[j] * t[j] * coeff) % P
        else:
            weight, target = products(groups, j, t[j], unit)
            M[s] = (M[s] + target * (coeff * inv(weight) % P)) % P
    height = (Ainv @ (np.array(t, dtype="int64") - 1)) % P
    for s in scales:
        remain = sorted(k for k in costs if costs[k] >= s)
        inds = np.ix_(remain, remain)
        results = []
        for Z in (0, 1, 2, 3, 5, 11)[: len(remain) + 1]:
            q = (D[inds] * Z - b * M[s][inds]) % P
            aug = np.zeros((1 + len(q),) * 2, dtype="int64")
            aug[0, 1:] = height[remain]
            aug[1:, 0] = height[remain]
            aug[1:, 1:] = q
            pred = det0(aug)
            val = tangent(A, R, Z, s, orders[s], height, H)
            results.append((pred, val))
        a, c = next((x, y) for x, y in results if x)
        assert c and all((v * a - c * p) % P == 0 for p, v in results), (
            i,
            t,
            s,
            orders,
            results,
        )
        stats["full pencils"] += 1
        arrivals = [k for k in E if costs[k] == s]
        if len(arrivals) > 1:
            stats["simultaneous"] += 1
            if len({t[k] for k in arrivals}) > 1:
                stats["unequal simultaneous"] += 1
        if angles and len(E) >= 3:
            branch = [k for k in E if N[k] & angles and angles.intersection(path(i, k))]
            assert len(branch) == 1
            if arrivals == branch or (
                len(arrivals) == 1 and numbers[arrivals[0]] == "2"
            ):
                stats["unequal shared pair stages"] += 1
        if s == max(scales) and len(remain) == 2:
            for j, extra in extras.items():
                if j in remain and t[j] % 2 == 1:
                    ratio = c * inv(a) * inv(pow(int(R[0, :, 0, 0].sum()), 12, P)) % P
                    next_order_check(
                        i,
                        j,
                        E,
                        U,
                        unit,
                        t,
                        stats,
                        s,
                        orders[s],
                        height,
                        mult[j],
                        b,
                        ratio,
                        extra,
                    )


def next_order_check(i, j, E, U, unit, t, stats, s, D, height, L, b, ratio, extra):
    # Keep only the coefficient of tau^(t+1) on p=tau,q=-tau.
    # The epsilon coefficient at order D+1 has tau degree <= D+1,
    # because each root direction carries at most one power of tau per order.
    n = t[j]
    (tail,) = N[j] & U
    vals = unit.copy()
    vals[tail] = 0
    for k in E:
        vals[k] = int(k == j)
    R_spec = prior((1,) * 6, nodes)
    R0 = ev(R_spec, [0 if k == j else v for k, v in enumerate(vals)])
    E0, w0 = R_spec
    powers = E0[:, j]
    rp = (w0 * terms(E0, vals)) % P
    assert int(rp[powers == 1].sum()) % P == (-R0 * L) % P
    g2 = (L * L * inv(2) - int(rp[powers == 2].sum()) * inv(R0)) % P
    a = int(height[tail])
    assert int(height[j]) == (2 * a) % P
    C, Cprime, X = extra
    scale = prod(pow(unit[k], t[k], P) for k in path(i, j) if k in E and k != j) % P
    C = C * scale % P
    Cprime = Cprime * scale % P
    X = X * scale % P
    Rstar = C * (n + 1) * ((n + 1) ** 2 - 3) * inv(2 * L) % P
    N1 = (
        2 * a * L * C * n * (n + 1)
        + a * a * Cprime * (n * n - 1)
        - a * a * X * (n + 1) * (n + 3)
    ) % P
    D1 = (8 * a * a * g2 + 4 * a * L * L) % P
    target = b * (N1 - Rstar * D1) % P
    x = np.arange(D + 2, dtype="int64")
    V = np.array([[pow(int(y), k, P) for k in range(D + 2)] for y in x], dtype="int64")
    coeff = invert(V)[n + 1]
    vals = unit.copy()
    vals[tail] = P - 1
    y = []
    L0 = prior(t, nodes)
    for tau in range(D + 2):
        vals[j] = tau
        num = jets(L0, vals, i, E, D + 1)
        den = jets(R_spec, vals, i, E, D + 1)
        H = int(num[0, :, 0, 0] @ np.arange(num.shape[1])) % P
        r0 = int(den[0, :, 0, 0].sum()) % P
        Z = b * Rstar * pow(tau, n - 1, P) % P
        y.append(tangent(num, den, Z, s, D + 1, height, H) * inv(pow(r0, 12, P)) % P)
    actual = int(coeff @ np.array(y, dtype="int64")) % P
    assert actual == (target * ratio) % P, (i, t, j, s, D, actual, target, ratio)
    stats["next-order full Hessian"] += 1


def main():
    global GROUP
    GROUP = full_group()
    assert all(P % j for j in range(2, 101))
    # Equal shifted labels on exterior active nodes. Use N=3 at the
    # retained root for the first two patterns and N=4 for the last.
    rng = Random(173)
    stats = Counter()
    for S, i, bridge in cases():
        for w in (2, 3, 5):
            labels = [
                (3 if w != 5 else 4) if j == i else (w if j in S else 1) for j in nodes
            ]
            check(S, i, bridge, labels, rng, stats)
    # This second family makes room for unequal costs at the shared
    # component and coincident path costs using different shifted labels.
    rng = Random(177)
    for S, i, bridge in cases():
        B, E, U, shared = geometry(S, i)
        for n in (1, 2):
            labels = [
                (3 if n == 1 else 4) if j == i else (2 if j in S else 1) for j in nodes
            ]
            for j in E:
                depth = sum(k in E for k in path(i, j))
                terminal = all(k == j or j not in path(i, k) for k in E)
                if terminal and depth == 1:
                    labels[j] = 4 if n == 1 else 6
                if terminal and shared and shared.intersection(path(i, j)):
                    labels[j] = 3
                if n == 2 and j in (1, 3) and not terminal:
                    labels[j] = 3
            check(S, i, bridge, labels, rng, stats)
    assert stats["touch"] == 500
    assert stats["bridge shared"] == 6 and stats["bridge red"] == 24
    assert stats["ordinary arrival"] == 1142 and stats["full pencils"] == 829
    assert stats["next-order full Hessian"] == 20
    for k, v in sorted(stats.items()):
        print(k, v)
    print("PASS full E6 numerator and determinant controls")


if __name__ == "__main__":
    main()
