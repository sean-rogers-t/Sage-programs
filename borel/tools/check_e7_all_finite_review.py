"""Binary E7 Weyl and deck action checks for E7_ALL_FINITE_REVIEW.md."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial, prod
import sys


# D has the seven simple coroots followed by j. Pairs are one-based.
EDGES = ((1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8))
E = tuple(1 << i for i in range(8))
B = E[1] ^ E[4] ^ E[6]


def quadratic(v):
    total = sum(bool(v & z) for z in E[:7])
    return (total + sum(bool(v & E[i-1]) and bool(v & E[j-1])
                        for i, j in EDGES)) % 2


def table(matrix):
    """Lookup table of all images under an 8-bit linear map given by columns."""
    out = [0]
    for column in matrix:
        out += [v ^ column for v in out]
    return out


def simple(i):
    e = E[i]
    return tuple(x ^ e if quadratic(x ^ e) == quadratic(x) else x for x in E)


def orbit(parabolic):
    """Build W(E6) on D, or representatives modulo it via the orbit of j."""
    gens = [table(simple(i)) for i in range(6 if parabolic else 7)]
    key = (lambda w: w) if parabolic else (lambda w: w[-1])
    seen = {key(E): 0}
    queue = [(E, 0)]
    for M, sign in queue:
        for g in gens:
            N = tuple(g[y] for y in M)
            if key(N) in seen:
                if parabolic:
                    assert seen[key(N)] == 1 - sign
                continue
            seen[key(N)] = 1 - sign
            queue.append((N, 1 - sign))
    return queue


def insert(pivots, x):
    while x:
        i = x.bit_length() - 1
        if pivots[i] == 0:
            pivots[i] = x
            return 1
        x ^= pivots[i]
    return 0


def check_weyl():
    for i in range(7):
        g = table(simple(i))
        assert g[B] == B and g[E[-1]] == (E[-1] ^ (E[6] if i == 6 else 0))
        assert all(quadratic(g[v]) == quadratic(v) for v in range(256))
    H = orbit(True)
    reps = orbit(False)
    assert len(H) == 51840 and len(reps) == 56
    assert all(M[-1] == E[-1] for M, _ in H)
    counts = Counter()
    for W, sign in reps:
        w = table(W)
        kappa = W[-1] ^ E[-1]
        for M, t in H:
            piv = [0] * 7
            rank = 0
            for i in range(7):
                rank += insert(piv, w[M[i]] ^ E[i])
            f = 6 - rank
            delta = insert(piv[:], kappa)
            assert insert(piv[:], kappa ^ B) == 1 - delta
            assert insert(piv, B) == 1
            assert delta == ((sign + t + f) & 1)
            counts[f, delta] += 1
    assert sum(counts.values()) == 2903040
    assert all(counts[f, 0] == counts[f, 1] > 0 for f in range(7))
    print("E7 Weyl elements by f, counts at each of delta=0 and 1")
    print([counts[f, 0] for f in range(7)])
    return counts



def frames(n, k):
    return prod(2**n - 2**j for j in range(k))


def ord_sp(h):
    return 2**(h*h) * prod(2**(2*i) - 1 for i in range(1, h+1))


def burnside():
    counts = {}
    for k in reversed(range(7)):
        alternating = 0
        for h in range(max(0, k-3), k//2+1):
            # Dimension of radical is k-2h, with nondegenerate quotient.
            t = k - 2*h
            alternating += (frames(k, t) // frames(t, t)) * (
                frames(2*h, 2*h) // ord_sp(h))
        total = ord_sp(3) * alternating
        for f, n in counts.items():
            total -= n * frames(f, k)
        assert total % frames(k, k) == 0
        counts[k] = total // frames(k, k)
    out = [counts[f] for f in range(7)]
    assert out == [608768, 608832, 202944, 28980, 1932, 63, 1]
    print("Burnside frame moments:", out)
    return out


def dot(a, b):
    return bin(a & b).count("1") % 2


def check_toy(t, p):
    """Uniform finite actions on p packets, including the full cycle law."""
    D = range(len(t))
    R = {v ^ t[v] for v in D}
    h = sum(v == t[v] for v in D)
    linear = [v for v in D if v and all(not dot(v, a) for a in R)]
    assert len(linear) + 1 == h
    tp = list(D)
    for _ in range(p):
        tp = [t[v] for v in tp]
    hp = sum(v == tp[v] for v in D)
    assert hp >= h
    counts = {a: Counter() for a in D}
    liftable = Counter()
    signs = {a: Counter() for a in D}
    for shifts in product(D, repeat=p):
        total = 0
        for v in shifts:
            total ^= v
        for perm in permutations(range(p)):
            seen_packets = set()
            cycles = []
            parity = dict.fromkeys(linear, 0)
            for start in range(p):
                if start in seen_packets:
                    continue
                x, length = start, 0
                ret = list(D)
                while x not in seen_packets:
                    seen_packets.add(x)
                    ret = [t[v] ^ shifts[x] for v in ret]
                    x = perm[x]
                    length += 1
                if any(ret[v] == v for v in D):
                    if length == p:
                        liftable[total] += 1
                # Action on each two-sheet quotient by a fixed deck functional.
                for f in linear:
                    b = dot(f, ret[0])
                    assert all(dot(f, ret[v]) == (dot(f, v) ^ b) for v in D)
                    parity[f] ^= b
                fly = set()
                lens = []
                for v in D:
                    if v in fly:
                        continue
                    y, m = v, 0
                    while y not in fly:
                        fly.add(y)
                        y = ret[y]
                        m += 1
                    lens.append(m)
                cycles.append((length, tuple(sorted(lens))))
            counts[total][tuple(sorted(cycles))] += 1
            signs[total][tuple(parity.values())] += 1
    n = factorial(p) * len(t)**(p-1)
    for a in D:
        assert sum(counts[a].values()) == n
        assert Fraction(liftable[a], n) == (Fraction(h, hp*p) if a in R else 0)
        assert signs[a] == Counter({tuple(dot(f, a) for f in linear): n})
        for b in R:
            assert counts[a] == counts[a ^ b]
        no = sum(freq for typ, freq in counts[a].items()
                 if not any(l == 1 and 1 in lens for l, lens in typ))
        base = sum(Fraction((-1)**j, h**j * factorial(j)) for j in range(p))
        extra = Fraction((-1)**p, h**(p-1) * factorial(p)) if a in R else 0
        assert Fraction(no, n) == base + extra
    print("Packet return, zero count, cycle law and two-sheet quotients checked:", p, h, hp)


if __name__ == "__main__":
    by_f = burnside()
    for g in ([1, 2, 4], [1, 3, 4], [1, 3, 6], [2, 3, 4]):
        for packets in (2, 3):
            check_toy(table(g), packets)
    if "--full" in sys.argv:
        direct = check_weyl()
        assert by_f == [direct[f, 0] for f in range(7)]
