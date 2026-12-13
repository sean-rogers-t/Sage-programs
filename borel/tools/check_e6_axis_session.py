"""Exact checks for E6_AXIS_SESSION.md. Run with ordinary Python 3.9+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1:])


def elementary():
    # Determinant rows 0,1,2,4,6 = Vandermonde * ((sum b)^3 - sum b^3)/3.
    lhs, rhs = Counter(), Counter()
    for p in permutations(range(5)):
        s = sign(p)
        lhs[tuple((0, 1, 2, 4, 6)[j] for j in p)] += 3*s
        for ix in product(range(5), repeat=3):
            if ix[0] == ix[1] == ix[2]:
                continue
            rhs[tuple(t + ix.count(j) for j, t in enumerate(p))] += s
    assert all(lhs[k] == rhs[k] for k in lhs.keys() | rhs.keys())
    for b in product((1, 5, 9, 13), repeat=5):
        assert (sum(b)**3 - sum(x**3 for x in b)) % 16 == 8
    # Actual Descartes counts including the possible singleton at zero.
    for eps in product((-1, 1), repeat=5):
        var = lambda p: sum(a != b for a, b in zip(p, p[1:]))
        v = [s*(-1)**i for i, s in enumerate(eps)]
        for z in (0, 1):
            assert var(list(reversed(v[z:]))+v) == 8-2*var(eps)
        assert var([-a for a in reversed(v)]+v) == 9-2*var(eps)
    print("Alternant identity, all 1024 sign-lift residues and 96 variation profiles passed.")


def d5_numerator(E):
    # E are doubled vector coordinates. Independently sum all 1920 signed
    # weights. Along vector letters (y, exp t, exp 2t, exp 3t, exp 4t)
    # confluence uses the first surviving t term of order 12.
    row = defaultdict(lambda: [0]*13)
    for p in permutations(range(5)):
        s = sign(p)
        for signs in product((-1, 1), repeat=5):
            if prod(signs) < 0:
                continue
            a, b, c, d, e = [E[j]*h for j, h in zip(p, signs)]
            n = b+2*c+3*d+4*e
            v = s
            for k in range(13):
                row[a][k] += v
                v *= n
    assert all(not any(v[:12]) and v[12] for v in row.values())
    return {i:v[12] for i,v in row.items()}


def d5():
    profiles = Counter()
    for half in (0, 1):
        for parity in product((0, 1), repeat=5):
            # Includes zero vector entries, both choices of final spin sign,
            # skipped and consecutive parity patterns, and both kinds of pin.
            E = [8*i+2*b+half for i,b in enumerate(parity)]
            if parity[2]:
                E[0] = -E[0]
            full = d5_numerator(E)
            jet = defaultdict(Q)
            for j in E:
                c = Q(1, prod(j*j-k*k for k in E if k != j))
                jet[j] += c
                jet[-j] += c
            assert full.keys() == jet.keys()
            assert len({jet[i]/full[i] for i in jet}) == 1
            # Ignore common i for half-integral powers.
            m = next(k for k in range(10) if
                     sum(n*(-1)**((i//2)%2)*i**k for i,n in full.items()))
            if half:
                assert m == 1
            elif len(set(parity)) == 1:
                assert m == 8
            else:
                assert m in (0, 2)
            profiles[half, m] += 1
    print("D5 full alternants and exact pin orders by (half, order)", sorted(profiles.items()))


def e6():
    # Compute orbit in Dynkin labels while independently recording each simple
    # lowering in the root basis. Count angular half-integrality by the two
    # spin labels, independent of coset and representative choice.
    adjacent = ((2,), (3,), (0,3), (1,2,4), (3,5), (4,))
    for end in (0, 5):
        start = tuple(int(i == end) for i in range(6))
        seen = {start:(0,)*6}
        todo = [start]
        while todo:
            v = todo.pop()
            for i,x in enumerate(v):
                w = list(v)
                w[i] -= 2*x
                for j in adjacent[i]:
                    w[j] += x
                w = tuple(w)
                loss = list(seen[v])
                loss[i] += x
                loss = tuple(loss)
                if w in seen:
                    assert seen[w] == loss
                else:
                    seen[w] = loss
                    todo.append(w)
        assert len(seen) == 27
        spin = adjacent[end][0]
        counts = Counter((loss[end], (v[1]-v[spin])%2) for v,loss in seen.items())
        assert counts == {(0,0):1, (1,1):16, (2,0):10}
        assert all(min(a) >= 0 and (a[end] or not any(a)) for a in seen.values())
        print("E6 omitted end", end+1, "layers (loss, half)", sorted(counts.items()))


def resonance():
    # h=7q odd and >=3 with 0<q<1/2. L determined by (2L+7)q=L.
    assert [(h, Q(7*h, 7-2*h)) for h in range(3,4,2)] == [(3,21)]
    # Check inverse Cartan row and parity directly.
    row = (4,3,5,6,4,2)
    edges = ((0,2),(1,3),(2,3),(3,4),(4,5))
    for i,n in enumerate(row):
        assert 2*n - sum(row[a+b-i] for a,b in edges if i in (a,b)) == 3*(i == 0)
    assert sum(row[1:])%2 == 0
    print("Parallel resonance L=21 incompatible with the inverse Cartan parity.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    elementary()
    d5()
    e6()
    resonance()
