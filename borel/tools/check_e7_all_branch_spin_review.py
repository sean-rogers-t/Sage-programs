"""Second D5 pencil proof by Freudenthal and a 16-term character recurrence.

No Lie package and no use of the specialized Weyl alternants of
check_e7_all_branch_spin.py. Run with standard Python.
"""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

I = range(5)
RHO = (8, 6, 4, 2, 0)
PLUS = [tuple(int(k == i)+s*int(k == j) for k in I)
        for i, j in combinations(I, 2) for s in (-1, 1)]
SIGN = [v for v in product((-1, 1), repeat=5) if prod(v) == 1]


def norm(v):
    return sum(x*x for x in v)


def dominant(u):
    a = sorted(map(abs, u), reverse=True)
    if prod(u) < 0:
        a[-1] = -a[-1]
    return tuple(a)


def below(v, highest):
    # Doubled coordinates. Require a nonnegative integral combination of
    # e_1-e_2,...,e_4-e_5,e_4+e_5 in the actual difference.
    d = [(x-y)//2 for x, y in zip(highest, v)]
    return (sum(d) % 2 == 0 and all(sum(d[:j]) >= 0 for j in (1, 2, 3))
            and sum(d[:4]) >= abs(d[4]))


def orbit(v):
    return {tuple(a*b for a, b in zip(w, eps)) for w in set(permutations(v))
            for eps in SIGN}


def seed(n, blue):
    # Highest weight 2*n*omega, or 2*((n+1)*omega-alpha_5).
    high = (n+1, n+1, n+1, n-1, n-1) if blue else (n,)*5
    allowed = range(high[0] % 2, high[0]+1, 2)
    candidates = set()
    for a in combinations_with_replacement(allowed, 5):
        d = tuple(reversed(a))
        for v in (d, d[:4]+(-d[4],)):
            if below(v, high):
                candidates.add(v)
    mult = {}
    for v in sorted(candidates, key=norm, reverse=True):
        if v == high:
            mult[v] = 1
            continue
        # Freudenthal with dominantization and doubled coordinates.
        num = 0
        for r in PLUS:
            for k in range(1, high[0]+1):
                u = tuple(x+2*k*y for x, y in zip(v, r))
                if max(map(abs, u)) > high[0]:
                    break
                val = mult.get(dominant(u), 0)
                if val:
                    num += 4*sum(x*y for x, y in zip(u, r))*val
        den = sum((a-b)*(a+b+2*c) for a, b, c in zip(high, v, RHO))
        q, r = divmod(num, den)
        assert q > 0 and r == 0
        mult[v] = q
    axis, line = Counter(), Counter()
    for v, count in mult.items():
        for w in orbit(v):
            axis[w[0]] += count
            assert (w[0]+w[1]) % 2 == 0
            line[(w[0]+w[1])//2] += count
    dim = sum(axis.values())
    assert dim == sum(line.values())
    assert dim*prod(sum(a*b for a, b in zip(RHO, r)) for r in PLUS) == prod(
        sum((a+b)*c for a, b, c in zip(high, RHO, r)) for r in PLUS)
    return axis, line


def extend(chars, axis, stop):
    # Coefficient of the k-th elementary function of the 16 spin monomials.
    den = [Counter({0: 1})]
    for w in SIGN:
        shift = w[0] if axis else (w[0]+w[1])//2
        den.append(Counter())
        for j in range(len(den)-1, 0, -1):
            for u, a in den[j-1].items():
                den[j][u+shift] -= a
    for n in range(max(chars)+1, stop+1):
        v = Counter()
        for k in range(1, 17):
            for u, a in den[k].items():
                for x, b in chars[n-k].items():
                    v[u+x] -= a*b
        assert min(v.values()) >= 0
        chars[n] = +v


def certified(blue):
    first = -8 if blue else -7
    axis, line = {}, {}
    for n in range(first, first+16):
        if n <= 0:
            value = (-1 if n == -1 else 0) if blue else int(n == 0)
            axis[n] = line[n] = Counter({0: value}) if value else Counter()
            if not value:
                w = tuple(n+a+(1 if j < 3 else -1)*int(blue) for j, a in enumerate(RHO))
                assert len(set(map(abs, w))) < 5
        else:
            axis[n], line[n] = seed(n, blue)
    start = 2+int(blue)
    extend(axis, True, start+19)
    extend(line, False, start+39)
    for n in range(start, start+20):
        A, L = axis[n], line[n]
        a = sum(k**2*c for k, c in A.items())
        b = sum(k**4*c for k, c in A.items())
        d = sum(A.values())
        assert d == sum(L.values())
        e6 = 16*sum(k**4*c for k, c in L.items())-2*b
        assert e6 % 6 == 0
        alpha = b-e6//2+2*a
        beta = e6//6-a
        if blue:
            assert 1155*alpha == -2*d*(n+1)*(n-2)*(5*n**2+89*n+368)
            assert 1155*beta == d*(n+1)*(n+9)*(15*n**2+102*n-40)
        else:
            assert 3*alpha == -2*beta
            assert 77*beta == d*n*(n-1)*(n+8)*(n+9)
    for n in range(start, start+40):
        L = line[n]
        z = 48*sum((-1)**((k//2) % 2)*k*k*c for k, c in L.items() if k % 2 == 0)
        if blue:
            check = [-2*n*(n+4)**2*(n+8)*(n+83),
                     -6*(n+3)**2*(n+7)*(n**2+18*n-16),
                     2*(n+2)*(n+6)*(n**3+7*n*n-64*n-628),
                     6*(n+1)*(n+5)*(n**3-3*n*n-186*n-704)]
        else:
            check = [-24*n*(n+4)**2*(n+8), -(n-1)*(n+3)**2*(n+7)*(n+20),
                     -120*(n+2)*(n+6), (n-12)*(n+1)*(n+5)**2*(n+9)]
        assert z == check[n % 4] and z


if __name__ == "__main__":
    certified(False)
    certified(True)
    print('D5 spin via Freudenthal and character recurrence: both tables verified.')
