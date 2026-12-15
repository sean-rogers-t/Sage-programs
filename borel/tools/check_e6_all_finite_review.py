"""Independent integer checks for E6_ALL_FINITE_REVIEW.md.

No project imports. Python 3.9 or later. Counts are exact, without random draws.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod


if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")


def cycles(perm):
    used = [False] * len(perm)
    lengths = []
    for j in range(len(perm)):
        if used[j]:
            continue
        length = 0
        while not used[j]:
            used[j] = True
            j = perm[j]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def affine_maps(p, sign):
    """Coordinates (packet i, letter u) encoded as 3*i + u."""
    for sigma in permutations(range(p)):
        for a in product(range(3), repeat=p):
            yield sum(a) % 3, tuple(
                3*j + (sign*u + a[j]) % 3 for j in sigma for u in range(3)
            )


def count_fixed(lengths, extension=1):
    return sum(l for l in lengths if extension % l == 0)


def cycle_recurrence(p, kind):
    """Integer cycle index times 3^p p!, by exposing the first packet cycle."""
    rows = [Counter({(): 1})]
    for n in range(1, p+1):
        result = Counter()
        for l in range(1, n+1):
            factor = factorial(n-1) // factorial(n-l) * 3**(l-1)
            if kind == "reflection" and l % 2:
                pieces = [((l, 2*l), 3)]
            else:
                pieces = [((l, l, l), 1), ((3*l,), -1 if kind == "fourier" else 2)]
            for tail, ct in rows[n-l].items():
                for block, mult in pieces:
                    result[tuple(sorted(tail+block))] += factor * mult * ct
        rows.append(result)
    return rows[p]


def num_divisors(n):
    return sum(n % l == 0 for l in range(1, n+1))


def shift_mean(p):
    return num_divisors(p) + (2*num_divisors(p//3) if p % 3 == 0 else 0)


def fixed_singletons(p):
    # p! times sum of (x-1)^j/j!
    from math import comb
    result = Counter()
    for j in range(p+1):
        for n in range(j+1):
            result[n] += (-1)**(j-n) * comb(j, n) * (factorial(p)//factorial(j))
    return result


def check_split():
    table = {}
    tested = 0
    for p in range(1, 7):
        assert Counter(cycles(g).count(1) for g in permutations(range(p))) == fixed_singletons(p)
        u = cycle_recurrence(p, "plain")
        v = cycle_recurrence(p, "fourier")
        w = cycle_recurrence(p, "reflection")
        total = factorial(p) * 3**p
        assert sum(u.values()) == sum(w.values()) == total
        assert sum(v.values()) == 0
        for sign in (1, -1):
            by_total = [Counter() for b in range(3)]
            for b, g in affine_maps(p, sign):
                by_total[b][cycles(g)] += 1
                tested += 1
            for b, seen in enumerate(by_total):
                assert sum(seen.values()) * 3 == total
                for key in seen.keys() | u.keys() | v.keys() | w.keys():
                    expected = w[key] if sign < 0 else u[key] + (3*(b == 0)-1)*v[key]
                    assert 3*seen[key] == expected
                if sign < 0:
                    fixed = Counter()
                    for cycle_type, ct in seen.items():
                        fixed[cycle_type.count(1)] += ct
                    assert all(fixed[j] == 3**(p-1)*fixed_singletons(p)[j] for j in range(p+1))
                else:
                    centered = sum(ct*(count_fixed(L, p)-shift_mean(p))
                                   for L, ct in seen.items())
                    assert centered == (3*(b == 0)-1)*(total//3)
                    assert seen[(3*p,)] == int(b != 0) * (total//(3*p))
            table[sign, p] = by_total
    print(f"Split action: {tested} words, full cycle types and conditional centers passed.")
    return table


def check_outer(table):
    tested = 0
    for p in range(1, 4):
        for epsilon in (1, -1):
            maps = list(affine_maps(p, -epsilon))
            actual = [Counter() for _ in range(3)]
            joint = [Counter() for _ in range(3)]
            for dest_b, g in maps:
                for dest_a, f in maps:
                    if (dest_a + dest_b) % 3:
                        continue
                    # Tagged order A,B. The first block maps to B, the second to A.
                    first = tuple(3*p+i for i in g) + f
                    second = tuple(f[i] for i in g)
                    rev_second = tuple(g[i] for i in f)
                    power_type = cycles(second)
                    assert cycles(rev_second) == power_type
                    assert cycles(first) == tuple(2*l for l in power_type)
                    assert count_fixed(cycles(first)) == 0
                    expected = (1+epsilon)*dest_a % 3
                    assert sum(second[3*i] for i in range(p)) % 3 == expected
                    actual[dest_a][second] += 1
                    joint[dest_a][power_type] += 1
                    tested += 1
            for b in range(3):
                expected = (1+epsilon)*b % 3
                group_size = factorial(p) * 3**(p-1)
                assert len(actual[b]) == group_size
                assert set(actual[b].values()) == {group_size}
                assert {g for c, g in affine_maps(p, 1) if c == expected} == set(actual[b])
                assert joint[b] == Counter({key: v*group_size for key, v
                                            in table[1, p][expected].items()})
    print(f"Outer tagged pair: {tested} words, both multipliers passed.")


def check_extensions():
    tests = 0
    for p in range(1, 19):
        v = cycle_recurrence(p, "fourier")
        for r in range(1, 91):
            k, h = 1, r
            while h % 3 == 0:
                k *= 3
                h //= 3
            hist = Counter()
            for lengths, ct in v.items():
                hist[count_fixed(lengths, r)] += ct
            assert (hist[0] != 0) == (p % k == 0)
            if p % k != 0:
                assert not any(hist.values())
            else:
                # Dynamic programming for ordered decompositions using visible lengths.
                parts = [l for l in range(1, p+1) if r % l == 0 and r % (3*l)]
                ways = {0: 1}
                for j in range(1, p+1):
                    ways = {n: sum(ways.get(n-l, 0) for l in parts)
                            for n in range(1, p+1)}
                    moment = sum(count*prod(range(n-j+1, n+1)) for n, count in hist.items())
                    if ways[p]:
                        assert moment == factorial(p)*3**p*ways[p]
                        break
                    assert moment == 0
                else:
                    raise AssertionError("Missing visible decomposition.")
            tests += 1
    print(f"Extension visibility and first nonzero factorial moment: {tests} (p,r) pairs passed.")


def matrices(n):
    """All ternary row spaces, once each via reduced echelon form."""
    for k in range(n+1):
        for piv in combinations(range(n), k):
            free = tuple(j for j in range(n) if j not in piv)
            positions = [(i, j) for i in range(k) for j in free if j > piv[i]]
            for data in product(range(3), repeat=len(positions)):
                rows = [[int(j == piv[i]) for j in range(n)] for i in range(k)]
                for (i, j), a in zip(positions, data):
                    rows[i][j] = a
                yield rows, piv, free


def span(n, rows):
    return [tuple(sum(c*a[j] for c, a in zip(coef, rows)) % 3 for j in range(n))
            for coef in product(range(3), repeat=len(rows))]


def dual_supports(n, rows, piv, free):
    # Construct the dual directly by assigning its free letters.
    support = [0] * (1 << n)
    for letters in product(range(3), repeat=len(free)):
        word = dict(zip(free, letters))
        for i, j in enumerate(piv):
            word[j] = -sum(rows[i][t]*word[t] for t in free) % 3
        support[sum(1 << j for j in range(n) if word[j])] += 1
    return support


def sign_canonical(n, rows, piv, free):
    # Global sign acts trivially. Rescale each pivot back to one.
    return piv, min(tuple(s[piv[i]]*s[j]*row[j] % 3
                          for i, row in enumerate(rows) for j in free)
                    for other in product((1, -1), repeat=n-1)
                    for s in [(1,)+other])


def all_subsets(n):
    return [tuple(j for j in range(n) if mask >> j & 1) for mask in range(1 << n)]


def check_codes(table):
    total = 0
    classes = 0
    for n in range(1, 6):
        by_dimensions = {}
        by_signs = {}
        subsets = all_subsets(n)
        p = tuple(range(1, n+1))
        denominators = [factorial(t)*3**t for t in p]
        # Integer no-solution probabilities times 3^p p! from actual enumeration.
        no = [[3*sum(ct for key, ct in table[1, t][b].items() if 1 not in key)
               for b in range(3)] for t in p]
        P = [sum(row)//3 for row in no]
        Z = [(-1)**t for t in p]
        for rows, piv, free in matrices(n):
            B = span(n, rows)
            size = len(B)
            support = dual_supports(n, rows, piv, free)
            dimensions = tuple(len({tuple(word[i] for i in s) for word in B}) for s in subsets)
            signs = sign_canonical(n, rows, piv, free)
            assert by_dimensions.setdefault(dimensions, signs) == signs
            assert by_signs.setdefault(signs, dimensions) == dimensions
            recovered = []
            full = []
            for u, sub in enumerate(subsets):
                total_no = sum(prod(no[i][word[i]] for i in sub) for word in B)
                assert total_no % size == 0
                marginal = total_no // size
                # Recover every dual coefficient, solely from subset zero counts.
                for mask in range(u):
                    if (mask & u) == mask:
                        marginal -= recovered[mask]*prod(
                            Z[i] if mask >> i & 1 else P[i] for i in sub)
                recovered.append(marginal // prod(Z[i] for i in sub))
                assert recovered[-1] == support[u]
                count_all_nonzero = sum(all(word[i] for i in sub) for word in B)
                full.append(count_all_nonzero)
                # Full cycles and subset counts of dual words give the same ranks.
                via_ie = sum((-1)**len(subsets[mask])*full[mask] for mask in range(u+1)
                             if (mask & u) == mask)
                assert via_ie * dimensions[u] == size
                assert sum(support[mask] for mask in range(u+1)
                           if mask & u == mask)*dimensions[u] == 3**len(sub)
                centered = sum(prod(3*(word[i] == 0)-1 for i in sub) for word in B)
                assert centered == size*support[u]
                # Check marginal stays a probability on the correct denominator.
                assert 0 <= total_no <= size*prod(denominators[i] for i in sub)
            total += 1
        classes += len(by_dimensions)
        assert len(by_dimensions) == len(by_signs)
    print(f"Ternary codes: all {total} row spaces of lengths 1-5 passed, "
          f"{classes} labeled sign classes.")


if __name__ == "__main__":
    split = check_split()
    check_outer(split)
    check_extensions()
    check_codes(split)
