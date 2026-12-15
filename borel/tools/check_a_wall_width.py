"""Independent degree check for A_WALL_SIZE.md, enumerating by total width.

This does not use the earlier checker or its recursive tree.  It builds
each centered tuple from the distinct parts of the partition,
then uses only two upper bounds on the packet degree.
"""
from itertools import combinations
from math import comb, factorial, gcd


def cutoff(n, a, b):
    # H for a unit at each active position, computed via partial sums.
    r = n - 1
    costs = []
    for i in range(a, n-b+1):
        column = [n-i] * i + [-i] * (n-i)
        costs.append(sum(sum(column[:j]) for j in range(a, n-b+1)))
    width = 2*len(costs)
    den = r*n*(2 if r < 8 else 1)
    while True:
        low = 2*sum(costs) + min(costs)*(width-2*len(costs))
        # Vertex alone works from here up, with a uniform envelope.
        power = (r-1)*low//den
        if ((n >= 14 or low >= 56*n)
                and (r-1)*width*min(costs) >= 2*r*den
                and 64*n*factorial(r)*width**r < 7*(1 << power)):
            return width
        width += 2


def works(d, m, p):
    if d >= 13 or (d >= 8 and m >= 2):
        t = m*(d-1)
    elif d >= 3 and m >= 8:
        t = m*(d-1)//2
    else:
        return False
    if t > p.bit_length()+5:
        return True
    return 32*p < 7*(1 << t)


def test():
    count = 0
    residual = []
    for n in range(5, 24):
        r = n-1
        for a in range(1, n):
            for b in range(max(2, a), n-a):
                s = n+1-a-b
                bound = cutoff(n, a, b)//2
                initial = count
                for values in combinations(range(1, bound), s):
                    count += 1
                    row = [2*values[-1]]*a
                    row.extend(2*t for t in reversed(values[:-1]))
                    row.extend([0]*b)
                    weight = sum(row)
                    divisor = gcd(n, weight)
                    q = n//divisor
                    x = [(n*t-weight)//divisor for t in row]
                    u, v = x[0], -x[-1]
                    assert sum(x) == 0
                    p = q*min((n*min(u, v)//q)**r, factorial(r)*row[0]**r)
                    f = 2 if x == [-e for e in reversed(x)] else 1
                    g = 0
                    for e in x:
                        g = gcd(g, e)
                    top = sum(sum(x[:j]) for j in range(a, n-b+1))
                    assert top % g == 0
                    if works(top//g, f*g, p):
                        continue
                    first = x[:n-b-1]
                    U = sum(first)
                    g = gcd(v, u if s == 2 else U)
                    d = (U+v)//g
                    m = f*g*row[n-b-1]**(b-1)
                    if works(d, m, p):
                        continue
                    residual.append((n, a, b, row, d, m, p))
                assert count-initial == comb(bound-1, s)
    assert count == 198842
    assert residual == [
        (5, 1, 3, [8, 2, 0, 0, 0], 4, 8, 10000),
        (5, 2, 2, [4, 4, 2, 0, 0], 3, 8, 6144),
        (6, 1, 3, [6, 4, 2, 0, 0, 0], 4, 8, 248832),
        (6, 1, 4, [4, 2, 0, 0, 0, 0], 4, 8, 7776),
    ]
    for _, _, _, _, d, m, p in residual:
        assert m == 8 and d in (3, 4)
        u, w, t = (16, 9, 8) if d == 3 else (24, 16, 14)
        assert min(2**(u-1), 3**(w-1), 7*2**(u-5),
                   (4**t-1)//3) > p
    print("PASS", count, "partition choices and four sharp configurations")


if __name__ == "__main__":
    test()
