"""Independent interval sieve by partition widths. No calls to the label recursion."""
from itertools import combinations
from math import comb, factorial, gcd


def threshold(n, a, b):
    r = n-1
    j = n-b
    costs = []
    for t in range(a, j+1):
        v = [n-t]*t + [-t]*(n-t)
        costs.append(sum(sum(v[:k]) for k in range(a, j+1)))
    width = len(costs)
    den = r*n*(2 if n <= 8 else 1)
    while True:
        low = sum(costs) + min(costs)*(width-len(costs))
        power = (r-1)*low//den
        if ((n >= 14 or low >= 56*n)
                and (r-1)*min(costs)*width >= 2*r*den
                and 64*n*factorial(r)*width**r < 7*(1 << power)):
            return width
        width += 1


def passes(d, m, limit):
    if d >= 13 or d >= 8 and m >= 2:
        t = (d-1)*m
    elif m >= 8 and d >= 3:
        if limit <= 6144 or d >= 4 and limit <= 248832:
            return True
        t = (d-1)*m//2
    elif m >= 16 and d == 2:
        t = m
    else:
        return False
    return t > limit.bit_length() + 5 or 32*limit < 7 << t


def blocks(x, a, b, q, f, p):
    n, v, u = len(x), -x[-1], x[0]
    j = n-b
    if b < 2:
        return False
    s = j-a+1
    k = (x[j-1]+v)//q
    R = sum(x[:j-1])
    g = gcd(v, u if s == 2 else R)
    if passes((R+v)//g, f*g*k**(b-1), p):
        return True
    if k != 1:
        return False
    if j == 2:
        return passes(2, f*v*(2**(b-1)-1), p)
    R = sum(x[:j-2])
    g = gcd(v, u if s <= 3 else R)
    return passes((R+v)//g, f*g*(2**b-1), p)


def run():
    count = 0
    final = set()
    for n in range(5, 24):
        r = n-1
        fac = factorial(r)
        old = count
        for a in range(1, n):
            for b in range(max(2, a), n-a):
                j = n-b
                s = j+1-a
                cap = threshold(n, a, b)
                initial = count
                for values in combinations(range(1, cap), s):
                    count += 1
                    w = values[-1]
                    weight = sum(values)+(a-1)*w
                    common = gcd(n, weight)
                    q = n//common
                    v = weight//common
                    u = w*q-v
                    # H scaled by q is the sum of centered partial sums.
                    top = a*u*s + sum(t*(q*z-v) for t,z in enumerate(values[:-1], 1))
                    g = gcd(v, *(q*z for z in values))
                    p0 = q*min((n*min(v, u)//q)**r, fac*w**r)
                    if passes(top//g, g, p0):
                        continue
                    x = [u]*a+[q*z-v for z in reversed(values[:-1])]+[-v]*b
                    assert sum(x) == 0 and top == sum(sum(x[:t]) for t in range(a, j+1))
                    dual = [-t for t in reversed(x)]
                    f = 2 if x == dual and q == 1 else 1
                    height = sum((r-2*i)*z for i,z in enumerate(x))//q
                    p = min(p0, q*height**r//fac)
                    if x == dual and q == 2:
                        p //= 2
                    if (passes(top//g, f*g, p)
                            or blocks(x, a, b, q, f, p)
                            or blocks(dual, b, a, q, f, p)):
                        continue
                    active = tuple((x[i-1]-x[i])//q for i in range(a,j+1))
                    if a == b:
                        active = min(active, active[::-1])
                    final.add((n, a, b, active))
                assert count-initial == comb(cap-1, s)
        print(n, count-old)
    return count, final


if __name__ == '__main__':
    count, final = run()
    print(count, len(final), sorted(final))
    table = {
        (5, 1, 2): '131 212 223 321 413 511',
        (5, 1, 3): '12 31 81',
        (5, 2, 2): '11',
        (6, 1, 2): '1113 1211 1312 2122 3111',
        (6, 1, 3): '111 141 331',
        (6, 1, 4): '11 41 101',
        (7, 1, 3): '1112 2121',
        (7, 1, 5): '51',
        (7, 2, 4): '21',
        (7, 3, 3): '11',
    }
    assert final == {(*t, (10, 1) if z == '101' else tuple(map(int,z))) for t, entries in table.items() for z in entries.split()}
