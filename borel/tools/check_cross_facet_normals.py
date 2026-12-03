"""Pure Python certificate separating E8 and F4 facet normal varieties."""
from itertools import product, combinations
from random import Random

P = 1000003
assert P % 4 == 3 and all(P % k for k in range(2,1001))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def doubled_roots(n):
    for i,j in combinations(range(n),2):
        for u,v in product([-2,2], repeat=2):
            row = [0]*n
            row[i],row[j] = u,v
            yield tuple(row)
    for a in product([-1,1],repeat=n):
        if n == 4 or sum(x<0 for x in a)%2 == 0:
            yield a
    if n == 4:
        for i in range(n):
            for u in [-2,2]:
                yield tuple(u*int(i==j) for j in range(n))


def frames(n):
    # Transport the standard frame by all root reflections, retaining one
    # frame per oriented normal. Frames are scaled by four and roots by two.
    roots = list(doubled_roots(n))
    assert len(roots) == {4:48,8:240}[n]
    start = [tuple(4*int(i==j) for j in range(n)) for i in range(n)]
    known = {start[-1]:start}
    todo = [start]
    while todo:
        frame = todo.pop()
        for a in roots:
            def reflect(b):
                d = dot(a,a)
                m = 2*dot(a,b)
                nums = [x*d-m*y for x,y in zip(b,a)]
                assert all(x%d == 0 for x in nums)
                return tuple(x//d for x in nums)
            u = reflect(frame[-1])
            if u not in known:
                nxt = list(map(reflect,frame))
                known[u] = nxt
                todo.append(nxt)
    assert len(known) == {4:24,8:2160}[n]
    return known


def sqrt_if_square(a):
    t = pow(a%P,(P+1)//4,P)
    return t if (t*t-a)%P == 0 else None


def candidates(n):
    c = int(n == 4)
    rng = Random(n)
    for _ in range(50):
        v = []
        y = []
        while len(v) < n-2:
            r = rng.randrange(1,P)
            s = sqrt_if_square(1-r*r)
            if s:
                v.append(r)
                y.append(s)
        s = (-c*pow(2,-1,P)-sum(y))%P
        r = sqrt_if_square(1-s*s)
        if r and s:
            yield v+[r,1], y+[s]


def satisfies(n,b):
    # In F_p[i] every scalar square root lies in F_p or i F_p.
    # The two independent signed sums must hit their respective targets.
    c = int(n == 4)
    real = {c*b[-1]%P}
    imag = {0}
    for u in b[:-1]:
        a = b[-1]**2-u*u
        r = sqrt_if_square(a)
        S = real
        if r is None:
            S = imag
            r = sqrt_if_square(-a)
            assert r is not None
        new = {(s+q*2*r)%P for s in S for q in [-1,1]}
        S.clear()
        S.update(new)
    return 0 in real and 0 in imag


def check(n):
    basis = frames(n)
    for b,y in candidates(n):
        assert all((s*s+r*r-1)%P == 0 for r,s in zip(b,y))
        assert (int(n==4)+2*sum(y))%P == 0
        admitted = [u for u,frame in basis.items()
                    if satisfies(n,[dot(v,b)%P for v in frame])]
        if len(admitted) == 2:
            assert all(u[:-1] == (0,)*(n-1) for u in admitted)
            print(n,b,y,admitted)
            return
    raise AssertionError("No separating normal")


if __name__ == '__main__':
    check(4)
    check(8)
