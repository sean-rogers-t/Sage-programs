"""Raw type A character controls for A_WALL_ODD.md, over the integers.

The left side of each test forms the full character Hessian by summing
weight outer products, with multiplicities counted by interlacing rows.
No Weyl numerator jets, path recurrences, pivot or root-location formulas
are used on that side. The right side evaluates the claimed leading form.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod

import sympy as S


@lru_cache(None)
def weights(shape):
    if len(shape) == 1:
        return {shape: 1}
    total = sum(shape)
    w = Counter()
    for small in product(*(range(b, a+1) for a, b in zip(shape, shape[1:]))):
        last = total-sum(small)
        for nu, mult in weights(small).items():
            w[nu+(last,)] += mult
    return w


def shape_of(labels):
    return tuple(sum(labels[j:]) for j in range(len(labels)+1))


def directions(labels):
    n = len(labels)+1
    shape = shape_of(labels)
    active = [j for j, x in enumerate(labels) if x]
    left, right = min(active), max(active)
    assert len(active) >= 2 and len(active) == 1+right-left

    def in_letters(coords):
        return [x if j <= left else -coords[j+1] if j >= right
                else sum(coords[:j+1]) for j, x in enumerate(coords[:-1])]
    total = sum(shape)
    h = in_letters([n*x-total for x in shape])
    assert all(x > 0 for x in h)
    return shape, in_letters, h


def mul(a, b):
    c = [0]*len(a)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(a)-i]):
                c[i+j] += x*y
    return c


def series_det(A, cap):
    r = len(A)

    @lru_cache(None)
    def rec(cols):
        if not cols:
            return [1]+[0]*cap
        c = [0]*(1+cap)
        for j, col in enumerate(cols):
            d = mul(A[r-len(cols)][col], rec(cols[:j]+cols[j+1:]))
            c = [x-y if j % 2 else x+y for x, y in zip(c, d)]
        return c
    return rec(tuple(range(r)))


class Direct:
    def __init__(self, labels, edge, y, cap):
        shape, to_letters, h = directions(labels)
        self.h = h
        self.cap = cap
        self.r = r = len(labels)
        self.scalar = Counter()
        self.cells = {(i, j): Counter() for i in range(r) for j in range(i+1)}
        for nu, mult in weights(shape).items():
            deficit = to_letters([u-v for u, v in zip(shape, nu)])
            assert min(deficit) >= 0
            k = deficit.pop(edge)
            d = sum(deficit)
            if d > cap:
                continue
            c = mult*prod(t**i for i, t in zip(deficit, y))
            self.scalar[k, d] += c
            coord = [(r+1)*u-sum(shape) for u in nu[:r]]
            for (i, j), cell in self.cells.items():
                cell[k, d] += c*coord[i]*coord[j]

    def normalized_jet(self, z, level):
        # Solve f(x(T),TY) = z*T^level to that order, m=2 only.
        cap = self.cap
        x = [-1]+[0]*cap
        if level == 0:
            x[1] = z
        else:
            for j in range(1, level+1):
                one = [1]+[0]*j
                p = [one]
                for _ in range(max(k for k, d in self.scalar)):
                    p.append(mul(p[-1], x[:j+1]))
                residual = sum(a*p[k][j-d] for (k, d), a in self.scalar.items()
                               if d <= j)
                x[j] = (z if j == level else 0)-residual
        p = [[1]+[0]*cap]
        for _ in range(max(k for k, d in self.scalar)):
            p.append(mul(p[-1], x))

        def expand(poly):
            c = [0]*(cap+1)
            for (k, d), a in poly.items():
                for j in range(d, cap+1):
                    c[j] += a*p[k][j-d]
            return c

        if level:
            assert expand(self.scalar)[:level+1] == [0]*level+[z]
        A = [[None]*self.r for _ in range(self.r)]
        for (i, j), cell in self.cells.items():
            A[i][j] = A[j][i] = expand(cell)
        det = series_det(A, cap)
        assert not any(det[:cap]), det
        return det[cap]


def h(k, xx):
    if k == 0:
        return S.Integer(1)
    if not xx:
        return S.Integer(0)
    return sum(xx[0]**i*h(k-i, xx[1:]) for i in range(k+1))


def log_hessian(f, xx):
    def entry(x, y):
        return x*S.diff(y*S.diff(f, y), x)
    return S.Matrix([[entry(x, y) for y in xx] for x in xx])


def restricted(f, xx, ys, a):
    H = log_hessian(f, xx).subs(dict(zip(xx, ys)))
    # Eliminate last direction by the height equation.
    V = S.eye(len(xx))[:, :-1]*a[-1]
    V[-1, :] = -S.Matrix(a[:-1]).T
    return S.expand((V.T*H*V).det())


Z = S.Symbol("Z")


def compare(test, F, level, title):
    reference = None
    for z in range(-1, test.cap+2):
        v = test.normalized_jet(z, level)
        w = F.subs(Z, z)
        if w == 0:
            assert v == 0
        else:
            if reference is None:
                reference = v/w
            assert reference and v == reference*w, (title, z, v, w, reference)
    assert reference
    print(title, "order", test.cap, "degree", S.degree(F, Z), flush=True)


def mixed(labels):
    # Exactly three active nodes. Edge is the middle one, with no
    # siblings. The two neighboring blocks need not have equal sizes.
    idx = [i for i, d in enumerate(labels) if d]
    assert len(idx) == 3
    j, edge, k = idx
    m = labels[edge]+1
    assert m % 2 == 0
    yy = S.symbols("y0:"+str(len(labels)-1))
    p, q = yy[:edge], yy[edge:]
    ys = list(range(1, len(yy)+1))
    test = Direct(labels, edge, ys, 3*(len(yy)-1))

    def part(X, P):
        f = sum(X)*Z**2+Z*sum(u*u for u in X)
        if P == 2:
            f -= (1+S.Rational(2, m))*Z*h(2, X)
            f += S.Rational(2, m)*(h(2, X)*h(1, X)-h(3, X))
        if P == 3:
            f -= S.Rational(2, m)*h(3, X)
        return f

    f = part(p, labels[j]+1)+part(q, labels[k]+1)-Z*sum(p)*sum(q)
    F = restricted(f, yy, ys, test.h[:edge]+test.h[k:])
    compare(test, F, 0, ("mixed", labels))


def both(m, n, t):
    # One left sibling and t right neighbors, no other letters.
    labels = (0, m-1, n-1)+(0,)*(t-1)
    p = S.symbols("p0:"+str(t))
    Y = 2
    ys = list(range(1, t+1))
    linear = Direct(labels, 1, [Y]+ys, 1+3*(t-1))
    W, L = Z+S.Rational(2*Y, m), Z+Y
    f = W*(L*sum(p)+sum(x*x for x in p))
    if n == 2:
        assert m == 2
        f -= (2*Z+Y)*h(2, p)
        f += h(1, p)*h(2, p)-h(3, p)
    compare(linear, restricted(f, p, ys, [1]*t), 0, ("siblings", labels))
    if m == 2 and n >= 4:
        later = Direct(labels, 1, [Y]+ys, 1+(n+1)*(t-1))
        f = Z*sum(x*x for x in p)+(n*Y//2)*h(n, p)
        f += h(1, p)*h(n, p)-h(n+1, p)
        compare(later, restricted(f, p, ys, [1]*t), n-1,
                ("delayed", labels))


def chain(t, long):
    # One left sibling and an all-odd active interval with three or
    # four active positions ending at t letters on the right.
    labels = (0, 1, 1)+(1,)*long+(1,)+(0,)*(t-1)
    Y, p = 2, 3
    distant = list(range(4, 4+long+t))
    ys = [Y, p]+distant
    c = long+t
    first = Direct(labels, 1, ys, 1+3*c)
    a = first.h
    entries = [a[2]**2]+[S.Rational(x*x, y)
                            for x, y in zip(a[3:], distant)]
    M = -4*Y*p**2
    F = Z**(c-1)*(entries[0]*Z-M*sum(entries[1:]))
    compare(first, F, 2, ("first", labels))
    past = 1+3
    if long:
        assert long == 1
        second = Direct(labels, 1, ys, past+5*(c-1))
        p *= distant[0]
        M = -4*Y*p**2
        F = Z**(c-2)*(Z*sum(entries[1:])-S.Rational(M, distant[0])*sum(entries[2:]))
        compare(second, F, 4, ("second", labels))
        past += 5
    if t >= 2:
        final = Direct(labels, 1, ys, past+(5+2*long)*(t-1))
        q = S.symbols("q0:"+str(t))
        f = Z*sum(q)+Y*p**2*h(2, q)
        compare(final, restricted(f, q, distant[-t:], [1]*t), 4+2*long,
                ("final", labels))


def resonance():
    """Only interlacing, with ordinary A2 lowering variables."""
    x, y = S.symbols("x y")
    point = {x: -S.Rational(1, 3), y: 2}

    def f(M):
        shape = shape_of((M-1, 1))
        return sum(a*x**(M-nu[0])*y**nu[-1]
                   for nu, a in weights(shape).items())

    F = f(8)
    value = F.subs(point)
    H = log_hessian(S.log(F), (x, y)).subs(point)
    d = S.Matrix([-1, -S.Rational(2, 3)])
    theta = (d.T*H.inv()*d)[0]
    assert value == S.Rational(2816, 2187)
    assert H.det() == -S.Rational(18225, 10903552)
    assert f(10).subs(point)/value == S.Rational(1183, 1152)
    assert theta == S.Rational(778624, 6561)
    print("A2 resonance", value, H.det(), theta, flush=True)


if __name__ == "__main__":
    resonance()
    mixed((0, 1, 1, 2))
    mixed((0, 2, 3, 1, 0))
    both(2, 2, 3)
    both(4, 4, 2)
    both(2, 4, 2)
    both(2, 4, 4)
    chain(2, 0)
    chain(2, 1)
