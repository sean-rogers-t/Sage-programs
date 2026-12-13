"""Exact lower-bound checks for F4_DEGREE_GAP.md.

Run with plain Python and SymPy. No files, imports from this
project, or character databases are used in the calculation.
"""

from functools import lru_cache
from itertools import product, permutations
from math import gcd
import sympy as s


def check_normals():
    I = s.eye(4)
    e1, e2, e3, e4 = [I.col(i) for i in range(4)]
    delta = (e1 + e2 + e3 + e4) / 2
    lattice = s.Matrix.hstack(e1, e2, e3, delta)
    roots = (e2 - e3, e3 - e4, e4, e1 - delta)
    coroots = tuple(2 * r / r.dot(r) for r in roots)
    frame = s.Matrix.hstack(*roots)
    assert abs(lattice.det()) == abs(frame.det()) == s.Rational(1, 2)
    normals = frame.T.inv()
    weights = s.Matrix.hstack(*coroots).T.inv()
    expected = s.Matrix([[2, 3, 2, 1], [3, 6, 4, 2],
                         [4, 8, 6, 3], [2, 4, 3, 2]])
    assert frame.inv() * weights == expected
    reflections = [I - r * u.T for r, u in zip(roots, coroots)]

    def orbit(v):
        found = {tuple(v)}
        todo = [v]
        while todo:
            w = todo.pop()
            for mat in reflections:
                x = mat * w
                if tuple(x) not in found:
                    found.add(tuple(x))
                    todo.append(x)
        return found

    known = set()
    for i, count in enumerate((24, 96, 96, 24)):
        v = normals.col(i)
        coords = lattice.T * v
        assert all(c.is_integer for c in coords) and gcd(*map(int, coords)) == 1
        values = orbit(v)
        assert len(values) == count and not known.intersection(values)
        known.update(values)
    assert normals.col(0) == e1 + e2 and normals.col(3) == 2 * e1

    a, b, c = (e1 - e2)/2, (e3 + e4)/2, (e3 - e4)/2
    for vectors in [(e1, a - b, b - c, 2*c), (delta, e2, e3, e4)]:
        basis = lattice.inv() * s.Matrix.hstack(*vectors)
        assert abs(basis.det()) == 1 and all(t.is_integer for t in basis)
    assert abs(s.Matrix.hstack(e1, a, b, c).det()) == abs(lattice.det())/2
    for i in range(4):
        wt = weights.col(i)
        radial = normals.col(0)
        angular = wt - expected[0, i] * radial / radial.dot(radial)
        assert angular == (s.zeros(4, 1), a+b+c, a+b, a)[i]
    assert weights.col(0) - e1 == e2
    print("Four primitive normals, 240 distinct orbit vectors and angular indices 2, 1")
    return expected


def finite_list(heights):
    sums = heights.row(0) + heights.row(3)
    assert list(sums) == [4, 7, 5, 3]
    # Exact bounds from sums * weights <= 16.
    cases = {}
    for d in product(*(range(16 // int(a) + 1) for a in sums)):
        if not any(d[1:]) or not any(d[:-1]):
            continue
        a1, a2, a3, a4 = map(int, heights * s.Matrix(d))
        if d[0] * (d[2]+d[3]):
            assert a2 >= 5
        elif d[1] * d[3]:
            assert a3 >= 11
        elif a1+a4 <= 16:
            cases[d] = (a1, a4)
    expected = ({(0, 0, 1, i) for i in range(4)}
                | {(0, 0, 2, i) for i in range(3)}
                | {(i, 1, 0, 0) for i in range(3)}
                | {(0, 0, 3, 0), (0, 1, 1, 0), (0, 2, 0, 0)})
    assert set(cases) == expected and len(cases) == 13
    # Ray d=3 at node 4 has only the C3 facet orbit.
    cases[(0, 0, 0, 3)] = (3, 0)
    print("13 remaining weights and one extra ray value")
    return cases


X, Y, Z, T = s.symbols("X Y Z T")
VARS = (X, Y, Z)


def highest(d):
    c, b, h = d
    return c+b+h, c+b, c


def c3_freudenthal(d):
    """Compute a C3 polynomial from individual dominant multiplicities."""
    top = highest(d)
    rho = (3, 2, 1)
    axes = list(range(3))
    pos = [tuple(2*int(k == i) for k in axes) for i in axes]
    pos += [tuple(int(k == i) + sign*int(k == j) for k in axes)
            for i in axes for j in axes if i < j for sign in (-1, 1)]

    def normplus(v):
        return sum((x+y)**2 for x, y in zip(v, rho))

    @lru_cache(None)
    def mult(v):
        if v == top:
            return 1
        if (sum(top)-sum(v)) % 2 or any(sum(v[:i]) > sum(top[:i])
                                       for i in (1, 2, 3)):
            return 0
        den = normplus(top) - normplus(v)
        assert den > 0
        total = 0
        for root in pos:
            # Above twice the largest coordinate the new point lies
            # outside the signed-permutation weight box.
            for j in range(1, 2*top[0]+1):
                w = tuple(x+j*a for x, a in zip(v, root))
                rep = tuple(sorted(map(abs, w), reverse=True))
                total += 2 * sum(x*a for x, a in zip(w, root)) * mult(rep)
        assert total % den == 0 and total >= 0
        return total // den

    def orbit_poly(x, i):
        return 1 if i == 0 else 2*s.chebyshevt(i, x/2)

    result = 0
    for p in product(range(top[0]+1), repeat=3):
        if p[0] < p[1] or p[1] < p[2]:
            continue
        m = mult(p)
        if m:
            for rep in set(permutations(p)):
                result += m * s.prod(orbit_poly(x, i) for x, i in zip(VARS, rep))
    result = s.expand(result)
    num = s.Matrix([[s.chebyshevu(u + 2-j, x/2)
                    for j, u in enumerate(top)] for x in VARS]).det()
    assert s.expand(num - result * (X-Y)*(X-Z)*(Y-Z)) == 0
    return result


def ray_series():
    t = T
    rad = s.prod(1-x*t+t**2 for x in VARS)
    for num in (1, 1+t):
        f = num / rad
        args = {X: 2, Y: 2, Z: -2}
        rhs = [num / ((1-t)**2 * (1-t*t)**2),
               num*t / ((1-t)**4 * (1-t*t)**2),
               num*t / (1-t*t)**4,
               2*num*t**2 / ((1+t)**2 * (1-t*t)**4)]
        lhs = [f, f.diff(X), f.diff(Z), f.diff(Z, 2)]
        assert all(s.cancel(a.subs(args)-b) == 0 for a, b in zip(lhs, rhs))
    for last in (2, -2):
        args = {X: -2, Y: -2, Z: last}
        rhs = ([1/((1+t)*(1-t*t)**2), t/((1-t)*(1-t*t)**3),
                t/((1+t)**3*(1-t*t)**2)] if last == 2 else
               [1/(1+t)**5, t/(1+t)**7, t/(1+t)**7])
        lhs = [f, f.diff(Z), f.diff(X)]
        assert all(s.cancel(a.subs(args)-b) == 0 for a, b in zip(lhs, rhs))
    assert 384*2 > 408 and 240*2 > 408 and 96*5 > 408
    print("B3 and C3 pin series checked symbolically")


def angular_count(d):
    f = c3_freudenthal(d)
    mixed = {
        (0, 2, 0): (10, 8, -20),
        (0, 2, 1): (10, 21, 5),
        (0, 2, 2): (28, 56, -56),
        (0, 3, 0): (-15, -12, 80),
        (1, 1, 0): (10, 5, -35),
        (2, 0, 0): (20, 24, -40),
    }
    if d in mixed:
        pin = {X: 2, Y: 2, Z: -2}
        assert tuple(q.subs(pin) for q in (f, f.diff(X), f.diff(Z))) == mixed[d]
        assert f.diff(Y).subs(pin) == mixed[d][1] and all(mixed[d])
        assert all(q.subs({x: 2 for x in VARS}) > 0
                   for q in [f] + [f.diff(x) for x in VARS])
        return 4
    diag = {
        (0, 0, 3): (2*T*(5*T**2-6), 5*T, s.Rational(2, 5)),
        (0, 1, 2): (3*(T**2-1)*(5*T**2+1), 4, s.Rational(2, 5)),
        (0, 1, 3): (8*T**3*(3*T**2-5), 10*T*(T**2+1), 1),
        (1, 0, 0): (T*(T**2+3), -T, -1),
    }
    if d in diag:
        p, q, sq = diag[d]
        sub = {x: T for x in VARS}
        assert s.expand(f.subs(sub) - p) == 0
        assert s.expand((f.diff(X, 2) - f.diff(X, Y)).subs(sub) - q) == 0
        hess = s.hessian(f, VARS)
        assert s.expand(hess.subs(sub).det() - p.diff(T, 2)*q**2/3) == 0
        assert s.rem(p.diff(T), T**2-sq, T) == 0
        assert s.gcd(p*p.diff(T, 2)*q, T**2-sq, T) == 1
        assert sq not in (0, 4)
        return 8
    if d == (0, 1, 1):
        assert s.expand(f - (X+Y)*(Y+Z)*(Z+X)) == 0
        pt = {X: 2, Y: -s.Rational(2, 3), Z: -s.Rational(2, 3)}
        assert (f*f.diff(X)*s.hessian(f, (Y, Z)).det()).subs(pt) != 0
        assert f.diff(Y).subs(pt) == f.diff(Z).subs(pt) == 0
        return 4
    assert d == (0, 1, 0) and f == X*Y + Y*Z + Z*X + 2
    pt = {X: 0, Y: 0, Z: 0}
    assert all(f.diff(x).subs(pt) == 0 for x in VARS)
    assert (f*s.hessian(f, VARS).det()).subs(pt) != 0
    t, u, v, w = s.symbols("t u v w")
    letters = (1+t*u, 1+t*v, -1-t**3*w)
    subst = {q: x+1/x for q, x in zip(VARS, letters)}
    # Compute numerator over the exact nonzero limiting denominator
    # using elementary one-letter derivatives before series substitution.
    assert f.subs({X: 2, Y: 2, Z: -2}) == -2
    vals = []
    for q, x in zip(VARS, letters):
        value = (x-1/x)*f.diff(q).subs(subst) / (-2*t**3)
        vals.append(s.cancel(value).subs(t, 0))
    assert vals == [-u*v**2, -u**2*v, 4*w]
    assert s.Matrix(vals).jacobian((u, v, w)).det() == -12*u**2*v**2
    return 7


if __name__ == "__main__":
    cases = finite_list(check_normals())
    ray_series()
    counts = {d: angular_count(d) for d in sorted({w[1:] for w in cases})}
    lower = {w: 24*(counts[w[1:]]*a+b) for w, (a, b) in cases.items()}
    assert min(lower.values()) == 408
    print("Freudenthal and Weyl characters agree for", len(counts), "triples")
    print("Angular critical loci and perturbation pass. Minimum bound:", min(lower.values()))
