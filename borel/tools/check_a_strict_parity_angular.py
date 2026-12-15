"""Exact controls for A_STRICT_PARITY_ANGULAR.md.

Run python -B tools/check_a_strict_parity_angular.py from borel.
The toy fold at the end checks formal differentiation and pole removal.
It is deliberately not a character or a counterexample to the theorem.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp

from check_a_strict_parity_four import quartic


def midpoint():
    d, s, u = sp.symbols("d s u")
    x = s + d/2
    # On an exact wall, every coefficient in tangential coordinates
    # is even in the recentered normal variable.
    count = 0
    for power in range(0, 18, 2):
        f = x**power * (1 + u + 2*u**2)
        jet = [sp.diff(f, s, i).subs(s, 0) for i in range(5)]
        assert sp.expand(jet[3] - d*jet[4]/2).series(d, 0, 2).removeO() == 0
        first = jet[1] - d*jet[2]/2 + d**3*jet[4]/24
        assert sp.expand(first).series(d, 0, 4).removeO() == 0
        mixed = sp.diff(jet[1] - d*jet[2]/2, u)
        assert sp.expand(mixed).series(d, 0, 2).removeO() == 0
        count += 3
    return Counter({"midpoint identities": count})


def scaled_quartic(p, q):
    """An integral multiple of F for direct function evaluation."""
    a = p*(p*p - 1)
    b = q*(q*q - 1)
    scale = p*q*a*b

    def evaluate(xx):
        x, y = xx[:p], xx[p:]
        sx, sy = sum(x), sum(y)
        z = q*sx-p*sy
        uu = [q*(p*z-sx) for z in x]
        vv = [p*(q*z-sy) for z in y]
        u, t = sum(z*z for z in uu), sum(z**3 for z in uu)
        v, w = sum(z*z for z in vv), sum(z**3 for z in vv)
        return (scale*z**4 - 6*z*z*(b*u+a*v)*p*q - 4*z*(b*t-a*w)*p*q
                + 3*b*q*u*u + 3*a*p*v*v - 6*(p*q-1)*p*q*u*v)
    sample = [i*i-3*i for i in range(p+q)]
    assert evaluate(sample) == scale*(p*q)**4*quartic(sample[:p], sample[p:])
    return evaluate


def inactive_directions():
    counts = Counter()
    for p, q in product(range(2, 7), repeat=2):
        f = scaled_quartic(p, q)
        n = p+q
        zero = [0]*n
        basis = [[int(i == j) for i in range(n)] for j in range(n)]
        inputs = basis + [[a+b for a, b in zip(x, y)] for x, y in combinations(basis, 2)]

        def mixed(x, j):
            value = 0
            for a, b in product((-1, 1), repeat=2):
                xx = x.copy()
                xx[0] += a
                xx[1] -= a
                xx[j] += b
                value += a*b*f(xx)
            return value

        # In the central mixed difference of a quartic the fourth-order
        # correction is independent of x, so subtract the value at zero.
        constants = [mixed(zero, j) for j in range(n)]
        rows = [[mixed(x, j)-constants[j] for j in range(n)] for x in inputs]
        matrix = sp.Matrix(rows)
        assert matrix.rank() == n-1
        assert matrix * sp.ones(n, 1) == sp.zeros(len(inputs), 1)
        counts["wall derivative ranks"] += 1
        counts["mixed differences"] += len(inputs)*n
    return counts


def moving_schur():
    """Differentiate a genuinely moving Hessian including its mixed row."""
    s = sp.Symbol("s")
    counts = Counter()
    for d in range(2, 7):
        rest = sp.Matrix(d, d, lambda i, j: 1 + (i+j+3)**2 + (i+j+5)*s)
        u = sp.Matrix([j**2+1+(j+1)*s+s**2 for j in range(1, d+1)])
        a = 3+s+2*s**2
        full = sp.Matrix([[a]]).row_join(u.T).col_join(u.row_join(rest))
        reduced = rest - u*u.T/a
        for at in (-2, 0, 3):
            lift = (-u.T/a).col_join(sp.eye(d)).subs(s, at)
            jac = full.subs(s, at)
            assert (jac*lift)[0, :] == sp.zeros(1, d)
            assert lift.T*jac*lift == reduced.subs(s, at)
            assert lift.T*full.diff(s).subs(s, at)*lift == reduced.diff(s).subs(s, at)
            counts["moving Schur comparisons"] += 1
    return counts


def synthetic_fold():
    """A moving gradient fold with an independently tilted polar direction.

    Write epsilon=t**8, h=1, C=7/4 and k=5/2. In actual variables
    w (scalar) and z=(x,y) the toy potential is

        w + (w+t**m b.z)**2/(2 t**8)
          + |x|**2/(2 t**6) + (y |x|**2/2+y**3/6)/t**20.

    Test (5) and the bounded projections at displacement t**14.
    """
    counts = Counter()
    t = sp.Symbol("t", nonzero=True)
    for d in (1, 2, 3, 4):
        u = sp.Matrix([sp.Rational(i, 2*d*d+1) for i in range(1, d+1)])
        r2 = u.dot(u)
        x = u/(1-r2)
        y = r2/(1-r2)
        z = x.col_join(sp.Matrix([y]))
        v = (-u).col_join(sp.Matrix([1]))
        dz = (sp.eye(d)/(1-r2)+2*u*u.T/(1-r2)**2).col_join(2*u.T/(1-r2)**2)
        dv = (-sp.eye(d)).col_join(sp.zeros(1, d))
        tangent = ((1+y)*sp.eye(d)).row_join(x).col_join(x.T.row_join(sp.Matrix([y])))
        dy = tangent * dz
        assert tangent*v == sp.zeros(d+1, 1)
        assert dy.rank() == d
        assert (-dv.T*dy).is_positive_definite

        def cubic(a, b, c):
            aa, bb, cc = a[:-1, 0], b[:-1, 0], c[:-1, 0]
            return a[-1]*bb.dot(cc)+b[-1]*cc.dot(aa)+c[-1]*aa.dot(bb)+a[-1]*b[-1]*c[-1]

        for i in range(d):
            assert cubic(v, v, dz[:, i]) == 0
            for j in range(d):
                assert cubic(v, dz[:, i], dz[:, j]) == -dv[:, i].dot(dy[:, j])
                counts["curvature identities"] += 1

        shift = sp.Matrix([1+i*i for i in range(d+1)])
        for m in (1, 8):
            # m=8 gives the O(epsilon) conormal reduction. The smaller
            # m=1 tests cancellation even with a tilt larger than t**2.
            b = t**m*shift
            normal = sp.Matrix([1]).col_join(b)
            lift = (-b.T).col_join(sp.eye(d+1))
            polar = (normal*normal.T)/t**2
            scaled_j = polar + sp.diag(0, tangent)
            assert (scaled_j*lift*v).applyfunc(sp.expand) == sp.zeros(d+2, 1)
            assert (scaled_j*lift*dz).applyfunc(sp.expand) == sp.zeros(1, d).col_join(dy)
            # Both points have bounded gradient at the scaled radius,
            # but only the first lies at the exact zero of the polar part.
            for deviation in (0, 3):
                point = lift*z + sp.eye(d+2)[:, 0]*t**2*deviation
                gradient = (polar*point).applyfunc(sp.expand)
                assert gradient == normal*deviation
                assert gradient[1:, 0].subs(t, 0) == sp.zeros(d+1, 1)
                counts["polar projection checks"] += 1
    return counts


if __name__ == "__main__":
    checks = midpoint() + inactive_directions() + moving_schur() + synthetic_fold()
    print("Angular and wall checks passed")
    for key in sorted(checks):
        print(key, checks[key])
