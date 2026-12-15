"""Exact controls on INTEGER_MIXED_PLANE.md (Python 3, SymPy).

Recompute the restricted character and every transverse ratio using
ordinary polynomial jets in T=t+1/t. Rebuild the log derivative row
formula separately, including the two extra shifts and missing pivots.
The odd-degree and specialization arguments are mathematical steps.
"""
from collections import Counter
from functools import lru_cache
from math import comb

import sympy as S


@lru_cache(None)
def col(kind, e):
    # p_j/b_0 as polynomial coefficients in ascending order.
    if kind == "D":
        n, a, b = int(e), [2], [0, 1]
    elif kind == "C":
        n, a, b = int(e - 1), [1], [0, 1]
    else:
        n, a, b = int(e - S.S.Half), [1], [1, 1]
    assert n >= 0
    for _ in range(n):
        a, b = b, [
            u-v for u, v in zip([0]+b, a+[0]*(1+len(b)-len(a)))
        ]
    return a


def jet(kind, E, t, l):
    return S.Matrix([[
        sum(comb(i, l)*a*t**(i-l)
            for i, a in enumerate(col(kind, e)) if i >= l)
        for e in E
    ]])


def parity(kind, s):
    return int(kind == "C" or (kind == "B" and s == 1))


def shift(kind, E, s, l):
    return S.Matrix([[
        s**int(e)*e**(2*l+parity(kind, s)) for e in E
    ]])


def rows(fn, kind, E, pins):
    return S.Matrix.vstack(*[
        fn(kind, E, s if fn == shift else 2*s, l) for s, l in pins
    ])


def repl(M, i, row):
    N = M.copy()
    N[i, :] = row
    return N.det(method="domain-ge")


def direct(kind, E, x, y, pins, sizes):
    # Common pinned rows through the last confluent jet. Differentiating
    # a single tail variable replaces only that last jet.
    M = S.Matrix.vstack(jet(kind, E, x, 0), jet(kind, E, y, 0),
                        rows(jet, kind, E, pins))
    den = M.det(method="domain-ge")
    assert den != 0
    replacement = {}
    for s, count in sizes.items():
        i = 2 + pins.index((s, count-1))
        replacement[s] = 2*s*repl(M, i, jet(kind, E, 2*s, count))/den
    lap = 0
    for i, t in enumerate([x, y]):
        d2 = 2*(t*t-4)*jet(kind, E, t, 2)+t*jet(kind, E, t, 1)
        lap += repl(M, i, d2)/den
    return den, replacement, lap


def wedge(a, b):
    return a[0]*b[1]-b[0]*a[1]


def total(kind, E, x, y, pins, sizes, coverage):
    R = rows(shift, kind, E, pins)
    # The independent Taylor constraints must span the same space.
    U = rows(jet, kind, E, pins)
    assert R.rank() == U.rank() == S.Matrix.vstack(R, U).rank()
    if R.rank() < len(pins):
        coverage["rank loss"] += 1
        return None

    reduced, pivots = S.Matrix.hstack(*R.nullspace()).T.rref()
    f, g = reduced[0, :].T, reduced[1, :].T
    i, j = pivots
    if pivots != (0, 1):
        coverage["skipped pivots"] += 1
    basis = S.eye(len(E))
    H = S.Matrix.vstack(R, basis[i, :], basis[j, :]).inv()
    ev = S.Matrix.vstack(jet(kind, E, x, 0), jet(kind, E, y, 0))
    W = wedge(ev*f, ev*g)
    assert W
    shift_f = S.zeros(len(E), 1)
    shift_g = S.zeros(len(E), 1)
    ratios = {}
    for s, count in sizes.items():
        r = pins.index((s, count-1))
        h = H[:, r]
        nex = shift(kind, E, s, count)
        a, b, c = [(nex*v)[0] for v in [f, g, h]]
        shift_f += a*h
        shift_g += b*h
        ratio = c + wedge(ev*(a*g-b*f), ev*h)/W
        full = S.Matrix.vstack(ev, R)
        assert ratio == repl(full, r+2, nex)/full.det(method="domain-ge")
        l = 2*(count-1)+parity(kind, s)
        ratios[s] = 2*ratio/((l+1)*(l+2))
        if not b:
            coverage["inactive shifted row"] += 1
    sq = S.diag(*(e**2 for e in E))
    assert shift_f == sq*f-E[i]**2*f
    assert shift_g == sq*g-E[j]**2*g
    return W, ratios


def degree(kind, s, m):
    roots = m*(m-1)+m*parity(kind, s)
    return m+2*roots


def test(kind, lam, plus, coverage):
    n = len(lam)
    rho = [S.Integer(n-i-1)+dict(B=S.S.Half, C=1, D=0)[kind]
           for i in range(n)]
    E = [e+abs(l) for e, l in zip(rho, lam)]
    sizes = {s: m for s, m in [(1, plus), (-1, n-2-plus)] if m}
    pins = [(s, l) for s, m in sizes.items() for l in range(m)]
    ratio0 = None
    den_corr = None
    for x, y in [(11, 5), (13, -7)]:
        actual = total(kind, E, x, y, pins, sizes, coverage)
        if actual is None:
            return
        W, a = actual
        V, b = total(kind, rho, x, y, pins, sizes, coverage)
        p, t, lap_p = direct(kind, E, x, y, pins, sizes)
        q, u, lap_q = direct(kind, rho, x, y, pins, sizes)
        ratio = p*V/(q*W)
        if ratio0 is not None:
            assert ratio == ratio0
        ratio0 = ratio
        assert {s: t[s]-u[s] for s in sizes} == {
            s: a[s]-b[s] for s in sizes
        }
        # The polynomial determinant omits the b0 factors. Accordingly
        # the radial identity needs their plane log drift as well.
        def drift(freq):
            M = S.Matrix.vstack(jet(kind, freq, x, 0),
                                jet(kind, freq, y, 0),
                                rows(jet, kind, freq, pins))
            corr = 0
            for i, T in enumerate((x, y)):
                r = repl(M, i, jet(kind, freq, T, 1))
                corr += dict(D=0, B=T+2, C=2*T)[kind]*r
            return corr/M.det(method="domain-ge")
        C = sum(e*e-r*r for e, r in zip(E, rho))
        assert sum(degree(kind, s, m)*(a[s]-b[s]) for s, m in sizes.items()) == (
            C-lap_p+lap_q-drift(E)+drift(rho)
        )
        corr = {s: b[s]+2*s*(S.S.One/(x-2*s)+S.S.One/(y-2*s))
                for s in sizes}
        if den_corr is not None:
            assert corr == den_corr
        den_corr = corr
        coverage[kind+" transverse comparisons"] += len(sizes)


def angular_checks():
    # Symbolically compare the second derivative in the balance and
    # the index extracted by the row replacement. Test both parities.
    l, m, d = S.symbols("ell m delta")
    j = -l/(m-1)
    assert S.simplify(l*(l-1)+j*(m-1)*(m-2)-l*(l+1-m)) == 0
    q = d/(m-1-l)
    assert S.simplify((m-l)*q-d-q) == 0
    # If ell=2 the unshifted second equation in (14) gives no order
    # contradiction. The odd denominator is genuinely used here.
    assert (m-l).subs(l, 2) == m-2
    assert (m-l).subs(l, 3) != m-2
    # t=tanh(s/2), D2 t=(1-t²)/2. Check both drift derivatives.
    a, b, t = S.symbols("a b t")
    D = lambda f: S.diff(f, t)*(1-t*t)/2
    R = a/t+b*t
    assert S.simplify(D(R).subs(a, b*t*t)) == 0
    assert S.simplify(D(D(R)).subs(a, b*t*t)-b*(1-t*t)**2/(2*t)) == 0


def main():
    angular_checks()
    coverage = Counter()
    for kind in "BCD":
        for lam in [
            (6, 5, 4, 3, 2, 1), (7, 6, 4, 3, 2, 1),
            (7, 6, 5, 3, 2, 1), (9, 7, 5, 3, 2, 1),
            (7, 6, 5, 4, 2, 1), (9, 7, 6, 4, 2, 1),
        ]:
            test(kind, lam, 2, coverage)
        weights = ((9, 7, 5, 2, 0), (10, 7, 6, 3, -1)) if kind == "D" else (
            (4, 2, 1), (9, 7, 5, 3, 1)
        )
        for lam in weights:
            for plus in range(len(lam)-1):
                test(kind, lam, plus, coverage)
    assert coverage["rank loss"] and coverage["skipped pivots"]
    assert coverage["inactive shifted row"]
    print("Integer mixed-plane exact checks passed.", dict(coverage))


if __name__ == "__main__":
    main()
