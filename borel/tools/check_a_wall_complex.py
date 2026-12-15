"""Independent checks of the terminal pair obstruction over cyclotomic fields.

Directly build the complete log Hessian from type A4 weight multiplicities.
Do not use a layer, denominator, pencil, arrival or shear formula in this test.
Additional exact tests verify the all-label fourth-root calculation.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb

import sympy as S


def gl5_weights(d, e, cap):
    """All required weights of (d+e,d+e,e,0,0), via interlacing rows."""
    h = d + e
    result = Counter()
    size = 2*h + e
    # Remove all boxes labeled 5, then all labeled 4.
    for b in range(e, h+1):
        for c in range(e+1):
            q = size - h - b - c
            if q > cap:
                continue
            for j in range(b, h+1):
                for k in range(c, b+1):
                    for l in range(c+1):
                        p = h + b + c - j - k - l
                        if p+q > cap:
                            continue
                        # GL3 row (j,k,l). Count middle rows of length two
                        # by fixing their sum and taking an interval.
                        for left in range(min(cap-p-q, h)+1):
                            a1 = h-left
                            for a2 in range(h+1):
                                a3 = j+k+l-a1-a2
                                low = max(k, a1+a2-k, a1, a2)
                                high = min(j, a1+a2-l)
                                if high >= low:
                                    result[(a1, a2, a3, p, q)] += high+1-low
    return result


def truncated_hessian(d, e, cap, order, compressed=False):
    """Keep jets at x=zeta + Z, with transverse letters T, T, T*u."""
    h = d + e
    weights = gl5_weights(d, e, cap)
    # Use the first four centered letter coordinates of each weight,
    # scaled by 5. This only changes the determinant by a constant.
    r = 3 if compressed else 4
    cells = {(i, j): defaultdict(lambda: [0, 0]) for i in range(r)
             for j in range(i+1)}

    zpow = [(1, 0), (0, 1)]
    if order == 3:
        zpow += [(-1, -1)]
    else:
        assert order == 4
        zpow += [(-1, 0), (0, -1)]
    for nu, mult in weights.items():
        a1, a2, _, p, q = nu
        deg = h-a1+p+q
        edge = h-a2
        entries = [5*x-(2*h+e) for x in nu]
        if compressed:
            if h-a1:
                continue
            # Suppress the left tail, retaining the full edge height
            # for the new edge variable, equal to twice (h - mean).
            entries = [entries[0]+entries[1], entries[3], entries[4]]
        vals = [(i, j, mult*entries[i]*entries[j]) for i, j in cells]
        for z in range(min(cap-deg, edge)+1):
            factor = comb(edge, z)
            real, imag = zpow[(edge-z) % order]
            for i, j, entry in vals:
                v = cells[i, j][deg, z, q]
                v[0] += entry*factor*real
                v[1] += entry*factor*imag
    return cells


def determinant(cells, cap, order, u):
    """Truncated determinant over Z[zeta], then divide by T^(r-2)."""
    a = {}
    for (i, j), poly in cells.items():
        m = defaultdict(lambda: [0, 0])
        for (dt, dz, du), (v, w) in poly.items():
            m[dt, dz][0] += v*u**du
            m[dt, dz][1] += w*u**du
        a[i, j] = a[j, i] = [(x, y, v, w) for (x, y), (v, w) in m.items()
                            if v or w]

    rank = 1+max(i for i, j in cells)

    @lru_cache(None)
    def det(cols):
        i = rank-len(cols)
        if not cols:
            return [(0, 0, 1, 0)]
        result = defaultdict(lambda: [0, 0])
        for s, j in enumerate(cols):
            m = det(cols[:s]+cols[s+1:])
            sign = (-1)**s
            for dt, dz, r, t in a[i, j]:
                for k, l, v, w in m:
                    if dt+dz+k+l > cap:
                        continue
                    f = result[dt+k, dz+l]
                    f[0] += sign*(r*v-t*w)
                    f[1] += sign*(r*w+t*v+(order-4)*t*w)
        return [(x, y, v, w) for (x, y), (v, w) in result.items() if v or w]

    data = det(tuple(range(rank)))
    assert min(x for x, _, _, _ in data) == rank-2
    return {(x-(rank-2), y): (v, w) for x, y, v, w in data}


def root(poly, field, cap):
    """Compute the unique simple root Z(T) through degree cap."""
    h = {(i, j): field.convert(a) + field.convert(b)*field.unit
         for (i, j), (a, b) in poly.items()}
    assert (0, 0) not in h and (0, 1) in h
    coeff = defaultdict(lambda: field.zero)
    coeff[0, 0] = field.one  # [T^i] Z(T)^j
    for k in range(1, cap+1):
        for j in range(2, k+1):
            coeff[k, j] = sum((coeff[i, 1]*coeff[k-i, j-1]
                               for i in range(1, k)), field.zero)
        residual = sum((v*coeff[k-i, j] for (i, j), v in h.items()
                        if i+j <= k), field.zero)
        coeff[k, 1] = -residual/h[0, 1]
    return [coeff[k, 1] for k in range(cap+1)]


def whole(d, e, order, cap, compressed=False):
    assert order in (3, 4)
    # Explicit generators also work with the SymPy shipped with Sage 9.5.
    field = S.QQ.algebraic_field((S.sqrt(-3)-1)/2 if order == 3 else S.I)
    assert field.unit**2 == (order-4)*field.unit - field.one
    cells = truncated_hessian(d, e, cap+2, order, compressed)
    values = [root(determinant(cells, cap+2, order, u), field, cap)
              for u in range(cap+2)]
    violations = []
    for k in range(1, cap+1):
        difference = sum(((-1)**(k+1-i)*comb(k+1, i)*values[i][k]
                          for i in range(k+2)), field.zero)
        if difference:
            violations.append(k)
    print("A4" if not compressed else "A4 compressed", (0, d, e, 0), "order", order, "violations", violations,
          flush=True)
    return violations


def fourth_coefficient():
    """A polynomial calculation valid for arbitrary odd n in the normalized germ."""
    n, a, c1, c2, c3, t, j, k = S.symbols("n a c1 c2 c3 t j k")
    y = 1+c1*t+c2*t**2+c3*t**3

    def g(x):
        return x-x**3/2-x**4/2

    def dg(x):
        return x-3*x**3/2-2*x**4

    def trunc(f, d=4):
        f = S.expand(f)
        return sum(f.coeff(t, i)*t**i for i in range(d+1))

    x, z = t, -t*y
    u, v = a-trunc(g(z)), a-trunc(g(x))
    T = trunc(dg(x)*u**2 + trunc(dg(z))*v**2)
    cs = {c1: 4/a, c2: 16/a**2, c3: -4+10/a+68/a**3}
    assert S.cancel(T.subs(cs)) == 0
    u, v = trunc(u.subs(cs), 3), trunc(v, 3)
    dy = S.expand((y-1).subs(cs))
    yj = trunc(1+j*dy+j*(j-1)*dy**2/2+j*(j-1)*(j-2)*dy**3/6, 3)
    f = trunc((u*n-(u+v)*j)**2, 3)
    h = trunc((u*(n+1)-(u+v)*j)**2, 2)
    terms = trunc(yj*(f-t*h), 3)
    # Pair consecutive summands instead of evaluating geometric derivatives.
    sums = [S.summation(S.expand((2*k)**b-(2*k+1)**b), (k, 0, (n-1)/2))
            for b in range(6)]
    coeffs = []
    for i in range(4):
        value = sum(terms.coeff(t, i).coeff(j, b)*sums[b] for b in range(6))
        coeffs.append(S.factor(value+(h.coeff(t, i-1).subs(j, 0) if i else 0)))
    assert coeffs[0] == 0
    assert S.expand(coeffs[1]-a*(n**2-1)*(a-2*(n+2))) == 0
    assert S.expand(coeffs[2]-2*(n-1)*(n+1)**2*(a-2*(n+2))) == 0
    obstruction = (24*n**5+166*n**4+334*n**3+109*n**2-207*n-84)
    assert S.cancel(coeffs[3].subs(a, 2*(n+2))-(n+1)*obstruction/(3*(n+2))) == 0
    print("General odd-pair coefficients at the fourth root verified.")


if __name__ == "__main__":
    fourth_coefficient()
    # Complete determinants from the actual GL5 characters.
    assert whole(2, 2, 3, 5) == [3, 4, 5]
    assert whole(2, 4, 3, 7) == [5, 6, 7]
    # Realize the apparent resonance with P_i=44 and P_j=9,
    # so the common height at the right pair is 22=2*(9+2).
    assert whole(43, 8, 4, 11) == [10, 11]
    assert whole(43, 8, 4, 11, compressed=True) == [11]
