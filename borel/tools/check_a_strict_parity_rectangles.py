"""Checks for A_STRICT_PARITY_RECTANGLES.md.

Run python -B tools/check_a_strict_parity_rectangles.py from borel.
The rectangular evaluations use Jacobi--Trudi and interpolation, which
avoid the semistandard-tableau branching in the argument.
"""

from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations
from math import prod

import sympy as sp

from check_a_strict_parity_four import content, det, mate, partitions, quartic


def jacobi(shape, letters):
    if not shape:
        return 1
    size = shape[0] + len(shape)
    h = [1]+[0]*(size-1)
    for x in letters:
        for k in range(1, size):
            h[k] += h[k-1]*x
    return det([[h[q+j-i] if q+j >= i else 0 for j in range(len(shape))]
                for i, q in enumerate(shape)])


@lru_cache(maxsize=None)
def pieces(p, q, r, s):
    return [(u, v, Fr((-1)**d, content(u, p)*content(v, q)))
            for d in range(r*s+1) for u in partitions(d, s, r)
            for v in [mate(u, r, s)]]


def rectangle(x, y, r, s):
    return sum(c*jacobi(u, x)*jacobi(v, y)
               for u, v, c in pieces(len(x), len(y), r, s))


def first_form():
    counts = Counter()
    cases = ((3, 1, 1, 3), (3, 3, 3, 3), (5, 3, 3, 3),
             (6, 4, 2, 4), (5, 3, 3, 5), (3, 7, 5, 3), (4, 5, 4, 4))
    for p, q, r, s in cases:
        # Coefficients are distinct and nonzero on the active block.
        # The last one enforces total sum zero; the outside coefficient
        # is zero. Eliminate index 0 in the selected first-cluster slots.
        weight = list(range(1, p+q))
        weight.append(-sum(weight))

        def complete(tail):
            return [-sum(a*b for a, b in zip(weight[1:], tail))]+tail

        center = complete(list(range(1, s-1)) + [0]*(p+q-s+1))
        assert len(center) == p+q and all(center[:s-1]) and not any(center[s-1:])
        for k in (1, 2, 3):
            step = complete([(-1)**j*(j+k)**k for j in range(1, p+q)])
            expected = (Fr((-1)**(r*(s-1))*prod(center[:s-1])**r,
                           content((r,)*(s-1), p))
                        * rectangle(step[s-1:p], step[p:], r, 1))
            m = r*s
            vandermonde = sp.Matrix([[i**j for j in range(m+1)] for i in range(m+1)])
            values = []
            for i in range(m+1):
                letters = [a+i*b for a, b in zip(center, step)]
                assert not sum(a*b for a, b in zip(weight, letters))
                values.append(rectangle(letters[:p], letters[p:], r, s))
            coeff = list(vandermonde.inv()*sp.Matrix(values))
            assert coeff[:r] == [0]*r and coeff[r] == expected
            counts["Jacobi-Trudi interpolations"] += 1
            counts["nonzero first terms"] += int(bool(expected))
    return counts


def exact_binary():
    a, b, c, xx, yy, z = sp.symbols("a b c X Xp Y")
    p, q = sp.symbols("P Q")
    beta = p/q
    gamma = p*(p+1)/(q*(q+1))
    quad = xx*yy-beta*(xx+yy)*z+gamma*z*z
    binary = sp.Poly(quad.subs(z, -(a*xx+b*yy)/c), xx, yy)
    u, v, w = [binary.coeff_monomial(mon) for mon in (xx**2, xx*yy, yy**2)]
    assert sp.cancel(u-a*(beta*c+gamma*a)/c**2) == 0
    assert sp.cancel(w-b*(beta*c+gamma*b)/c**2) == 0
    assert sp.cancel(v*v-4*u*w-((c+beta*(a+b))**2+4*(gamma-beta**2)*a*b)/c**2) == 0
    count = 0
    for n in range(2, 7):
        for m in range(2, 7):
            term = quartic([xx, yy]+[0]*(n-2), [z]+[0]*(m-1))
            factor = sp.Rational(12, n*n*(n*n-1))
            assert sp.expand(term-factor*xx*yy*quad.subs({p:n, q:m})) == 0
            count += 1
    return Counter({"binary formula comparisons": count, "symbolic discriminant tests": 3})


def has_witness(x, y):
    p, q = len(x), len(y)
    # Cleared formula for each possible triple.
    for a, b in combinations(x, 2):
        for c in y:
            endpoint1 = (q+1)*c+(p+1)*a
            endpoint2 = (q+1)*c+(p+1)*b
            discr = (q+1)*(q*c+p*(a+b))**2+4*p*(q-p)*a*b
            if endpoint1*endpoint2*discr:
                return True
    return False


def finite_hyperplanes():
    values = [i for i in range(-5, 6) if i != 0]
    counts = Counter()
    for n in range(4, len(values)+1):
        for subset in combinations(values, n):
            if sum(subset):
                continue
            for p in range(2, n-1):
                for x in combinations(subset, p):
                    y = tuple(i for i in subset if i not in x)
                    if n == 4:
                        # On c . x=0 the two root rows become parallel
                        # iff their span contains the weight.
                        roots = [sp.eye(4).row(i)-sp.eye(4).row(j)
                                 for i in (0, 1) for j in (2, 3)]
                        row = sp.Matrix([x+y])
                        repeats = sum(row.col_join(f).col_join(g).rank() == 2
                                      for f, g in combinations(roots, 2))
                        assert repeats == int(set(y) == {-a for a in x})
                        counts["single repeated pairs"] += repeats
                        counts["four-active-slot controls"] += 1
                    else:
                        assert has_witness(x, y) or has_witness(y, x)
                        counts["higher-dimensional hyperplanes"] += 1
    return counts


if __name__ == "__main__":
    checks = first_form() + exact_binary() + finite_hyperplanes()
    print("Rectangular hyperplane checks passed")
    for key in sorted(checks):
        print(key, checks[key])
