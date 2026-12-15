"""Exact controls for the adjusted-radial type A arguments.

The stationary quartic test uses full polynomial elimination rather
than coefficient propagation. The grade test compares against direct
exterior multiplication of nilpotent Taylor columns without pruning.
"""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import factorial
from random import Random

import sympy as sy


def stationary_quartic():
    letters = sy.symbols('x:4')
    basis = [letters[i]*letters[j]
             for i, j in combinations_with_replacement(range(4), 2)]
    coefficients = sy.symbols('q:10')
    quadratic = sum(x*c for x, c in zip(basis, coefficients))
    full = sy.prod(letters)
    edges = [letters[i]**3*letters[(i+1) % 4] for i in range(4)]
    triangles = [edges[i] * letters[(i+2) % 4] / letters[i] for i in range(4)]
    base = ({full} | {x**4 for x in letters} | set(edges) | set(triangles)
            | {letters[i]**2*letters[i+2]**2 for i in range(2)})
    assert len(base) == 15
    count = 0
    for omitted in (None, 0):
        linear = sum(x for i, x in enumerate(letters) if i != omitted)
        F = sy.Poly(quadratic**2 - linear**4, *letters)
        for matching in [(0, 2), (1, 3)]:
            allowed = base | {letters[i]*letters[(i+1) % 4]**3 for i in matching}
            missing = [coefficient for powers, coefficient in F.terms()
                       if sy.prod(x**e for x, e in zip(letters, powers)) not in allowed]
            assert len(missing) == 18
            ideal = sy.groebner(missing, *coefficients, order="grevlex")
            assert ideal.reduce(F.coeff_monomial(full))[1] == 0
            count += 1
    return count


def nilpotent_chain_columns(parts, seed):
    rng = Random(seed)
    n = sum(parts)
    B = sy.zeros(n)
    start = 0
    for length in parts:
        for i in range(length - 1):
            B[start+i+1, start+i] = 1
        start += length
    columns = []
    for j in range(n):
        x = sy.Matrix([rng.randrange(-3, 4) for _ in range(n)])
        if j % 3 == 2:
            y = B*x
            if y != sy.zeros(n, 1):
                x = y
        chain = []
        while x != sy.zeros(n, 1):
            chain.append(x)
            x = B*x
        columns.append(chain)
    return columns


def expand_exterior(columns):
    """All coefficients by multiplying columns in the exterior algebra."""
    n = len(columns)
    partial = {((), 0): 1}
    for chain in columns:
        following = defaultdict(int)
        for (powers, mask), coefficient in partial.items():
            for exponent, x in enumerate(chain):
                for row, entry in enumerate(x):
                    bit = 1 << row
                    if not entry or bit & mask:
                        continue
                    sign = (-1)**bin(mask >> (row+1)).count("1")
                    following[powers+(exponent,), mask | bit] += sign*coefficient*entry
        partial = {k: v for k, v in following.items() if v}
    full = (1 << n) - 1
    return {powers: sy.Rational(v, sy.prod(factorial(j) for j in powers))
            for (powers, mask), v in partial.items() if mask == full}


def verify_histogram(columns):
    determinant = expand_exterior(columns)
    if not determinant:
        return 0, 0
    degree = max(map(sum, determinant))
    top = [p for p in determinant if sum(p) == degree]
    n = len(columns)
    anchor = top[-1]
    basis = sy.Matrix.hstack(*(chain[k] for chain, k in zip(columns, anchor)))
    inv = basis.inv()
    arrows = []
    for j, chain in enumerate(columns):
        for k, vector in enumerate(chain):
            for i, entry in enumerate(inv*vector):
                if entry:
                    arrows.append((j, i, anchor[i] - k))
    a = [0]*n
    for _ in range(n - 1):
        old = a[:]
        for j, i, length in arrows:
            a[i] = min(a[i], old[j] + length)
    assert all(a[i] <= a[j] + cost for j, i, cost in arrows)
    b = sorted(h-x for h, x in zip(anchor, a))
    for powers in top:
        assert sorted(k-x for k, x in zip(powers, a)) == b
        for k, x in zip(powers, a):
            assert set(range(-x, -x+k+1)).issubset(b)
    for i, j in combinations(range(n), 2):
        count = defaultdict(int)
        for powers in top:
            count[tuple(v for k, v in enumerate(powers) if k not in (i, j))] += 1
        assert max(count.values()) <= 2
    return len(top), int(len(set(a)) > 1)


def bordered_hessian():
    """Check the constant leading coefficient on both affine quadric models."""
    t = sy.Symbol('t')
    total = 0
    for m in (2, 3, 4):
        x = sy.Matrix(sy.symbols('z:' + str(m)))
        for singular_matrix in (False, True):
            M = sy.diag(*([2*i+1 for i in range(m-1)] + [0 if singular_matrix else -3]))
            a = sy.Matrix(list(range(1, m+1)))
            Q = (x.T*M*x)[0]/2 + a.dot(x)
            grad = M*x + a
            B = sum(v**3 for v in x) + x[0]**2*x[-1]
            C = sy.hessian(B, x) + t*M
            block = C.row_join(grad).col_join(grad.T.row_join(sy.zeros(1)))
            lead = sy.expand(block.det(method='berkowitz')).coeff(t, m-1)
            residual = sy.expand(lead + 2*M.det()*Q)
            assert residual == -a.dot(M.adjugate()*a) != 0
            total += 1
    return total


def binary_controls():
    for d in range(5, 13):
        for interior in [{1, d-1}] + [{k} for k in range(1, d)]:
            assert any(a not in interior and a+1 not in interior for a in range(1, d-1))
    for d in range(4, 13):
        allowed = [pair for pair in combinations(range(d+1), 2)
                   if all(i in pair or i+1 in pair for i in range(d))]
        assert allowed == ([(1, 3)] if d == 4 else [])
    # Degree-four harmonics can attain the exceptional binary pattern
    # before the third-coordinate histogram test.
    x, y, z = sy.symbols('x y z', real=True)
    H = sy.expand(sy.im((x+sy.I*y+2*z)**4))
    assert H.subs(z, 0) == 4*x**3*y-4*x*y**3
    assert sy.Poly(H, x, y, z).coeff_monomial(x**2*y*z) != 0


if __name__ == '__main__':
    print('Stationary quartic eliminations:', stationary_quartic())
    terms = varied = cases = 0
    for parts in [(4,), (3, 1), (5,), (3, 2), (4, 2), (3, 2, 1)]:
        for seed in (17, 19, 23):
            count, nonuniform = verify_histogram(nilpotent_chain_columns(parts, seed))
            terms += count
            varied += nonuniform
            cases += int(count != 0)
    assert cases >= 12 and varied >= 4
    print('Nilpotent determinants:', cases, 'with', terms, 'top terms and',
          varied, 'nonuniform slot lists')
    print('Bordered Hessian tests:', bordered_hessian())
    binary_controls()
    print('Binary support tests passed.')
