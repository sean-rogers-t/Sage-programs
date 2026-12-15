"""Exact finite controls for E6_ALL_ISOGENIES_REVIEW and E6_ALL_POWER_EXAMPLE.

Run with python -B tools/check_e6_all_isogenies_review.py from borel/.
The symbolic calculations use only SymPy.  No Sage character data are read.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from sympy import Matrix, eye, ones


RANK = 6
EDGES = ((1, 3), (3, 4), (4, 5), (5, 6), (2, 4))
C = 2 * eye(RANK)
for i, j in EDGES:
    C[i - 1, j - 1] = C[j - 1, i - 1] = -1
assert C.det() == 3
ADJ = tuple(tuple(int(x) for x in row) for row in (3 * C.inv()).tolist())
SIMPLES = tuple(tuple(int(x) for x in row) for row in C.tolist())
FUND = tuple(tuple(int(i == j) for j in range(RANK)) for i in range(RANK))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(k, x):
    return tuple(k * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def root_coords3(x):
    return tuple(dot(row, x) for row in ADJ)


def pair3(x, y):
    return dot(x, root_coords3(y))


def reflect(x, i):
    return add(x, scale(-x[i], SIMPLES[i]))


def orbit(x, step=reflect):
    found = {x}
    queue = [x]
    while queue:
        y = queue.pop()
        for i in range(RANK):
            z = step(y, i)
            if z not in found:
                found.add(z)
                queue.append(z)
    return found


def root_checks():
    roots = orbit(FUND[1])
    assert len(roots) == 72 and set(SIMPLES) <= roots
    assert all(pair3(x, x) == 6 for x in roots)
    assert tuple(len(orbit(v)) for v in FUND) == (27, 72, 216, 720, 216, 27)
    assert [scale(-1, u) in orbit(v) for u, v in zip(FUND, FUND)] == [
        False, True, False, True, False, False
    ]
    assert {i + 1 for i, v in enumerate(FUND)
            if all(r % 3 == 0 for r in root_coords3(v))} == {2, 4}

    # Any support with more than one nonzero label has orbit size >= 270.
    # Its stabilizer is contained in the stabilizer for some two-node support.
    assert min(len(orbit(add(x, y))) for x, y in combinations(FUND, 2)) == 270
    w = eye(RANK)
    for i in range(RANK):
        w = w * (eye(RANK) - Matrix(SIMPLES[i]) * Matrix(FUND[i]).T)
    assert (eye(RANK) - w).det() == 3

    perpendicular = {(a, b) for a in roots for b in roots if not pair3(a, b)}
    assert len(perpendicular) == 72 * 30
    pairs = orbit(next(iter(perpendicular)),
                  lambda p, i: tuple(reflect(a, i) for a in p))
    assert pairs == perpendicular
    for a in roots:
        perp = [x for x in roots if not pair3(x, a)]
        for b in roots - {a, scale(-1, a)}:
            assert any(pair3(b, x) == 3 for x in perp)

    weights = sorted(orbit(FUND[0]))
    assert all(Counter(pair3(x, y) for y in weights)
               == Counter({4: 1, 1: 16, -2: 10}) for x in weights)
    root_forms = {tuple((pair3(r, x) // 3) % 2 for x in weights)
                  for r in roots}
    all_forms = [tuple(dot(a, x) % 2 for x in weights)
                 for a in product(range(2), repeat=RANK)]
    assert Counter(map(sum, all_forms)) == Counter({0: 1, 12: 36, 16: 27})
    assert {f for f in all_forms if sum(f) == 12} == root_forms
    print("Roots 72, orthogonal pairs 2160, nonzero minuscule binary weights 36x12, 27x16.")
    return weights


def field_checks():
    # Check all reduced spanning orbits, not only those of fundamental weights.
    for prime in (2, 3):
        vectors = set(product(range(prime), repeat=RANK))
        forms = [x for x in vectors if any(x) and next(y for y in x if y) == 1]
        for lattice in ("P", "Q"):
            def step(x, i):
                if lattice == "P":
                    y = reflect(x, i)
                else:
                    y = add(x, scale(-dot(x, SIMPLES[i]), FUND[i]))
                return tuple(z % prime for z in y)

            unseen = set(vectors)
            spanning = 0
            while unseen:
                current = orbit(next(iter(unseen)), step)
                unseen.difference_update(current)
                masks = [sum(1 << j for j, x in enumerate(current)
                             if dot(x, f) % prime) for f in forms]
                if 0 in masks:
                    continue  # The orbit does not span the given reduced lattice.
                spanning += 1
                assert all(a & b for a, b in combinations(masks, 2))
            assert spanning
            print(f"Modulo {prime}, {lattice}: {spanning} spanning orbits, "
                  f"{comb(len(forms), 2)} functional pairs each.")


def dominant_alternant(x):
    sign = 1
    while min(x) < 0:
        x = reflect(x, x.index(min(x)))
        sign = -sign
    return x, sign if min(x) else 0


def alphabet_product(first, second):
    return Counter(add(x, y) for x in first for y in second)


def character_checks(weights):
    # Weyl numerator check.  Multiplication by the denominator reduces any
    # invariant Laurent polynomial to the alternating sums of its weights + rho.
    char = Counter(add(x, y) for x, y in combinations_with_replacement(weights, 2))
    char.subtract(scale(-1, x) for x in weights)
    assert min(char.values()) >= 0 and sum(char.values()) == 351
    assert all(char[reflect(x, i)] == m for x, m in char.items() for i in range(RANK))
    rho = (1,) * RANK
    numerator = Counter()
    for x, m in char.items():
        y, sign = dominant_alternant(add(x, rho))
        numerator[y] += sign * m
    assert {x: m for x, m in numerator.items() if m} == {add(rho, scale(2, FUND[0])): 1}

    # D5 rows 1,3,4,2,5.  Record vector weights multiplied by two for spinors.
    D = Matrix([[1, -1, 0, 0, 0], [0, 1, -1, 0, 0], [0, 0, 1, -1, 0],
                [0, 0, 0, 1, -1], [0, 0, 0, 1, 1]])
    assert D * D.T == C.extract([0, 2, 3, 1, 4], [0, 2, 3, 1, 4])
    labels_to_vector = 2 * D.inv()

    def vector2(x):
        y = labels_to_vector * Matrix([x[i] for i in (0, 2, 3, 1, 4)])
        assert all(a.is_Integer for a in y)
        return tuple(map(int, y))

    def layer(data, height):
        return Counter(vector2(x) for x in data if root_coords3(x)[5] == height)

    vector, spin = layer(weights, 2), layer(weights, -1)
    dual_spin = Counter(scale(-1, x) for x in spin.elements())
    assert len(vector) == 10 and all(dot(x, x) == 4 for x in vector)
    assert len(spin) == 16 and all(abs(a) == 1 for x in spin for a in x)
    assert len({prod(x) for x in spin}) == 1
    assert layer(weights, -4) == Counter({(0,) * 5: 1})
    assert 10 + 16 + 1 == len(weights)
    top = Counter(add(x, y) for x, y in combinations_with_replacement(vector, 2))
    top[(0,) * 5] -= 1
    second = alphabet_product(vector, spin)
    second.subtract(dual_spin)
    assert layer(char.elements(), 4) == top and sum(top.values()) == 54
    assert layer(char.elements(), 1) == second and sum(second.values()) == 144
    assert all((4 - root_coords3(x)[5]) % 3 == 0 for x in char)

    def eval_omega(poly, z):
        # z_j in {0,-1,1} gives zeta^z_j, zeta^3=1. Take sqrt(zeta)=zeta^2.
        a, b, c = (sum(m for x, m in poly.items() if 2 * dot(x, z) % 3 == j)
                   for j in range(3))
        return a - c, b - c

    pin_test = [(l, k) for l in range(6) for k in range(l - 5, 6 - l, 2)
                if k * k == (l - 2) * (l + 1)]
    assert pin_test == [(3, -2), (3, 2)]
    pins = [z for z in product((0, 1, -1), repeat=5) if z.count(0) == 2]
    assert len(pins) == 80
    for z in pins:
        assert eval_omega(top, z) == eval_omega(second, z) == (0, 0)
        assert eval_omega(vector, z) == (1, 0)
        assert eval_omega(spin, z) == eval_omega(dual_spin, z)
    # Free logarithmic derivatives have squared value -3 at every free pin.
    hessian_det = 6**2 * (eye(3) + ones(3)).det() * (-3)**3
    assert hessian_det == -3888
    orders = [scale(-80, root_coords3(x)) for x in orbit(FUND[5])]
    assert all(all(n % 16 == 0 for n in x) for x in orders)
    reduced = [tuple(n // 16 % 2 for n in x) for x in orders]
    assert Counter(sum(dot(a, x) % 2 for x in reduced)
                   for a in product(range(2), repeat=6)) == {0: 1, 12: 36, 16: 27}
    print("2 omega_1: numerator, D5 layers 54 and 144, 80 Morse points, totals modulo 32.")


def pencil_checks():
    # y_i(t)=a_i+b_i*t, z=1, sum_i y_i=0.  Clear denominators of all roots.
    a = (1, 5, 13, 21, 37, -77)
    b = (2, 3, 5, 7, 11, -28)
    assert sum(a) == sum(b) == 0
    roots = [Fraction(e - u, v) for u, v in zip(a, b) for e in (1, -1)]
    assert len(set(roots)) == 12
    den = prod(r.denominator for r in roots)
    roots = tuple(int(r * den) for r in roots)
    coeff = {(x, y, z): (-(x+y+z), x*y+x*z+y*z, -x*y*z)
             for x, y, z in combinations(roots, 3)}

    def partitions(seq):
        if not seq:
            yield ()
            return
        for y, z in combinations(seq[1:], 2):
            triple = (seq[0], y, z)
            for rest in partitions(tuple(x for x in seq if x not in triple)):
                yield (triple,) + rest

    count = 0
    for blocks in partitions(roots):
        count += 1
        # Four monic cubics in a pencil have collinear coefficient triples.
        x, y, z, w = (coeff[t] for t in blocks)
        u, v, t = [add(point, scale(-1, x)) for point in (y, z, w)]
        assert any(u[i] * r[j] != u[j] * r[i]
                   for r in (v, t) for i, j in combinations(range(3), 2))
    assert count == 15400
    print("Cubic pencils: no pencil among all 15400 partitions on the test line.")


if __name__ == "__main__":
    alphabet = root_checks()
    field_checks()
    character_checks(alphabet)
    pencil_checks()
