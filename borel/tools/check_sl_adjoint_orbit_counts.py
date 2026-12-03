"""Run with sage -python. Exact degrees of the original SL_N Levi character equations."""

from itertools import product
from math import factorial, gcd, prod

from sage.all import Partitions, PolynomialRing, QQ


def check(singleton_targets, double_targets, expected=None):
    s = len(singleton_targets)
    d = len(double_targets)
    n = s + 2 * d
    targets = list(singleton_targets) + list(double_targets)
    assert sum(singleton_targets) + 2 * sum(double_targets) == 0
    assert len(set(targets)) == len(targets)

    names = ([f"v{i}" for i in range(s)] + [f"p{j}" for j in range(d)]
             + [f"b{j}" for j in range(d)])
    ring = PolynomialRing(QQ, names, order="degrevlex")
    variables = ring.gens()
    v, p, b = variables[:s], variables[s:s + d], variables[s + d:]
    units = v + p
    determinant = prod(units)
    # On determinant one, the product of all other torus variables is the inverse.
    inverse = [prod(units[:i] + units[i + 1:]) for i in range(s + d)]
    a_trace = sum(v) + sum(b)
    b_trace = sum(inverse[:s]) + sum(bj * inv for bj, inv in zip(b, inverse[s:]))

    equations = [determinant - 1]
    equations.extend(b_trace * vi - a_trace * inv - c
                     for vi, inv, c in zip(v, inverse[:s], singleton_targets))
    equations.extend(b_trace + a_trace * inv for inv in inverse[s:])
    equations.extend(-a_trace * bj * inv - c
                     for bj, inv, c in zip(b, inverse[s:], double_targets))
    ideal = ring.ideal(equations)
    assert ideal.dimension() == 0
    length = ideal.vector_space_dimension()
    if expected is None:
        expected = n * (2**s - (2 if d == 0 else 0))
    assert length == expected
    print(f"SL_{n}, s={s}, d={d}: original quotient length {length}", flush=True)


def check_all_classes(blocks, targets, expected=None):
    """Count fixed spectra of each cycle type from the original torus map."""
    n = sum(blocks)
    assert sum(m * c for m, c in zip(blocks, targets)) == 0
    assert len(set(targets)) == len(targets)
    weighted_count = 0
    for cycle_types in product(*(Partitions(m) for m in blocks)):
        cycles = [length for partition in cycle_types for length in partition]
        target = [c for c, partition in zip(targets, cycle_types) for _ in partition]
        ring = PolynomialRing(QQ, [f"t{i}" for i in range(len(cycles))],
                              order="degrevlex")
        t = ring.gens()
        determinant = prod(ti ** size for ti, size in zip(t, cycles))
        inverse = [determinant // ti for ti in t]
        a_trace = sum(size * ti for size, ti in zip(cycles, t))
        b_trace = sum(size * inv for size, inv in zip(cycles, inverse))
        equations = [determinant - 1]
        equations.extend(b_trace * ti - a_trace * inv - c
                         for ti, inv, c in zip(t, inverse, target))
        ideal = ring.ideal(equations)
        assert ideal.dimension() == 0
        # A stabilizing permutation can fix coincident eigenvalues. Count
        # the geometric fixed points even if an equation has multiplicity.
        fixed_count = ideal.radical().vector_space_dimension()
        multiplicity = prod(factorial(m) // partition.centralizer_size()
                            for m, partition in zip(blocks, cycle_types))
        weighted_count += multiplicity * fixed_count
    order = prod(factorial(m) for m in blocks)
    actual, remainder = divmod(weighted_count, order)
    assert remainder == 0
    if expected is None:
        expected = n * (prod(m + 1 for m in blocks) - gcd(*blocks) - 1)
    assert actual == expected
    print(f"SL_{n}, blocks {blocks}: {actual} total classes by Burnside", flush=True)


if __name__ == "__main__":
    for singleton, double in [
        ((3, -3), ()),
        ((2, 7, -9), ()),
        ((2, 7, 13, -22), ()),
        ((-6,), (3,)),
        ((3, 7), (-5,)),
        ((-18,), (2, 7)),
        ((2, 7, 13), (-11,)),
    ]:
        check(singleton, double)
    for blocks, targets in [((2, 1), (5, -10)), ((2, 2), (7, -7)),
                            ((3, 1), (5, -15))]:
        check_all_classes(blocks, targets)
    # Non-generic directions at ordinary scales; compare the directional theorem.
    check((11, -11), (0,), expected=8)
    check((11, -11, 17, -17), (), expected=48)
    check_all_classes((2, 1, 1), (0, 11, -11), expected=32)
