"""Run with sage -python. Direct type C torus equations and collision nilpotents."""

from itertools import combinations, product
from math import comb, factorial, prod

from sage.all import QQ, Partitions, PolynomialRing


def quotient_count(blocks, residual_rank, targets):
    """Use permutation-fixed torus spectra; all test inputs avoid residual collisions."""
    all_sum = 0
    regular_labeled = 0
    group_order = prod(factorial(size) for size in blocks)
    for partitions in product(*(Partitions(size) for size in blocks)):
        slots = [(i, int(length)) for i, part in enumerate(partitions) for length in part]
        weight = prod(factorial(size) // part.centralizer_size()
                      for size, part in zip(blocks, partitions))
        identity = all(length == 1 for _, length in slots)
        # Include T so even a one-block scalar input uses a multivariate ring.
        ring = PolynomialRing(QQ, [f"x{i}" for i in range(len(slots))] + ["T"],
                              order="degrevlex")
        x, trace = ring.gens()[:-1], ring.gens()[-1]
        regular_disc = prod(x[j] - x[k] for j, k in combinations(range(len(slots)), 2)
                            if slots[j][0] == slots[k][0])
        for p in range(residual_rank + 1):
            for q in range(residual_rank + 1 - p):
                r = residual_rank - p - q
                equations = [(1 + r) * trace - 2 * (p - q)
                             - sum(length * value for (_, length), value in zip(slots, x))]
                equations.extend((value**2-4)*(trace+value)**2-targets[i]**2
                                 for (i, _), value in zip(slots, x))
                ideal = ring.ideal(equations)
                assert ideal.dimension() == 0
                # Compute the support from the original squared torus equations.
                radical = ideal.radical()
                assert (radical + ring.ideal(trace**2-4)).is_one()
                all_sum += weight * radical.vector_space_dimension()
                if identity and p == q == 0 and r <= 1:
                    if regular_disc == 1:
                        reg = radical
                    else:
                        reg = radical.saturation(ring.ideal(regular_disc))[0]
                    regular_labeled += reg.vector_space_dimension() if not reg.is_one() else 0
    total, remainder = divmod(all_sum, group_order)
    regular, regular_remainder = divmod(regular_labeled, group_order)
    assert remainder == regular_remainder == 0
    assert total == comb(residual_rank+2, 2)*prod(comb(b+3,3) for b in blocks)
    assert regular == (prod(comb(4,b) for b in blocks) if residual_rank <= 1 else 0)
    print(f"Sp blocks={blocks}, residual rank={residual_rank}: {total} total / {regular} regular",
          flush=True)


def collision_exponent(k, constant):
    ring = PolynomialRing(QQ, [f"y{i}" for i in range(k)] + ["z"], order="degrevlex")
    y, z = ring.gens()[:-1], ring.gens()[-1]
    ideal = ring.ideal([yi**2-z*yi for yi in y] + [constant*z+sum(y)])
    assert ideal.vector_space_dimension() == 2**k
    assert (z**(k+1)).reduce(ideal.groebner_basis()) == 0
    assert (z**k).reduce(ideal.groebner_basis()) != 0
    print(f"collision diagonal: rank={k}, C={constant}, nilpotency index={k+1}",
          flush=True)


if __name__ == "__main__":
    for blocks, residual, targets in [
        ((2,), 0, (5,)),
        ((1,), 1, (7,)),
        ((1, 1), 0, (5, 8)),
        ((2,), 1, (11,)),
        ((2,), 2, (11,)),
        ((3,), 0, (5,)),
    ]:
        quotient_count(blocks, residual, targets)
    for k in range(1, 7):
        collision_exponent(k, 3)

