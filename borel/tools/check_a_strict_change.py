"""Exact controls for the real sign and incidence audit in A_STRICT_CHANGE_REVIEW.md."""

from itertools import combinations_with_replacement, product
import sympy as s


def endpoint_profiles(max_n=14):
    zero = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2)]
    infinity = [(0, 1), (1, 0), (1, 1), (2, 2)]

    def stats(pairs):
        return (sum(x for x, _ in pairs),
                sum(y for _, y in pairs),
                sum((x-y) % 2 for x, y in pairs))

    compatible = obstructed = 0
    for n in range(1, max_n + 1):
        profiles = {}
        for pairs in combinations_with_replacement(zero, n):
            a, b, odd = stats(pairs)
            profiles.setdefault((a, b), []).append((odd, pairs.count((0, 0))))
        for pairs in combinations_with_replacement(infinity, n):
            a, b, odd = stats(pairs)
            common = pairs.count((2, 2))
            for odd0, empty in profiles.get((a, b), ()):
                # This identity independently reconstructs the sign-count obstruction.
                assert odd - odd0 == 2 * (common + empty)
                if odd == odd0:
                    compatible += 1
                    assert common == empty == 0
                elif common:
                    obstructed += 1
    assert compatible and obstructed
    print("endpoint multiset pairs through degree", max_n,
          "compatible", compatible, "mixed off-line obstruction", obstructed)


def real_boundary_controls():
    x, t = s.symbols("x t", real=True)
    # A separating rational map of degree two. No simultaneous double pole.
    base = x - 1/x
    left, right = x - 1, 1/x + 1
    assert s.cancel(left-right-base+2) == 0
    assert s.discriminant(x*x-t*x-1, x) == t*t+4
    assert s.cancel((left/right).subs(x, 1+s.sqrt(2))) == 1
    assert s.cancel((left/right).subs(x, 1-s.sqrt(2))) == 1
    for h in (-7, -1, 1, 7):
        ratio = [s.sign((left/right).subs(x, (h+e*s.sqrt(h*h+4))/2))
                 for e in (-1, 1)]
        assert ratio == [s.sign(h), s.sign(h)]
    # Real endpoint fibers alone do not suffice. Off-line simultaneous pole at x=infinity.
    den = x*x - x - 1
    base = x*(x*x-1)/den
    left, right = x*x, (x*x-1)**2/den
    assert s.cancel(right-left-base+1) == 0
    assert s.discriminant(den, x) == 5
    assert s.gcd(den, x*(x*x-1)) == 1
    assert s.discriminant(x*(x*x-1)-den, x) == -23
    # The finite real endpoint fibers are simple, but the fiber at t=1 is not all real.
    print("separating quadratic and nonseparating cubic controls passed")


def label_tables():
    # Count normalized joint frequency tables, independently of choosing supports first.
    # Each row has sum m+1, each column sum 3. The entries are nonnegative integers.
    # The transport polytope of any chosen support is integral. These finite checks
    # only test the combinatorics and do not require this fact for the proof.
    checked = 0
    admitted = 0
    for m in (2, 3, 4):
        column_choices = [(a, b, 3-a-b) for a in range(4) for b in range(4-a)]
        for columns in product(column_choices, repeat=m+1):
            if any(sum(c[i] for c in columns) != m+1 for i in (0, 1)):
                continue
            checked += 1
            finite = [(i, j) for j, c in enumerate(columns[:-1]) for i in (0, 1) if c[i]]
            if any(i != ii and j != jj for i, j in finite for ii, jj in finite):
                continue
            admitted += 1
            assert m == 2
            assert columns[-1][-1] == 0
            assert (any(columns[-1][i] == 3 for i in (0, 1))
                    or any(columns[j][-1] == 3 for j in (0, 1)))
    assert checked > admitted > 0
    print("balanced label tables", checked, "passing finite-pair test", admitted)


def independent_tensor_test():
    # Normalize the labels on each factor to 0, 1, infinity.
    vectors = [s.Matrix([1, 0]), s.Matrix([1, 1]), s.Matrix([0, 1])]
    domain = [(1, 2), (0, 0), (0, 1), (2, 0), (2, 1)]
    ranks = [0]*5
    for mask in range(1, 32):
        cells = [c for k, c in enumerate(domain) if mask >> k & 1]
        ev = s.Matrix.hstack(*(s.kronecker_product(vectors[i], vectors[j])
                              for i, j in cells))
        ranks[ev.rank()] += 1
        if not any((0, j) in cells and (2, j) in cells for j in (0, 1)):
            assert ev.rank() <= 3
    assert ranks[4]
    print("evaluation ranks 0 through 4", ranks)


if __name__ == "__main__":
    endpoint_profiles()
    real_boundary_controls()
    label_tables()
    independent_tensor_test()
