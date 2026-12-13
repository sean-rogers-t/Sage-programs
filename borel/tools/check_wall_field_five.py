"""The two E6 interior walls. Run with ordinary Python and SymPy.

All node numbers here are Bourbaki numbers, converted to zero-based only
for calls into the shared root routines. Pass --discover to search again.
"""
from check_wall_field_interior import *

CASES = {
    3: ((1, 4), (2, 5, 6), [0, 1, 38, 97, 252, 344, 894, 944, 976]),
    4: ((3, 5), (1, 6, 2), [0, 2, 36, 146, 182, 315, 368, 620, 792]),
}


def check(missing, pair, free_order, seeds):
    inactive = missing - 1
    edge = tuple(i - 1 for i in pair)
    outside = tuple(i - 1 for i in free_order)
    I = tuple(i for i in range(6) if i != inactive)
    assert set(outside) == set(I) - set(edge)
    A = cartan_E(6)
    (option,) = [o for o in candidates(6, I) if o[0] == edge]
    path = option[1]
    assert path == [edge[0], inactive, edge[1]]
    rank_test(6, I)
    B, W, _ = project_data(6, I, option)
    free = [i - int(i > path[0]) for i in outside]
    assert len(B[0][0]) - len(free) == 2
    split_projector(B, W, free)
    for node in outside[:2]:
        assert A[inactive, node] == 0
        assert sum(A[j, node] == -1 for j in edge) == 1
        data = layer_data(6, I, option, node, free, B, W)
        old, new, change = data[3:6]
        assert change
        assert [v[1] for v in old] == [v[1] for v in new]

        # s_node fixes the inactive simple root. In particular both
        # projected denominator lists agree up to signs at each vertex.
        def unoriented(record):
            return sorted(
                tuple((1 if next(x for x in b if x) > 0 else -1) * v for v in b) for b in record[0]
            )

        assert list(map(unoriented, old)) == list(map(unoriented, new))
    # The metric tests are common to the two activations. Their only
    # first-layer requirements involve the FREE coordinates in this order.
    trials = range(8000) if "--discover" in sys.argv else seeds
    return test(data, trials, True, "two_activations")


if __name__ == "__main__":
    assert S.isprime(p) and p == 257
    for missing, args in CASES.items():
        print(missing, check(missing, *args))
