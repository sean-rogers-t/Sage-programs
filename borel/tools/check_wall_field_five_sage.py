"""Full-pencil verification of both E6 walls in the prime-173 model.

Run with sage -python. All indices are Bourbaki indices.
The optional --discover flag discards the saved witness seeds.
"""
from check_wall_field_four_sage import rank_four
from check_wall_field_interior_sage import *

CASES = {
    3: ((1, 4, 0), (2, 5, 6), [0, 3, 151, 173, 229, 562, 615, 726, 1061]),
    4: ((3, 5, 0), (1, 6, 2), [0, 3, 4, 94, 99, 320, 452, 455, 724]),
}


if __name__ == "__main__":
    table = setup(6)
    graph, L, roots, S = table
    assert p == 173
    for missing, (choice, free, seeds) in CASES.items():
        I = tuple(i for i in range(1, 7) if i != missing)
        i, j, _ = choice
        assert list(graph.shortest_path(i, j)) == [i, missing, j]
        rank_four(table, I)  # This shared inverse-gradient test uses len(I).
        (path,) = [x for x in paths(graph, I) if x[0] == (i, j)]
        for node in free[:2]:
            assert missing not in graph.neighbors(node)
            assert len(set(graph.neighbors(node)) & {i, j}) == 1
            # Check the actual exponent shift on every alternating pair.
            # The root-alpha_node change is common to the two numerator
            # terms, and it restricts to the corresponding free coordinate.
            for w in path[2]:
                P = orbit(L, range(1, 7), w)
                Q = orbit(L, range(1, 7), [node] + w)
                R0 = orbit(L, range(1, 7), [missing] + w)
                R1 = orbit(L, range(1, 7), [missing, node] + w)
                for a in range(6):
                    assert Q[a] - P[a] == R1[a] - R0[a]
                    row = (P[a] - Q[a]).to_vector() * S.inverse()
                    assert all(row[k - 1] == int(k == node == a + 1) for k in free)
        z = initialize(table, I, choice, five=free)
        trials = range(8000) if "--discover" in sys.argv else seeds
        print(missing, certify(z, trials))
