"""Primitive exposed edges of the distinguished E6 determinant factor.

Ordinary Python.  With --witnesses print one cost, tied pair and
simple reflection per nonempty support in Bourbaki order.
"""

from itertools import product, combinations
from math import gcd
import sys


nodes = range(6)
cartan = [[2 * int(i == j) for j in nodes] for i in nodes]
for i, j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
    cartan[i][j] = cartan[j][i] = -1


def find_path(i, j, visited=()):
    if i == j:
        return (i,)
    for k in nodes:
        if k not in visited and cartan[i][k] < 0:
            tail = find_path(k, j, visited + (i,))
            if tail:
                return (i,) + tail
    return None


paths = {(i, j): find_path(i, j) for i in nodes for j in nodes}


def edge_witness(active, costs):
    """Find a binomial initial and two saturated edge vectors."""
    distances = []
    roots = []
    for j in nodes:
        scores = sorted(
            (sum(costs[k] for k in paths[i, j]), i) for i in active
        )
        if len(scores) > 1 and scores[0][0] == scores[1][0]:
            return None
        distances.append(scores[0][0])
        roots.append(paths[scores[0][1], j])
    farthest = [j for j in nodes if distances[j] == max(distances)]
    if len(farthest) != 2:
        return None
    a, b = farthest
    delta = [int(i in roots[a]) - int(i in roots[b]) for i in nodes]
    assert sum(c * x for c, x in zip(costs, delta)) == 0
    labels = [sum(x * y for x, y in zip(row, delta)) for row in cartan]
    for i in nodes:
        reflected = [x - labels[i] * y for x, y in zip(labels, cartan[i])]
        g = gcd(
            *(
                labels[j] * reflected[k] - labels[k] * reflected[j]
                for j, k in combinations(nodes, 2)
            )
        )
        if g == 1:
            return (a + 1, b + 1), i + 1, tuple(delta)
    return None


def audit(verbose=False):
    count = 0
    largest_cost = 0
    for mask in product((0, 1), repeat=6):
        active = tuple(i for i in nodes if mask[i])
        if not active:
            continue
        for costs in product(range(1, 6), repeat=6):
            witness = edge_witness(active, costs)
            if witness:
                count += 1
                largest_cost = max(largest_cost, *costs)
                if verbose:
                    print("".join(str(i + 1) for i in active), costs, witness)
                break
        else:
            raise AssertionError(active)
    assert count == 63
    print("supports", count, "largest cost", largest_cost)


if __name__ == "__main__":
    audit("--witnesses" in sys.argv)
