"""Check the tangent root basis test against parabolic orbits in E6–8.

Two independent support tests. The first enumerates all first-orbit roots
from Cartan reflections and takes a lattice determinant. The second uses
only connected components and attachments of inactive nodes. No weights
are sampled. This does not test the analytic degree argument.
"""

from collections import Counter
import sympy as sp


def orbit_test(c, inactive):
    n = len(c)
    roots = {tuple(int(i == j) for i in range(n))
             for j in range(n) if j not in inactive}
    stack = list(roots)
    while stack:
        a = stack.pop()
        for i in inactive:
            b = list(a)
            b[i] -= sum(x * y for x, y in zip(c[i], a))
            b = tuple(b)
            if b not in roots:
                roots.add(b)
                stack.append(b)
                if len(roots) > n:
                    return False
    return len(roots) == n and abs(sp.Matrix(sorted(roots)).det()) == 1


def attachment_test(c, inactive):
    unseen = set(inactive)
    used = set()
    neighbors = [{j for j, x in enumerate(row) if x < 0} for row in c]
    while unseen:
        start = unseen.pop()
        stack = [start]
        component = {start}
        while stack:
            i = stack.pop()
            if len(neighbors[i]) > 2:
                return False
            news = neighbors[i] & unseen
            unseen -= news
            component |= news
            stack.extend(news)
        outside = [j for i in component for j in neighbors[i] - component]
        if len(outside) != 1 or outside[0] in used:
            return False
        used.add(outside[0])
    return True


if __name__ == "__main__":
    for n in range(6, 9):
        c = [[2 * int(i == j) for j in range(n)] for i in range(n)]
        for i, j in [(0, 2), (1, 3)] + [(k, k + 1) for k in range(2, n - 1)]:
            c[i][j] = c[j][i] = -1
        accepted = Counter()
        for mask in range((1 << n) - 1):
            inactive = {i for i in range(n) if mask & (1 << i)}
            a = orbit_test(c, inactive)
            b = attachment_test(c, inactive)
            assert a == b, (n, inactive, a, b)
            if a:
                accepted[len(inactive)] += 1
        assert sum(accepted.values()) == {6: 12, 7: 17, 8: 22}[n]
        print(f"E{n}: {sum(accepted.values())} supports by number of zeros "
              f"{sorted(accepted.items())}")

