"""Exact checks for ORDERED_LOG_AUDIT.md. Standard Python only."""

from fractions import Fraction as Q
from math import comb, factorial


def partitions(n, smallest=1):
    if n == 0:
        yield ()
    for j in range(smallest, n + 1):
        for tail in partitions(n - j, j):
            yield (j,) + tail


def moving_subsets(maximum=26):
    """Count fixed subsets as unions of cycles, independently of pair moments."""
    tests = 0
    for p in range(4, maximum + 1):
        for lengths in partitions(p):
            moved = p - lengths.count(1)
            if not moved:
                continue
            poly = [1] + [0] * p
            for ell in lengths:
                for j in range(p, ell - 1, -1):
                    poly[j] += poly[j - ell]
            for k in range(1, p):
                all_sets = comb(p, k)
                observed = Q(all_sets - poly[k], all_sets)
                u = k * (p - k)
                lower = Q(moved * (p - 3) * u, p * (p - 1) * (u - 2))
                assert observed >= lower, (p, lengths, k, observed, lower)
                tests += 1
    return tests


def rho(r):
    """Root coordinates of rho from the Bourbaki diagram."""
    edges = {(1, 3), (2, 4)} | {(i, i + 1) for i in range(3, r)}
    a = [
        [Q(2 if i == j else -int(tuple(sorted((i, j))) in edges))
         for j in range(1, r + 1)] + [Q(1)]
        for i in range(1, r + 1)
    ]
    for i in range(r):
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(r):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def min_orbit(r):
    """Breadth-first enumeration of each fundamental weight orbit."""
    edges = [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, r - 1)]
    neighbors = [[t for x, y in edges for s, t in ((x, y), (y, x)) if s == i]
                 for i in range(r)]
    sizes = []
    for j in range(r):
        v = tuple(int(j == i) for i in range(r))
        seen, todo = {v}, [v]
        while todo:
            x = todo.pop()
            for i, entry in enumerate(x):
                if entry <= 0:
                    continue
                y = list(x)
                y[i] = -entry
                for k in neighbors[i]:
                    y[k] += entry
                y = tuple(y)
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        sizes.append(len(seen))
    return min(sizes), sizes[3]


def constants():
    for r, order, m, orbit, p in [
        (6, 51840, 8, 27, 15120),
        (7, 2903040, Q(27, 2), 56, 241920),
        (8, 696729600, 29, 240, 65318400),
    ]:
        coords = rho(r)
        assert min(coords) == m
        smallest, fourth = min_orbit(r)
        assert smallest == orbit
        assert fourth * 12 * factorial(r - 3) == order
        pairing = 2 if r == 7 else 1
        assert fourth * coords[3] == p * pairing
        assert Q(smallest, pairing) >= 27
        # Strict finite inequality is equivalent to (27-2r)p>81.
        assert (27 - 2 * r) * p > 81
        a = Q(p - 3, p - 1) * (r + 1 - Q(1, m))
        assert r < a < r + 1
        print(f"E{r}: min height {m}, min orbit {orbit}, packets >= {p}, A={a}")


if __name__ == "__main__":
    print("Moving-subset comparisons:", moving_subsets())
    constants()
