"""Independent exact controls for A_STRICT_DEFORM_BLOCK.md."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod
from random import Random

from sympy import Matrix, simplify, symbols


def height():
    for n in range(7, 151):
        assert sum((i - 2) * (n - i) for i in range(3, n)) == comb(n - 1, 3)
        assert comb(n - 1, 3) > 2 * (n - 1)
        for d1 in (1, 2, 3, 173):
            for mode in (0, 1, 2):
                d = [d1] + [
                    10**7 if (mode == 1 and i == 2) or (mode == 2 and i == n - 1)
                    else 1 for i in range(2, n)
                ]
                for at_low_end in (False, True):
                    labels = d[::-1] if at_low_end else d
                    first = F(sum((n - i) * v
                                  for i, v in enumerate(labels, 1)), n)
                    mu = [first]
                    for v in labels:
                        mu.append(mu[-1] - v)
                    A = sum((n - 1 - i) * v for i, v in enumerate(mu))
                    extreme = -mu[-1] if at_low_end else mu[0]
                    assert (d1 + 1) * A >= 2 * n * extreme
    A, H, Delta, Gamma, r = symbols("A H D G r", nonzero=True)
    Y = -Gamma * H / Delta
    dGamma = (1 - A) * Gamma * r / Delta
    dY = -dGamma * H / Delta
    assert simplify((Y * r - Delta * dY) / dGamma - A * H / (A - 1)) == 0


def rooted_cycles(n):
    for tail in permutations(range(1, n)):
        w = (0,) + tail
        yield tuple(zip(w, w[1:] + (0,)))


def cost_checks():
    cycles = list(rooted_cycles(4))
    # The exponential columns may be truncated after their linear terms
    # when extracting a squarefree derivative of the log determinant.
    rng = Random(42)
    for _ in range(40):
        B = Matrix(4, 4, lambda i, j: rng.randrange(-5, 6))
        d = {}
        for mask in range(1, 16):
            subset = [j for j in range(4) if (mask >> j) & 1]
            d[mask] = int(B.extract(subset, subset).det())

        def log_coeff(free, power):
            if power == 0:
                return int(free == 0)
            return sum(a * log_coeff(free ^ m, power - 1)
                       for m, a in d.items() if (m & free) == m)

        lhs = sum(F((-1)**(k + 1) * log_coeff(15, k), k) for k in range(1, 5))
        rhs = -sum(prod(int(B[i, j]) for i, j in c) for c in cycles)
        assert lhs == rhs

    # Split each Hamiltonian union and count any surviving long cycle.
    for c, d in permutations(cycles, 2):
        diff = next(e for e in d if e not in c)
        a, b = diff
        edges = list(c) + list(d)
        edges.remove(diff)
        path = [a, b]
        while path[-1] != a:
            x = path[-1]
            y = dict(c)[x]
            path.append(y)
            edges.remove((x, y))
        lengths = [len(path) - 1]
        assert 2 <= lengths[0] < 4
        while edges:
            path = [edges[0][0]]
            while path[-1] not in path[:-1]:
                path.append(next(y for x, y in edges if x == path[-1]))
            path = path[path.index(path[-1]):]
            for e in zip(path, path[1:]):
                edges.remove(e)
            lengths.append(len(path) - 1)
        assert sum(lengths) == 8
        assert lengths.count(4) <= 1
    for m in range(5, 19):
        rows = []
        for i in range(m):
            for j in range(i + 2, m):
                if j - i != m - 1:
                    rows.append([int(k in (i, j)) for k in range(m)])
        assert Matrix(rows).rank() == m


def orders():
    # All valuations multiplied by ten. C is ranged independently.
    counts = [0, 0]
    for C, delta, alpha in product(range(20, 45), range(1, 10), range(1, 10)):
        if delta > alpha:
            continue
        p = C - delta
        rho = C - alpha
        for gamma in range(1, 11):
            D = p - gamma
            for a in range(delta + 1, min(2 * delta, alpha - 1) + 1):
                if a + 10 - alpha < 2 * delta:
                    continue
                eta = a - delta
                assert D > eta > 0 and D > delta - 4 * eta
                assert 2 * D + 10 > p + eta
                counts[0] += 1
            if 2 * delta < 10:
                for h in range(rho, p):
                    eta = p - h
                    assert D > eta > 0 and D > delta - 4 * eta
                    assert 2 * D + 10 > p + eta
                    counts[1] += 1
    return counts


def balanced_blocks():
    # Derive all allowed z by exact linear algebra instead of the
    # propagation proof. Each listed tuple is a primitive zero-sum block.
    checked = 0
    for raw in permutations(list(range(-5, 0)) + list(range(1, 6)), 5):
        f = -sum(raw)
        if not f or f in raw:
            continue
        lam = list(raw) + [f]
        if any(sum(lam[:i]) == 0 for i in range(1, len(lam))):
            continue
        n = len(lam)
        # Solve the row equations in t, retaining the total weighted sum.
        rows = [[lam[j] * (j > i) + sum(lam[i+1:]) * (i == j)
                for j in range(n)] for i in range(n)]
        if not any(sum(lam[i+1:]) == lam[i] for i in range(n)):
            continue
        for t in Matrix(rows + [lam]).nullspace():
            M = Matrix(n, n, lambda i, j:
                       (t[i]+t[j])*lam[j] if i < j else 0)
            coeff = Matrix(n*n, n, lambda row, k:
                           M[row//n, k] * M[k, row % n])
            for ij in range(n*n):
                coeff[ij, ij % n] -= sum(coeff[ij, :])
            for z in coeff.nullspace():
                assert sum(lam[i] * t[i] * z[i] for i in range(n)) == 0
            checked += 1
            if checked == 90:
                return checked
    assert checked
    return checked


if __name__ == "__main__":
    height()
    cost_checks()
    print("Exact height, angular derivative, fourth log and cycle controls passed")
    print("Augmented and tangent order checks", orders())
    print("Primitive block kernels", balanced_blocks())
