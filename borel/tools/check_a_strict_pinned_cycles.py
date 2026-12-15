"""Direct tests of the jet and orientation identities in A_STRICT_PINNED_CYCLES."""
from sympy import Matrix, Rational as Q, symbols, diff, cancel, zeros
from math import factorial
from itertools import combinations, permutations


def mixed(n, staircase):
    # Only vary one evaluation column. Compute the ordered triple sum
    # independently of the Cauchy interpolation formula.
    x = symbols("x")
    letters = [Q((i + 1) ** 2, i + 2) * (-1) ** i for i in range(n)]
    exponents = [i if staircase else i * i + 2 * i for i in range(n)]
    D = Matrix.diag(*exponents)
    E = Matrix([[z**j for z in letters] for j in exponents])
    B = E.inv() * D * E
    count = 0
    for i, j, k in permutations(range(n), 3):
        if staircase:
            a, b, c = [letters[h] for h in (i, j, k)]
            assert B[i, j] * B[j, k] * B[k, i] == a * b * c / (
                (b - a) * (c - b) * (a - c)
            )
            count += 1
    for i in range(n):
        T = E.copy()
        T[:, i] += x * (D * E[:, i])
        # Truncating at first order is exact for the derivative at zero.
        A = (T.inv() * D * T).applyfunc(cancel)
        for j in range(n):
            if i == j:
                continue
            direct = diff(A[i, j] * A[j, i], x).subs(x, 0)
            from_products = (B[j, j] - B[i, i]) * B[i, j] * B[j, i] + sum(
                B[i, j] * B[j, k] * B[k, i] for k in range(n) if k != i and k != j
            )
            assert direct == from_products
            count += 1
    return count


def orientations(n):
    # Exhaust every nonempty set of reversed triangle orientations
    # on positive ordered letters, retaining the edge sums.
    vertices = list(range(1, n + 1))
    triples = list(combinations(vertices, 3))
    cols = []
    for i, j, k in triples:
        p = Q(i * j * k, (j - i) * (k - j) * (i - k))
        cols.append({(i, j): p, (j, k): p, (i, k): -p})
    for mask in range(1, 1 << len(triples)):
        assert any(
            sum(c.get(e, 0) for j, c in enumerate(cols) if mask & (1 << j))
            for e in combinations(vertices, 2)
        )
    return (1 << len(triples)) - 1


def nilpotent(missing):
    # At the worst bound use e = epsilon^(1/2) and work modulo e^3.
    n = 5
    x = Matrix.diag(1, -3, 4, 0, 2)
    v = Matrix([1, 1, 1, 1, int(not missing)])
    w = Matrix([3, 2 if not missing else 1, -1, -3, -1 if not missing else 0])
    R = v * w.T
    assert R * R == zeros(n)
    # Rational perturbation with tr(RJ)=0. No spectral assumptions beyond that.
    J = Matrix(n, n, lambda i, j: (3 * i + 5 * j + j * j * i + 4) % 11 - 5)
    J[0, 0] -= (R * J).trace() / w[0]
    assert (R * J).trace() == 0
    K = J.T
    values = []
    for sign in range(-5, 7):
        diag = x * sign
        a, b, c = Matrix.eye(n), zeros(n), zeros(n)
        U, V, W = Matrix.eye(n), zeros(n), zeros(n)
        for j in range(1, 8):
            a, b, c = R * a, R * b + J * a, R * c + J * b + K * a
            M = diag**j / factorial(j)
            U += a * M
            V += b * M
            W += c * M
        assert a == b == c == zeros(n)
        value = 0
        for i in range(n):
            M = U.copy()
            M[:, i] = W[:, i]
            value += M.det()
            for j in range(i):
                M = U.copy()
                M[:, i], M[:, j] = V[:, i], V[:, j]
                value += M.det()
        values.append(value)
    assert any(values)
    for _ in range(5):
        values = [a - b for a, b in zip(values[1:], values)]
    assert not any(values)


if __name__ == "__main__":
    n = sum(mixed(i, b) for i in (3, 4, 5) for b in (False, True))
    checks = orientations(5)
    nilpotent(True)
    nilpotent(False)
    print(
        f"Pinned cycles: {n} exact entry/derivative comparisons, {checks} orientation subsets and both matrix jets passed."
    )
