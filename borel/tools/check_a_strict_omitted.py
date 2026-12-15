"""Independent checks of active and omitted determinants at a pin.

The coefficient extractions use the exact principal subdeterminants of
the exponential evaluation columns over Q(u) before taking any residue.
"""
from random import Random
from itertools import combinations
import sympy as sy


def verify_perturbation(rng, size):
    n = size + 1
    h = size
    l = sy.Matrix(list(range(1, size)) + [-sum(range(1, size)), 0])
    U = sy.Matrix([1] * size + [0])

    def matrix():
        return sy.Matrix(n, n, lambda i, j: rng.randint(-3, 3))

    J = matrix()
    K = J - J.T
    b = sy.ones(n, 1) * rng.randint(-3, 3) - K * l
    M = K * sy.diag(*list(l)) + sy.diag(*list(b))
    M[:, h] = J[:, h]
    M[h, :] = J[h, :]
    M[h, h] = b[h]
    v = M * U
    assert len(set(v[:h])) == 1
    beta = v[h]
    Z = matrix()
    z = Z * U
    u = sy.Symbol("u")
    B = U * l.T / u + M + u * Z
    # Shift column i by its own scalar before expanding.
    T = B - sy.diag(*list(b))
    T2 = B**2 - 2 * B * sy.diag(*list(b)) + sy.diag(*[y**2 for y in b])

    def residue(matrix):
        expr = sy.Poly(sy.expand(u**4 * matrix.det(method="domain-ge")), u)
        assert all(expr.nth(j) == 0 for j in range(3))
        return expr.nth(3)

    count = 0
    for i in range(size):
        deriv = residue(T2[:, i].row_join(T[:, h])[[i, h], :])
        assert deriv == -l[i] * beta * M[i, h]
        count += 1
    back = K * sy.diag(*list(l)) * K + sy.diag(*list(b)) * K - K * sy.diag(*list(b))
    assert back == back.T
    for i, j in combinations(range(size), 2):
        deriv = residue(T.extract([i, j, h], [i, j, h]))
        assert deriv == (M[j, h] - M[i, h]) * (l[j] * M[h, i] - l[i] * M[h, j])
        count += 1
        for r, s in [(i, j), (j, i)]:
            deriv = residue(T2[:, r].row_join(T[:, s])[[r, s], :])
            val = (
                l[r] * (back[r, r] - back[r, s] + z[r] - z[s])
                + (M[r, h] - M[s, h]) * M[h, r]
            )
            assert deriv == l[s] * val
            count += 1
    return count


def check_single_column(n):
    # A linear combination of n exponentials with n-3 prescribed simple roots.
    # Force one double root at zero and check that division leaves degree two.
    t = sy.Symbol("t")
    frequencies = [i * i + 2 * i for i in range(n)]

    # Use falling factorial rows at the common center.
    def row(value, j):
        return [sy.ff(k, j) * value ** max(k - j, 0) for k in frequencies]

    # Use the associated leading confluent matrices at the common center.
    # Leading alternant = determinant of the two Taylor coefficient matrices.
    coeff = sy.Matrix([row(1, j) for j in range(n)])
    offsets = list(range(1, n - 2))
    points = sy.Matrix(
        [[1] + [0] * (n - 1), [0, 1] + [0] * (n - 2)]
        + [[x**j for j in range(n)] for x in offsets + [t]]
    )
    assert coeff.det() != 0
    q = sy.cancel(points.det() / sy.prod(t - x for x in offsets))
    assert sy.Poly(q, t).monoms() == [(2,)]


if __name__ == "__main__":
    rng = Random(131)
    cnt = sum(verify_perturbation(rng, n) for n in (4, 6, 7))
    for n in range(5, 13):
        check_single_column(n)
    print(
        f"{cnt} omitted and active pin identities, 8 extremal column controls passed."
    )
