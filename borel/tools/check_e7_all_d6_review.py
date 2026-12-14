"""Independent E7/D6 degree, angular-fold and conormal checks in characteristic zero.

Run python -B tools/check_e7_all_d6_review.py. See E7_ALL_D6_REVIEW.md.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
import sympy as s
from check_e7_all_path_review import angular

c = (-4, 1, 1, 1, 1, 1, 1)


def layers():
    """Build first two retained layers by projecting the 912-dimensional character."""
    A = angular(frozenset(range(7)), (0, 1, 0, 0, 0, 0, 0))
    assert sum(A.values()) == 912

    def letter(i):
        return tuple(2 * int(i == j) for j in range(6))

    V = [letter(i) for i in range(6)]
    roots = [(-1, -1, -1, -1, -1, 1), (0, 0, 0, 0, 2, 2)] + [
        tuple(x - y for x, y in zip(V[i], V[i + 1])) for i in range(4, -1, -1)
    ]
    layers = [Counter(), Counter()]
    for a, m in A.items():
        if a[0] > 1:
            continue
        v = tuple(1 - sum(r * d for r, d in zip(a, z)) for z in zip(*roots))
        layers[a[0]][v] += m
    assert layers[0] == Counter(w for w in product((-1, 1), repeat=6) if prod(w) == 1)
    V += [tuple(-x for x in v) for v in V]
    exts = Counter(tuple(map(sum, zip(*r))) for k in (1, 3) for r in combinations(V, k))
    assert layers[1] == exts
    print("character layers", *[sum(D.values()) for D in layers])


def boundary():
    balanced = sum(
        1 for e in product((-1, 1), repeat=7) if sum(a * b for a, b in zip(c, e)) == 0
    )
    assert balanced == 12
    base = sum(
        1
        for e in product((-1, 1), repeat=7)
        if prod(z**k for z, k in zip(e, c)) == -1
    )
    assert base == 64
    nodes = Counter()
    for j, u in enumerate(c):
        for e in product((-1, 1), repeat=6):
            a = sum(k * v for k, v in zip(c[:j] + c[j + 1 :], e))
            if abs(a) < abs(u):
                nodes[j, a] += 1
    assert nodes == {(0, 0): 20, (0, -2): 15, (0, 2): 15}
    degree = 5 * balanced + 4 * sum(nodes.values())
    degree_by_poles = sum(
        max(0, sum(z * k for z, k in zip(e, c))) for e in product((-1, 1), repeat=7)
    )
    assert degree == degree_by_poles == 260
    corrections = (
        3 * base,
        2 * 5 * balanced,
        sum((4 if a == 0 else 2) * n for (j, a), n in nodes.items()),
    )
    assert corrections == (192, 120, 140)
    residual = 7 * degree - sum(corrections)
    assert residual == 4 * 342
    print(
        "projective curve degree", degree, "removed", corrections, "residual", residual
    )


def simp(x):
    return s.expand(s.radsimp(s.expand(x)))


def witness():
    a = s.sqrt(s.Rational(425, 2))
    b = s.sqrt(s.Rational(297, 2))
    t = [s.Integer(2)] + [s.I] * 4 + [(a + b) / 2, (a - b) / 2]
    assert simp(prod(z**k for z, k in zip(t, c))) == 1
    inv = [simp(1 / x) for x in t]
    Y = s.Matrix([simp(x + y) for x, y in zip(t, inv)])
    Z = s.Matrix([simp(x - y) for x, y in zip(t, inv)])
    assert all(z != 0 for z in Z)
    R = s.Matrix([simp(y / z) for y, z in zip(Y, Z)])
    n = s.Matrix([simp(j / z) for j, z in zip(c, Z)])
    assert simp(R.dot(c)) == 0
    df = simp(-4 * sum(j * r * simp(1 / z**2) for j, r, z in zip(c, R, Z)))
    assert df == -s.Rational(25000, 153)
    # Metric in the basis (2 alpha,e_1,...,e_6).
    beta = s.Matrix(
        [s.Rational(1, 4)] + [s.Rational(i, 2) for i in (-1, -1, 1, 1, -1, 1)]
    )
    G = s.diag(8, 1, 1, 1, 1, 1, 1)
    W = s.eye(7) - beta * beta.T * G
    assert W**2 == s.eye(7) and W.T * G * W == G
    y = W * Y
    v = W.T * n
    assert y[1] == -y[3] and simp(y[0] ** 2 - y[1] ** 2) != 0
    assert simp(v[1] ** 2 - v[3] ** 2) != 0 and v[0] != 0
    det = s.Matrix(
        [[c[i] ** 2, simp(v[i] ** 2), simp(v[i] ** 2 * y[i] ** 2)] for i in (0, 1, 3)]
    )
    assert simp(det.det()) == s.expand(s.I * (27797500 - 550625 * s.sqrt(66)) / 294912)
    E = [simp((t[0] + x) / (t[0] - x)) for x in t[1:]]
    U = [simp(z + 1 / z) for z in E]
    A = [simp(z - 1 / z) for z in E]
    X = simp(6 * sum(U) + sum(a * b * c1 for a, b, c1 in combinations(U, 3)))
    D = [
        simp(v * (6 + sum(a * b for a, b in combinations(U[:i] + U[i + 1 :], 2))))
        for i, v in enumerate(A)
    ]
    Q = simp(n[0] * X / 4 + sum(z * w for z, w in zip(n[1:], D)))
    assert X == s.Rational(368, 15) and Q == s.Rational(2656, 45)
    print(
        "kernel derivative", df, "conormal shift", Q, "reflected minor", simp(det.det())
    )


if __name__ == "__main__":
    layers()
    boundary()
    witness()
