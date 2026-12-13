"""Fundamental-weight Jacobian check for PRESCRIBED_CUBIC_AUDIT.md."""

from itertools import permutations
from math import prod


def orbit():
    # Dynkin coordinates of each weight. Subtract its i-th coefficient
    # times row i of the E6 Cartan matrix to apply s_i.
    adjacent = [(2,), (3,), (0, 3), (1, 2, 4), (3, 5), (4,)]
    pending = [(1, 0, 0, 0, 0, 0)]
    result = set()
    while pending:
        w = pending.pop()
        if w in result:
            continue
        result.add(w)
        for i in range(6):
            v = list(w)
            v[i] = -v[i]
            for j in adjacent[i]:
                v[j] += w[i]
            pending.append(tuple(v))
    return sorted(result)


def det(rows):
    n = len(rows)
    return sum(
        (-1) ** sum(p[i] > p[j] for j in range(n) for i in range(j))
        * prod(rows[i][p[i]] for i in range(n))
        for p in permutations(range(n))
    )


def main():
    x = (0, 5, 12, 15, -12, 13)
    weights = orbit()
    assert len(weights) == 27
    points = [sum(a * b for a, b in zip(w, x)) for w in weights]
    assert points.count(0) == 1
    assert weights[points.index(0)] == (1, 0, 0, 0, 0, 0)
    jac = [
        [
            sum(t ** (d - 1) * w[i] for t, w in zip(points, weights))
            for i in range(6)
        ]
        for d in (2, 5, 6, 8, 9, 12)
    ]
    for row in jac:
        print(*(a % 101 for a in row))
    minor = det([row[1:] for row in jac[:5]])
    assert (det(jac) % 101, minor % 101) == (54, 52)
    assert all(t % 101 != 0 for t in points if t)
    gradient = [
        sum(
            w[i] * prod(points[:j] + points[j + 1 :])
            for j, w in enumerate(weights)
        )
        for i in range(6)
    ]
    new = det(jac[:5] + [gradient])
    assert new == -minor * prod(t for t in points if t)
    assert new % 101
    print("Two Jacobians and the first-column minor passed.")


if __name__ == "__main__":
    main()
