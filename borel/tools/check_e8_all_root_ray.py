"""E8_ALL_ROOT_RAY.md. Reconstruct leading faces and the normal test from simple roots."""
from itertools import product
from sympy import Matrix, eye, zeros
from collections import Counter


def subsystem():
    A = 2 * eye(8)
    for i, j in [(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)]:
        A[i - 1, j - 1] = A[j - 1, i - 1] = -1
    # Coordinates of roots in the simple basis.
    S = [eye(8) - eye(8)[:, j] * A.row(j) for j in range(8)]
    roots = {tuple(eye(8)[:, 0])}
    seq = list(roots)
    for b in seq:
        for s in S:
            u = tuple(s * Matrix(b))
            if u not in roots:
                seq.append(u)
                roots.add(u)
    assert len(seq) == 240
    theta = Matrix(max(roots, key=sum))
    assert A * theta == eye(8)[:, 7]
    return A, theta, seq


def shape(R, A):
    if len(R) < 2:
        return "point"
    M = Matrix(R)
    if M.rank() == len(R):
        assert M * A * M.T == eye(len(R)) + Matrix.ones(len(R))
        return "simplex" + str(len(R))
    k = len(R) // 2
    assert len(R) == 2 * k
    center = M.T * Matrix.ones(len(R), 1) / len(R)
    D = M - Matrix.ones(len(R), 1) * center.T
    assert M.rank() == k + 1
    B = D * A * D.T
    assert {tuple(x) for x in D.tolist()} == {tuple(x) for x in (-D).tolist()}
    for i in range(len(R)):
        assert sorted(B.row(i)) == [-1] + [0] * (len(R) - 2) + [1]
    return "cross" + str(2 * k)


def check():
    A, theta, seq = subsystem()
    layer = [r for r in seq if r[7] == 1]
    assert len(layer) == 56
    for j in range(7):
        Z = [r for r in layer if not A.row(j).dot(Matrix(r))]
        Y = [r for r in layer if r not in Z]
        assert all(abs(A.row(j).dot(Matrix(r))) == 1 for r in Y)
        assert len(Y) == 24 and len(Z) == 32
        for V, d in ((Z, 6), (Y, 7)):
            M = Matrix.hstack(*(2 * Matrix(r) - theta for r in V))
            assert M.rank() == d and M * Matrix.ones(len(V), 1) == zeros(8, 1)
    print("E7 root/weight pairing ranks 6 and 7, all seven simple roots")
    first = Counter()
    for mask in product(range(2), repeat=7):
        if any(mask):
            R = [r for r in layer if all(not u or not v for u, v in zip(mask, r))]
            first[shape(R, A)] += 1
    print("First-root minimal faces", first)
    full = Counter()
    for mask in product(range(2), repeat=8):
        if not any(mask):
            continue
        R = [r for r in seq if all(not z or v == w for z, v, w in zip(mask, r, theta))]
        full[shape(R, A)] += 1
    print("Full dominant exposed faces", full)
    assert full["cross14"] == 1 and first["cross12"] == 1
    assert all(z.startswith("simplex") or z in ("point", "cross14") for z in full)
    assert all(z.startswith("simplex") or z in ("point", "cross12") for z in first)
    for k in (2, 3):
        for c in product((-1, 0, 1), repeat=k):
            if (k + 1) * sum(x * x for x in c) - sum(c) ** 2 == 2 * (k + 1):
                assert sum(c) == 0


if __name__ == "__main__":
    check()
