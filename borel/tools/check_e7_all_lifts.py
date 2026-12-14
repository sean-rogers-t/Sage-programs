"""Root-lattice checks for the E7 geometric and arithmetic lift audit.

Python only. Simple coroot coordinates are used on cocharacters of
the simply connected torus. Fundamental coweight coordinates are
used for the orbit enumeration.
"""

N = range(7)
I = tuple(tuple(int(i == j) for j in N) for i in N)
ADJ = set()
for a, b in ("13", "34", "45", "56", "67", "24"):
    i, j = int(a) - 1, int(b) - 1
    ADJ.update({(i, j), (j, i)})
C = tuple(tuple(2 * int(i == j) - int((i, j) in ADJ) for j in N) for i in N)


def mul(A, B):
    return tuple(tuple(sum(a * b for a, b in zip(r, c)) for c in zip(*B)) for r in A)


def matvec(A, v):
    return tuple(sum(a * b for a, b in zip(r, v)) for r in A)


def det(A):
    # Small exact matrices, cofactor expansion.
    if not A:
        return 1
    return sum(
        (-1) ** i * t * det([r[:i] + r[i + 1 :] for r in A[1:]])
        for i, t in enumerate(A[0])
        if t
    )


def twice_inverse():
    assert det(C) == 2
    B = tuple(
        tuple(
            (-1) ** (i + j)
            * det([r[:i] + r[i + 1 :] for h, r in enumerate(C) if h != j])
            for j in N
        )
        for i in N
    )
    assert mul(C, B) == tuple(tuple(2 * a for a in r) for r in I)
    assert [B[i][i] for i in N] == [4, 7, 12, 24, 15, 8, 3] and all(
        x > 0 for r in B for x in r
    )
    return B


def word(w):
    # Product s_i ... s_j acting on column cocharacters from the right.
    A = I
    for c in w:
        i = int(c) - 1
        R = tuple(tuple(I[j][k] - int(j == i) * C[i][k] for k in N) for j in N)
        A = mul(A, R)
    return A


def neg(A):
    return tuple(tuple(-t for t in r) for r in A)


def orbit(v):
    # s_i(v)=v-v_i alpha_i^vee in fundamental labels.
    queue = [v]
    seen = set(queue)
    for a in queue:
        for i in N:
            if a[i]:
                b = tuple(s - a[i] * r for s, r in zip(a, C[i]))
                if b not in seen:
                    seen.add(b)
                    queue.append(b)
    return seen


def congruence(A, v, sign, z):
    w = matvec(A, v)
    assert all((x - sign * y - 2 * t) % 4 == 0 for x, y, t in zip(w, v, z))


def test():
    B = twice_inverse()
    z = (0, 1, 0, 0, 1, 0, 1)
    assert matvec(C, z) == (0, 2, 0, -2, 2, -2, 2)
    assert tuple(c % 2 for c in B[6]) == z
    assert tuple(c % 2 for c in matvec(C, z)) == (0,) * 7
    assert word("1234567" * 9) == neg(I)
    # beta=omega_7-alpha_1 is odd and orthogonal to omega_1^vee.
    beta = tuple(b - a for a, b in zip(C[0], I[6]))
    assert sum(b * c for b, c in zip(beta, z)) % 2 == 1
    assert matvec(B, beta)[0] == 0
    sizes = []
    for i in N:
        O = orbit(I[i])
        sizes.append(len(O))
        assert tuple(-x for x in I[i]) in O
        if i == 0:
            for v in O:
                assert all(x % 2 == 0 for x in matvec(B, v))
    assert sizes == [126, 576, 2016, 10080, 4032, 756, 56]
    assert min(sizes) == 56 and all(x % 4 == 0 for x in sizes[1:])
    print("fundamental orbits", sizes, "odd character", beta)

    # Evaluating a coroot vector at i uses reduction modulo four.
    # Translation at the first test point, twisted inversion at the second.
    v = word("754365432456")
    w = neg(v)
    a = (0, 1, 1, 0, 0, 2, 0)
    for A, s, b, n in [(neg(I), 1, z, 128), (w, -1, a, 8)]:
        D = tuple(tuple(I[i][j] - A[i][j] for j in N) for i in N)
        assert det(D) == n
        congruence(A, b, s, z)
        assert any((x - y) % 4 for x, y in zip(matvec(A, b), b))
        print("witness", b, "sign", s, "det(1-w)", n)
    print("PASS E7 lifts")


if __name__ == "__main__":
    test()
