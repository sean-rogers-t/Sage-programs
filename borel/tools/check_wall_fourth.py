"""Independent diagram and two-variable character tests, with Sage's Python."""

from sage.all import (
    GF,
    ZZ,
    QQ,
    RootSystem,
    PolynomialRing,
    matrix,
    vector,
    gcd,
    WeylCharacterRing,
)


def diagram():
    survivors = set()
    for r in (6, 7, 8):
        C = matrix(QQ, RootSystem(["E", r]).cartan_type().cartan_matrix())
        A = C.inverse()
        count = 0
        for mask in range(1, 2**r):
            active = {i for i in range(r) if mask & (1 << i)}
            inactive = set(range(r)) - active
            rays = []
            for i in active:
                S = {tuple(ZZ(i == j) for j in range(r))}
                todo = list(S)
                while todo:
                    z = vector(todo.pop())
                    for j in inactive:
                        v = vector(list(z))
                        v[j] -= C[j] * z
                        if tuple(v) not in S:
                            S.add(tuple(v))
                            todo.append(tuple(v))
                rays.append((i, S))
            M = matrix([u for _, s in rays for u in s])
            if M.nrows() != r or abs(M.det()) != 1:
                continue
            count += 1
            k = {i: len(s) for i, s in rays}
            nb = lambda i: [j for j in active if C[i, j] < 0]
            for b in active:
                if k[b] != 2 or len(nb(b)) != 1:
                    continue
                i = nb(b)[0]
                for n in range(5, r + sum(k[z] for z in nb(i)) + 2, 4):
                    for P in range(4, 2 * (5 * n + 13) + 1, 4):
                        d = vector([int(j in active) for j in range(r)])
                        d[i] = P - 1
                        d[b] = n - 1
                        if A[i] * d <= 5 * n + 13:
                            survivors.add((P, n, k[i]))
        assert count == {6: 12, 7: 17, 8: 22}[r]
    assert survivors == {(4, 5, 2), (4, 5, 3), (4, 9, 1), (4, 9, 2), (4, 9, 3)}
    print("Diagram bound", sorted(survivors))


def faces():
    R = PolynomialRing(ZZ, names="x,y")
    x, y = R.gens()
    A = WeylCharacterRing(["A", 2], style="coroots")
    for n, primes, degrees, edge in [
        (5, [13, 127], [7, 19], [4, 11]),
        (9, [17, 41], [11, 31], [8, 23]),
    ]:
        # Direct weight moments, with no use of the local Taylor formula.
        entries = [
            (w[1] + w[2], w[2], m)
            for w, m in A(3, n - 1).weight_multiplicities().items()
        ]
        # The A ambient realization can shift all three coordinates.
        lo = min(j for _, j, _ in entries)
        lx = min(i for i, _, _ in entries)
        entries = [(i - lx, j - lo, m) for i, j, m in entries]
        H = matrix(R, 3, 3)
        for i, j, m in entries:
            w = vector(R, [1, i, j]).column()
            H += m * x**i * y**j * w * w.transpose()
        f = H[0, 0]
        assert f * (1 - x) * (1 - y) * (1 - x * y) == 1 - x**4 - y**n + x ** (
            4 + n
        ) * y**n + x**4 * y ** (4 + n) - x ** (4 + n) * y ** (4 + n)
        G = R(H.det() / (x * y))
        for a, p, D, E, contact in zip([f, G], primes, degrees, edge, [n, n - 1]):
            assert a.degree(y) == D and a(0, y).degree(y) == E
            assert gcd([a.coefficient({y: j}) for j in range(D + 1)]) == 1
            assert not (a(x, 0) % (x**2 + 1)) and a.derivative(x)(x, 0) % (x**2 + 1)
            assert (
                min(j for j in range(D + 1) if a.coefficient({y: j}) % (x**2 + 1))
                == contact
            )
            t = PolynomialRing(GF(p), "t").gen()
            b = a(2, t)
            assert b.degree() == D and ZZ(D).is_prime()
            assert pow(t, p**D, b) == t and b.gcd(t**p - t).degree() == 0
            # Full bivariate factorization as a separate check.
            assert [(v.degree(y), e) for v, e in a.change_ring(QQ).factor()] == [(D, 1)]
        print("A2 row", n, "passed")


if __name__ == "__main__":
    diagram()
    faces()
