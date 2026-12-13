"""Formal branch regression checks for SINGLE_FOLD_INDEPENDENT_REVIEW.md.

Run with sage -python. These exercise the correction formula, not the
uniformity theorem. The comparison computes the two branch germs
separately by implicit lifting, with no interpolation of potentials.
"""
from sage.all import QQ, CartanMatrix, PowerSeriesRing, vector, matrix, prod


def trial(typ, labels, depth):
    C = CartanMatrix(typ)
    r = len(labels)
    a = C.inverse() * vector(QQ, labels)
    A = sum(a)
    # Simple-root coefficient tuples of shifted Weyl deficits.
    p = vector(QQ, [b + 1 for b in labels])
    zero = (0,) * r
    terms = {zero: 1}
    queue = [zero]
    while queue:
        d = queue.pop()
        for i in range(r):
            t = list(d)
            t[i] += int((p - C * vector(d))[i])
            u = tuple(t)
            if u not in terms:
                queue.append(u)
                terms[u] = -terms[d]
            assert terms[u] == -terms[d]
    # Formal Weyl denominator reciprocal by positive root strings.
    roots = {tuple(int(i == j) for i in range(r)) for j in range(r)}
    queue = list(roots)
    while queue:
        d = queue.pop()
        for i, b in enumerate(C * vector(d)):
            if b < 0:
                u = list(d)
                u[i] -= int(b)
                u = tuple(u)
                if u not in roots:
                    roots.add(u)
                    queue.append(u)

    def truncated(h):
        f = {d: s for d, s in terms.items() if sum(d) < h and sum(d) <= depth}
        for root in roots:
            e = {}
            for d, b in f.items():
                while sum(d) <= depth:
                    e[d] = e.get(d, 0) + b
                    d = tuple(i + j for i, j in zip(d, root))
            f = {d: b for d, b in e.items() if b}
        return f

    # Choose a rational reciprocal direction. Normalize all targets by the
    # constant product R, which cancels even for nonintegral a_i.
    z = list(map(QQ, range(2, r + 1)))
    z.append(-a[-1] ** 2 / sum(a[i] ** 2 / z[i] for i in range(r - 1)))
    Y = [-z[i] + a[i] * z[0] / a[0] for i in range(1, r)]
    S = PowerSeriesRing(QQ, "t", default_prec=depth + 4)
    t = S.gen()

    def branch(h):
        f = truncated(h)
        rows = []
        for d, b in f.items():
            w = vector(QQ, d) - a
            rows.append((d, b * prod(x**i for x, i in zip(z, d)), w))

        def eq(V):
            L = prod(v ** (-b) for v, b in zip(V, a))
            weights = [
                (L * m * t ** sum(d) * prod(v**i for v, i in zip(V, d)), w)
                for d, m, w in rows
            ]
            # Direct full derivatives. Keep enough extra powers before dividing.
            G = [sum(-m * w[i] for m, w in weights) for i in range(r)]
            D = matrix(
                S,
                [
                    [sum(m * w[i] * w[j] for m, w in weights) for j in range(r)]
                    for i in range(r)
                ],
            )
            R0 = G[0] / a[0]
            eqs = [D.det() >> (r - 1)] + [
                ((G[i] - a[i] * R0) >> 1) - Y[i - 1] for i in range(1, r)
            ]
            return vector(S, eqs), (A - 1) * (1 - R0)

        V = [S(1).add_bigoh(depth + 4)] * r
        f0, d0 = eq(V)
        assert all(not e[0] for e in f0) and not d0[0]
        J = (
            matrix(
                QQ,
                [
                    [
                        b[1] - a0[1]
                        for b, a0 in zip(
                            eq([v + int(i == j) * t for i, v in enumerate(V)])[0], f0
                        )
                    ]
                    for j in range(r)
                ],
            )
            .transpose()
            .inverse()
        )
        for n in range(1, min(h, depth)):
            change = J * vector(QQ, [g[n] for g in eq(V)[0]])
            V = [v - t**n * c for v, c in zip(V, change)]
        e, b = eq(V)
        assert all(g.valuation() >= min(h, depth) for g in e)
        return b

    full = branch(depth + 1)
    for h in sorted(set(sum(d) for d in terms if 0 < sum(d) <= depth)):
        gap = branch(h) - full
        expected = -sum(
            c
            * prod(x**b for x, b in zip(z, d))
            * sum(i * j / k for i, j, k in zip(d, a, z))
            for d, c in terms.items()
            if sum(d) == h
        )
        assert gap.valuation() >= h - 1 and gap[h - 1] == expected, (
            typ,
            h,
            gap[h - 1],
            expected,
        )
        print(
            typ, labels, "height", h, "terms", sum(sum(d) == h for d in terms), "passed"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    trial("A3", (1, 2, 3), 6)
    trial("A3", (2, 2, 2), 6)
    trial("B3", (1, 1, 1), 6)
    trial("C3", (1, 1, 1), 6)
