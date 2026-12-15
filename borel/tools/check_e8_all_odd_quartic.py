"""E8_ALL_ODD_QUARTIC.md. Pure odd quartics on four coordinates.

Run under sage -python. Arithmetic over QQ in degree 16 (one exceptional
parameter) and over a residue field in all other degrees.
"""
from sage.all import QQ, GF, matrix, prod, PolynomialRing
from check_e8_all_competitor import VARS
from check_e8_all_quartic_review import gradient_norms, split


def project(l, K, W):
    """Set the last two coordinates to zero after dividing H by h."""
    out = []
    for p in split(l)[1]:
        assert all(c.denominator() == 1 for c in p.coefficients())
        data = {
            tuple(m[:4]) + (0,) * 3: K(v)
            for m, v in p.dict().items()
            if not m[4] and not m[5]
        }
        out.append(W(data))
    return out


def rank(B, K):
    data = [f.dict() for f in B]
    ms = sorted(set().union(*(set(d) for d in data)))
    return matrix(K, len(ms), len(B), lambda i, j: data[j].get(ms[i], 0)).rank()


def cells(F, A):
    """Coefficients in the geometric variables, with three parameters."""
    x, y, r = A.gens()
    z = {}
    for m, v in F.dict().items():
        key = tuple(m[:4])
        z[key] = z.get(key, 0) + v * x ** m[4] * y ** m[5] * r ** m[6]
    return z


def specialize(D, i, row, k, I, T):
    b = list(row)
    b.insert(i, 1)
    coeff = [T.base_ring().zero() for _ in range(k + 1)]
    for m, v in D.items():
        if m[i] <= k:
            coeff[m[i]] += prod(s**j for s, j in zip(b, m)) * v
    return T([I.reduce(q) for q in coeff])


def exclude(q, G, l, chart, dim, infinite, A):
    """Exclude nonconstant common divisors except the indicated degree-16 point."""
    q = cells(q, A)
    G = cells(G, A)
    x, y, r = A.gens()
    T = PolynomialRing(A, "u")
    total = 0
    for i in range(4):
        U = max(m[i] for m in q)
        if not U:
            continue
        eq = [
            v
            for D in [q, G]
            for m, v in D.items()
            if sum((j + 1) * m[j] for j in range(i + 1)) < i + 1
        ]
        if infinite:
            eq.append(r)
        if dim < 3:
            eq.append(y)
        if dim < 2:
            eq.append(x)
        I = A.ideal(eq)
        if l == 16 and infinite and i == 0 and chart == 0:
            # q is divisible by a only here. Handle the full J and psi
            # directly at that point, with no reduction mod p.
            assert not I.reduce(13 * x - 471)
            continue
        for k in range(U, 0, -1):
            if I.dimension() == -1:
                break
            top = [I.reduce(v) for m, v in q.items() if m[i] == k and I.reduce(v)]
            if not top:
                continue
            h = max(m[i] for m in G)
            pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
            J = I
            for row in pts:
                p = specialize(q, i, row, k, I, T)
                if p.degree() != k:
                    continue
                v = specialize(G, i, row, h, I, T)
                if not v:
                    continue
                # Pad the second polynomial to ambient degree h.
                ans = p.resultant(v) * p[k] ** (h - v.degree())
                if not ans:
                    continue
                pol = prod(t0 for t0, w in ans.factor())
                J = A.ideal(list(J.groebner_basis()) + [pol])
                if J.dimension() == -1 or all(not J.reduce(v0**12) for v0 in top):
                    total += 1
                    break
            else:
                raise AssertionError(
                    (l, chart, infinite, "abcd"[i], k, J.groebner_basis())
                )
            # Continue with the lower degree without retaining resultants.
            I = A.ideal(list(I.groebner_basis()) + top)
    return total


def solve(l):
    K = QQ if l == 16 else GF(32003)
    W = PolynomialRing(K, "a,b,c,d,x,y,r")
    a, b, c, d, x, y, r = W.gens()
    A = PolynomialRing(K, "x,y,r")
    F = project(l, K, W)
    assert 1 <= len(F) <= 3
    assert rank([p.subs({d: 0}) for p in F], K) == len(F)
    total = 0
    for j in range(len(F)):
        q = sum(z * f for z, f in zip([1, x, y], F[j:]))
        N, M = gradient_norms(q, [a, b, c, d])
        assert N and M
        for G, inf in [(N, True), (M + r * N**2, False)]:
            total += exclude(q, G, l, j, len(F) - j, inf, A)
    print("PASS", l, "basis", len(F), "resultant exclusions", total, flush=True)


def special():
    a, b, c, d, e, h = VARS
    J0, J1 = split(16)[1]
    J = J0 + QQ(471) / 13 * J1
    assert J.subs({a: 0, e: 0}) == 0 and J.subs({e: 0}) != 0
    N, _ = gradient_norms(J, VARS[:5])
    cross = sum(
        (5 - i) * g * J.derivative(z)
        for i, (g, z) in enumerate(zip([1, a, b, c, d], VARS[:5]))
    )
    psi = e * N + d * J**2 + 4 * e * J * cross
    assert J.gcd(N).is_constant()
    divisor = psi
    for z in VARS[:5]:
        divisor = divisor.gcd(psi.derivative(z))
    assert divisor.is_constant()
    print("PASS degree 16 special parameter gcds")


if __name__ == "__main__":
    for l in range(10, 40, 2):
        if split(l)[1]:
            solve(l)
    special()
