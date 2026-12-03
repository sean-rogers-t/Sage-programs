"""Effective inverse-sheet permutations over a single prime, on the ordered Cartan."""

from sage.all import GF, PolynomialRing, is_prime


FIELD = GF(1009)
RING = PolynomialRing(FIELD, "u")
U = RING.gen()


def quartic(t, c, sign):
    return (U**2-4)*(t+sign*U)**2-c**2


def trace_polynomial(family, c):
    # For each t, form the norm of t-a-sum(x_i) over the quartic root choices.
    n = len(c)
    a = int(family == "B")
    sign = 1-2*a
    inner_points = [FIELD(j) for j in range(17)]
    values = []
    for index in range(4**n+1):
        t = FIELD(index)
        first = quartic(t, c[0], sign)
        second = quartic(t, c[1], sign)
        if n == 2:
            value = first.resultant(second(t-a-U))
        else:
            pair_sum = RING.lagrange_polynomial(
                [(v, first.resultant(second(v-U))) for v in inner_points])
            value = quartic(t, c[2], sign).resultant(pair_sum(t-a-U))
        values.append((t, value))
    polynomial = RING.lagrange_polynomial(values)
    if a == 0:
        assert all(polynomial[i] == 0 for i in range(1, polynomial.degree()+1, 2))
        polynomial = RING(polynomial.list()[::2])
    return polynomial.monic()


def cycle_data(family, target):
    polynomial = trace_polynomial(family, tuple(map(FIELD, target)))
    n = len(target)
    assert all(FIELD(c) != 0 for c in target)
    assert len({FIELD(c)**2 for c in target}) == n
    if family == "C":
        assert polynomial[0] != 0
    degree = (2**n*(2**n-n)) if family == "B" else 4**n//2
    assert polynomial.degree() == degree
    if not polynomial.is_squarefree():
        return None
    return sorted(f.degree() for f, _ in polynomial.factor())


def witnesses(family, n, targets):
    evidence = {}
    m = 2**n*(2**n-n) if family == "B" else 4**n//2
    for c in targets:
        degrees = cycle_data(family, c)
        if degrees is None:
            continue
        labels = ["odd" if (m-len(degrees)) % 2 else "even"]
        if any(m//2 < p <= m-3 and is_prime(p) for p in degrees):
            labels.append("prime cycle")
        for label in labels:
            if label not in evidence:
                evidence[label] = (c, degrees)
                print(f"{family}{n} {label}: {c}, {degrees}", flush=True)
        if len(evidence) == 3:
            return
    raise AssertionError("cycle witnesses missing")


if __name__ == "__main__":
    examples = {
        ("B", 2): [(246, 242), (336, 110), (318, 302)],
        ("B", 3): [(290, 405, 341), (466, 28, 140)],
        ("C", 3): [(222, 321, 84), (440, 371, 170), (364, 361, 262)],
    }
    for (family, n), targets in examples.items():
        witnesses(family, n, targets)
