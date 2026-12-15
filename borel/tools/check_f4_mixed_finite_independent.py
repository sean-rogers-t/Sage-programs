"""Independent finite F4 exclusion via Freudenthal and Frobenius gcds.

From borel/ run sage -python tools/check_f4_mixed_finite_independent.py.
No data, alternants, character routines or factoring code from the first
finite computation are used. All multiplicities are computed over Z.
"""
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")

# Integral root coordinates, long squared length four.
I = tuple(range(4))
B = ((4, -2, 0, 0), (-2, 4, -2, 0),
     (0, -2, 2, -1), (0, 0, -1, 2))
OMEGA = ((2, 3, 4, 2), (3, 6, 8, 4),
         (2, 4, 6, 3), (1, 2, 3, 2))
IDENTITY = tuple(tuple(int(i == j) for j in I) for i in I)
ZERO = (0, 0, 0, 0)


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def weight(labels):
    return tuple(sum(labels[i] * OMEGA[i][j] for i in I) for j in I)


def add(x, y):
    return tuple(i+j for i, j in zip(x, y))


def sub(x, y):
    return tuple(i-j for i, j in zip(x, y))


def inner(x, y):
    return dot(x, tuple(dot(row, y) for row in B))


def labels(x):
    return tuple(2*dot(x, B[i]) // B[i][i] for i in I)


def dominant(x):
    x = list(x)
    while True:
        for i, d in enumerate(labels(x)):
            if d < 0:
                x[i] -= d
                break
        else:
            return tuple(x)


def orbit(x):
    reached = {x}
    work = [x]
    while work:
        y = work.pop()
        for i, d in enumerate(labels(y)):
            z = y[:i] + (y[i]-d,) + y[i+1:]
            if z not in reached:
                work.append(z)
                reached.add(z)
    return reached


assert tuple(map(labels, OMEGA)) == IDENTITY
ROOTS = orbit(IDENTITY[0]) | orbit(IDENTITY[3])
POS = tuple(sorted(b for b in ROOTS if min(b) >= 0))
SHORT = tuple(b for b in POS if inner(b, b) == 2)
RHO = weight((1, 1, 1, 1))
TWICE = (0, 0, 2, 2)
assert (len(ROOTS), len(POS), len(SHORT)) == (48, 24, 12)
assert tuple(map(sum, zip(*POS))) == add(RHO, RHO)
assert tuple(map(sum, zip(*SHORT))) == weight(TWICE)


def below(a, start=0):
    """All dominant weights at most a in the root order."""
    yield ZERO
    for i in range(start, 4):
        upper = sub(a, OMEGA[i])
        if min(upper) >= 0:
            for x in below(upper, i):
                yield add(x, OMEGA[i])


def freudenthal(d):
    a = weight(d)
    shift = add(a, RHO)
    norm = inner(shift, shift)
    mult = {a: 1}
    for x in sorted(below(a), key=sum, reverse=True):
        if x == a:
            continue
        assert x not in mult
        count = 0
        for root in POS:
            y = add(x, root)
            while min(sub(a, y)) >= 0:
                z = dominant(y)
                if min(sub(a, z)) >= 0:
                    count += 2*inner(y, root)*mult[z]
                y = add(y, root)
        rho_x = add(x, RHO)
        delta = norm - inner(rho_x, rho_x)
        assert delta > 0 and count > 0 and count % delta == 0
        mult[x] = count // delta
    m = {}
    for x, k in mult.items():
        for y in orbit(x):
            assert y not in m and min(sub(a, y)) >= 0
            m[y] = k
    assert sum(m.values()) * prod(inner(RHO, b) for b in POS) == prod(
        inner(shift, b) for b in POS)
    assert all(m[sub(ZERO, x)] == k for x, k in m.items())
    return m


def oriented(h, u, v, w):
    seq = (u, v, 0, w)
    return seq if h == 1 else seq[::-1]


def cases():
    """Enumerate by height at p, the outer node adjacent to i.

    2u + 3v + hw < 2P + 3I <= 17 implies
    u <= 6, v <= 4, w <= 11. Use the other end of the diagram
    for the second inequality. All labels here are ordinary.
    """
    out = {}
    for h, u, v, w in product((1, 2), range(1, 7), range(1, 5), range(12)):
        if w:
            P, D = 2*(u % 2), (h if v % 2 else 1)
        else:
            P, D = 2+2*(u % 2), (2*(h-1) if v % 2 else h+1)
        d = oriented(h, u, v, w)
        forced = TWICE if d[2] % 2 and d[3] % 2 else ZERO
        for p, i in product(range(P+1), range(D+1)):
            b = oriented(h, p, i, 0)
            if min(sub(b, forced)) < 0:
                continue
            diff = sub(weight(b), weight(d))
            assert diff[0 if h == 1 else 3] == 2*p + 3*i - 2*u - 3*v - h*w
            if min(diff[0], diff[3]) <= 0:
                continue
            valid = out.setdefault((d, forced), set())
            if b != forced:
                valid.add(sub(b, forced))
    return out


def spec(mu, costs, units):
    return dot(costs, mu), prod(c**e for c, e in zip(units, mu))


def evaluate(d, forced, multiplicity, costs, units):
    """Compute the specialized determinant in Z[t], before reduction."""
    from sage.all import PolynomialRing, ZZ, matrix
    R = PolynomialRing(ZZ, "t")
    t = R.gen()
    a = weight(d)
    size = 2*dot(costs, a) + 1
    moments = {(i, j): [0]*size for i in I for j in range(i+1)}
    for y, mult in multiplicity.items():
        k, b = spec(sub(a, y), costs, units)
        r = mult*b
        for (i, j), data in moments.items():
            data[k] += r*y[i]*y[j]
    M = matrix(R, [[R(moments[max(i,j), min(i,j)]) for i in I] for j in I])
    J = M.det()
    assert J
    if forced != ZERO:
        for beta in SHORT:
            k, b = spec(beta, costs, units)
            J, residue = J.quo_rem((1+b*t**k)**2)
            assert not residue
    return J


def possible_degrees(J, p, max_degree):
    """Frobenius gives the counts of factors of each relevant degree."""
    from sage.all import GF, PolynomialRing
    R = PolynomialRing(GF(p), "t")
    t = R.gen()
    f = R(J)
    assert f
    f = f.shift(-int(f.valuation())).monic()
    rem = t
    degrees = {0}
    for j in range(1, max_degree+1):
        if not f.degree():
            break
        irreducible_remainder = int(f.degree()) < 2*j
        if irreducible_remainder:
            sizes = [(int(f.degree()), 1)]
        else:
            sizes = []
            rem = pow(rem, p, f)
            while True:
                g = f.gcd(rem-t)
                if not g.degree():
                    break
                assert g.degree() % j == 0
                sizes.append((j, int(g.degree())//j))
                f, residue = f.quo_rem(g)
                assert not residue
                if not f.degree():
                    break
        for size, number in sizes:
            degrees = {x+i*size for x in degrees for i in range(number+1)
                       if x+i*size <= max_degree}
        if irreducible_remainder:
            break
    return degrees


def digits(d):
    return ''.join(map(str, d))


if __name__ == '__main__':
    batch = cases()
    assert len(batch) == 14 and sum(map(len, batch.values())) == 31
    assert [d for (d, _), c in batch.items() if not c] == [(1, 0, 1, 1)]
    samples = [
        (211, (2, 1, 1, 1), (3, -2, 7, 5)),
        (223, (1, 1, 2, 1), (5, -7, -3, 2)),
        (227, (1, 2, 1, 1), (-2, 5, 3, 7)),
        (229, (1, 1, 1, 2), (7, 3, -5, -2))]
    for (d, forced), candidates in sorted(batch.items()):
        m = freudenthal(d)
        print(digits(d), len(m), sum(m.values()), len(candidates), end=" ")
        for p, costs, units in samples:
            if not candidates:
                break
            assert p > max(weight(d)) and all(x % p for x in units)
            J = evaluate(d, forced, m, costs, units)
            required = {q: 2*dot(costs, weight(q)) for q in candidates}
            options = possible_degrees(J, p, max(required.values()))
            candidates = {q for q in candidates if required[q] in options}
            print((p, len(candidates)), end=" ")
        print(flush=True)
        assert not candidates, candidates
    print("All 31 extra vectors excluded by independent specializations.")
