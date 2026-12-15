"""Independent finite lattice checks for the E7 isogeny argument.

Elements of T[4] use simple coroot coordinates modulo four. The
angular torus is the quotient by the highest coroot, whose final
coefficient is one. Orbits use only simple reflections.
"""

from itertools import product

I = range(7)
EDGES = {(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)}
C = tuple(
    tuple(2 * int(i == j) - int(tuple(sorted((i, j))) in EDGES) for j in I) for i in I
)
THETA = (2, 2, 3, 4, 3, 2, 1)
ZETA = (2, 3, 4, 6, 5, 4, 3)
B = (0, 1, 0, 0, 1, 0, 1)
ZERO = (0,) * 7


def add(v, w, scalar=1):
    return tuple(a + scalar * b for a, b in zip(v, w))


def mod(v, n=2):
    return tuple(a % n for a in v)


def mat(v):
    return tuple(sum(a * b for a, b in zip(v, r)) for r in C)


def reflect(v, i):
    a = list(v)
    a[i] -= mat(v)[i]
    return tuple(a)


def orbit(v, generators, act):
    queue = [v]
    seen = {v}
    for a in queue:
        for i in generators:
            b = act(a, i)
            if b not in seen:
                seen.add(b)
                queue.append(b)
    return seen


def basis(v):
    return tuple(int(a == v) for a in I)


def test_origins():
    assert mat(THETA) == basis(0)
    assert mat(ZETA) == add(basis(6), basis(6))
    assert mod(ZETA) == B
    vectors = set(product([0, 1], repeat=7))
    solutions = {v for v in vectors if mod(mat(v)) == ZERO}
    assert solutions == {ZERO, B}
    image = {mod(add(mat(v), basis(6), e)) for v in vectors for e in [0, 1]}
    assert image == vectors
    for i in I:
        assert add(reflect(ZETA, i), ZETA, -1) == (
            add(ZERO, basis(6), -2) if i == 6 else ZERO
        )
    pending = vectors - {ZERO}
    sizes = []
    while pending:
        v = min(pending)
        O = orbit(v, I, lambda a, i: mod(reflect(a, i)))
        assert O <= pending
        pending -= O
        span = {ZERO}
        for a in O:
            span |= {mod(add(x, a)) for x in span}
        assert span == ({ZERO, B} if v == B else vectors)
        sizes.append((len(O), len(span)))
    print("mod 2 orbits and spans", sorted(sizes), "origin image", len(image))


def angular(v):
    return mod(add(v, THETA, -v[-1]), 4)


def displacement(a):
    y = angular(add(a, ZETA, -1))
    assert mod(y) == ZERO
    return tuple(c // 2 for c in y)


def test_angular():
    z = angular(add(B, B))
    assert z != ZERO
    labels = {
        v for v in product(range(4), repeat=7) if v[-1] == 0 and angular(add(v, v)) == z
    }
    assert len(labels) == 64
    pending = set(labels)
    sizes = []
    while pending:
        a = min(pending)
        O = orbit(a, range(1, 7), lambda v, i: angular(reflect(v, i)))
        assert O <= pending and len(O) % 4 == 0
        pending -= O
        total = ZERO
        for v in O:
            inverse = angular(add(ZERO, v, -1))
            assert inverse in O and inverse != v
            paired = mod(add(displacement(v), displacement(inverse)))
            assert add(paired, paired) == z
            total = mod(add(total, displacement(v)))
        assert total == ZERO
        sizes.append(len(O))
    print("D6 angular orbits", sorted(sizes), "each has zero translation")


if __name__ == "__main__":
    test_origins()
    test_angular()
    print("PASS E7 isogenies review")
