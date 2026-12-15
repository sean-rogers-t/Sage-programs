"""Independent exact tests of reciprocal-Jacobian transfer, with SageMath."""
from collections import defaultdict
from itertools import product
from sage.all import CartanMatrix, QQ, ZZ, WeylCharacterRing, matrix, vector


def layer(ct, labels, odd, test_node=None):
    """Use actual weight multiplicities, with no edge-orbit reduction."""
    assert odd > 0 and odd % 2
    w = WeylCharacterRing(ct, style="coroots")
    lam = sum(k * w.fundamental_weights()[i] for i, k in enumerate(labels, 1))
    roots = w.simple_roots()
    cartan = matrix(QQ, CartanMatrix(ct))
    cinv = cartan.inverse()
    active = [i for i, k in enumerate(labels) if k]
    r = len(labels)

    def coordinates(weight):
        # All test systems are simply laced. Coroot pairings automatically
        # remove any type A common central direction in Sage's ambient model.
        return cinv * vector(QQ, [weight.scalar(roots[i + 1]) for i in range(r)])

    a = coordinates(lam)
    assert cartan * a == vector(labels)
    target = vector(ZZ, odd * a)
    n = sum(target[i] for i in active)
    if test_node is not None:
        assert len(active) == 1
        levi = [i for i in range(r) if i not in active]
        pos = levi.index(test_node - 1)
        v = cartan[levi, levi].inverse()[pos] * cartan[levi, :]
    else:
        assert len(active) >= 2
        v = vector(QQ, [int(i in active) for i in range(r)])
        v[active[-1]] -= v.dot_product(a) / a[active[-1]]
    assert not v.dot_product(a)

    terms = []
    values = set()
    for weight, mult in w(lam).weight_multiplicities().items():
        d = vector(ZZ, a - coordinates(weight))
        if sum(d[i] for i in active) == 1:
            assert min(d) >= 0 and v.dot_product(d)
            values.add(v.dot_product(d))
            terms.append((tuple(d), mult * v.dot_product(d)))
    if test_node is not None:
        assert len(values) == 2

    # Multiply with exact rational coefficients and actual signs. Truncation
    # at the target is legitimate because all differences are nonnegative.
    coeff = {(0,) * r: QQ.one()}
    for _ in range(n):
        result = defaultdict(QQ.zero)
        for old, c in coeff.items():
            for d, b in terms:
                new = tuple(x + y for x, y in zip(old, d))
                if all(x <= y for x, y in zip(new, target)):
                    result[new] += c * b
        coeff = result
    moment = coeff[tuple(target)]
    assert moment != 0
    print(ct, labels, "layer", len(terms), "power", n, "level +1 moment", moment)


def vector_projector(r):
    """Independent quadratics have inverse sheets indexed by sign choices."""
    # For each coordinate solve t-1/t=h by prescribing one rational t.
    roots = [(QQ(k), -1 / QQ(k)) for k in range(2, r + 2)]
    sheets = list(product(range(2), repeat=r))
    a = []
    for s in sheets:
        j = QQ.one()
        for i, bit in enumerate(s):
            t = roots[i][bit]
            j *= t + 1 / t
        a.append(1 / j)
    # Orbitals are differences in the binary translation group.
    c = [x / a[0] for x in a]
    assert all(v in (-1, 1) for v in c)
    d = QQ(len(a)) / sum(v**2 for v in c)
    assert d == 1
    p = matrix(QQ, [[d / len(a) * c[i ^ j] for j in range(len(a))]
                    for i in range(len(a))])
    assert p == p.transpose() == p**2 and p * vector(a) == vector(a)
    assert p.rank() == d
    print("independent quadratics rank", r, "projector verified")


if __name__ == "__main__":
    layer("A4", (0, 1, 0, 0), 5, 1)
    layer("D5", (0, 0, 0, 0, 4), 1, 1)
    layer("E6", (1, 0, 0, 0, 0, 0), 3, 6)
    layer("E6", (0, 0, 1, 0, 0, 0), 3, 1)
    layer("A4", (1, 0, 0, 2), 5)
    vector_projector(4)
