"""Run with sage -python. Checks for TRANSVERSE_STRETCH_DEGREES.md."""


def ramification():
    # Work over effective inverse simple roots and invert their product.
    from sage.all import GF, PolynomialRing, prod, matrix

    K = GF(65537)
    R = PolynomialRing(K, names="x,y,z,t")
    x, y, z, t = R.gens()
    den = x**3 * y**3 * z**2
    f = prod(1 + e for e in [x, y, z, x * y, y * z, x * y * z]) * (
        1 + x**2 + (x * y) ** 2 + (x * y * z) ** 2
    )

    def d(F):
        return [a * F.derivative(a) - m * F for a, m in zip([x, y, z], [3, 3, 2])]

    g = d(f)
    J = matrix([d(v) for v in g]).det()
    lines = [(101, 217, 1337, 541), (507, 1361, 91, 811)]
    eq = [sum(a * b for a, b in zip(row, g + [den])) for row in lines] + [
        J,
        t * x * y * z - 1,
    ]
    I = R.ideal(eq)
    assert I.vector_space_dimension() == 756
    J2 = matrix([[p.derivative(a) for a in R.gens()] for p in eq]).det()
    assert (I + R.ideal(J2)).is_one()
    print("Actual A3 logarithmic Jacobian, 756 simple intersections mod 65537")


def repeated():
    # Direct characteristic-zero singular ideal, independent of recurrence.
    from itertools import combinations, combinations_with_replacement
    from sage.all import PolynomialRing, QQ, prod

    count = 0
    for sizes in [(3,), (1, 1), (1, 3), (1, 1, 1), (2, 1, 3), (1, 2, 1, 1)]:
        r = len(sizes)
        R = PolynomialRing(QQ, names=list("xyzw"[:r]) + ["t"])
        x = R.gens()[:-1]
        t = R.gens()[-1]
        letters = [a for a, m in zip(x, sizes) for _ in range(m)]
        for j in range(1, 1 + len(letters)):
            for choose in [combinations, combinations_with_replacement]:
                F = sum(prod(sub) for sub in choose(letters, j))
                assert R.ideal(
                    [F] + [F.derivative(a) for a in x] + [t * prod(x) - 1]
                ).is_one()
                count += 1
    print(count, "repeated-letter singular ideals are unit ideals over QQ")


if __name__ == "__main__":
    repeated()
    ramification()
