"""D5-D7 isolated fold and irreducible section certificates.

Run with sage -python. Set MS to an msolve executable for --regenerate.
Stored lists suffice for replay. No elimination output is trusted.
"""
import argparse, ast, json, os, subprocess, tempfile
from itertools import product
from pathlib import Path
from sage.all import GF, PolynomialRing, matrix, diagonal_matrix, vector, prod
from exceptional_inverse_witness import verify

prime = 32003
F = GF(prime)
data = {
    5: (
        (31507, 6519, 17671, 28710, 6402, 22212),
        (22485, 13922, 27576, 24246, 12664, 25892),
    ),
    6: (
        (23562, 6431, 12447, 15853, 7300, 17818, 4526),
        (22415, 26678, 24896, 24081, 12229, 29399, 18377),
    ),
    7: (
        (8115, 13040, 12812, 30044, 28556, 16271, 6759, 2641),
        (13647, 19336, 4945, 12939, 21331, 1584, 27596, 30632),
    ),
}


def geometry(n):
    V = matrix(F, [s for s in product([1, -1], repeat=n) if prod(s) == 1])

    def terms(point):
        *z, U = map(F, point)
        assert U and U**2 == prod(z)
        return vector(
            F, [prod(t for t, s in zip(z, v) if s == 1) / U for v in V.rows()]
        )

    R = PolynomialRing(F, "Y")
    Y = R.gen()
    weights = [int(v[0] == 1) + int(v[1] == 1) for v in V.rows()]
    mul = [a * Y**w for a, w in zip(terms(data[n][0]), weights)]
    H = V.change_ring(R).transpose() * diagonal_matrix(mul) * V.change_ring(R)
    J, rem = H.det().quo_rem(Y)
    assert not rem and J.degree() == 2 * n - 2 and J[0] and J.is_irreducible()
    val = terms(data[n][1])
    K = V.transpose() * diagonal_matrix(val) * V
    assert K.rank() == n - 1
    v = K.right_kernel().basis()[0]
    cubic = sum(a * b**3 for a, b in zip(val, V * v))
    target = V.transpose() * val
    assert cubic and all(target) and len(set(h**2 for h in target)) == n
    print(
        n,
        "section degree",
        J.degree(),
        "fold",
        v,
        "cubic",
        cubic,
        "target",
        target,
        flush=True,
    )
    return target


def equations(n, target):
    R = PolynomialRing(F, names=["z" + str(i + 1) for i in range(n)] + ["b", "v"])
    z = R.gens()[:n]
    b, v = R.gens()[n:]
    f = R((prod(1 + x for x in z) + prod(x - 1 for x in z)) / 2)
    eq = [2 * x * f.derivative(x) - f - b * h for x, h in zip(z, target)]
    eq.extend([b * b - prod(z), v * b - 1])
    return R, eq


def obtain(n, R, eq, regenerate):
    if not regenerate:
        return json.loads(
            (
                Path(__file__).resolve().parent
                / "spin_minuscule_witnesses"
                / ("d%d.json" % n)
            ).read_text()
        )
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        src, dst = work / "input.ms", work / "result.ms"
        src.write_text(
            ",".join(R.variable_names())
            + "\n"
            + str(prime)
            + "\n"
            + ",\n".join(map(str, eq))
            + "\n"
        )
        subprocess.run(
            [os.environ["MS"], "-f", str(src), "-o", str(dst), "-l", "2", "-t", "2"],
            check=True,
        )
        return ast.literal_eval(dst.read_text().strip().rstrip(":"))


def run(n, regenerate):
    R, eq = equations(n, geometry(n))
    f, bad, _ = verify(obtain(n, R, eq, regenerate), R, eq)
    print(n, "distinct", f.degree(), "singular entries", bad.degree(), flush=True)
    assert f.degree() - bad.degree() == (2 ** (n - 1) * (n * n - 3 * n - 2) + 4 * n) - (
        8 if n % 2 == 0 else 2
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    for n in (5, 6, 7):
        run(n, args.regenerate)
