"""Independent replay of the spin monodromy inputs. Run with sage -python.

Uses the three submitted lists as data only. No project modules, eliminator,
polynomial-system Jacobian or precomputed target values are used for replay.
"""
from itertools import product
from math import comb, factorial
from pathlib import Path
import json

from sage.all import CartanMatrix, GF, PolynomialRing, QQ, matrix, vector, prod


K = GF(32003)
R = PolynomialRing(K, "x")
X = R.gen()
ROWS = {
    5: (
        [31507, 6519, 17671, 28710, 6402, 22212],
        [22485, 13922, 27576, 24246, 12664, 25892],
    ),
    6: (
        [23562, 6431, 12447, 15853, 7300, 17818, 4526],
        [22415, 26678, 24896, 24081, 12229, 29399, 18377],
    ),
    7: (
        [8115, 13040, 12812, 30044, 28556, 16271, 6759, 2641],
        [13647, 19336, 4945, 12939, 21331, 1584, 27596, 30632],
    ),
}


def via_products(z, U):
    """h and its twice-logarithmic derivative on U^2=prod(z). No division by z +/- 1."""
    assert U**2 == prod(z)
    n = len(z)

    def parity(toggle):
        return sum(
            prod(a + (d * (-1 if i in toggle else 1)) for i, a in enumerate(z))
            for d in [1, -1]
        ) / (2 * U)

    ring = U.parent()
    h = [parity({i}) for i in range(n)]
    H = matrix(ring, n, lambda i, j: parity({i} ^ {j}))
    return h, H


def check_section(n, row):
    # Interpolate the Laurent determinant after clearing its proved minimum.
    *z, U = map(K, row)
    pairs = []
    for y in map(K, range(1, 2*n)):
        _, H = via_products([y*z[0], y*z[1]] + z[2:], y*U)
        pairs.append((y, y**(n-1)*H.det()))
    f = R.lagrange_polynomial(pairs).monic()
    m = 2*n-2
    assert f.degree() == m and f[0]
    # Any proper factor has a prime factor of degree <= m/2.
    a = X
    for _ in range(m//2):
        a = pow(a, K.order(), f)
        assert f.gcd(a-X) == 1
    print("D%d irreducible section, monic low-to-high" % n, list(map(int, f)))


def check_fold(n, row):
    *z, U = map(K, row)
    h, H = via_products(z, U)
    assert all(h) and len({a*a for a in h}) == n and H.rank() == n-1
    v = H.right_kernel().basis()[0]
    # First-order perturbation in a kernel direction on the Spin torus.
    A = R.quotient(X*X, "t")
    t = A.gen()
    dh, dH = via_products(
        [a*(1+2*t*b) for a, b in zip(z, v)], U*(1+t*sum(v))
    )
    assert dh == list(map(A, h))
    # Division-free determinant via the multilinear first variation.
    delta = dH.apply_map(lambda a: a.lift()[1], R=K)
    derivative = K.zero()
    for i in range(n):
        M = H.copy() if hasattr(H, "copy") else matrix(K, H)
        M.set_row(i, delta.row(i))
        derivative += M.det()
    assert derivative
    if n % 2 == 0:
        # Distinct translates on the submitted fiber, including all folds.
        orbit = {
            tuple(((-1)**j * a**((-1)**k)) for a in z)
            + ((-1)**k * U**((-1)**k),)
            for j, k in product(range(2), repeat=2)
        }
        assert len(orbit) == 4
        for point in orbit:
            assert via_products(point[:-1], point[-1])[0] == h
    print("D%d target" % n, h, "kernel determinant derivative", derivative)
    return h


def det_mod(H, f):
    # Newton traces over the univariate residue algebra.
    n = len(H)
    M = H
    traces = []
    e = [R.one()]
    for k in range(1, n+1):
        traces.append(sum(M[i][i] for i in range(n)) % f)
        v = sum((-1)**j * t * e[k-j-1] for j, t in enumerate(traces))
        e.append((v * (K(k)**(-1))) % f)
        if k != n:
            cols = list(zip(*H))
            M = [[sum(a*b for a, b in zip(row, col)) % f for col in cols] for row in M]
    return e[-1]


def check_list(n, target):
    path = Path(__file__).parent / "spin_minuscule_witnesses" / ("d%d.json" % n)
    raw = json.loads(path.read_text())[1]
    assert raw[3] == ["z%d" % (i+1) for i in range(n)] + ["b", "v", "A"]
    eliminant, denominator, nums = raw[-1][-1]
    f = R(eliminant[1])
    assert f.gcd(f.derivative()) == 1
    den = R(denominator[1])
    deninv = den.xgcd(f)[1] % f
    assert (den*deninv) % f == 1
    *z, U, invU = [(-R(entry[0][1])*deninv) % f for entry in nums]
    assert len(z) == n and (U*invU) % f == 1 and (prod(z)-U**2) % f == 0
    # Every parameter is a known linear combination of z,U and 1/U.
    assert len(raw[4]) == n+3 and K(raw[4][-1])
    assert sum(a*b for a, b in zip(raw[4], z+[U, invU, X])) % f == 0

    # Evaluate the individual weights, not the product equations used to
    # generate the list. The Hessian lives on a smooth torus in odd prime.
    h = [R.zero() for i in z]
    H = [[R.zero() for i in z] for j in z]
    for s in product((-1, 1), repeat=n):
        if prod(s) == -1:
            continue
        m = (invU*prod(a for a, b in zip(z, s) if b == 1)) % f
        for i in range(n):
            h[i] += s[i]*m
            for j in range(n):
                H[i][j] += s[i]*s[j]*m
    assert h == list(map(R, target))
    critical = det_mod(H, f).gcd(f)
    simple = f.degree()-critical.degree()
    folds = 4 if n % 2 == 0 else 1
    # Recompute the degree from the deformation stratum sum, without its simplification.
    facet = sum(
        comb(n-1, k)*comb(n-1-k, l)*factorial(n-1-k-l)*(k-1)*(l-1)
        for k in range(2, n-2) for l in range(2, n-k)
    )
    degree = 2*factorial(n)-2**n-2*n*facet
    assert simple + 2*folds == degree
    print("D%d simple residues %d, separate folded length %d, total %d" %
          (n, simple, 2*folds, degree), flush=True)


def symbolic():
    T = PolynomialRing(QQ, names="p,F,L,n,x").fraction_field()
    p, F, L, n, x = T.gens()
    # The rank-two Gram correction uses sum_i x_i^j / ((1-x_i)(x_i-p)).
    coeffs = [(1,1,0), (1,p,0), (1,p*p,p-1)]
    for j, (a,b,c) in enumerate(coeffs):
        assert (1-p)*x**j / ((1-x)*(x-p)) == a/(1-x)+b/(x-p)+c
    S0, S1, S2 = [(a*F+b*L+c*n)/(1-p) for a,b,c in coeffs]
    H = (1-p)*((1+S2)*(1+p*S0)-p*S1*S1)
    h00, h10, h01, h11 = (1-n)*(1-p), 1-(n-1)*p, p*(p-n+1), p*(1-p)
    assert H == h00 + h10*F + h01*L + h11*F*L
    assert h00*h11 - h10*h01 == -p*p*(n-2)**2
    jets = matrix(T, [[1,j,p**j,j*p**(j-1)] for j in range(1,5)])
    assert jets.det() == p**2*(p-1)**4
    print("Rank-two determinant, mixed coefficient, and jet independence verified.")


def cartan_checks():
    # Sample the four infinite series and exhaust the exceptional diagrams.
    # Sage rows are simple coroots. The general argument reads off the diagrams.
    types = [(a,n) for a in "ABCD" for n in range(2 if a != "D" else 4,12)]
    types.extend([("E",6), ("E",7), ("E",8), ("F",4), ("G",2)])
    for a,n in types:
        even = [i for i,row in enumerate(CartanMatrix([a,n]).rows()) if all(v%2==0 for v in row)]
        assert even == ([n-1] if a == "B" else [0] if (a,n)==("C",2) else [])
    print("Cartan check found only the short B reflection, including C2=B2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    symbolic()
    cartan_checks()
    for n, (section, fold) in ROWS.items():
        check_section(n, section)
        target = check_fold(n, fold)
        check_list(n, target)
