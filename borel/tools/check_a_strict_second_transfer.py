"""Exact controls for the pin transfer in A_STRICT_SECOND_FINAL_PIN.md.

The proofs in the notes are uniform. These controls detect a transpose
or sign change, and check the pair specialization and summation formulas.
"""
from itertools import permutations
from math import prod

import sympy as s


def interpolation(points):
    """Start with actual jet evaluation columns, with letters indexing columns."""
    m = len(points)
    y = s.Matrix(points)
    E = s.Matrix(m, m, lambda i, j: y[j]**i)
    dE = s.Matrix(m, m, lambda i, j: i*y[j]**(i-1) if i else 0)
    B = E.inv()*dE
    R = [prod(y[i]-y[j] for j in range(m) if j != i) for i in range(m)]
    assert B*s.Matrix([1/v for v in R]) == s.zeros(m, 1)
    assert B.T*s.ones(m, 1) == s.zeros(m, 1)
    assert B**m == s.zeros(m)
    assert B**(m-1) != s.zeros(m)
    for i in range(m):
        assert B[i, i] == sum(1/(y[i]-y[j]) for j in range(m) if i != j)
    for i, j in permutations(range(m), 2):
        assert B[i, j] == R[j]/(R[i]*(y[j]-y[i]))
    for i, j, k in permutations(range(m), 3):
        assert B[i, j]*B[j, k]*B[k, i] == 1/(
            (y[j]-y[i])*(y[k]-y[j])*(y[i]-y[k]))
    if m == 2:
        a, tau = s.symbols("a tau")
        d = 1/(y[0]-y[1])
        C = s.diag(2*d+tau*a, -2*d-tau*a)-B
        assert s.expand(C.det() + tau*a*(tau*a+2*d)) == 0


def crossing():
    # Compute both leading products before identifying the affine factors.
    ri, rl, xi, xl, li, ll, lj, k, y, z = s.symbols(
        "R_i R_l X_ij X_lj lambda_i lambda_l lambda_j k y z")
    Ail = rl/(ri*(z-y))
    Ali = ri/(rl*(y-z))
    ri0, rl0 = 1/(ri*xi), 1/(rl*xl)
    total = Ail*xl*(-k*li*lj/xi)+Ali*xi*(-k*ll*lj/xl)
    wedge = ri0/(rl0*ll)-rl0/(ri0*li)
    assert s.cancel(total/(k*li*ll*lj)-wedge/(y-z)) == 0
    assert s.cancel((1/y-1/z)/(y-z)**2
                    -(1/y)*(1/y**2-1/(y*(y-z))-(1/y+1/z)/y)) == 0


def laplacian(m):
    # Use translated offsets with exactly zero reciprocal sum.
    y = [s.Integer(j*j+1) for j in range(1, m)]
    y.append(-1/sum(1/t for t in y))
    f = [1/t for t in y]
    d = [sum(1/(y[i]-y[j]) for j in range(m) if i != j) for i in range(m)]
    rates = [sum((f[i]-f[j])/(y[i]-y[j])**2
                 for j in range(m) if j != i)/f[i] for i in range(m)]
    assert all(u == 1/t**2-a/t for t, a, u in zip(y, d, rates))
    assert sum(t*t*u for t, u in zip(y, rates)) == m - m*(m-1)//2
    if m >= 3:
        assert len(set(rates)) > 1


if __name__ == "__main__":
    crossing()
    for m in range(2, 10):
        interpolation([(-1)**j*(2*j*j+3) for j in range(m)])
        laplacian(m)
    print("Pin transfer: evaluation columns, skew identity and Laplacian passed")
