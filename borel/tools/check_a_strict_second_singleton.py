"""Controls for the skew error, spectator argument and singleton exclusions.

Check by exact algebra. No classification relies on a finite cutoff.
"""
from itertools import product

import sympy as s


def skew(m):
    # Start with an actual evaluation matrix and differentiate the basis.
    letters = [s.Integer(2*i+1) for i in range(m)]
    exponents = [i**2+i for i in range(m)]
    F = s.diag(*[(-1)**i*(3*i+1) for i in range(m)])
    E = s.Matrix(m, m, lambda i, j: letters[j]**exponents[i])
    H = s.diag(*exponents)
    B = E.inv()*H*E
    dE = H*E*F
    dB = E.inv()*(H*dE-dE*B)
    R = B*(B*F-F*B)
    assert dB == R
    W = B.multiply_elementwise(R.T)
    # Before passing to the residue the symmetric error is a pair derivative.
    assert W+W.T == dB.multiply_elementwise(B.T)+B.multiply_elementwise(dB.T)
    one = s.ones(m, 1)
    for t in (1, 2):
        expected = s.Matrix((B**3*F**t-B**2*F**t*B).diagonal().T)
        if t == 1:
            assert expected == W*one
        else:
            assert expected == 2*W*F*one + (F*(W+W.T)-(W+W.T)*F)*one
    # Full determinant check of the weighted identity at the origin.
    for i in range(m):
        column = H*E[:, i]
        delta = E.copy()
        delta[:, i] = column
        top = 0
        for j in range(m):
            base = E.copy()
            base[:, j] = H**2*E[:, j]
            move = base.copy()
            move[:, i] = H*base[:, i]
            top += F[j,j]*(move.det()*E.det()-base.det()*delta.det())
        assert top/E.det()**2 == (W*one)[i]


def orientation():
    # Compare the two ways to replace the spectator via alternating cycles.
    B = s.Matrix(4, 4, s.symbols('e0:16'))
    def P(i, j):
        return B[i,j]*B[j,i]
    def V(i, j, k):
        return B[i,j]*B[j,k]*B[k,i]
    for i, x in [(0,1), (1,0)]:
        h, g = 2, 3
        assert V(h,i,x)*V(h,x,i) == P(i,h)*P(i,x)*P(x,h)
        ratio = s.cancel(V(h,i,x)*P(x,g)/(V(g,i,x)*P(x,h)))
        assert s.cancel(ratio-V(x,h,g)*P(i,h)/(V(i,h,g)*P(x,h))) == 0
        assert s.cancel(ratio-V(i,g,h)*P(x,g)/(V(x,g,h)*P(i,g))) == 0
    checked = 0
    for d, e, f in product(range(1,14), repeat=3):
        if [d,e,f].count(max(d,e,f)) < 2:
            continue
        # A two-step path of unit entries has one orientation cheaper
        # than its reverse. Every orientation must cost at least min(T,s).
        T = 2*max(d,e,f)+1
        assert 2*f < min(T, 2*d+2*e, d+e+f)
        checked += 1
    return checked


def sum_rule(m):
    # Compare the trace prescription with the actual dot product
    # of the pairwise pin Laplacians. The singleton mass is positive.
    k, a, z = s.symbols('k a z')
    d = s.symbols('d0:'+str(m))
    q = s.symbols('q0:'+str(m))
    S = z + 2*sum(v*v for v in q)
    energy = sum(4*t*t*v*v for t,v in zip(d,q))
    # Residuals of (3), the two trace constraints, and their consequence.
    pin = [((3*a*S+8*t*t)*v+2*k*t*S) for t,v in zip(d,q)]
    scalar = 3*a*S**2-k*k*S**2+4*energy
    trace = k*S+4*sum(t*v for t,v in zip(d,q))
    assert s.expand(scalar + k*S*trace -
                    2*sum(v*p for v,p in zip(q,pin))-3*a*z*S) == 0


if __name__ == "__main__":
    checked = orientation()
    for count in range(2, 7):
        skew(count)
    for count in range(1, 11):
        sum_rule(count)
    print("Skew and determinant controls, %d order triples, spectator and trace identities passed" % checked)
