"""Exact sanity checks for the local cubic collision proofs, using SymPy."""

from math import comb

import sympy as sp


def symplectic_slice(coefficient):
    z, w, a11, a12, a22 = sp.symbols("z w a11 a12 a22")
    a = sp.Matrix([[a11, a12], [a12, a22]])
    b = sp.Matrix([[0, -w], [w, 0]])
    x = (b/2).row_join(a).col_join(sp.eye(2).row_join(b/2))
    original = list(x**3-z*x) + [sp.trace(x**2)-coefficient*z]
    variables = (a11,a12,a22,z,w)
    gb = sp.groebner(original,*variables, domain=sp.QQ)
    assert gb.reduce(w**3)[1] == 0 and gb.reduce(w**2)[1] != 0
    assert gb.reduce(z)[1] != 0 and gb.reduce(z**2)[1] == 0
    assert [poly.LM(order=gb.order).exponents for poly in gb.polys] == [
        (1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(0,0,0,1,0),(0,0,0,0,3)]
    return len(gb.polys)


def binomial_matrix(j,k,h):
    return sp.Matrix(k+1,k+1,lambda r,l:
                     comb(h,j+1+r-l) if 0 <= j+1+r-l <= h else 0)


if __name__ == "__main__":
    for coefficient in (-2,-4,-6,-12):
        symplectic_slice(coefficient)
    checked = 0
    for j in range(6):
        for k in range(6):
            for h in range(j+1,j+6):
                assert binomial_matrix(j,k,h).det()>0
                checked += 1
    print(f"Four symplectic slices have length three; {checked} binomial determinants positive.")

