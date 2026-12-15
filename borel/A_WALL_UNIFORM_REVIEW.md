# Audit of the two real Schur jet tests

These project deductions are checks on [the Schur proof](A_WALL_JET.md)
and [the positive-scale argument](A_WALL_SCALE.md).
They concern the log derivatives in the diagonal letters
of an irreducible type A character. No assumption about the
signs of the individual real letters is needed. On a real
effective torus one works with real ratios, removing the
common scalar by homogeneity.

## 1. The unscaled character

**Consequence.** Suppose a Schur polynomial at a tuple of
nonzero real letters has nonzero value. The Hessian and
the third derivative tensor of its logarithm in log
coordinates can vanish together only for a determinant
power. Conversely those powers have affine formal
logarithm. This includes restrictions to sum-zero spatial
directions since higher log derivatives vanish whenever
one direction is the diagonal. Only local formal ratios
are used for the logarithm at negative values.

Here is a verification of the obstruction with a sum of
nonnegative terms. Use the notation of §8 of the Schur proof.
The nodes are the distinct values with positive multiplicities
\(m_i\), \(l=\sum m_i\). Extend \(v_{ij}\) by zero on
the diagonal. Define
\[
 E=\sum_{i,j}m_i m_j\big(v_{ij}+u_i-\bar u\big)^2,\qquad
 J=\sum_{\{i,j,k\}\ {\rm negative}}m_i m_j m_k(m_i+m_j+m_k).
\]
Then the weighted sign equations (5) force
\[
                 3l(T-V)=E+D+8N_2+2J .                         \tag{1}
\]
Thus if even one triple is negative the inequality is
**strictly** in the wrong direction for (6).
If none is negative then \(V=T=0\) and the strict
spectral increase in (6) still gives the contradiction.

To verify (1), the weighted column sums of \(v\) are
zero by antisymmetry. Thus its weighted row means are
\(\bar u-u_i\), giving \(E=Q-lV\).
The identity \(lT=2J+4N_2+8N_4\) counts whether the
extra index belongs to the triple. Substitute these in
(14) of that proof to get (1).

For the potentially delicate identity (14) the terms
with a fourth index can be checked without assuming the
existence of any Schur evaluation with those signs.
Subtract the oriented triangle sums of \(A\) in §8 there
even before setting them to zero. For two negative faces
\(123,124\) write
\[
    a=r_{12},\quad p=r_{13},\quad q=r_{23},
    \quad r=r_{14},\quad s=r_{24},\quad f=r_{34}.
\]
The four products from the complementary edge sets give
\[
 (a+q)(r-f)+(a+s)(p+f)+(-a+p)(s-f)+(-a+r)(q+f).
\]
Subtract \((a+q-p)(r-s)+(a+s-r)(p-q)\).
Cancellation leaves
\(2pr+2qs-(p-r+q-s)f\). The two cyclic identities
\(pr-(p-r)f=1,\ qs-(q-s)f=1\) reduce this to
\(2+pr+qs\). For four negative faces each complementary
edge term and each fourth-index curl is zero. In the
square sum \(Q/2\) each omitted index contributes one,
giving the subtraction of four. With three indices,
the coefficient of the extra multiplicity \(m_k\) on
a negative triple after removing its weight is
\(1-bc+(a+b+c)(b+c)=b^2+c^2\). Here \(a,b,c\)
are the three cyclic \(r\)'s. These are precisely the
terms in \(D\). See also [the polynomial verification](tools/check_a_wall_jet_identity.py).

The limiting step matters as much as the graph expansion.
For a triple with two letters approaching the same node,
the perturbed reference triangle has a simple pole.
The two orientation ratios have difference \(O(\eta^2)\)
by the third derivative, product \(1+O(\eta^2)\) by
the pair estimates and initial value one by column
replacement. Thus neither leaves a constant error
after multiplication by the pole. In the trace term the
difference of the two first derivatives is \(O(\eta^2)\)
or better, so the simple pole of the reference row
also disappears. This verifies the use of whole positive
multiplicities in (5) and (6) of the Schur proof.
The common gradient obstruction applies directly in
[the equal-height comparison](A_WALL_EQUAL.md).

## 2. A finite derivative version at the last scale

Here is a useful strengthening of §6 of the scale note.
Take a fixed type A character on sum-zero spatial
coordinates and use real ratios. Multiply the character
by a scalar independent of the spatial variable \(X\).
Let \(h(X)\) be the resulting value at
\(s\exp(\epsilon^p X)\), where \(p>0\) and \(s\) is a
Puiseux point with
\[
                 \nu(s_i/s_j-1)\le p\qquad(i\ne j).
\]
Extend the function by projecting the spatial variable
onto the sum-zero subspace. Suppose **only** that
\(\epsilon^{2p}h(0)=o(1)\) and the spatial derivatives
of orders one through three are integral with residues
\(w,\alpha w^2,\beta w^3\), respectively, \(w\ne0\).
Then the estimate (6) of the scale note and its Laplacian
identity still hold. No bound on higher coefficients or
integrality of \(h(0)\) itself is required.

Indeed, put \(s'_i=s_i\exp(\epsilon^p X_i)\) and use the
centered Weyl numerator and denominator. Each is a sum
of exponentials with one squared exponent length, so
applying the ordinary Laplacian to their quotient by
the product rule gives
\[
 \Delta h+\sum_{i<j}\epsilon^p\frac{s'_i+s'_j}{s'_i-s'_j}
                      (\partial_i-\partial_j)h
      =\epsilon^{2p}c h .
\]
Here \(c=\|\mu+\rho\|^2-\|\rho\|^2\) for highest weight
\(\mu\) and Weyl vector \(\rho\). Each drift coefficient
and its first derivatives are integral at zero. Indeed
only the pairs of order exactly \(p\) contribute to
their reductions. They form clusters with distinct
offsets \(x_i\) and give \(2/(x_i-x_j)\) and the
directional derivatives \(-2(c_i-c_j)/(x_i-x_j)^2\)
along a direction with entries \(c_i\). The right side
and its first derivative both have zero residue by
hypothesis. Reducing the equation and its derivative
therefore gives
\[
 \alpha\|w\|^2=-2\sum_I\frac{w_i-w_j}{x_i-x_j},\qquad
 (\beta-\alpha^2)\|w\|^2 w=2L_I w ,
\]
where \(I\) consists of these pairs and \(L_I\) has
edge weights \((x_i-x_j)^{-2}\). Testing against \(w\)
and applying Cauchy–Schwarz proves the inequality.
This proof does not apply to a smaller scale exponent
than some root contact without additional integrality.
The common jet in [the strict guide](A_STRICT_SECOND_GUIDE.md),
§4, has the required third tensor only **after** the
extra covector is proved proportional to the gradient.
