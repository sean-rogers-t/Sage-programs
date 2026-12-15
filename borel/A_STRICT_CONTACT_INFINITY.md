# Necessary directions at infinity in the primary slice

This note complements the
[moving-family differential](A_STRICT_ALTERNATE.md). We give a
project deduction for its regime of harmonic polynomial gradients,
in particular when \(c>1+2p\) there. The argument works over the
algebraic closure of the angular function field. Real coefficients
refer to the initial real closure, not to an assumption that
directions at infinity are real.

## The reciprocal-coordinate equations

Use \(\lambda=\sum_{i=1}^r a_i\alpha_i\), \(A=\sum a_i\) as
in that note. For a transverse output \(P\) take its representative
in \(K=\lambda^\perp\) and write
\[
                 P=\sum_i a_i p_i\alpha_i .
\]
Equivalently the \(p_i\) may be translated simultaneously.
Let \(S\) be its critical hypersurface from the moving-family
argument, in \(k+1\) spatial variables. All \(p_i\) are real
polynomials and every nonconstant \(p_i-p_j\) has squarefree
top form. The latter holds for any real linear combination of
harmonic components, also after invertible linear changes
of variables. In the clean cycle setting one can work directly
on the effective Euclidean space, using its projected gradient.

Write \(b_i=\alpha_i(v)\) in projective normalization. By
\(P=dR(v)\) modulo \(\lambda\) on \(S\), with
\(R=C\prod_i b_i^{a_i/A}\) on the relevant sheet, there is a
common scalar \(T\) such that, in the function field of \(S\),
\[
  W_i=p_i+T=\frac{R}{A b_i},\qquad
  \prod_i W_i^{a_i}=\text{constant}\ne0,\qquad
  \sum_i\frac{a_i}{W_i}=0,\qquad
  \sum_i\frac{a_i\,d_X p_i}{W_i}=0 .                     \tag{1}
\]
The last equation holds in the **ambient spatial cotangent
space**, by the actual criticality before passing to this
field. The \(W_i\) are rational, since the general point of the
target recovers its projective normal and \(R=v\cdot P\).
In particular no \(W_i\) has a zero or pole above the affine
part of \(S\). A pole of \(T\) there would give a simultaneous
pole of all \(W_i\), contradicting the product. Regularity and
the product then give the assertion on the normalization.

## An integrality test at every generic infinity component

Let \(D\) be an irreducible component of the intersection
of the projective closure of \(S\) with the hyperplane at
infinity. Use any branch over its generic point, and
normalize its valuation to give the infinity parameter \(z\)
order one, allowing rational orders. The following hold
provided some \(p_i-p_j\) has a pole on that branch.

* All orders of \(W_i\) are integers in this normalization.
  Their maximum \(\rho\) is a positive integer.
* For \(J=\{i:\nu W_i=\rho\}\) we have \(|J|\ge2\).
  For each pair \(i,j\in J\), the polynomial \(p_i-p_j\)
  is nonconstant and its top form vanishes on \(D\) with
  multiplicity exactly one.
* The degree of \(D\) is strictly less than \(d=\deg P\).
  The leading map \(P_d\) has
  at least three equal weighted coordinates on \(D\).
  All such directions are confined to a union of fixed
  linear flats. The projected codimension of those flats
  must be checked in the actual variation space.

### Proof

Write \(\rho=\max\nu W_i\). The product and the pole assumption
give \(\rho>0\), and the reciprocal sum gives at least two
indices attaining it. For \(i,j\in J\), \(p_i-p_j=W_i-W_j\)
has positive order. It cannot be the zero polynomial, since
the moving family dominates the original sheet, whose
coordinates are generically distinct in these ratios.
Thus it has degree at least one, and the top homogeneous
polynomial vanishes on \(D\). Its multiplicity there is one
by squarefreeness.

There is also a direct exclusion of \(|J|=2\) when the
difference between its two entries has full degree. We keep
track of the other summands in (1) since their degrees
can differ.

Use affine projective coordinates at the general point of
\(D\), with \(z\) as above, one coordinate \(u\) transverse
to \(D\) on the plane at infinity and all remaining coordinates
as parameters. One may take this choice by a separating
projection of \(D\), completing at its generic point. Write
\(p_i=p_i(z,u)\) in this chart. Any nonconstant difference
\(p_i-p_j\) with positive order has
\[
  \nu\,\partial_u(p_i-p_j)=-\deg(p_i-p_j)
\]
when \(D\) divides its top form, by the simple vanishing
along the chosen transverse coordinate.

We first prove integrality, using a choice of the tightest
reference across all indices. Fix \(j\in J\). Put
\(d_i=\deg(p_i-p_j)\) for \(i\ne j\). For a nonzero constant
difference put \(d_i=0\). Write \(h_i=\nu W_i\) and
\[
                 B=\max_{i\ne j}(d_i+h_i).
\]
This is positive, and indeed \(B\ge1+\rho\). For every
index attaining \(B\) one has
\(\nu(p_i-p_j)\ge h_i>-d_i\). Thus its leading homogeneous
form vanishes to first order on \(D\). Solving the equation
\(p_i-p_j=0\) for \(u\) gives a series \(\phi_i(z)\)
in *integral* powers of \(z\) over the residue coefficient
field, by the simple root. In the local ring of the chart
\[
             p_i-p_j=z^{-d_i}(u-\phi_i(z))\,A_i(z,u)
\]
with \(A_i\) a unit. The actual branch \(u(z)\) agrees with
\(\phi_i\) up to orders below \(B\).

If \(B\) is not integral, all the \(\phi_i\) for maximizing
indices agree even at order \(B\), with zero coefficient there.
Write \(\xi\) for the coefficient of \(u(z)\) at that order
and \(A_i^*\) for the leading unit. Let \(W_i^*\) be the
leading coefficient of \(W_i\). In (1), subtract the
\(p_j\) differential by the reciprocal sum and take the
\(\partial_u\) equation at order \(-B\). This gives
\[
                 \sum_{i:\ d_i+h_i=B}
                         \frac{a_i A_i^*}{W_i^*}=0 .        \tag{2}
\]
For \(h_i<\rho\) in this sum we have \(W_i^*=A_i^*\xi\).
For \(h_i=\rho\) we have \(W_i^*=W_j^*+A_i^*\xi\).
Every \(l\in J\) not in the sum has
\(W_l^*=W_j^*\) in the nonintegral-\(B\) case **if
\(\rho\) is nonintegral**. Indeed \(d_l+\rho<B\) for
\(l\ne j\), so all coefficients of \(p_l-p_j\) up to
order \(\rho\) come from the integral expansion of \(u\)
below \(B\). In this case multiply (2) by \(\xi\). Using
the reciprocal sum on \(J\), the result is
\[
   0=\sum_{i\notin J:\ d_i+h_i=B} a_i
                  +\sum_{i\in J} a_i,
\]
which is impossible. If instead \(\rho\) is integral while
\(B\) is not, no index in \(J\) can occur in (2) and the
first displayed sum alone is strictly positive after
multiplication by \(\xi\). Thus \(B\) is integral.

For clarity, \(\rho\) and every \(h_i\) are now integral
too. For \(i\notin J\) the difference \(p_i-p_j\) has
order exactly \(h_i\), read from the integral expansion
of \(u\) through all orders below \(B\) and its one
coefficient at the integral order \(B\), because
\(d_i+h_i\le B\). If \(\rho\) were nonintegral all
differences within \(J\) would have order strictly
greater than \(\rho\) by the same comparison. Their
common leading coefficient \(W_j^*\) contradicts the
reciprocal sum on \(J\).

The calculation (2) excludes a single maximizing index,
but does not in general exclude two maximal \(h_i\)'s
when a higher degree outside \(J\) ties in (2).
For every maximizing index \(i\), however, the degree-\(d\)
part of \(p_i-p_j\) vanishes on \(D\), either by its smaller
degree or by the simple vanishing shown above. Thus at least
three entries of the leading output are equal on \(D\).
If some pair within \(J\) has difference of degree \(d\),
choose \(j\) from that pair. Then \(B=d+\rho\), so every
maximizer belongs to \(J\) and \(|J|\ge3\).

Finally \(\deg D\le d\) by taking any pair within \(J\).
Suppose equality holds. Choose \(j\in J\) again. All
\(p_i-p_j\) for \(i\in J\setminus\{j\}\) must then have
degree \(d\) and proportional leading forms, since \(D\)
divides each of them. Subtracting multiples of one such
difference gives polynomials of smaller degree still
vanishing along the branch. They must be zero, since a
nonzero constant is impossible and any positive degree
would require its leading form to vanish on \(D\).
Write \(p_i-p_j=c_i(p_l-p_j)\) for a fixed \(l\in
J\setminus\{j\}\), taking \(c_j=0\). In (2) all indices
in \(J\setminus\{j\}\) are maximizing and these are all
the maximizers. Their \(A_i^*\) are \(c_i A_l^*\).
Consequently \(\sum_{i\in J}a_i c_i/W_i^*=0\).
But \(W_i^*=W_j^*+c_i(W_l^*-W_j^*)\), so combining with
the reciprocal sum gives \(\sum_{i\in J}a_i=0\), impossible.
This proves the strict degree bound.

## A bound from the moving differential

In the clean gradient regime of the moving-family theorem all
infinity components qualify. In fact if every \(p_i-p_j\) were
bounded, the degree-\(d\) output would vanish on \(D\).
In effective coordinates its lift is the gradient of a real
homogeneous harmonic polynomial of degree \(d+1\), projected
injectively on its variation space. Thus this polynomial would
have all first derivatives divisible by the defining prime of
\(D\). Euler's formula and differentiation then give a
repeated factor, impossible by harmonic squarefreeness.

Let \(\delta=\deg S\) and let \(\rho_{\min}\) be the least
maximum \(\rho\) over the branches above all these generic
components. We have
\[
             1\le \rho_{\min}\le\delta-k-1 .
\]
For the upper bound take the relative top form constructed
from (2) in the moving-family theorem. At a branch with
integral ramification index \(e\) above the general
hyperplane at infinity of a finite linear projection
\(S\to\mathbb A^k\), its order is at least \(e\rho-1\).
Indeed choose \(b_i\) integral with one a unit. Then
\(R=A b_i W_i\) for that index, of order \(e\rho\)
in the unscaled discrete valuation. The remaining logarithmic
wedge has at worst a simple pole, as in the top-form proof.
Here the infinity parameter of the projection agrees with the
one used above up to a unit at generic points, by the finite
projective projection.

Take the trace after multiplying by the \(j\)-th power of
the last affine coordinate, \(0\le j<\delta\). At this
branch the coefficient of the pulled-back local volume now
has order at least \(e(\rho-j-1)\), since the volume has
order \(e-1\). Thus the trace has pole order at most
\(j+1-\rho_{\min}\) at infinity, and none in affine space.
If \(\delta-\rho_{\min}\le k\), each such trace vanishes
by the degree of the canonical bundle of projective space.
This contradicts nondegeneracy of the trace pairing as in
the original argument.

In particular every component at infinity is supported on a
factor of degree at most \(d-1\), even though the total
hypersurface has degree at least \(k+2\). The estimates do
not exclude a union of such factors with multiplicities.
Nor do they control valuations over nongeneric centers at
infinity.
