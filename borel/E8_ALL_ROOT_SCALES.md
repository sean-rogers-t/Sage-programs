# Complex target scales on the E8 highest-root ray

Let \(\vartheta=\omega_8\) be the highest root of E8,
\(F_m=D\chi_{m\vartheta}\) on the torus, and \(B_m\) the
irreducible branch of its critical divisor. The following
project deduction strengthens the [all-weight sign result](E8_ALL_SIGNS.md)
on an infinite family. Here no order on the scalar field and
no real specialization is used.

**Theorem.** If \(B_n=c B_m\), \(c\in\mathbb C^\times\),
then \(n=m\) and \(c=\pm1\). Conversely these identifications
hold. Consequently the simultaneous groups for \(F_m/c\)
on the ordered Cartan, the simultaneous quotient and the Lie
algebra are the products of the symmetric groups indexed by
the distinct pairs
\[
                        (m,c^2).
\]
Inputs that differ by sign are identified by inversion. This
is a statement about actual inverses for arbitrary nonzero
complex scales. Trace normalization is included by rescaling.

## Proof

Assume \(m\ge n\), interchanging the two branches and
inverting \(c\) if needed. Use the moving fold and its
general limiting normal \(v\in\vartheta^\perp\) in the
[highest-root proof](E8_ALL_ROOT_RAY.md), §1. Write
\(y=F_m(t)\), \(H=2m\). The component in the highest-root
line has pole \(H\) in \(\epsilon\). The transverse component
and the pairing with the moving normal \(v_\epsilon\) both
have pole **exactly** \(H-1\). To check the latter, write
the leading character as
\[
      r^{-H}(1+rP(z)+O(r^2)),\qquad r\sim\epsilon .
\]
Here \(r\) is the letter scaling the height under
\(\vartheta^\vee\), \(P\) is the minuscule E7 character
and we have used a finite torus cover. In log coordinates
\((-\log r,\log z)\), the leading radial Hessian row after
stripping the monomial has entries
\(H^2+O(r),(H-1)rDP+O(r^2)\).
Thus the radial component of the kernel is
\(-(H-1)rDP(v)/H^2+O(r^2)\). Pairing the gradient gives
\(rDP(v)/H+O(r^2)\) after stripping. This is nonzero to
first order by the nonconical minuscule fold.

There is a critical lift with \(F_n(t')=cy\) on the general
arc under the hypothesized branch equality. Its kernel
contains the same moving normal. Let \(p\) be its order
vector and \(h\) its greatest weight height. Then \(h\ge H\).

* The exclusions in [§§2–5](E8_ALL_ROOT_RAY.md) hold
  unchanged for this comparison. At \(h>H\) they concern
  only singular zeros of faces for the label \(n\) and the
  generic normal. At \(h=H\) they use only the **line** of
  the nonzero limiting gradient. In particular the constants
  denoted by \(m\) in the D7 angular log slopes there are now
  \(n\), from the competing radial degree, irrespective of
  \(c\) and the prescribed pole \(H\).
* The remaining face is a vertex \(\pm n\vartheta\). Invert
  the lift to orient it positively if necessary, changing
  \(c\) to \(c'=\pm c\). In the dominant chamber of the
  stabilizer its costs \(p_i\) on the simples are nonnegative,
  \(p_8>0\). If \(p_8<1\) at least one other cost is positive
  since \(H\ge2n\). The proper-face exclusion for the projected
  56 in [§6](E8_ALL_ROOT_RAY.md) applies verbatim. If \(p_8>1\)
  the entire projected gradient is too small to have pole
  \(H-1\), as all nontrivial deficits involve the eighth node.

Hence \(p_8=1\). In lowering letters \(x_i=t'^{-\alpha_i}\)
write \(P_0=t'^{-n\vartheta}\langle F_n(t'),v_\epsilon\rangle\),
a polynomial in the \(x_i\) with bounded coefficients. It has
order one by the pairing above. The kernel equations are
\[
                x_i\partial_i P_0=n a_iP_0,\qquad
           \vartheta=\sum_i a_i\alpha_i,\quad a_i>0 .
\]
The derivatives hold \(v_\epsilon\) fixed. For \(i\ne8\) every
monomial on the left uses both letters 8 and \(i\), so has
order at least \(1+p_i\). Therefore every other cost is zero.
We get \(2m=H=2n\), proving equality of labels.

Write \(r'\sim b r\) for the height letter of the oriented
competitor on the same finite cover. Radial comparison gives
\(b^{-2m}=c'\). Thus \(b\) is constant on each irreducible
comparison germ. Comparing ratios of transverse to radial
output gives \(bDP(z'_0)=DP(z_0)\). The limiting kernel
equation forces \(z'_0\) critical for \(DP\), since \(v\)
is transverse. The minuscule branch is irreducible, and \(z_0\)
varies over a dense part of its critical hypersurface.
Consequently \(b\) stabilizes that branch. By the
[residual scalar theorem](WALL_FOLD_FUNDAMENTAL.md), §Exceptional
minuscule characters, \(b^2=1\). It follows that \(c'=1\).
This proves necessity. Sufficiency follows from
\(F_m(t^{-1})=-F_m(t)\).

A small loop about the selected branch is a single transposition
by [the single-fold theorem](E8_ALL_ROOT_RAY.md). It can be
taken at a general point off all other critical values and all
nonproper divisors. Indeed every critical divisor in this family
has irreducible image \(B_j\), and every divisorial nonproper
value is conical by [logarithmic residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Each such transposition therefore occurs in isolation in the
simultaneous group. Conjugating by lifts from each symmetric
projection gives its full symmetric factor, proving the product.
Return to the other bases as in the [general classification](E8_ALL_CLASSIFICATION.md).

## Independent order check

There is a check of the key step at a potentially unequal label
that avoids the normal pairing and its stationarity calculation.
Suppose \(p_8=1\) and some other cost is positive. The projection
of the gradient at order one is then supported on a proper face
of the centered 56. Its nonzero value must be on the minuscule
branch. So must a general point of that branch, up to a scalar.
Such points do not lie in a fixed proper linear subspace, by
irreducibility and the irreducible Weyl action. There are only
finitely many faces.

For a full-span simplex the projected monomials at its vertices
give a nonsingular Hessian, since there are seven independent
vertices and all coefficients are nonzero. For a full-span
crosspolytope write its potential in independent coordinates
as \(s\sum_{i=1}^6(z_i+z_i^{-1})\). Its restriction under
dilation of \(s\) is homogeneous of degree one. The limiting
transverse Hessian must kill \(v\), by the projected kernel
equation. Its row along the exposing coordinate therefore
forces the gradient to pair to zero with \(v\). But that
gradient is proportional to \(DP(z_0)\), which pairs nontrivially
with \(v\). In fact this last Euler-row argument works for
**every** proper face, of any dimension, since the exposing
height is nonzero. It again proves \(p_i=0\) for \(i\ne8\),
independently of the order of the full radial pairing. Both
arguments use the same minuscule and competing-face inputs,
independently audited in the [root-ray check](E8_ALL_ROOT_RAY_REVIEW.md).
