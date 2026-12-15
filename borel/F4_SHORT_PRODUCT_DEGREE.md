# A degree and genus check for the short-root product in F4

Let \(\lambda=\omega_3+\omega_4\) in Bourbaki numbering for \(F_4\).
On the actual torus the logarithmic gradient \(F=D\chi_\lambda\)
has generic degree
\[
                   \boxed{N=1056}.
\]
For a general affine line in the **ordered Cartan target**, the
completed normalized inverse curve has genus \(2617\). The reduced
nonconical branch hypersurface has degree \(6336\). These are
project deductions. We give an elementary sheet count and check
it independently against the [arrangement formulas](RHO_ESCAPE_AND_DEGREE.md).
The genus calculation uses those formulas. The reduced branch
degree also uses the [single-fold theorem](F4_SINGLE_FOLD_GUIDE.md).
The trace identification with the Springer–Cayley map changes
the target by an invertible linear transformation, preserving all
three conclusions.

## 1. The character and its faces

This is the \(D_4\) specialization of the
[binomial classification](BINOMIAL_CHARACTER_CLASSIFICATION.md),
last section. Normalize long roots to squared length two.
The half sum of the positive short roots is
\(\rho_s=\omega_3+\omega_4\), by pairing with the simple
coroots. Since \(\rho+\rho_s\) is half the sum of the positive
coroots in these coordinates, Weyl's character and denominator
formulas give
\[
     \Phi=\chi_{\rho_s}
       =\prod_{\beta>0\ {\rm short}}
                     (t^{\beta/2}+t^{-\beta/2}).
\]
The product is integral on the actual character lattice
\(M=\mathbb Z^4+\mathbb Z(1,1,1,1)/2\), even though individual
factors may require a cover. Equivalently it is a Laurent
monomial times the product of \(1+t^\beta\) for the twelve
positive short roots.

Use the [facet frames](F4_DEGREE_GAP.md), §§1–2. The only
facet orbits are the end deletions, each of size 24 counting
both orientations. Indeed a dominant normal exposes the convex
hull of the orbit under the simple reflections that fix it,
so a facet requires exactly one omitted node. At each inner
deletion the left component has no active node. For an end
deletion the height and the centered angular character \(H\)
are as follows, writing \(X=x+x^{-1}\) and likewise for \(Y,Z\).

| Retained type | Primitive normal | Height | \(H\) |
|---|---|---:|---|
| B3 | \(2e_1\) | 5 | \(\prod_{u=x,y,z}(u^{1/2}+u^{-1/2})\) |
| C3 | \(e_1+e_2\) | 3 | \((X+Y)(X+Z)(Y+Z)\) |

In B3 the angular lattice has basis \(e_2,e_3,e_4\).
In C3 the vector letters have exponents
\((e_1-e_2)/2,(e_3+e_4)/2,(e_3-e_4)/2\), and the angular
lattice is the sublattice of even coordinate sum. Thus divide
the three C3 letters by simultaneous sign, with no further
identification. The table follows by retaining just the
orthogonal short roots as product factors. In C3 the two
lines \(v_i\pm v_j\) for each pair give the single centered
factor \(X_i+X_j\).

## 2. Why the facet count is exact

We give the argument here independently of arrangement
chamber counts. Follow the sheets over \(\epsilon^{-L}y\)
for an indeterminate general vector \(y\), with \(L=15\),
using Puiseux series. The full map is dominant by its second
moment at the identity. We may take \(\Phi\ne0\) on every
sheet since the image of its zero set has lower dimension.
Write \(t=\epsilon^{-v}z\), where \(v\ne0\) is a rational
cocharacter and \(z\) has nonzero limiting units. Then
\[
       (D\log\Phi)(v)\longrightarrow
                H_v=\tfrac12\sum_{\beta>0\ {\rm short}}
                    |\langle v,\beta\rangle|>0 .
\]
Each factor with nonzero pairing contributes its dominant
exponent. Each zero pairing contributes identically zero.
Since \(y(v)\ne0\) by generality, \(\Phi\) has order \(-L\)
and every component of \(D\log\Phi\) is bounded.

No factor orthogonal to \(v\) can vanish at the limiting
units. Otherwise their product evaluated on \(z\) would
have positive order. Its log gradient is bounded by
subtracting the nonorthogonal terms, whose log derivatives
are bounded separately. Contract with
\(\epsilon\,d\log z/d\epsilon\), which tends to zero.
The result must limit to the positive order of the product,
a contradiction. Hence \(H_v=L\), and the initial equation
is the face gradient equal to \(y\). The face spans the
full weight space as a linear space, so is a facet.
This forces \(v=(L/a)e\) for one of the normals \(e\)
of height \(a\) in §1. Conversely every simple solution
of that face equation lifts uniquely, as in
[the lower bound](F4_DEGREE_GAP.md), §1. Thus it suffices
to count angular solutions of \(D\log H\) at general
angular ratio and multiply by the respective heights.

In B3 the three ratios are independently
\((x-1)/(2(x+1))\) and its analogues, of joint degree one.
In C3 use first the ratio zero. This computes the generic
degree once all solutions there are simple. In fact a
Puiseux arc with angular log gradient approaching zero
cannot escape to infinity, since evaluation on its
nonzero valuation direction would have a nonzero limit
by the product argument above, the angular factors spanning.
A finite angular limit with \(H=0\) is impossible by the
same logarithmic differentiation. Taking a general
perturbation of zero thus counts all sheets.

At zero, an angular letter is called pinned if it is
\(1\) or \(-1\). For an unpinned first letter the equation
is \(2X+Y+Z=0\), and similarly in each other free position.
Throughout we require \(H\ne0\).

* With no pins the three equations give the forbidden
  all-zero \(X,Y,Z\). With two pins their signs must agree.
  They would force the remaining letter to be pinned too.
* With all pinned there is one class, represented by \(+++\).
  It is simple since all three ordinary derivatives of \(H\)
  are nonzero and the log Hessian is diagonal invertible.
* With one pin, say \(x=1\) after simultaneous sign, the
  two linear equations have the unique solution
  \(Y=Z=-2/3\). It is simple by their invertible matrix
  and \(H_X\ne0\). This gives four lifts per choice of the
  pinned letter, hence twelve.

The C3 angular degree is 13. Consequently
\[
                    N=24(5\cdot1+3\cdot13)=1056 .
\]

## 3. A second direct inversion test

One can change the C3 angular right side to \((1,0,0)\)
in the log-letter coordinates. It still gives the generic
count if the solutions there are simple. Indeed escape
would require \(v_1=\sum_{i<j}\max(|v_i|,|v_j|)\) for a
nonzero valuation vector \(v\), using the six binomial
directions of \(H\). The right side is positive and
at least \(2|v_1|\). The exclusion of limits on \(H=0\)
is unchanged.

Here \(x\) is unpinned. The last two equations give the
following alternatives.

* If \(y,z\) are both pinned they have the same sign.
  Set both to 1 using simultaneous sign. The first
  equation is \(2(x-1)/(x+1)=1\), giving \(x=3\).
* If just \(y\) is pinned, take \(y=1\). Then
  \(Z=-(X+2)/2\) and the first equation becomes
  \(x-x^{-1}=3X+2\), or \(x^2+x+2=0\). Each root
  gives two choices of \(z\). Including the choice
  of pinned letter gives eight classes.
* With neither pinned we have \(Y=Z=-X/3\).
  Then \(3(x-x^{-1})/X=1\), or \(x^2=2\).
  Fix one root by simultaneous sign. The two choices
  for each of \(y,z\) give four classes.

All the unpinned eliminations are unramified changes of
coordinates followed by invertible linear systems and
simple one-variable roots. The ordinary derivative at
every pin is nonzero. Each solution has \(H\ne0\).
The [exact test](tools/audit_f4_short_product.py)
also checks these inequalities by polynomial reduction.
Thus we obtain \(1+8+4=13\) independently.

## 4. Arrangement count, affine escape and genus

For clarity we detail the input from the
[arrangement theorem](RHO_ESCAPE_AND_DEGREE.md).
On the rank-three angular torus let \(b\) be the number
of vanishing factors at a full-rank intersection, and
\(\mu\) the absolute constant coefficient of the local
central arrangement characteristic polynomial.
The chamber count for the oriented facet is the sum
of the \(\mu\)'s. At a general point of the corresponding
affine wall the escaping sheets in this orientation
have \(\mu g\) cycles of length \(a/g\) per intersection,
where \(a\) is the height and \(g=\gcd(a,b-1)\).

In B3 the three coordinate factors meet only at
\((-1,-1,-1)\), with \(b=3,\ \mu=1\).
In C3 the two binomials on a pair of indices give
\(x_i=-x_j\) or \(x_ix_j=-1\). In either case
\(X_i+X_j=0\), and both equations hold exactly when
the two letters are opposite pins. A full-rank intersection
therefore has one of two forms.

* When all three pairs occur, every \(X_i=0\).
  There are \(2^3/2=4\) classes. The three sum equations
  have independent differentials there, so \(b=3,\ \mu=1\).
* When only two pairs occur, one pair must contribute
  both binomials. All three letters must then be pinned.
  The three mixed sign classes have \(b=4\), with
  normals up to permutation \(e_1\pm e_3,e_2\pm e_3\)
  in the angular frame. Every triple is independent.
  Thus \(\mu=4-1=3\) by inclusion and exclusion.

This recovers \(1\) and \(4+3\cdot3=13\) chambers.
At infinity on a general affine line each oriented facet
gives one length-\(a\) cycle per chamber. Hence the
ramification contributions at infinity and at all the
affine escapes are respectively
\[
 \begin{split}
 R_\infty&=24(4+13\cdot2)=720,\\
 R_{\rm escape}&=24(4+4\cdot2)=288 .
 \end{split}
\]
Indeed the mixed C3 pins contribute \(3\cdot3\cdot3=27\)
unramified escaping cycles per orientation. Each geometric
wall has two orientations and the 24 normals in either
orbit already include both.

The arrangement theorem counts ramification at actual
torus points along this line as
\(R_{\rm torus}=(2\cdot4-2)N=6336\). By the
[single-fold result](F4_SINGLE_FOLD_GUIDE.md) there is one
ordinary fold at a general point of the nonconical branch.
The remaining determinant factors have lower-dimensional
images. Thus the reduced branch degree is \(6336\).
The inverse of a general affine line is irreducible by
successive applications of Bertini irreducibility to
the hyperplanes pulled back by \(F\). The linear systems
have no base points on the torus and the successive
images have dimension at least two before the last cut,
by generic finiteness over an open of the target.
Passing to the normalization of its projective completion
and applying Riemann–Hurwitz gives
\[
        2g-2=-2\cdot1056+720+288+6336=5232 ,
        \qquad g=2617 .
\]
These counts are for ordered targets. They do not include
additional ramification introduced by changing the base
to a quotient.

## 5. Checks

Run `python -B tools/audit_f4_short_product.py`
with SymPy and assertions enabled. It verifies the short
root projections, the second direct inversion, the
arrangement counts and the genus arithmetic. It also
performs a separate finite-grid check of the projected
degrees used in the reflection calculation. The proof
of the boundary ramification formula is in the
arrangement theorem linked above.
