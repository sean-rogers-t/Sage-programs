# Deformation constraints on the residual curve in arbitrary genus

This note extends the tensor calculation in
[the zero-middle-weight proof](A_STRICT_PARITY_ENDPOINT.md).
It gives rank and residue obstructions for \(A_1>0\).
It does not show they fail in every positive genus.

Use the data of [the genus bound](A_STRICT_RADIAL_GENUS.md)
over the algebraic closure \(L\) of the angular coefficient
field. The smooth projective curve \(C\) of \(F=L(t,u,h)\)
has genus \(g\ge1\). The map \(t\) has degree \(N\).
Write \(E=E_0+E_\infty\) for its two unramified endpoint
fibers, \(K\) for a canonical divisor and \(R\) for the
ramification divisor, with multiplicities.
Let \(r=n-1\), let the \(a_i>0\) be the weights and put
\[
 \eta=d\log t,\quad \omega_i=d\log Z_i,\quad
 \Omega=\langle\omega_i\rangle_L\subset H^0(K+E),\qquad
 B=\sum_{j=0}^2 j^2 A_j .
\]
Use relative differentials on \(C/L\) unless stated otherwise.
The [metric identities](A_STRICT_CONTACT_RADIAL_METRIC.md) give
\[
 \sum_i a_i\omega_i=(A-1)\eta,\qquad
 \sum_i a_i \omega_i^2=B\eta^2,\qquad
 \operatorname{div}\eta=R-E .
\]
In particular \(\eta\in\Omega\). All statements are local
deductions on the given algebraic family. They do not require
simple ramification of \(t\).

## 1. Angular variation at fixed \(t\)

Let \(\delta\) be an angular derivation, extended to the
function field keeping \(t\) fixed. This is unique by
separability. Define
\[
 F_{i,\delta}=\delta Z_i/Z_i,\qquad
 \psi_\delta=\sum_i a_i F_{i,\delta}\omega_i,\qquad
 H_{\delta,\sigma}=\sum_i a_i F_{i,\delta}F_{i,\sigma}.
\]
Near an interior ramification point \(P\) choose a local
parameter \(x\) with \(t=t_P+x^e\), \(e=e_P\). Write
\(\dot\delta\) for the derivation of the power series
coefficients leaving \(x\) fixed. Put
\[
   a_{P,\delta}=\frac{\delta t_P}{t},\quad
   \phi_i=\omega_i/\eta,\quad B_{i,\delta}=\dot\delta Z_i/Z_i.
\]
Here \(B_{i,\delta}\) is regular and
\[
 F_{i,\delta}=B_{i,\delta}-a_{P,\delta}\phi_i,\quad
 \psi_\delta=\sum_i a_i B_{i,\delta}\omega_i
                                   -B a_{P,\delta}\eta .       \tag{1}
\]
In particular \(\psi_\delta\) is regular at \(P\). Its
only possible poles are simple ones at the endpoints,
where all \(F_{i,\delta}\) are regular since the exponents
are fixed. In the local Artin ring of \(R\) at \(P\),
\(a_{P,\delta}\) reduces to the constant
\(\delta t_P/t_P\). Thus there is a linear branch-variation map
\[
 \mathcal A:\delta\longmapsto
     (\delta t_P/t_P)_P\in H^0(\mathcal O_R).
\]
This notation counts even higher ramification correctly.
The image has constant value across the thickening at
each ramification point, and equal branch values have
equal variation.

Combine (1) for two angular derivations. Modulo regular
functions at \(P\) one has
\[
 H_{\delta,\sigma}
 \equiv-\frac{(\mathcal A\delta)\psi_\sigma+
                 (\mathcal A\sigma)\psi_\delta}{\eta} .      \tag{2}
\]
Indeed expansion by (1) leaves a product of regular terms
and the regular correction \(-B a_{P,\delta}a_{P,\sigma}\).
Thus all poles are bounded by \(R\).

## 2. Normalizing at the marked point

Let \(P_*\) denote the initial real marked point over \(t=1\).
Subtract \(F_{i,\delta}(P_*)\) from each \(F_{i,\delta}\)
to obtain \(\widetilde F_{i,\delta}\), the logarithmic
variation of \(Z_i/Z_i(P_*)\). Define \(\widetilde\psi\)
and \(\widetilde H\) by the same replacement. Equations
(1)–(2) persist with the corresponding constant subtractions
in \(B_{i,\delta}\). The normalized logarithmic differential
satisfies
\[
 \widetilde\psi_\delta\in H^0(K+E-P_*).
\]
Its map on the \(r-2\) angular variables has kernel of
dimension at most one. In fact if \(\widetilde\psi_\delta=0\)
then (2) gives that \(\widetilde H_{\delta,\delta}\)
is regular on the entire projective curve, hence zero
by evaluation at \(P_*\). For a real direction, positivity
on a real arc at the marked point gives
\(\widetilde F_{i,\delta}=0\) for all \(i\). The rank
assertion extends to the complex field by real structure.

The same conclusion follows if \(\mathcal A\delta=0\),
since \(F_{i,\delta}\) then have no poles anywhere by (1).
For either kernel the normalized vector of letters is
therefore fixed under the variation. Its leading coefficient
differences at infinity span the plane
\[
       \left\langle(1/Z_i(P_*))_i,\ (b_i/Z_i(P_*))_i\right\rangle
\]
by noncollinearity. These coefficients are extracted at fixed
\(1/t\), so the plane too is fixed infinitesimally. The initial
projective reciprocal vector therefore varies only along that
projective line. The initial angular map to this vector has
rank \(r-2\) by marked genericity and characteristic zero.
This proves both kernel bounds, in particular
\[
  \operatorname{rank}\mathcal A\ \ge r-3,\qquad
  \operatorname{rank}\widetilde\psi\ \ge r-3 .                \tag{3}
\]
Thus at least \(r-3\) distinct moving branch values
are necessary even if some local ramification indices
are greater than two.

## 3. A product-rank obstruction

Define the subspace of quadratic differentials
\[
 \mathcal P=\Omega\cdot H^0(K)\subset H^0(2K+E),
\]
where the dot denotes the linear span of products.
Then
\[
 \boxed{\ \operatorname{codim}_{H^0(2K+E)}\mathcal P
                                         \ \ge r-4 .\ }       \tag{4}
\]
In fact for a quadratic differential \(q\) regular at
the points of \(R\), set
\[
 \langle a,q|_R\rangle_R=
         \sum_{P\in R}\operatorname{Res}_P\!\left(a\,q/\eta\right),
                 \qquad a\in H^0(\mathcal O_R).
\]
This gives a perfect pairing on the two spaces of jets
of length \(\deg R=2N+2g-2\). Locally it extracts the
coefficient of \(x^{e-2}\) in a product modulo \(x^{e-1}\)
times a unit, proving nondegeneracy. For any holomorphic
differential \(\xi\), the residue theorem applied to
\(F_{i,\delta}\xi\) and (1) shows that \(\mathcal A\delta\)
annihilates \((\omega_i\xi)|_R\). The kernel of restriction
on \(H^0(2K+E)\) is exactly \(\eta H^0(K)\), by division
by \(\eta\), and this space already lies in \(\mathcal P\).
Riemann–Roch gives \(\dim H^0(2K+E)=2N+3g-3\).
Thus the pairing bound is actually
\[
 \operatorname{rank}\mathcal A\le
 2N+2g-2-(\dim\mathcal P-g)
   =1+\operatorname{codim}\mathcal P.                         \tag{5}
\]
The extra one on the right comes from the residue constraint
on jets of a global differential. Together with (3) this proves (4).
By [the variation bound](A_STRICT_RADIAL_VARIATION.md)
and the [two split lines](A_STRICT_RADIAL_ZEROS.md)
this codimension must be at least \(N+1\).

One numerical consequence uses only the integer endpoint
lists. Let \(k\) be the rank of the matrix with rows
\((\operatorname{ord}_P Z_i)_i\) over all \(P\in E\).
Then \(\dim \Omega=k\), since rational linear relations
among the order columns become products of units of zero
divisor upon clearing denominators. The matrix has integral
entries, so such rational relations span its full kernel.
Taking a point with local parameter and bases of \(\Omega\)
and \(H^0(K)\) of strictly increasing orders gives
\(\dim\mathcal P\ge k+g-1\): take the products along one
row and then one column of the rectangle of basis elements
in increasing order. In particular
\[
                         k+r\le 2N+2g+2.                       \tag{6}
\]
For \(g=1\), \(\dim\mathcal P=k\) since there is a single
nonzero canonical differential up to scale. Thus at genus
one the endpoint order matrix must have rank at most \(N-1\)
by \(r\ge N+5\).

## 4. Additional skew constraints and the fixed-slope subspace

Taking residues of \(\widetilde H_{\delta,\sigma}\xi\)
for \(\xi\in H^0(K)\) in (2) yields
\[
 \langle\mathcal A\delta,(\widetilde\psi_\sigma\,\xi)|_R\rangle_R
 +\langle\mathcal A\sigma,(\widetilde\psi_\delta\,\xi)|_R\rangle_R
 =0 .                                                        \tag{7}
\]
The same equations hold without tildes by §3.
The actual radial form of the letters gives a further
simplification over \(R\):
\[
             \psi_\sigma|_R=
      \left(\sum_i\frac{a_i\,\sigma b_i}{Z_i}\right)dh\Big|_R .
                                                                    \tag{8}
\]
Indeed write (1) in the local frame of fixed \(x\) at each
ramification point. Modulo the zero divisor of \(dt\),
\(\omega_i=(du+b_i dh)/Z_i\) as differentials in the
curve coordinate. Apply \(\dot\sigma\) to the two stationary
sums. The resulting identities
\(\sum a_i B_{i,\sigma}/Z_i=0\) and
\(\sum a_i b_i B_{i,\sigma}/Z_i=\sum a_i(\sigma b_i)/Z_i\)
give (8).

Let \(\mathcal U\subset H^0(K+E)\) be the sum of \(\Omega\)
and the span of all \(\psi_\sigma\). For a variation
\(\delta b=0\), equation (8) gives \(\psi_\delta|_R=0\),
hence \(\psi_\delta\) is a constant multiple of \(\eta\).
Equation (7) then says that \(\mathcal A\delta\) annihilates
the restriction of the larger space
\(\mathcal U\cdot H^0(K)\). If \(k_b\) denotes the dimension
of the angular directions fixing \(b\), then
\[
         \operatorname{codim}(\mathcal U\cdot H^0(K))
                                      \ge k_b-1               \tag{9}
\]
in \(H^0(2K+E)\). In fact (5) applies with this larger space,
and the kernel of \(\mathcal A\) on the fixed-\(b\) directions
is zero. To see the latter, a kernel direction preserves the
normalized shift plane as in §2. Write \(z_i=1/Z_i(P_*)\).
Then both \(z'_i\) and \(b_i z'_i\) belong to
\(\langle z,bz\rangle\) since \(b\) is fixed. Thus
\(z'_i/z_i=\alpha+\beta b_i\) and \(b_i(\alpha+\beta b_i)\)
is also affine in \(b_i\). There are at least three distinct
slopes by noncollinearity and the three joining lines.
Therefore \(\beta=0\), and the marked projective rank forces
the direction to vanish.

For an equivalent test, (8) permits computing the restriction
of \(\mathcal U\cdot H^0(K)\) using the logarithmic forms,
the derivative \(dh\) and the actual variations of the slopes.
No higher angular derivatives or choice of ramification
coordinates enter the final rank tests.

## Limit of the product bound

Unlike the rational calculation, (7) is a family of skew
pairings involving **two** maps of the same space of
variations. Proving that the mixed maps have high rank
separately does not imply that their images are mutually
orthogonal. Equation (4) rules out a large product image,
but a general lower bound for that product beyond (6)
has not been established here. No exclusion of all curves
with \(A_1>0\) follows from these inequalities alone.

## 5. The three-sheet case is impossible

**Corollary.** In this setting \(N\ge4\).

First note a further consequence of (3). Since
\(\widetilde\psi_\delta\) differs from \(\psi_\delta\)
by a constant combination of the \(\omega_i\), its image
is in \(\mathcal U\). It vanishes at the marked point,
while \(\eta\in\Omega\) is nonzero there. Thus
\[
                       \dim\mathcal U\ge r-2.
\]
For \(g=1\), multiplication by the nonzero canonical
differential identifies \(\mathcal U\) with its product
space. The ambient space has dimension \(2N\), so (9)
gives \(r+k_b\le2N+3\). This is impossible for \(N=3\)
by \(r\ge N+5\) and \(k_b\ge2\) using the two independent
equalities of slopes from the split lines. The same
conclusion follows directly from the differential zero at
an infinity place off just one split line, which avoids
using the two-line refinement.

For \(N=3\) only genus two remains by the genus theorem.
Apply the [maximal-genus incidence proof](A_STRICT_CONTACT_RADIAL_MAXIMAL.md).
There are three noncollinear infinity points, each with
one place. There are two split common lines, each with
two slots since \(l+1\) must divide six and \(2\le l\le4\).
For a slot from either line the function \(Y_i=Z_i/t\)
has degree two. For each line the pole fiber and two
finite designated fibers partition the six endpoint
places into pairs.

All degree-two functions on this genus-two curve induce
the same involution \(\iota\). Indeed a degree-two divisor
with at least two sections is canonical by Riemann–Roch,
so all such pencils are the same up to choice of basis.
Thus the two partitions are the same three fibers. The
pole pair for each line has exactly one infinity place,
the point opposite that edge of the triangle. The pole
pairs are different. Hence all three pairs have one
infinity and one zero place each, and \(t^\iota=c/t\)
for a nonzero constant \(c\), by taking divisors.

At infinity all exponent-one slots belong to the two
split lines. A slot incident only with one point has
exponent zero there since the maximal-genus argument
requires a zero pole degree somewhere. A nonsplit
common line is bounded everywhere it is incident, by
its weight strictly larger than \(A_1\) and equality
of its linear coefficients. Since the four split
quotients are invariant under \(\iota\), the slots
of exponent one at each infinity place still have
exponent one at the paired zero place. They already
exhaust the weight \(A_1\) there. Thus at either
endpoint every remaining slot has exponent zero or two.

Choose such a remaining slot \(j\), possible by \(r\ge8\).
The two different split slopes form an invertible pair
of shift coordinates. Eliminating \(u/t,h/t\) by one
split quotient from each line gives
\[
         Y_j=G+a t+b/t,\qquad G^\iota=G,\qquad
         Y_j-Y_j^\iota=(a-b/c)(t-c/t).
\]
In each of the six endpoint places \(Y_j\) has a simple
zero or simple pole. It has no other zeros or poles.
If \(Y_j\) is invariant, its divisor orders agree in
each pair, impossible since three of the six places
must be zeros. If it is not invariant the difference
has a pole at every endpoint. Therefore both points
of a pair cannot be zeros of \(Y_j\). Consequently
there is one zero and one pole per pair. The order
of \(Y_j\) agrees with that of \(t\) in either one
or two pairs, since the slot has both pole degrees
zero and two somewhere at infinity by maximal genus.
Thus either \(Y_j/t\) or \(Y_j t\) has divisor
\(2P-2Q\) on a single pair \(P,Q\). This gives a
degree-two map with a double pole at a nonramified
point of the unique pencil, impossible. This proves
the genus-two exclusion and hence the corollary.

## 6. Controls

The [exact checker](tools/check_a_strict_parity_residue.py)
uses seven rational null-residue examples of sizes four
through sixteen to test the commutator, nullity and isotropic
bound of the [rational calculation](A_STRICT_PARITY_ENDPOINT.md).
It separately tests (1)–(2) on completely explicit formal
local data at ramification orders two through seven, the
conic row equations and the genus-two permutation of zeros
and poles. All calculations are in characteristic zero.
These controls check algebraic identities and do not
construct examples of actual competing inverses.
