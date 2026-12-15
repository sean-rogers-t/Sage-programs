# Seven mixed supports of F4 from a single ramification prime

## Conditional theorem and inputs

This is a project deduction. Work on the ordered, complex Cartan and
take the irreducible with nonzero ordinary Dynkin labels on exactly
one of
\[
       12,\quad 34,\quad 124,\quad 134,\quad 13,\quad 24,\quad 14
\]
in Bourbaki order. Write \(F=D\chi_\lambda,\ J=\det D^2\chi_\lambda\)
using logarithmic derivatives and \(P=\operatorname{conv}(W\lambda)\).
The published [Kostant–Michor construction](https://arxiv.org/abs/math/0109066)
and [Rogers formula](https://arxiv.org/abs/1701.01538) give this
normalization up to a fixed linear isomorphism. The root lattice is
the entire character lattice. A generic Cartan target is regular
semisimple, and each group inverse centralizes that target by
equivariance. Thus these are the actual inverses.

Call the support \(S\), set \(x_i=t^{-\alpha_i}\) and write
\[
 \lambda=\sum_i d_i\omega_i=\sum_i a_i\alpha_i,\qquad
 g=\gcd_i d_i=\gcd_i a_i,\qquad
 H=\sum_{j\in S}a_j,\qquad h=\sum_i a_i.
\]
All \(a_i\) are positive. Give active letters \(x_j\), \(j\in S\),
cost one and all others cost zero. Let \(U\) be the first positive
layer after removing the highest monomial, and let
\[
               K_0=\det(D^2U|_{\ker\lambda})
\]
up to Laurent units. Here \(\ker\lambda\) is the tangent hyperplane
annihilated by the exponent column. On support 13 remove the factor
\(T\) of §1 from this determinant, again up to monomials. On the
original torus this means removing \(1+u^2\).

Assume the following two inputs.

1. \(K_0\) is a simple irreducible nonunit in the original Laurent
   ring. Then a unique simple global prime \(K\) of \(J\) carries
   it, because the first nonzero layer of \(J\) is the displayed
   restricted determinant up to a monomial. See the
   [first-layer calculation](WALL_DET_NEWTON.md) or expand the
   Hessian after its rank-one leading term. The stronger assignment
   of **all** initial factors to \(K\) is sufficient.
2. At least one of these alternatives holds.
   * For some nonzero covector \(v\),
     \(w_v(\mathcal N(K))\ge 3w_v(P)\), with \(w_v\) the width
     and \(\mathcal N\) the Newton polytope.
   * Only \(K\) among torus critical primes maps onto a
     nonconical divisor. For instance this holds if the only
     remaining primes are the [forced binomials](WALL_F4_BINOMIAL_EXACT.md)
     with images in root lines.

**Conclusion.** The geometric group is the full symmetric group
on the actual inverses, with no lower bound on the positive labels.
It stays symmetric after forgetting the marking or passing to the
Lie algebra. We prove the implication here. The
[critical determinant calculations](F4_MIXED_VERTEX.md)
concern the separate inputs. We use earlier project results on
[log traces](BLOCK_LOG_TRACE_THEOREM.md),
[conical inertia](CONICAL_INERTIA_THEOREM.md),
[adjunction](WALL_ADJUNCTION.md) in the width alternative,
[finite doubly transitive actions](REGULAR_ALTERNATING_THEOREM.md)
and [F4 parity](WALL_FOLD_F4_PARITY.md).

For an end fundamental coweight \(v\), the width alternative follows
already from \(w_v(\mathcal N(J/K))\le w_v(P)\). In fact
\(w_v(\mathcal N(J))=4w_v(P)\). The retained rank-three diagram is
connected and sees an active node. Its face spans affinely three
dimensions by irreducibility, in a hyperplane missing zero. Four
linearly independent weights from that face therefore contribute
to the maximal height by Cauchy–Binet with positive coefficients.
The opposite face gives the minimum.

## 1. A leading map of three variables

Put \(x_i=\epsilon^{\ell_i}z_i\) where \(\ell\) is the active
indicator. Write \(z^\lambda=\prod_i z_i^{a_i}\). After stripping
off \(\epsilon^{-H}z^{-\lambda}\) the character starts
\(1+\epsilon U+O(\epsilon^2)\). Here
\[
 U=\sum_{\gamma>0,\ \ell\cdot\gamma=1} z^\gamma,\qquad
 W_1=DU,\qquad M=D^2U,\qquad \overline W_1=W_1\bmod\mathbb C\lambda.
\]
Indeed one can group the Weyl formula over the inactive Levi.
The inactive denominator cancels against the first group of
numerator terms. In a reduced word for any remaining term the
first active step lowers the shifted weight by at least two
units of active cost. Any preceding inactive steps can only
increase the relevant pairing.
The remaining denominator gives the stated roots.

Fix a complement to \(\mathbb C\lambda\) and identify the quotient
with it. Use the target
\[
                   \epsilon^{-H}(\lambda-\epsilon Y)
                   \qquad(Y\text{ in the complement}).
\]
The gradient after removing the same highest monomial starts
\(\lambda(1+\epsilon U)-\epsilon W_1+O(\epsilon^2)\).
Keep its radial equation and divide its complementary equation
by \(\epsilon\). The two leading conditions are
\[
                   z^\lambda=\delta,\qquad \overline W_1=Y .
                   \tag{1}
\]
The direct chart has \(\delta=1\). The opposite chart uses
\(t^{-1}\) in place of \(t\) and \(\delta=-1\), since inversion
negates the gradient. Each sign has \(g\) connected slices
\(z^{\lambda/g}=\zeta,\ \zeta^g=\delta\). On each slice the
second equation is a logarithmic gradient on a translated torus.
Their degrees are equal by scaling all active \(z_j\) by one
common \(c\), which scales \(W_1,M\) by \(c\) and \(z^{\lambda/g}\)
by \(c^{H/g}\).

For each active node \(j\), let \(\beta_j\) be the projection of
\(\alpha_j\) perpendicular to the inactive roots. Use \(p_j=z^{\beta_j}\)
and angular letters on the inactive weight lattice. These coordinates
can be used on a finite étale cover. In the order in the table write
the \(p_j\) as \(p,q,r\) and their coefficients in \(\lambda\) as
\(a,b,c\), omitting the third when absent. Thus
\(\lambda=\sum_{j\in S}a_j\beta_j,\ z^\lambda=\prod_j p_j^{a_j}\).
In these coordinates \(U=\sum_j p_j P_j\).

| Support | Order | Attachment polynomials \(P_j\) |
|---|---|---|
| 12 | 1,2 | \(1,\ h_2(X,Y_0,Z_0)\) |
| 34 | 4,3 | \(1,\ h_1(X,Y_0,Z_0)\) |
| 124 | 1,2,4 | \(1,\ T^2-1,\ T\) |
| 134 | 4,3,1 | \(1,\ T,\ T\) |
| 13 | 1,3 | \(T,\ TC\) |
| 24 | 4,2 | \(T,\ (T^2-1)C\) |
| 14 | 1,4 | \(1+TC,\ T+C\) |

Here \(T=u+u^{-1}, C=v+v^{-1}\), and \(h_i\) is complete
symmetric of degree \(i\) with \(XY_0Z_0=1\). Generating sets for
the inactive root lattice are the ratios on A2, squares on the
A1 factors and \(uv,u/v\) on B2 in the spin coordinates of
the last row. On
13 and 24 the intermediate A1 supplies \(u\). The table follows
by projecting the roots of active height one. In particular a mass
\(p_jP_j\) on the original torus is just \(z_j\) times a fixed
Laurent polynomial in the inactive root letters. If the masses
are nonzero, those letters and the masses recover the point on
the original torus uniquely.

## 2. A fold with controlled conormal

In the coordinates above let \(A\) be the exponent column of
\(\lambda\), with active entries \(a,b,c\) and angular entries zero.
Write \(Z=M^{-1}A\) where defined. On this open set the restricted
determinant is proportional to \(\det M\) times
\[
                         R=A^tM^{-1}A .
\]
Choose angular letters at the identity. Prescribe the nonzero active
masses \(B_j=p_j P_j(1)\) by
\[
   (B_1,B_2)=(-a^2/b^2,1),\qquad
   (B_1,B_2,B_3)=(-a^2/(b+c/2),b,2c)
\]
using positions in the table. Call this point \(x_0\), without
imposing a radial level. All angular first derivatives vanish. The
active block of \(M\) is diagonal with entries \(B_j\), and the
angular block is
\(\sum_j B_j D^2\log P_j(1)\). The latter is positive definite on
the first four rows by inspection of the supports. On the last three
rows it is respectively
\[
 \operatorname{diag}(1-a^2/b^2,1),\qquad
 \operatorname{diag}(8/3-a^2/b^2,1),\qquad
 (1/2-4a^2/(5b^2))I_2 .
\]
Here \(a<b\) on 13 and 24, and \(5/8\) is not a rational square.
Thus \(M\) is invertible. We have
\[
  R=0,\qquad Z=(a_j/B_j,0)_{j\in S},\qquad
  D_Z R=-\sum_j a_j^3/B_j^2\ne0 ,
\]
where the zero indicates the whole angular block. The active entries
of \(Z\) are nonzero and pairwise distinct. Since \(Z\) spans the
kernel on the radial level, transversality gives an ordinary fold.
Equivalently the four-dimensional map
\((z^\lambda,\overline W_1)\) has a fold there, locally injective
on its critical hypersurface.

The normal to the branch on the radial level is represented by
\(Z\) and
\[
                 W_1^t Z=\ell^t M Z=H .
\]
In particular the branch is nonconical. These properties are open
on \(K_0\) and propagate to the general point of **each** component
on every slice. Indeed \(K_0\) is irreducible and homogeneous for
active scaling. The saturation of any such component is dense in
it, because the scaling changes the radial coordinate by a positive
power and thus has only finitely many choices returning to the
slice. On support 13 the removed factor has image of dimension at
most one by \(U=T(p+qC)\), so contributes no branch divisor.

## 3. Separation within and between all the leading slices

We prove that over the general point of any leading nonconical
branch there is a single ramified point in (1), counting **all**
\(2g\) slices. Suppose two distinct ramified points \(x,y\) occur
generically. Their image normals agree. The normalization by \(H\)
above fixes the scalar, since the common projected gradient
pairs with the normal. Consequently with \(Z=M(x)^{-1}A\),
\[
    y^\lambda=\pm x^\lambda,\qquad
    \overline W_1(y)=\overline W_1(x),\qquad M(y)Z=A .
    \tag{2}
\]
The last equality also follows directly from the normal equation
\(M(y)Z\in\mathbb C A\) by pairing with \(\ell\). Scaling both
points simultaneously preserves (2), with \(Z\) scaled inversely.
Thus these pairs dominate \(K_0\) in the first coordinate.

Specialize the first point to \(x_0\) of §2. This can be done along
a curve of pairs, with the second point allowed to escape. Indeed
compactify its torus, take the closure of a dominating component of
pairs, and use properness of projection followed by a curve through
a point over \(x_0\) meeting the original open. Normalization and a
finite base change permit Puiseux coordinates, also on the angular
cover. We use primes to denote the data for \(y\).

**No escaping competitor.** Suppose some monomial summand of some
\(p'_jP'_j\) has a pole. Choose the largest pole order \(m>0\).
For each affected attachment the active row of \(M(y)Z=A\)
at this order is the limiting nonzero active entry \(a_j/B_j\)
times the sum of the corresponding leading monomials. The angular
entries of \(Z\) tend to zero. Thus that sum is zero, so the
exposed face polynomial of \(P_j\) vanishes at the leading
angular units. A constant attachment cannot be affected.

There are at most two nonconstant attachments. Their angular
gradient contributions at pole order \(m\) sum to zero by the
middle equation in (2), since \(A\) has no angular entries.
The same contributions weighted by the distinct \(a_j/B_j\)
sum to zero by the angular rows of the last equation in (2).
Each therefore vanishes separately. In particular every affected
face has a singular torus zero.

Here is the full list of possibilities. The A2 polynomials are a
linear form and a nonsingular projective conic with simple edge
strings. Passing to the two ratio coordinates is étale. On A1,
\(T,T^2-1\) have simple zeros. The polynomial \(1+TC\) has no
stationary zero since its vanishing forces \(T,C\ne0\), and
stationarity would force \(T,C=\pm2\). Its edges are binomials.
For \(TC,(T^2-1)C,T+C\) all proper faces are smooth in the same
sense by binomials or the A1 strings. Their full singular zeros
are respectively
\[
         T=C=0,\qquad T=\pm1,\ C=0,\qquad T=-C=\pm2.
\]
Each has nonsingular angular Hessian, by transverse products in
the first two cases and the diagonal second derivatives in the
last.

Thus the only remaining possibility has both angular letters units,
\(q'\) a pole and \(p'\to0\) by (2). Write \(Q=P_2\). The angular
gradient equation then gives \(q'DQ'\to0\), since the limiting
gradient at \(x_0\) has zero angular part. At the limiting stationary
zero the entries of \(DQ\) are local parameters by the nonsingular
Hessian. Hence \(Q\) belongs locally to their ideal, giving
\(q'Q'\to0\). Both masses now tend to zero, contradicting
\(\overline W_1(x_0)^t Z(x_0)=H\).

With no pole in any monomial, each centered \(p'_j\) has
nonnegative order because the mean angular exponent in each
attachment is zero. The radial relation forces all their orders
to vanish. Each angular exponent then pairs to zero with the
valuation, again by averaging. These exponents jointly span
the angular space. All variables are therefore units.

**The finite limit.** The active rows of the last equation in
(2) now fix every limiting mass to \(B_j\). The same two angular
equations as before imply that each attachment is stationary
separately. The nonzero masses force all their values nonzero.
For the A1 factors this gives \(u=\pm1\), and where needed
\(v=\pm1\), using the attachment \(T\) first. For B2 the nonzero
\(T+C\) forces the signs equal. The original inactive root letters
are the identity in each case. On A2, stationarity of \(h_1\)
implies equal letters. For \(h_2\) the equations include
\[
       (X-Y_0)(X+Y_0+Z_0+X+Y_0)=0
\]
and its cyclic variants. If the three letters are not equal, two
equal \(t\), and \(t^3=-2/3\). Here \(h_2=9t^2/4\) has modulus
less than 6. This contradicts (2), since the mass of the constant
attachment fixes \(p'\), and equal moduli of the radial monomials
then force \(|q'|=|q(x_0)|\). Thus also on A2 the original
inactive letters are the identity.

Consequently the limiting second point in the original torus is
\(x_0\), by the mass reconstruction in §1. Opposite radial signs
are impossible. For the same sign, local injectivity on the critical
hypersurface of \((z^\lambda,\overline W_1)\) near \(x_0\) contradicts
distinct points. This finishes the separation proof. It concerns
only the leading maps. Extra ramification of the full map away from
these charts must still be allowed.

## 4. The distinguished subsets and their sizes

The angular identity with masses \(a_j\) gives \(W_1=A\),
\(M\ell=A\), and \(R=H\). The full Hessian \(M\) is invertible
by positivity and span. Thus the map on the radial level is
étale there. Rescale actively to each slice in (1), giving \(H/g\)
distinct étale inverses of \(Y=0\) per slice. They are distinct
on the original torus since an active root letter scales by the
same scalar.

For support 14 take also
\[
       u=1,\quad C=-\frac{4a+b}{2(a+b)},\quad
       p=\frac a{1+2C},\quad q=\frac b{2+C}.
\]
Here \(1/2<a/b<1\) and \(-2<C<-1\). The angular equations give
\(W_1=A\) again, since \(2p+q=0\). For invertibility eliminate
the active diagonal block of \(M\), obtaining the angular Hessian
of \(a\log(1+TC)+b\log(T+C)\). Its mixed entry is zero. Its
\(u\) entry is \(2(pC+q)=2p(C-2)\ne0\). Its \(v\) entry is
nonzero by the simple zero of
\(2a/(1+2C)+b/(2+C)\) and \(D_v C\ne0\). Equivalently the full determinant here is
\(24p^4(C-2)(C^2-4)\). Thus \(R=H\) again.
The inactive root letters differ from the identity, giving at
least a second set of \(H/g\) inverses in each slice.

Write \(m\) for the common degree and \(L=H\) except \(L=2H\)
on 14. We have proved \(m\ge L/g\). Using coroot rows,
\[
 C_{\rm Cartan}^{-1}=
 \begin{pmatrix}
 2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2
 \end{pmatrix}
\]
gives \(L\ge14g\) and \(h\le 3L\) by column sums on each support.

Each slice is connected and has a local inverse at zero. Its
divisorial escapes are conical. Indeed the residue of
\(dU=\overline W_1\cdot d\log z\) on the slice pairs the limiting
gradient with the nonzero valuation vector to give zero, so the
target divisor lies in a linear hyperplane through zero. By
[conical inertia](CONICAL_INERTIA_THEOREM.md) the nonconical
branch meridians normally generate a transitive subgroup on each
slice. By §3 each acts as a single transposition on its slice,
fixing all the others pointwise. Work over the common open of all
the leading covers, deleting their omitted cones as well. Further
deletions do not diminish the projection to each monodromy group,
by perturbing loops. Conjugating the single transpositions now
gives the product \(S_m^{2g}\) on the slices.

Take finitely many compact based loops realizing this action.
Equation (1) at ordinary inverse points lifts by the implicit
function theorem, so at one common small nonzero \(\epsilon\)
the full group has a subgroup preserving these \(2g\) disjoint
sets of \(m\) actual points and inducing the same product on them.
One may perturb the full target paths and base point to avoid any
additional exceptional values. The selected inverse continuations
are unaffected. Arbitrary extra permutations away from these
sets are allowed.

Moreover a general leading nonconical fold persists as a fold of
the actual map on \(K\) for small nonzero \(\epsilon\). The radial
derivative is a unit in the scaled equations, leaving a simple
angular fold, which persists by implicit elimination of a simple
double root with a transverse parameter. The stripped determinant
has a simple zero on \(K_0\) here, away from its other initial
factors. Thus its deformation lies on \(K\). The resulting values
sweep a divisor, since the two angular branch parameters and
\(\epsilon\) are independent in the full target. Its image is
nonconical because the projective directions
\([\lambda-\epsilon Y]\) have full rank three there. Indeed in a
projective chart the leading derivatives span the two angular
tangents and \(Y\) itself, independent by the nonzero normal pairing
in §2. Hence general points of the actual branch can be used.

## 5. Recovering a single orbital swap

Let \(G_*\) be the actual ordered monodromy group. An orbital is
one of its orbits on ordered pairs of letters. By the
[log-trace argument](BLOCK_LOG_TRACE_THEOREM.md), every orbital
incidence matrix acts by a constant scalar on the column of inverse
pullbacks of a fixed logarithmic volume form. Only top degree is
needed, so no span theorem on Hessians is required. To recall the
argument, sum the pullbacks over the mates of a marked point in
the given relation. This gives a rational top form on its torus
with at most logarithmic poles on a coordinate compactification,
by pullback to an extension splitting the mates. At a torus prime
with a mate escaping at finite target, the exposed character face
has vanishing gradient, hence value zero by its positive height.
The mate's angular leading coefficients are constrained by a
nonzero equation on a three-torus. The residue of a logarithmic
volume form there is zero because it uses three angular
differentials. Interior mates also have zero residue. Thus the
rational form is regular in the torus, so is a constant multiple
of the logarithmic volume form by the coordinate compactification.

Pull back the column to the scaled parameter space and take the
coefficient of \(d\epsilon/\epsilon\) at zero using a common
Puiseux extension over the generic \(Y\). The scalar identities
remain true for the column of residues. We claim that **all entries
outside the sets in §4 vanish**.

Consider an inverse with valuation vector \(w\) in descending root
letters and largest monomial pole order \(h_0\ge H\). A logarithmic
volume residue contracts the leading log differentials against
\(w\), so on passing to a lattice basis adapted to \(w\) only the
three angular leading coefficients matter. A nontrivial
scale-invariant algebraic condition on the four leading units
forces the residue to vanish, since the angular transcendence
degree then drops below three. Here scaling means the one-parameter
torus of \(w\), after clearing denominators.

* If \(h_0>H\), the leading face gradient vanishes. This gives
  such a condition.
* If \(h_0=H\) and the leading face has positive dimension,
  its gradient must lie in \(\mathbb C\lambda\). This condition
  is proper since two distinct weights in the same hyperplane
  at nonzero height cannot both lie on that line.
* Otherwise the leading vertex is \(\lambda\) or \(-\lambda\),
  by equality of Weyl lengths. Invert in the latter case and
  use the inactive Weyl group to take \(w_i\ge0\), strictly
  positive on each active node. This is possible by the normal
  cone of the vertex. It does not alter the highest direction.
  Let \(s\) be the smallest active order. If \(s<1\), the first
  projected correction must vanish. It is the projection of
  the gradient of the sum of the terms of \(U\) of order \(s\),
  since every nonzero lowering involves some active letter.
  These terms omit at least one coordinate. Indeed otherwise
  all active orders equal \(s\), all inactive orders are zero
  and \(h_0=sH<H\). The omitted coordinate has positive
  coefficient in \(\lambda\), so the vanishing projection forces
  the full first correction gradient to vanish. This is a proper
  homogeneous condition since the sum contains a simple active
  term. Finally \(s\ge1\) and \(h_0=H\) force \(w=\ell\), which
  is fixed by the inactive Weyl group. These are precisely the
  selected lifts over general \(Y\) in (1).

At every selected entry the residue is a nonzero invariant volume
form on the corresponding slice pulled back along its inverse.
Indeed contraction with \(\ell\) is transverse to the radial level
by \(H\ne0\). In local fold coordinates
\((s,t_2,t_3)\mapsto(s^2,t_2,t_3)\) its two inverse pullbacks
differ by their opposite nonzero singular leading terms. Continue
the residue column around a general leading fold. The selected
entries permute as in §3, and the other entries remain zero.
Subtracting therefore gives a nonzero multiple of \(e_i-e_j\).
Every orbital matrix and its transpose acts scalarly on this
difference. The projector onto its line commutes with every
orbital matrix, so the swap \((i,j)\) preserves all orbitals.

The same two labels are exchanged at an actual fold of \(K\).
For clarity, one may start the residue calculation over a small
regular parameter patch near the leading branch, using a common
local root of \(\epsilon\) after normalization at the generic
divisor. The two implicit solutions at the starting point are
precisely the two labels in the local degree-two neighborhood of
the leading fold. That neighborhood persists over a transverse
disk at small nonzero \(\epsilon\), with the branch moving
holomorphically. Paths to its actual fold can avoid other omitted
values, keeping both points in this neighborhood. This is the
[residue-label comparison](DOUBLE_TRANSITIVITY_THEOREM.md) in
top degree. We have established a swap preserving all orbitals
for two letters exchanged by an actual meridian. That meridian
may itself have other cycles.

## 6. Propagation and the permutation group

Join any two letters whose single swap preserves all orbitals.
The graph is invariant under \(G_*\) and also under Weyl return,
since normalizing \(G_*\) permutes its orbitals. In particular
the components define a Weyl-stable intermediate field. The fold
of §5 joins two letters in one component, so \(K\) has ramification
index two over that intermediate field. Indeed a general fold
has local index two and the two letters are in one block. In
terms of meridians, the orbit length of either letter is two and
that of its block is one. Irreducibility of \(K\) gives the same
index on every geometric generic branch of this prime.

If the graph were disconnected the intermediate field would be
strictly larger than the target field. In the width alternative
the [adjunction obstruction](WALL_ADJUNCTION.md) puts a translate
of \(\mathcal N(K)\) strictly inside \(3P\), a contradiction.
In the other alternative every nonconical branch meridian acts
within graph components. There is no divisorial escape off cones,
and all ramified cycles there come from \(K\). The identity of
the torus supplies a local inverse at zero by nondegeneracy of
the trace form. [Conical inertia](CONICAL_INERTIA_THEOREM.md)
then contradicts disconnection as well. Thus all permutations
preserve the orbitals, since the graph swaps generate the full
symmetric group. In particular \(G_*\) is doubly transitive.

Write \(n\) for the inverse degree. Apply the configuration
bound and the published doubly transitive list as in
[the alternating argument](REGULAR_ALTERNATING_THEOREM.md),
using the actual \(2g\) distinguished subsets of size \(m\)
from §4. For the classification see
[Cameron, Chapter 7](https://www.cambridge.org/core/books/abs/permutation-groups/tables/AE6E9C25412917E510F18055816F8E52)
and [Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16).
Put
\[
               B=2g(m-1)\ \ge\ 2L-2g\ \ge\ 13L/7.
\]
Since \(m\ge14\), the isolated actions are excluded by order and
the rank-one actions with solvable point stabilizers are excluded
by the action fixing one distinguished point. In the projective,
affine and binary symplectic alternatives the independent
alternating actions need at least \(B\) vector dimensions in
projective coordinates. Consequently \(n\ge 7\cdot 2^{B-5}\)
in all three cases, by the degree comparisons in the cited
argument.

On the other hand the toric degree bound in the simple-root
box with sides \(2a_i\) gives
\[
       n\le24\prod_i(2a_i)\le24(h/2)^4\le24(3L/2)^4.
\]
At \(L=14\) we have \(24\cdot 21^4<7\cdot 2^{21}\).
For larger integers \(L\) the polynomial bound grows by a factor
at most \((15/14)^4<2\) per step, while the exponential lower
bound using \(13L/7\) grows by a factor greater than two.
Thus \(G_*\) contains \(A_n\).
The [odd meridian theorem](WALL_FOLD_F4_PARITY.md) gives \(S_n\).
The unmarked and Lie algebra groups contain the ordered action,
so the same conclusion follows there.

## 7. The other four supports with at least two labels

The same geometric implication applies on \(23,123,234,1234\).
This gives a common passage from determinant data to symmetric
monodromy for all eleven supports. Here are the details replacing
the attachment argument of §§1–4.

In each case the only inactive nodes, if any, are independent
ends. The roots of active cost one consist of the active simples
and, for each inactive end \(e\) adjacent to the active node \(j\),
one additional \(\alpha_j+\alpha_e\). Indeed the inactive Levi
adds exactly these length-two strings. These four roots are a
unimodular lattice basis, by subtracting the corresponding active
simple at each end. Write \(z'_i\) for their torus letters. The
coefficients \(b_i\) of \(\lambda\) in this basis are positive.
At each inactive end the original simple coefficients satisfy
\(a_j=2a_e\) by the zero end label. Thus each new twin has
coefficient \(a_e\), and the other coefficients are unchanged.
In particular
\[
       \sum_i b_i=H,\qquad \gcd_i b_i=g,\qquad
       H\ge24g,\qquad h\le 3H/2 .
\]
The lower bound follows already from active nodes 2 and 3 by the
inverse Cartan matrix. The primitive exponent \(\lambda/g\)
defines connected slices on precisely the original torus.

Now \(U=\sum_i z'_i\), so \(M=\operatorname{diag}(z'_i)\) and
\(R=\sum_i b_i^2/z'_i\). This defines a single simple prime by
linearity in the inverse coordinates. A fold occurs by taking
\(z'_j=b_j\) at all entries except the first and then choosing
\(z'_1=-b_1^2/\sum_{j>1}b_j\). The same transverse derivative
and normal pairing as in §2 apply. In (2) the condition
\(M(y)Z=A\) fixes every \(z'_i(y)=z'_i(x)\) immediately, since
\(Z_i=b_i/z'_i(x)\). Finally \(z'_i=b_i\) at **all** positions
gives the local section at zero after rescaling. Distinct active
scalings give distinct original points, and again \(m\ge H/g\).

The arguments in §§5–6 now apply verbatim with \(L=H\). For
the global alternatives use the separate [middle](WALL_F4_MIDDLE.md)
and [one missing end](WALL_F4_ONE_END.md) width proofs, and the
[strict determinant proof](F4_UNRESTRICTED_DETERMINANT.md) in
full support. In the strict case the other prime factors are
contracted to root lines, so only the second alternative is needed.

## 8. Audit boundary

For the seven supports in the statement, the geometric implication
uses only the simple initial \(K_0\)
and either global alternative in the statement. It does not
assume that the actual global fold has only one ramified point
over a general value. The separation argument was needed on the
leading slices to control distinguished subsets and orbital
matrices. Its proof allows both extra unselected ramification
and points escaping in the specialization of (2).

The [exact check](tools/check_f4_mixed_geometry.py) reconstructs
the attachments from Euclidean F4 roots, tests the Hessians,
stationary equations, bounds and radial counts, and checks the
numerical comparison. It is a check on explicit algebra in the
proof. The geometric steps and the two global inputs require
the arguments cited or given above.
