# Audit of singular components and the adjusted radial line

**Finding.** I found no failure in the [singular-component
argument](A_STRICT_CONTACT_SINGULAR.md) or the
[adjusted radial line](A_STRICT_CONTACT_RADIAL_LINE.md).
In particular the repeated derivative has the orientation
needed in the case \(t=a>0\). Section 2 below extends uniqueness
of the homogeneous singular component to **four active letters**,
so the final double-vanishing consequence there also applies in
the omitted-letter case for \(n=5\).

The geometric arguments are in characteristic zero. For the
application I use the [real strict chart](A_STRICT_PARITY.md),
the actual trace-normalized character gradient on the effective
torus with lattice \(Q+\mathbb Z\mu\) for competing weight \(\mu\),
and full marked conormal. The sum-zero frame is extended to
all letter coordinates by common translation invariance. Real
arguments allow passage to a real closure, and geometric
components are taken over the algebraic closure.

## 1. Testing the codimension and the multiplicity

Let \(D=\det[\exp(X_iB)c_i]\) be squarefree and nonzero,
\(B\) nilpotent. Let \(L=\sum\lambda_i X_i\) have distinct
coefficients with at most one zero. At a codimension-two
singular component in \(L=0\), the following checks recover
the rank dichotomy used in the proof.

* Under a tight subset split the factors have disjoint
  coordinate sets. Their hypersurface components meet
  generically with multiplicity one on each side. Containment
  of a product in \(L=0\) forces the two restricted forms
  constant on those hypersurfaces. If all active letters
  are on one side, the other side has at most one slot and
  hence constant determinant. Thus the reduction to strict
  subset inequalities preserves the number of active slots
  whenever the product case has not finished the argument.
* In that reduction, take the annihilator \(f\) general
  over the component's generic point \(X\). If \(J\) is the
  set of identically annihilated orbit curves, the others
  contribute only algebraic choices over \(f\). For nonempty
  \(J\), the bound on the dimension of its cyclic span gives
  \(\operatorname{trdeg}(X,f)\le n-2\). Equality forces rank
  \(n-1\), and the \(X_J\) are independent even after
  selecting the other roots. Thus \(J\) has to be the
  omitted slot. Independence of nilpotent iterates persists
  for every nonzero projected generator on the quotient.
  The general \(f\) there gives simple roots or no roots.
  The adjugate formula requires a multiple root outside the
  omitted slot, excluding this case.
* With \(J\) empty and rank \(n-1\), \(f\) has transcendence
  degree \(n-2\). Two multiple selected roots force the same
  discriminant, since each discriminant is irreducible by
  the independent coefficients on a cyclic span. All
  selected multiple roots are then ordinary double roots
  generically. Their discriminant conormals agree, hence
  the two projective column points agree. This gives a
  translated coordinate equality because the nonconstant
  nilpotent orbit is injective. The second derivative in
  either dependent slot is nonzero. Only that column is
  differentiated twice, so there is no derivative of any
  cofactor in this calculation.
* In lower rank, \(f\) is general since the fiber contributes
  at least one dimension. It contributes exactly one, giving
  rank \(n-2\). The [independent exchanges](A_STRICT_ALTERNATE_ALTERNANT.md)
  force a common sum of the \(\lambda_i\)'s per selected
  root on each nonlinear curve, counting unselected roots
  with sum zero. With at least four active letters and at
  most one independent coincidence, a nonzero common sum
  on a nonlinear curve would use one double group and one
  singleton on a quadratic curve. The three slots then
  form a proper tight subset. With all nonlinear sums zero,
  at least one active singleton has degree one. For each
  group of those degree-one curves with proportional
  \(Bc_i=b_i v\), cancellation of the pole \(f(v)=0\)
  forces \(\sum(\lambda_i/b_i)c_i\in\langle v\rangle\).
  In this sum include all active degree-one slots with
  that pole, even those selecting a common point. This
  again yields a tight subset, or all slots and an
  at-most-linear determinant. Therefore there are two
  independent coincidences. With four or more active
  letters these must be disjoint pairs.

In the last case the component is exactly the intersection of
the two translated equalities. The confluent two-pair determinant
is generically nonzero. For the first pair, fix the remaining
columns freely and pass to the two-dimensional quotient. Its
projective curve is nonconstant since independence holds for
generic unequal parameters. Separability gives the two jets
there. For the second pair, these first two jets can now be
held fixed at a general common parameter since the intermediate
determinant is nonzero for general remaining parameters. The
same quotient argument gives its two jets. This verifies exact
multiplicity two for four or more active slots. For just the
linearity assertion with three active slots, any one
coincidence already cuts \(L=0\) independently. When none
occurs the exchanges and pole argument still apply.

## 2. Uniqueness with four active letters

**Extension.** Let \(F\) be homogeneous, squarefree and a
common-nilpotent determinant up to scalar. Let the real form
\(L\) have four nonzero entries, all entries pairwise distinct
and at most one zero. Then there is at most one codimension-two
singular component of \(F=0\) in \(L=0\). If present it is
linear and real.

Here \(n=4\) or \(5\). Any such component is invariant under
common translation and under scaling because the groups are
connected and preserve the whole singular locus. In particular
\(\sum\lambda_i=0\). In a tight split with active entries on
both sides the only possible component is the product of the
two linear hyperplanes cut out by the restricted \(L\)'s.
If an unneeded slot splits off, discard it.

In the strict subset case, §1 gives the following two options.

1. A rank-\((n-1)\) component has equations
   \(X_i=X_j,\ L=0\), where \(c_i,c_j\) are proportional.
   Homogeneity removes the translation constant.
2. A lower-rank component has equations \(X_i=X_j,\ X_k=X_l\),
   again with proportional initial vectors in each pair.
   Its four coefficients must occur as two opposite pairs.
   Since they are distinct, this pairing is unique.

In either case \(F\) changes sign under transposition of the
proportional pair. In case 1 the nonzero polynomial
\[
       P_{ij}=(\partial_i F)|_{X_i=X_j=0}
\]
is divisible by \(L|_{X_i=X_j=0}\). It is nonzero by
squarefreeness along \(X_i=X_j\) and common translation.
The [row grade property](A_STRICT_CONTACT_STATIONARY.md), §5,
implies that fixing all but two exponents in \(P_{ij}\)
leaves at most two monomials. The corresponding binary
coefficient is homogeneous. Its nonzero ratio roots are simple,
and distinct real ones must be opposite. Two different linear
factors that have proportional restrictions on two letters,
with both coefficients nonzero, are therefore impossible.
Indeed at the least total exterior degree every nonzero
binary coefficient is divisible by the two restrictions.

### A second pair disjoint from the first

Suppose case 1 holds for \(i,j\) and \(c_k,c_l\) are
proportional for a disjoint pair. If all four letters are
active, \(P_{ij}\) is divisible by both
\[
               X_k-X_l,\qquad \lambda_k X_k+\lambda_l X_l .
\]
Fix any omitted exponent with nonzero coefficient. The
binary root test gives \(\lambda_k=-\lambda_l\), and then
\(\lambda_i=-\lambda_j\). Thus the component is precisely
the intersection of the two pair equalities. If \(i,j\)
contains an omitted letter, \(P_{ij}\) is divisible by
a linear form on three active letters, including \(k,l\),
as well as by its transposition in \(k,l\). These two
distinct forms are impossible. For every pair of the three
letters their coefficient ratios must be equal up to sign
by the binary test at least exterior degree. Two of the
three ratios then agree, giving a repeated binary root.

It follows that two components in case 1 with disjoint
pairs coincide, by choosing the omitted pair first when
necessary. A component in case 2 cannot coexist with a
different case 1 component. Indeed the pair of case 1
either agrees with a pair of case 2, uses the omitted
slot and leaves one disjoint pair, or joins the two
different pairs of case 2. In the last situation all
four active initial vectors are proportional, so the
complementary pair is also available. The disjoint-pair
test forces the case 1 pair to be an opposite pair of
coefficients, uniquely prescribed already by case 2.

### Two overlapping pairs

Suppose case 1 holds on \(i,j\) and on \(i,k\). All
three initial vectors are proportional. Interchanging
\(j,k\) on the second component gives a second factor of
\(P_{ij}\), with the coefficient at \(k\) changed from
\(\lambda_k\) to \(\lambda_j\). If any of the three
slots is omitted, take as first pair one containing that
slot. At least two unchanged active entries give the
forbidden repeated binary root.

Thus \(i,j,k\) are active. Let \(m\) be the remaining
active letter. Write \(h\) for the omitted letter if
present. By the two linear factors and the Vandermonde
on \(i,j,k\), one has
\[
 X_k^2(\lambda_k X_k+\lambda_m X_m)
       (\lambda_j X_k+\lambda_m X_m)\mid P_{ij}.
\]
Each nonzero binary coefficient at fixed \(h\)-exponent
has at least two distinct nonzero ratio roots. Its
exponents of \(X_k\) start at least at two and have
spread at least two. The upper bound \(n-1\) forces
\(n=5\) and both exponents \(2,4\).

Use now the graded determinant realization of \(F\) in
the proof of the row grade property. Since \(X_k^4\)
occurs, the reduced generator has a chain of length five.
Consequently the five grades are \(0,1,2,3,4\) after a
common shift, each of dimension one. Each initial vector
is nonzero of a single grade \(p_d\), and **every**
permutation of the final grades with final grade at
least \(p_d\) in slot \(d\) contributes a nonzero
monomial. Indeed the successive vectors on this one
chain are nonzero in each permitted grade, and a
prescribed exponent tuple determines the assignment.
Antisymmetry in \(i,j,k\) gives exponent four in
each of these slots somewhere in \(F\), hence
\(p_i=p_j=p_k=0\).

For \(P_{ij}\) the grades assigned to \(i,j\) are \(1,0\).
There remain \(2,3,4\) for \(k,m,h\). To allow both
\(2,4\) at \(k\) for the same \(h\)-exponent, the grade
of \(h\) must be three and \(p_m\le2\). Now assign grade
four to \(h\). The remaining two grades \(2,3\) can be
assigned in either order to \(k,m\), producing a nonzero
binary coefficient of spread one. This is impossible.
The overlapping case is excluded and uniqueness follows.

Combining this extension with the proof for at least five
active letters in the singular-component note covers every
strict \(\mathrm{SL}_n\) application for \(n\ge5\).

## 3. Angular vanishing and cycle orientations

Use the [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
with \(c=1+\rho>1,\ j=0,\ \lambda(w)=0,\ p<\rho\)
and \(C<\beta=\rho+q\). Write \(U\) for the span of the
normalized angular residues and \(T\) for the span below
order \(C\). The [binary theorem](A_STRICT_CONTACT_BINARY.md)
gives Hessian order \(-\rho\) and \(v\in U\) since its
leading Hessian is invertible on \(U^\perp\). This holds
also at the moved points, because the angular flows preserve
orders and keep a nonzero leading minor at the origin.
The [Schur rank bound](A_STRICT_CONTACT_SCHUR.md) gives
\(C>0\) since angular rank \(r-2\) alone is too large.

Let \(a\) be the order of the nonconstant gradient at scale
\(C\), with leading variation \(\nabla H\). One has
\(a\le C-\rho<q<1\). On the corrected fast angular flow
the entries of \(\epsilon^C DG\) have order at least
\(C-\rho\). Thus \(D^2H\) vanishes on the reduced family
for \(a<C-\rho\). Its gradient vanishes also at equality
and \(H=0\) follows by integration from zero.

Put \(W=T^\perp\cap K\) where \(K=\ker L\) inside the
sum-zero space. The slow space \(T\) stays fixed by the
chain rule and the independent residues of the angular
frame. The tangent space of the rank-\(l\) displacement
is \(U'\cap W\) at a moving point. Indeed every tangent
vector is a reduced combination of the new normalized
angular columns and lies in \(W\), and both spaces have
dimension \(l\). The projection of \(v'\in U'\) to \(W\)
belongs to that tangent space. An affine hyperplane
containing the displacement would give a fixed nonzero
vector in \(W\) killed by all \(v'\). The rank-\(l\)
target in \(\bar Y+W\) rules this out by
[definite projective curvature](A_STRICT_ALTERNATE.md).

For \(a\le0,\ \gamma\ge C+a\) the top homogeneous part
of the scalar initial polynomial times the top denominator
is a common-nilpotent determinant \(F\). This uses two
lattice reductions, first at order \(C\) and then to
highest total degree, retaining all wall factors in the
first step. Summing the second column derivatives gives
\(\Delta F=\operatorname{tr}(B^2)F=0\) by row action. The
real multiple of \(F\) is squarefree even geometrically.
A repeated complex factor gives a repeated real factor
by conjugation. Its square times the complementary factor
would contradict harmonic orthogonality to that complementary
factor on the sphere. Since \(L\nmid F\) by the affine-factor
theorem, \(H|_W\ne0\) and the family fills an irreducible
hypersurface there. Its defining equation has degree
\(b\ge2\) by nonaffinity.

The leading piece of that equation divides the restrictions
of \(F\) and its first derivatives to \(\ker L\) in the
full letter space. Restriction commutes with taking the
piece in the original top degree, allowing a zero restriction,
and multiplication by the denominator uses the product rule.
Triple vanishing therefore contradicts §1 immediately.
Even under double vanishing uniqueness forces that piece
to be a \(b\)-th power of one real linear form up to scalar.
Thus every restricted first derivative vanishes to order two
there. The Hessian kills all of \(\ker L\), is symmetric,
and has zero trace. Since \(L\) is real, this forces the
entire Hessian to vanish, contradicting §1 also at \(a=C-\rho\).

### Strict comparisons of the linear order

For \(a<C-\rho\) in the remaining ranges, harmonicity
when \(C>p\) follows for \(a<0\) by the scalar radial
equation and for \(a\ge0\) by \(C-p>a\). The nonaffine
triple locus forces \(\deg H\ge4\). At smaller linear
order \(t=C-\gamma<a\) with \(a>0\), the hypotheses for
the [quartic comparison](A_STRICT_QUARTIC.md) survive
normalization by \(a\). In particular the error in an
omitted slot is of normalized order at least one even
after translating a center with \(\gamma\ge C\).
The necessary invariance \(\partial_w H=0\) follows by
applying \(\epsilon^C(\dot{\ }-A-C\,\mathrm{Euler})\)
to the scaled gradient, which has order strictly above
\(a\) after this operation.

When \(t>a,\ D=t+a\ge0\) and \(2(C-p)>D\), the
shifted mixed quadratic log terms cost strictly more
than \(D\). This uses the vanishing Hessian, \(2t>D\)
and the reference denominator bound. For \(a<0\) the
linear terms themselves cost more than \(D\). When
\(a\ge0\) their positive cost suffices. The signed sums
in degree at least three force individual cycle costs
at least \(D\) by induction. Two minimizing Hamiltonians
of cost \(d<D\) on the same support split into at least
three shorter cycles or one Hamiltonian and at least
two shorter cycles, giving costs at least \(3D\) or
\(d+2D\), both exceeding \(2d\). This still works for
\(D=0\). Terms with only loops cancel in nonlinear log
coefficients, so at least one nonloop cycle costs \(D\).

For consecutive \(i,j,k\) on a shortest such cycle,
differentiating \(B=E^{-1}\operatorname{diag}(M)E\)
with the scale included in \(M\) gives
\[
 d B_{ik}=\sum_l B_{il}B_{lk}(dX_k-dX_l).
\]
Every two-step path inside the cycle other than via \(j\)
has strictly higher cost by shortcut comparison. The
leading right side annihilates the tangent to the
component, since \(B_{ik}\) itself has higher order
on the component and differentiation preserves orders.
Restricted to the cycle the resulting rows are
\(A_j dX_k-B_j dX_j\), \(B_j\ne0\). The rank is at least
the cycle length minus one, forcing length three. An
outside vertex on two such minimizing paths would use a
pair of cost strictly greater than \(D\) and another path
of cost at least that of the remaining triangle edge.
Thus it occurs in at most one row. The unique relation
among the three restricted rows has all coefficients
nonzero and already holds in the two-dimensional conormal.
Consequently no outside coordinate occurs. This would
put \(L\) on three slots, impossible.

### The tie

For \(t=a>0,\ D=2a\) the shifted quadratic log term
is \(-L^2/(2\Gamma^2)\) at order \(D\), so each active
pair has cost \(D\) and leading product
\(\lambda_i\lambda_j/\Gamma^2\). The sign follows from
the negative mixed log derivative of the determinant.
All loops have positive cost. Higher log terms give at
least one cycle of length at least three costing \(D\).
Splitting at active chords yields a triangle with that
cost and preserves any one prescribed vertex through
successive choices of subcycle. The reverse triangle
costs at least \(2D\). Its squarefree coefficient cannot
cancel, so \(D^3H\) is nonzero at a general point and
each vertex on such a longer cycle has nonzero projection
to the conormal plane.

For a directed edge \(i\to j\) on a longest minimum cycle
through a prescribed active pair, use the identity
\[
 \partial_i\partial_j^2\log W_B
   =-(B_{ii}-B_{jj}) B_{ij}B_{ji}
      -\sum_{k\ne i,j} B_{ji}B_{ik}B_{kj}.
\]
The reference terms and the loop term are too expensive.
A nonzero entry \((D^3H)_{ijj}\) would give a replacement
\(i\to k\to j\) costing at most the original arrow.
An internal \(k\) would make two nonloop cycles of combined
cost at least \(2D\), while an external \(k\) would extend
the prescribed cycle. Both contradict minimal cost or
maximal length. This includes cycles of length two.

Vanishing of those entries on the real harmonic conormal
cubic gives \(r_i r_j^2=-\overline b/b\) in the notation
of the singular proof. For length \(m\), iteration gives
\(r_i^{1-(-2)^m}=(-\overline b/b)^{(1-(-2)^m)/3}\).
All active ratios therefore have zero logarithmic
differential, since each pair lies on such a cycle.
For \(u=\lambda/\|\lambda\|\) and the other unit conormal
\(n_0\), put \(s_i=(n_0)_i/u_i\) on active slots.
The common \(ds_i/(1+s_i^2)\) vanishes since
\(\sum u_i^2 ds_i=0\) and \(\sum u_i^2(1+s_i^2)>0\).
The omitted coordinate is determined by the sum-zero
condition. A constant conormal plane forces the component
affine linear in characteristic zero, again impossible.

These comparisons cover every \(a<C-\rho\) when
\(2p\le\rho+\gamma\). Indeed
\(2(C-p)-(t+a)=C-a-2p+\gamma>0\)
whenever that comparison is needed.

## 4. The adjusted line and the distinction at \(q=0\)

Project the normalized angular frame onto the initial
\(U\). It is invertible in residue, so the required
corrections to the adjusted derivative have orders at least
\(\beta-C_i>0\). The corrected angular velocity in residue
is still nonzero. This uses that at least one of
\(\epsilon^{q-C_i}a_i\) is a unit and the angular frame
change is invertible over the valuation ring. With the
initial plane \(E=U^\perp\) frozen the displacement stays
in \(E\), and its scaled initial derivative is \(\bar e\).
The full Hessian at order \(-\rho\) on the moving point
acts by \(D^2H_\beta(X)\) on \(E\). Its determinant there
is a unit in the formal parameter because the value at
zero is nonzero. The actual conormal therefore puts
\(v'\in U\), proving \(v'\cdot b=0\) along this whole line.

For the quadratic case put \(M=D^2H_\beta|_E\) and
\(W_\epsilon=\epsilon^{-q}(G(\epsilon^\beta X)-\lambda)\).
The scalar equation \(b\cdot MX=0\) is always a line,
including when \(b^t M b=0\). A transverse lift direction
can be \(M^{-1}b\). Its derivative in this equation is
one, so all coefficients of the implicit lift are polynomial
in a line coordinate. The discrepancy from the actual
transverse coordinate has order at least \(1-q\).
Every derivative of \(\operatorname{pr}_U W_\epsilon\)
has positive order. Hence the lifted and actual projections
agree through order \(1-q\) at the actual line coordinate.
That coordinate is dominant after reduction since the
displacement has rank one there. Thus any nonzero polynomial
coefficient below order \(1-q\) on the lifted line would
survive substitution, impossible by the target expansion.

The factor obtained from the original normalization is
\(r^{1-A}\) on that first projected target. Moving it
to the other side gives \(r_0^{A-1}\) times the polynomial,
as asserted. For \(q>0\) this factor is one. In the
[real chamber argument](A_STRICT_ALTERNATE_FOLD.md), §3,
the fixed slope is nonzero in \(K\), hence independent
of the common shift in letter coordinates. The negative
definite stationarity Jacobian then supplies the analytic
lift from the formal family after specialization. The fixed
nonzero product allows continuation along the real line
with the initial signs. Averaging the chamber vertices on
a tail yields positive polynomial letters with bounded
weighted product, hence constant letters there. This
makes the projected target constant, contrary to rank one.

For \(q=0\), \(r_0=\tau\), and the line point is
\((\tau^{-A}-1)M^{-1}\lambda\). The first projected
target therefore retains the radial factor. The cubic
alternative in either case is excluded at \(\gamma\le\rho\)
with \(q>0\), or \(\gamma<\rho\) with \(q=0\), by
[the binary cubic test](A_STRICT_ALTERNATE_BINARY.md),
since \(\beta-p>q\) and \(\beta-\gamma\ge q\) there.
Else a surviving cubic term gives
\(a\le q-2(\beta-C)<C-\rho\), by rescaling its quadratic
gradient part. This contradicts §3 since \(2p<\rho+\gamma\).
The line argument thus excludes all \(q>0\) in this chart.

## 5. Degree of the residual shift

I also checked the [curvature bound](A_STRICT_RADIAL_SHAPE.md)
at \(q=0\), with the [endpoint argument](A_STRICT_CONTACT_RADIAL_METRIC.md)
as its input. Write \(t=\tau^{-A}\) and
\(Y_t=t^{1/A-1}(P(t)+h(t)b)\). Here \(P\) is polynomial
in \(U\) and \(b\) has unit length in \(K\cap U^\perp\).

The full radial ratio has unit first derivative at the
starting point. Its formal inverse over the valuation ring
permits differentiation at fixed \(t\), so the new radial
parameter is held fixed exactly when varying the original
angles. Differentiating the logarithmic displacement
\(O(\epsilon^\rho)\) preserves that bound, strictly above
every angular order. The normalized angular span \(U\)
and slow span \(T\) are consequently unchanged along the
radial line. For \(B=U\cap T^\perp\) and an orthonormal
fast frame \(e_j\) there, pair each transported fast column
with each transported slow column in the actual Hessian.
The lower-order terms show \(\delta_j Y_t\in W\);
the two fast columns give symmetry of
\((e_i\cdot\delta_j Y_t)\). The common \(\tau\) factors
are fixed under these angular derivatives. In the corrected
fast angular immersion at \(t=1\) the slow corrections have
positive order, so \(\delta_j b\) are the derivatives of
the unit normal. They belong to \(B\) by constancy of \(T\)
along that immersion and by the unit condition. This
verifies the symmetric operator \(S\) used there.

The projected conormal \(\xi=\operatorname{pr}_B v_1\)
is nonzero by the same curvature argument as in §3.
The rank-\(l\) image of the indicated \(l\) derivatives
is \(W\cap\xi^\perp\), containing \(b\). Its projection
onto \(B\) has exact rank \(l-1\) with left kernel \(\xi\),
hence right kernel \(\xi\) too by symmetry. Therefore
\(\delta_\xi Y_1=\kappa b\), \(\kappa\ne0\). Differentiating
\(v_1\cdot b=0\) gives the sign
\[
 \delta_\xi v_1\cdot\delta_\xi Y_1=-\kappa\,\xi^t S\xi.
\]
Strict definiteness makes this nonzero. Thus the adjugate
derivative of \(\det(R(1)+xS)\) at \(h(1)\) is nonzero,
including when \(l=1\). Since the varying pencil still
has the projected conormal in its left kernel, this gives
the degree bound by \(\operatorname{rank}S\).

Taking **all** angular derivatives at fixed \(t\) recovers
\([v_t]\) over \(L(t,h)\). The derivations extend uniquely
through the separable extension, and the first marked
target has full rank \(r-2\) at \(t=1\), hence generically.
The common factor in \(Z_i=\mathrm{const}/\alpha_i(v_t)\)
is \(v_t\cdot(P+hb)/A\). Thus \(u\in L(t,h)\). This also
gives a short proof of the lower bound. If \(h\) is rational,
the \(Z_i\) are rational as well and units off \(0,\infty\)
by the two stationary equations and product. They must be
monomials. The product degree \(A-1\) excludes a common
integer exponent since \(A>1\). Grouping the stationary
sum by the different exponents gives a proper vanishing
subsum at the generic initial normal, impossible.

These arguments establish the stated lower bound two
and upper bound \(\operatorname{rank}S\). They leave open
by themselves the case of two or more algebraic sheets.

## 6. Exact controls

From the project directory I ran

    python -B tools/check_a_strict_alternate_singular.py

The [independent checker](tools/check_a_strict_alternate_singular.py)
verified exact multiplicity two on four indecomposable
double-root examples and a separate double-pair example.
It expands the remaining three grades in §2 for all choices
of the two initial grades. Of 55 nonzero binary coefficients,
12 have spread two, each accompanied by the obstructing
coefficient of spread one. Cramer's rule on actual
alternants verified 656 entry derivatives, 124 repeated
log triples and 68 squarefree triples. It also checked
1,020 closed directed phase recursions. These are finite
controls on signs, degree restrictions and the rank cases.
The uniform arguments above use generic rank and the real
marked comparison.
