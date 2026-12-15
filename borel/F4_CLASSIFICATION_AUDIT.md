# Independent audit of the F4 permutation argument

The [classification](F4_CLASSIFICATION_SESSION.md) concerns actual geometric
inverse points. This audit checks the passage from the critical prime and
the selected angular solutions to the permutation group. It gives another
finite-group proof using a uniform volume estimate. It also checks the
centers and the comparison of branches in the affine and Lie extensions.
The source calculations used as inputs retain their separate audits.

For the direct [single-fold route](F4_SINGLE_FOLD_GUIDE.md),
use §§4–20 and §24 for the local arguments. Section 21 checks
the dependencies and the global conclusion without the
classification of finite doubly transitive groups. Sections 22–23 give the
number of simple exchanges on a general affine line in terms
of the boundary valuations, including sharp volume bounds.
Section 25 checks the [path genera](F4_PATH_GENUS.md) by a
separate calculation of the two minimal reflection actions.
All of these are internal mathematical checks and deductions.

## 1. The local exchange and the global labels

Use the [mixed](F4_MIXED_GEOMETRY.md) and [ray](F4_RAY_REVIEW.md)
calculations. Their inputs here are the unique noncontracted critical
prime \(K\) with multiplicity one in the determinant, the stated
angular inverse sets with étale general members, and the separation of
the selected exchanges. For the two end rays separation takes place
at nonzero deformation parameter. It would be incorrect to count a
generic limiting meridian there as an isolated exchange.

The following argument avoids any need to identify all Puiseux sheets
along a moving loop. Write \(\Omega\) for the invariant top form and
\(v=(t_i^*\Omega)_i\) for its pullbacks on a splitting field of the
ordered inverse problem. For each orbital matrix \(M\), the \(i\)-th
row sum descends to a rational top form on the torus of the marked
solution. This follows by invariance under the stabilizer of \(i\).
On normalizing a coordinate compactification in the splitting field
each summand is logarithmic at worst. At the generic point of a
divisor downstairs the order \(k\) of a top form becomes
\(ek+e-1\) above it, by a uniformizer and separability of the residue
extension in characteristic zero. Thus the descended form too is
logarithmic at worst.

At an interior prime the target is finite. An escaping summand with
toric order vector \(w\ne0\) has vanishing gradient on its exposed
face. Its pole height is positive since zero is interior to the
weight hull. Divide a nonzero face equation by a face monomial.
The leading units modulo \(w\)-scaling now have transcendence degree
at most two. In a lattice basis adapted to \(w\) the residue needs
three independent angular differentials, so is zero. Interior
summands have zero residue as well. This excludes any pole on the
torus. The log canonical line bundle of the coordinate compactification
with its coordinate boundary is trivial. Consequently \(Mv=c_Mv\)
with \(c_M\) constant. This also holds for \(M^t\).

In the scaled target coordinates \((\epsilon,Y)\), write each entry
in units of \(d\epsilon/\epsilon\wedge d^3Y\). The table of limits
at \(\epsilon=0\) can be evaluated **at fixed general \(Y\)**. To
see this, normalize the parameter space in the finite splitting
field after base change, taking one field factor. Over a dense open
of \(\epsilon=0\) the normalization is smooth, the reduced divisor
maps étale to that open, and the inverse coordinates have only this
divisor in their local zero and pole sets. These facts follow from
normality in codimension one, separability and finiteness. Locally
over the complex numbers take coordinates \(s,Y\) with
\(\epsilon=s^e\), absorbing the unit by an analytic root. Each torus
coordinate is a power of \(s\) times a unit. This realizes the
valuation residues as ordinary limits, up to the common factor
\(1/e\) converting \(ds/s\) to \(d\epsilon/\epsilon\).

The residue tests of [mixed §5](F4_MIXED_GEOMETRY.md) and
[ray §4](F4_RAY_REVIEW.md) leave only the selected entries. In
particular a higher face at equal pole height gives a proper equation
because no positive-height affine hyperplane contains two different
points on \(\mathbb C\lambda\). At a vertex the first projected
correction below order one would have to vanish. It contains a simple
active monomial with nonzero projection, hence is again a proper
angular condition. In the surviving charts the radial order is
transverse to the radial equation. The limiting entries of the two
members of a selected fold differ at a general nearby base point,
by their opposite leading singular terms in the local square-root
coordinate.

Choose this point in a small regular patch near a general selected
fold. For each sufficiently small nonzero \(\epsilon\) use a based
loop exchanging the two labels \(i,j\) in its local degree-two
neighborhood and fixing the other selected labels. This uses
persistence of the unramified inverse patches along compact paths,
and, in the paired end case, disjoint small transverse disks around
the two displaced branch values. The path to the disk and its return
cancel on the other selected sheets. Extra branch sets may be
avoided by perturbation, and the meridian can be taken at a general
point of the actual branch since an ordinary fold immerses its
critical locus. Other labels may still move.

Label these fibers using the normalization chart. Along a sequence
\(\epsilon\to0\) pass to a subsequence with fixed labeled group
and orbital matrices, possible since the degree is finite. The
eigenvalues may likewise be kept constant by finiteness of the
spectra. Subtract the permuted column from the original. Both obey
the same eigenvector relations since the loop commutes with the
orbital matrices. In the limit the difference is a nonzero multiple
of \(e_i-e_j\), even if the unselected labels were permuted. Its
line is invariant for every \(M,M^t\), so its orthogonal projector
commutes with the orbital matrices. Thus the **single swap**
\((i,j)\) preserves the orbitals. Only the potentially larger
permutation of the meridian has been placed inside monodromy.

All general folded pairs on this branch are equivalent by continuation.
Indeed the dense open of \(K\) finite étale over a good open in its
image is connected. A path there between ramification points transports
the unordered local pairs along a small displacement off the branch,
using a nonvanishing normal direction along the path. Different
approach paths only conjugate by monodromy. This proves orbital
preservation for each separate swap in the meridian and its conjugates.
All other divisorial escape is on cones by logarithmic residue.
The [conical inertia argument](CONICAL_INERTIA_THEOREM.md) applies
because the identity is an étale section near zero. Consequently
the graph of these pairs is connected. Its swaps generate \(S_N\),
so there are only diagonal and off-diagonal orbitals.

## 2. A shorter exclusion of finite alternatives

Let the selected disjoint sets of size \(m\) number \(b_0\).
Their preserving subgroup induces the product \(S_m^{b_0}\).
In an almost simple alternative, intersection with the socle still
induces at least \(A_m^{b_0}\), by perfection and solvability of the
outer group. Use the published list in [Buekenhout and Van Maldeghem,
Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16)
and [Schreier's theorem](https://arxiv.org/pdf/2001.05718#page=5).

In a projective realization write \(D\) for the ambient vector
dimension. One set has span dimension \(k\ge m-3\). Every \(k\)
columns are independent by alternating transitivity on subsets.
If \(k\le m-4\), a three-cycle off a frame of \(k+1\) points
would be projectively trivial on the span. Over the binary
field when \(m=6\) we even have \(k\ge4\) since
\(|GL_3(2)|=168<|A_6|\). The bounds add. Fix previously used
points individually. The resulting action on their span is
diagonal in a basis chosen from them. By transitivity if one
new point lies there then all do, impossible by nonsolvability.
If two coincide upon projection, all coincide by double
transitivity, giving a triangular action on the enlarged span,
also impossible. Apply the bound in the quotient.

This excludes the projective unital in row TS3, which lives in
vector dimension three while \(D\ge6\). For TS4 the small Ree
order \(q^3(q^3+1)(q-1)\), \(q=3^{2j+1}\), is prime to five.
For TS5 the Suzuki order \(q^2(q^2+1)(q-1)\), \(q=2^{2j+1}\),
is prime to three. The small Ree derived subgroup also passes
the exclusion. For the formulas and orders see the
[finite simple group table](https://people.math.harvard.edu/~ctm/links/math/periodic-table.pdf).
Rows TS7–14 have at most one factor of five in the socle order.
[HS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/HS/) and
[Co3](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Co3/) have
three. We require at least four for \(m\ge12,\ b_0\ge2\) or
\(m=6,\ b_0\ge4\). For \(m=6,\ b_0=2\) we require two, and
the degrees 176 and 276 exceed the bound 96 below.

For one volume bound covering all cases write \((a,b,h,k)\)
for the orthogonal coordinates of the highest weight. Every
weight satisfies \(|x_i|+|x_j|\le a+b\) for distinct \(i,j\),
by the orbit of the highest long root. At right side one this
body has volume \(64\int_0^1\min(t,1-t)^3dt=2\), by fixing
signs and the largest coordinate. Lattice covolume \(1/2\)
therefore gives the toric bound \(N\le96(a+b)^4\).

For affine and projective actions use homogeneous coordinates.
For TS6 use that quadratic forms polarizing to a fixed symplectic
form constitute an affine space of dimension \(2e\) in characteristic
two over the binary field. Thus \(D=2e+1\) for this embedding.
In these alternatives respectively \(N\ge2^{D-1}\),
\(N\ge2^D-1\), or \(N\ge 2^{e-1}(2^e-1)\). A common lower bound
is \(7\cdot2^{D-5}\).

* On mixed supports use \(g,L\) from
  [mixed §4](F4_MIXED_GEOMETRY.md). Coefficientwise
  \(5(a+b)\le2L\) and the minimum \(L\) for labels divisible
  by \(g\) is at least \(14g\). Thus \(N<3L^4\), whereas
  \(D\ge 2g(m-3)\ge2L-6g\ge L+8\). The contradiction holds
  at \(L=14\) and persists since \((15/14)^4<2\).
* On rays 1, 2, 3 of label \(d\), \(N\le96(3d)^4\) and
  \(D\ge18d\), already impossible at \(d=1\).
* On ray 4, \(N\le96d^4\). If the field has size at least
  three, \(N\ge3^{6d-1}\). Over the binary field \(D\ge8d\).
  At \(d=1\) the respective minima are \(128,255,120\), using
  \(e\ge4\) by integrality. At \(d=2\) the common lower bound
  already suffices. In each ray comparison the upper bound
  increases by a factor at most 16 and the exponential bounds
  faster.

This leaves the natural alternating or symmetric action, with
no appeal to complementary projective configurations. The odd
meridian from the [sign calculation](F4_JOINT_REVIEW.md)
then gives \(S_N\). On the regular semisimple open, a group
inverse commutes with its target. Pulling back to ordered Cartan
targets recovers exactly the torus family. Likewise a quotient
inverse has a unique Weyl representative mapping to a given
ordered target. Restricting these families to the common good
open therefore realizes the full ordered permutations on the
actual generic fibers in both cases.

The exact bounds can be replayed with
[the independent script](tools/audit_f4_classification.py)
using Python with assertions enabled. It computes the four
orbits directly by Euclidean reflections and checks each
coefficient inequality for the eleven supports. It does not
certify the geometric arguments.

## 3. Additional checks on the branch argument

I used [the independent sign proof](F4_JOINT_REVIEW.md) for oddness.
In particular the specialization must track the **weighted** critical
fiber on the ambient graph. A sign group of order a power of two acting
on a multiset of field factors of odd total degree fixes a factor of
odd degree and odd weight. Residue through the iterated complete
discrete valuations preserves odd degree in residue characteristic
zero. At the last step the group acts trivially because the automorphism
group of an odd finite extension has odd order. The no-escape condition
is needed at **each** step. The invariant order would still kill the
final target, impossible in the fixed plane by varying projective
direction, or on the fixed axis by nonzero pairing. At the discarded
ordinary fold, lifting three free outputs and the determinant uses
an invertible four-by-four Jacobian. It prevents a second critical
section from sharing that specialization. An isolated calculation
on the plane would not justify this step.

For [Cartan rigidity](F4_AFFINE_RIGIDITY.md) I checked the short
sign subgroup in the candidate frame, the transformed angular
endpoints, the factor \(\theta^2\) in the squared denominator for
trivial tails, and the changed axial pin. With \(r=s(u)u^3\) the
transformation \((r,u)\mapsto(-r,-u)\) preserves the unique implicit
solution for \(s\). At the first changed grade the angular output
in the stated units starts with \(3B_{uu}u/4\). Thus slope is an
odd local parameter. The competing radial output times the even
power of slope cannot have a linear term. At the selected node 1
fold the linear coefficient in the radial parameter is \(-2/5\)
for label one and \(8-4/A\) for larger labels, both nonzero.

For [Lie rigidity](F4_LIE_RIGIDITY.md) the restriction to each
Cartan is justified on the regular semisimple open by étale marking.
Finiteness of the Cartan stabilizer forces the infinitesimal field
projected onto each Cartan to vanish there. In the root proof the
alternating form \(b(x,y)=(Dx,y)\) vanishes on every Cartan pair.
After removing an inner derivation to annihilate the fixed Cartan,
the second derivative on conjugated pairs kills the coefficients
on distinct, nonopposite root spaces. Skewness handles equal roots.
The resulting diagonal map has \([D,\mathrm{ad}\,e_\gamma]
-d_\gamma\mathrm{ad}\,e_\gamma\) both diagonal and of nonzero
weight, hence zero. This establishes the required innerness.
Finally a translation on either branch would generate the span of
its symmetry-group orbit as a translation subgroup, impossible by
irreducibility. Central symmetry therefore has a unique center.
This prevents an affine translate of an escape cone from sharing
one of the selected branches. Independent odd meridians combined
with the symmetric projections suffice for the joint product.

## 4. Optional refinements on the number of folds

These checks concern extra results. The argument in §§1–3 did not
use uniqueness of a fold over the generic branch value.

**Mixed heights.** For [the exact-height reduction](F4_HEIGHT_REDUCTION.md)
I independently obtained the same path table by enumerating all 15
nonempty subsets of costly positions for each of the eleven supports.
I used the coefficient differences
\(\sum_{j\in J}(C^{-1})_{ji}-\sum_{j\in S}(C^{-1})_{ji}\)
for \(i\in S\) and counted occupied positions on each inclusive
interval. The active cost and the common-letter exception on 13
are both necessary. In projecting the conormal, let \(R\) be the
angular root span. Since \(R\subset\ker c\) and \(c\cdot\lambda'\ne0\),
restriction \(\ker\lambda'\to R^*\) is onto. The reference mass
point gives an invertible derivative of \(M^{-1}a\) before restriction.
Together these justify the general angular direction at equality.
For the A2 row the fixed log-gradient condition gives only finitely
many angular points. The exposed edges away from a new vertex give
a connected chain with opposite generic exposing directions. A
repeated summand cannot expose one and the same vertex in both.
When a vertex cancels, the truncated triangle has simple strings.
At a zero log Hessian, \(X_i=\eta_i/(1+\eta_i)\) up to scale gives
\((h_{m+1})_{ij}=h_m(1+\eta_i)(1+\eta_j)\), including the diagonal.
For odd \(m\) this contradicts the strictly positive definite Hessian
of the even row via the simplex integral. For even \(m\) the gap
condition forces two positive \(\eta_i\), giving a negative direction
for the Hessian of \(h_m\). The cost bound used here changes for
larger heights.

**Outer rays.** I checked [the single-fold argument, §§1–6](F4_SINGLE_RAYS.md).
At equal letters the transverse eigenvalue in C3 is \(5X\).
In B3 it is \(P(1-r^2)/4\), whose common log rate is
\(3r/2-r=r/2\). Both derivatives are nonzero at the chosen folds.
This gives a general projective angular normal. The identity
\(v_0\cdot dY_0=0\) then prevents \(v_0\cdot Y_0=v_0\cdot C\)
for a constant vector on an open. Thus a finite list of candidate
limiting units cannot solve the gap-one comparison.

On a triangle or edge the log gradient of the complete symmetric
row has no nonzero affine zero by restricting to the nonzero
coordinates and descending the degree. Its fibers are finite by
homogeneity. At higher facets Hermite interpolation forces finitely
many triples. In the double unpinned block subtraction of the
tangent leaves a third-order zero, giving the nonsingular
two-by-two block with off-diagonal magnitude half the diagonal.
For distinct nodes the angular Hessian is diagonal. The differential
equation forbids two zero unpinned entries, while two pins leave
the entry at 2 nonzero. Each nonzero diagonal contributes a single
axis which cannot lie in the target line.

At exact height the B3 radial-zero test requires both derivatives
of \(g(x,y)=f(x,y,cy)\) to vanish. With equal pole orders, applying
\(d-y\partial_y\) at fixed \(x/y\) forces the second layer to vanish
even when the first varies along the Puiseux arc. The remaining
polynomial \(U S_d(U)/(U-c)\) has simple roots. With unequal orders
the only possible unit cancellation would be a double root of
\(x+x^{-1}+1\). Finally the possible singular square in the B3 spin
layer has a rank-two block at the two free letters \(-1\). Its
kernel misses a general normal. These exclusions leave exactly the
previously separated vertex charts.

## 5. Higher poles on the B2 plane for every mixed weight

**Deduction.** Under [the height comparison](F4_HEIGHT_REDUCTION.md),
with at least two positive labels, a higher-pole competitor cannot
have the signed plane \(I=\{2,3\}\) as leading face. This extends
[the strict plane argument, §§1–2](F4_SINGLE_FACE_REVIEW.md)
and [its correction on later linear terms](F4_POLAR_REVIEW.md).
The new issue on a wall is that a radial gradient may be on a
reflection hyperplane. The radial Hessian rows exclude it even there.

Keep \(n_i=d_i+1\), simple coefficients \(a_i\) and gap orders
\(p_i\) in the competing chamber. Now \(p_1,p_4>0\),
\(p_2=p_3=0\), \(h=a_1p_1+a_4p_4>A\). Write \(m\) for the
Weyl-transformed leading target and \(v_0\) for the general
limiting conormal in \(\ker m\). The two angular and radial planes
are the coordinate planes \(E=\langle e_3,e_4\rangle\) and
\(E^\perp=\langle e_1,e_2\rangle\). The target \(m\) belongs to
**neither** plane. Indeed both carry B2 root systems, so membership
in either would force a B2 subsystem perpendicular to the dominant
weight. With at least two active nodes this requires exactly the
inactive nodes 2 and 3, contrary to a two-dimensional face on them.
Consequently the projection of \(v_0\) to \(E\) is general.

Use the radial monomial and the Weyl numerator expansion of
[§1](F4_SINGLE_FACE_REVIEW.md). After dividing out
\(u_1^{-a_1}u_4^{-a_4}\), the terms have radial degrees
\(r_i=[\lambda+\rho-w(\lambda+\rho)]_{\alpha_i}\) on the two ends
and angular coefficients the signed Levi characters, up to a
common unit with constant term one. Orders are in \(\epsilon\)
with \(\operatorname{ord}u_i=p_i\). Strip the radial monomial from
the gradient and Hessian **after** differentiation. A term of degree
\((r_1,r_4)\) then has radial exponent covector
\(\mu=(a_1-r_1,a_4-r_4)\) in the basis of the projected simple
roots. Its two radial Hessian rows paired with the conormal give
\(\mu\) multiplied by the conormal pairing of that term's gradient.

### Leading pin and first changed terms

The angular character has zero value and gradient at the limiting
angular tuple. Such tuples form a finite set. Indeed the polygon
has only simple edge strings, excluding any repeated factor by
exposing an edge of its Newton summand. A reduced plane curve
has isolated singularities. The angular Hessian must be zero as
it kills a general angular projection. This requires multiplicity
at least three.

For completeness the raw B2 numerator is the determinant with
columns
\(s(t)=(\sin(kt),\sin(lt))\) at two phases \(x,y\), with
\(k=n_2+n_3/2,\ l=n_3/2\). If both columns are nonzero,
a stationary zero requires them and their first derivatives to
be on one line. It cannot be a coordinate axis by simplicity of
sine zeros, and a second derivative leaves that line since
\(k\ne l\). With just the first column zero, multiplicity three
would require \(s(y),s'(y)\) proportional to
\(s'(x)=(\pm k,\pm l)\). The squares of the two cosines at \(y\)
would agree and the sines would have ratio \(\pm k/l\), impossible.
With both columns zero, independent derivatives give order two.
Proportional derivatives give precisely the quartic
\[
                P_4=XY(X^2-Y^2)
\]
up to a nonzero scalar in the phase displacements \(X,Y\), by
the first and third derivatives. Thus the phases are real multiples
of \(\pi\) by rationals. The Weyl denominator removes either zero
or one line, since the residual order is at least three.

Here are details controlling **all** terms through the first change.
A quadruple for retained shifted labels \(b_2,b_3\) is equivalent to
\[
 b_2(x+y),\ b_2(x-y),\ 2b_2x,\ 2b_2y,\ b_3x,\ b_3y
                       \in 2\pi\mathbb Z .
\]
The first end changes are \(s_1,s_4\), at orders \(n_1p_1,n_4p_4\).
They add their label to \(b_2,b_3\) respectively. If they preserve
these congruences then all terms using just those preserving ends
do too. Indeed a short label involves only even coefficients of
long labels under the reflection matrices. The congruences for
\(b_2\) imply those for \(2b_2\) as a short label, and those
for \(b_3\) imply the long ones. In a reduced word, the first
use of an end adds at least its shifted label to that end's
deficit. Before that step no other label uses that end's label.
If this is the only end used and its deficit equals its shifted
label, all preceding steps commute with it, since any earlier
neighbor step raises the cost. Up to the retained left Weyl group
this gives just the simple reflection. These facts depend only
on positivity of the **shifted** labels.

Let \(U\) be the least first-change order among ends losing the
quadruple, or infinity if neither does. Every lower term retains
it, and its first losses are exactly the simple reflections tying
at \(U\). For node 1, \(k\) changes by \(n_1\) and \(l\) is fixed.
For node 4 use phases \((x+y)/2,(x-y)/2\) and frequencies \(k+l,k-l\).
The determinant is unchanged by product-to-sum, and now the first
frequency changes by \(n_4\). In each frame the unchanged frequency
has zero sine at both phases. A losing term starts with a nonzero
linear form when a changed sine is nonzero, otherwise with the
product of the displacements in that frame. Thus before denominator
division the possible quadratics are \(XY\) and \(X^2-Y^2\).
The omitted denominator unit has constant one with all other
terms of positive radial order. It and its derivatives cannot
affect the first terms considered below.

### Radial rows, including a denominator wall

Write \(q=\min(\operatorname{ord}X,\operatorname{ord}Y)\).
For a binary cubic left after deleting a line, \(q<U\) would
make its Hessian at the first nonzero displacement kill a general
angular direction. This is impossible. Any squarefree binary
cubic becomes \(X^3+Y^3\) by an invertible linear substitution
and scaling, giving just two possible projective kernels. For the
quartic with no deletion, the analogous argument works at \(2q<U\),
using \(X\pm iY\) to write it as a difference of fourth powers up
to scale. If \(q=U=\infty\) the gradient vanishes identically.

For finite \(U\) the exponents
\[
                (a_1-n_1,a_4),\qquad (a_1,a_4-n_4)
\]
are independent. In fact the nontrivial angular label gives
\(a_1>n_1,\ a_4>n_4\) directly by the inverse Cartan matrix,
and their determinant is \(n_1n_4-a_1 n_4-a_4 n_1\).
This avoids requiring either ratio \(n_j/a_j<1/2\).

Suppose one line was removed. Now \(q\ge U\), so the old angular
gradient has order at least \(2q>U\). At order \(U\) the radial
Hessian rows therefore force the individual gradient of each
first losing term to pair to zero with \(v_0\). The same argument
applies with no line removed when \(2q\ge U\) and there is a
linear first change, since then \(3q>U\). Each affected
gradient has a fixed projective direction, because the pin
belongs to a finite list and the radial unit multiplies the
whole gradient. Thus it would have to be parallel to \(m\).

If the value of the changed term at the pin vanishes, its
nonzero linear part gives a purely angular gradient, impossible.
If it is nonzero, divide by the value including its radial unit.
The radial entries become the real nonzero exponent vector,
and the angular entries are purely imaginary. Indeed the
B2 character is real on the compact torus by self-duality,
and its logarithmic derivatives there are \(1/i\) times the
real phase derivatives. Parallelism to the real \(m\) would
force the angular entries to vanish, also impossible. This
last argument accommodates targets on reflection walls.

### The remaining quartic balance

There is no denominator line, and every first loss at \(U\)
is quadratic. Their nonzero linear combination with radial
units is a nonzero quadratic because the two quadratics are
independent. At \(2q>U\) the Hessian at order \(U\) is angular
and diagonal in \(X\pm iY\), which excludes a general projected
normal. At \(2q=U\), a later linear term could still intervene in
the gradient through order \(3q\). This is the correction in
[the polar review](F4_POLAR_REVIEW.md).

In the sine frame of any first quadratic, the labels of that
end together with the old labels keep both columns zero, though
their derivatives need no longer be proportional. In the
node-1 frame the long labels have phases in \(\pi\mathbb Z\)
and the short ones in \(2\pi\mathbb Z\). In the node-4 frame
all labels have phases in \(\pi\mathbb Z\). These statements
follow from the congruences above and also include a retaining
opposite end. Hence a term of displacement degree below two
through order \(3q\) can first come only from a losing opposite
end \(j\) with a linear simple change. Combined deficits cost at
least \(4q\). If the first such linear term has radial order
strictly between \(2q\) and \(3q\), it gives a purely angular
leading direction. At order exactly \(3q\) the radial gradients
still vanish through that order. Hence the angular gradients
through that order must sum to zero since \(m\notin E\).
Subtract the common exponent times the pairing of this zero
sum with \(v_0\) from the \(j\)-th radial Hessian row. Only
\(-n_j\) times the pairing of the new linear gradient with
\(v_0\) remains, since the old quartic and first quadratic
have no deficit at \(j\). This is nonzero by generality.

Thus only the quartic and the first quadratics contribute to
the angular gradient at \(3q\) and angular Hessian at \(2q\).
The gradient must vanish there, and the diagonal Hessian must
annihilate the general angular projection. In each split
coordinate the first and second derivatives of \(bz^4+cz^2\),
\(b\ne0\), must both vanish, forcing \(z=0\). This contradicts
the nonzero first displacement. This completes the signed-plane
exclusion for every mixed weight.

## 6. Check of the ternary cubic test

The [cubic polar argument](F4_CUBIC_POLAR.md) uses a fixed angular
limit and integral radial powers. I checked the following points.

* At fixed old log point \(Z\), differentiating
  \(X=Z-Z_*(u)\) by \(-u\partial_u\) gives **plus**
  \(\dot Z_*\). The angular stationary solution thus starts in
  order at least \(\min(b,L)\). At \(j=2b\) its leading term
  is \(-T_w^{-1}B_bw\). Products involving \(\dot Z_*\)
  do not enter the coefficient of the gradient at this order.
* In the proposed cancellation the evaluation on
  \(Z_*(u)+u^b z\) has angular gradient \(o(u^{2b})\).
  At an exactly pinned wall the drift is removable. Using
  the path of displacement \(\tau\alpha\) gives the factor
  \(2/\|\alpha\|^2\) with positive sign multiplying
  \(H(z)[\alpha,\alpha]\). The other pinned drifts have
  denominator of order \(b\) and contribute nothing at that
  order. Each removal works even at intersections by invariance
  under the individual reflection. Radial second derivatives
  of the moving center have at least one extra order whenever
  they hit the angular variables.
* For rank one the orthogonal complement of \(D^{-1/2}w\)
  has determinant in the square class of its squared norm.
  The norm restricted to the real-defined \(W\) has rank
  at least two and is nonsquare in \(\mathbb C(W)\), including
  rank two by distinct linear factors. This contradicts a
  rational isotropic line. For rank two the derivative of the
  proposed center takes values in \(\mathbb Cw\). A nonconstant
  image would be a curve supplying all projective tangent
  directions. In a plane it lies in a translate of that plane
  and occurs with multiplicity at least two in a cubic, which
  allows only a line. In dimension three its directions cannot
  fill the projective plane.
* The final radial derivative must be taken at fixed \(v\)
  before evaluating on the moving normal. Angular stationarity
  kills the chain term. The inequality \(p>1\) then places
  the actual order \(j+1/p\) strictly below the required \(j+1\).
  This last inference does not cover \(p\le1\). Moving angular
  centers or degeneracy of \(T_w\) on all available directions
  are outside the test as well.

## 7. The inner rays and the other lower faces

I independently generated the two inner Weyl orbits by reflecting
the doubled weights \((4,2,2,0)\) and \((3,1,1,1)\) in the
ordinary Euclidean frame. Each orbit has 96 members. Projection
onto the face spans gives the exceptional normalized triangular
coefficients \((-3,1,3)\) and only signed vertices on the
square. Direct sums of rank-one Hessian contributions of the
monomials in \(P\) also give the triples
\((\det D_vB,v^tD_vBv,v\cdot DP)=(8,4,1),(26,9,8)\)
modulo 29 in [the ray proof, §7](F4_SINGLE_RAYS.md).

In §§8–11, the two-variable signed row test follows from the
subtracted differential equations at \(X,Y\), giving
\(2(m+1)/x=-2Y-b\) with the paper's \(m,b\). The combination
of the two adjacent derivative equations allows at most one
excess contact since the off-diagonal coefficient after changing
basis is nonzero of degree at most one. For the terminal quotient
the Riccati residual of an affine function has degree at most
two, so the required contacts force identical vanishing. At
poles the positive partial fractions isolate the summands for
one or two different poles, and at three poles the mixed Hessian
entries are all nonzero. These tests include confluent nodes.

I also checked the [B3 triple, §12](F4_SINGLE_RAYS.md) by both
routes. The harmonic cubic is smooth by the distinct parabola
tangents when all \(r_i\ne0\), and the squarefree binary section
and the remaining partials when one vanishes. A real pencil of
trace-zero symmetric matrices singular on a whole plane gives
either a common kernel or a common totally isotropic plane for
the two forms. Cubic symmetry then contradicts smoothness, as
in that proof. In the direct calculation at a pin the first
changed coefficient is \(+\sigma\ell u E_1 E_2 y_3[e_3,t]\)
because both the Weyl sign and the derivative of the last spin
factor contribute a minus. Both translated polynomials give
\(D_i-D_j=(X_i-X_j)(2-X_k)/4\ne0\). The angular gradient at
order two survives.

In [the mixed A2 proof](F4_MIXED_FACES.md) the changed column
can be taken uppermost by dualizing. If both nonconstant columns
are changed, their linear determinant gives the reciprocal
phases after removing the common product. Either convention has
the same circle obstruction. For supports 124 and 134 the shifted
connector is one and the opposite string changes by one. The
differences \(A-a_i\) are positive by the displayed coefficient
formulas. These observations check the wall cases where a
regular-weight argument would need adjustment. The remaining
signed plane was treated in §5 above.

## 8. Rescaling at aligned pins for strict weights

I checked the rescalings of [the aligned proof, §§4–10](F4_POLAR_REVIEW.md)
against the hypotheses of the [cubic obstruction](CUBIC_VERTEX_OBSTRUCTION.md).
In the notation there, \(u\) has order \(p\) in \(\epsilon\),
and \(D=h/p-A/p\). The identity \(m(e)\ne0\) for the transformed
strict target forces the normalized character to have order \(D\)
in \(u\) by differentiating along the Puiseux arc. Thus when the
leading chart value at order \(w\) vanishes we have \(D>w\).
With \(r\) the finer angular order, center at the competing point
and use \(\epsilon^{pr}\) in **all** log directions and a factor
\(\epsilon^{-pw}\) on the normalized potential. The new gradient
exponent is \(p(D+r-w)>0\). Its prescribed target is unchanged
after removing that power. These affine substitutions have
invertible linear parts over the Puiseux field. Consequently
the [repeated pullback](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md)
test survives whenever the reduction being tested is nonzero.

At the two-scale tie in §8 the orders are \(r=2q,\ w=13q\),
or \(w=12q\) after dividing by the removed \(X\) in §9.
The longitudinal variation in the coarser chart has order
\(p(r-q)>0\). Only the finer transverse jet survives. The two
Euler equations together with \(12A_0+2B_0=0\) still give
\(A_0=B_0=C_0=0\) with either longitudinal equation. Since
\(Y=\pm Z\ne0\), the translated quartic has cubic a sum of
two nonzero pure cubes in split coordinates, in one of finitely
many projective ratios. It is squarefree with real essential
plane. In the equal-scale ties in §§6 and 10 the three real
factors are \(Z,X-Y,X+Y\) up to scalar and permutation. In both
tests projection from \(\ker m\) to the angular space is an
isomorphism, and every simple coefficient of the strict highest
weight is greater than one. This checks the applicability of
the obstruction in rank four. The same reasoning does not
justify dropping \(m(e)\ne0\) or the regularity used for pinned
derivatives in §9.

## 9. Independent arithmetic test of three-frequency rigidity

The [three-frequency argument](THREE_SINE_RIGIDITY.md) checks
out. I rederived the commensurable-frequency reduction and
give a second way of handling the two size estimates. Scale to
\(m<n<l\) primitive, write \(w=e^{2ix}\) and suppose
\(R=k(w^k+1)/(w^k-1)\) is the same nonzero number for
these three \(k\). Each of \(w^k\) is fractional linear in
\(R\) with rational inverse. Bézout gives
\(\mathbb Q(w)=\mathbb Q(R)\). For \(g=\gcd(m,n)\),
\(M=m/g,\ B=n/g\), cross multiplication at \(z=w^g\)
has degree \(M+B\) and a triple root at \(1\). We have
\(z\ne1\) and \(\mathbb Q(z)=\mathbb Q(w)\), proving the
degree bound \(d\le M+B-3\le 2B-4\).

For \(u>0\) the identity
\[
  \sqrt t\coth(u\sqrt t)=1/u+
    2u\sum_{j\ge1}\frac{t}{u^2t+\pi^2j^2}
\]
from the partial fractions of cotangent gives strict concavity
for \(t>0\) directly, as does the hyperbolic-function inequality
in the note. The conjugate modulus equations consequently force
all complex conjugates onto the unit circle. For a root of unity
of order \(D\), a divisor preserving \(\varphi(D)\) can only
be \(D\) or \(D/2\), the latter when \(D/2\) is odd. Two of
the powers must then have identical conjugate sets. The maximum
of the absolute values of the conjugates of \(R\) cannot be
two different positive multiples of the same positive maximum.
This leaves only nonintegral \(w\).

Here is a norm proof avoiding heights. For the minimal monic
polynomial take a prime \(p\) at which some coefficient has
negative valuation. Write \(w_i\) for its roots in
\(\overline{\mathbb Q}_p\) with \(v_p(p)=1\). The elementary
symmetric functions imply
\(\sum_i\max(0,-v_p(w_i))\ge1\). Put
\[
 D(T)=(m-l)T^m+(m+l),\qquad
 N(T)=(m+l)T^m+(m-l).
\]
The equation \(w_i^lD(w_i)=N(w_i)\) holds with both sides
nonzero, since the determinant of the fractional linear map is
\(4ml\ne0\). At **every** finite prime,
\[
    v_p(D(w_i))\ \ge\ (l-m)\max(0,-v_p(w_i)).
\]
For integral \(w_i\) this is immediate, and otherwise it follows
from \(v_p(N(w_i))\ge m v_p(w_i)\). The rational norm of
\(D(w)\) is thus a nonzero integer divisible by \(p^{l-m}\).
At the infinite place it has modulus at most \((2l)^d\).
In particular \(l-m\le d\log_2(2l)\).

Choose a root with \(v_p(w_i)=-c<0\). Subtracting \(k\) from
the formula for the corresponding conjugate of \(R\) gives
valuation \(v_p(2)+v_p(k)+kc>v_p(k)\). Thus \(v_p(k)\)
is common to the three integers, hence zero. Differences have
valuation \(v_p(2)+kc\) for the smaller \(k\) of each pair.
In particular \(gc\) is a positive integer,
\(p^{v_p(2)+M}\mid B-M\) and \(B\ge4\). We have
\(t=l-m>l-n\ge2^{B+1}\) even for odd \(p\), since
\(3^B\ge2^{B+1}\). From \(t>g(B-M)\) one obtains \(l\le Bt\).
At \(t=2^{B+1}\) the inequality
\((2B-4)\log_2(2Bt)\le t\) holds with equality at \(B=4\),
using \(\log_2 B\le B/2\). It is strict for larger \(t\) by
monotonicity of \(t/\log_2(2Bt)\). This contradicts the norm
bound. In particular a nonzero stationary row has all cosines
zero and consists of signs.

The [independent Sage check](tools/audit_f4_classification_three_sines.py)
used polynomial gcds for all 16,648 primitive triples up to 50
over the rationals and all 286,516 up to 128 by degree-preserving
reduction modulo \(1,000,000,007\). A common factor over the
rationals of larger degree would survive primitive integral
reduction since the original leading coefficients remain units.
No exceptional gcd was found. These finite computations are
checks only.

For the frequencies \(1,m,n\), the implications match the
published wording and root convention in [Gutkin, pp. 378–380,
Conjectures 1–2](https://link.springer.com/content/pdf/10.1007/s00021-011-0071-0.pdf#page=16).
The exclusions of \(1,-1\) are essential. I checked that
\(S_k'''(1)=k(k^2-1)\) and that \(S_k'(-1)=-2(k^2-1)\)
for odd \(k\). Pairwise disjointness does not settle the
stronger individual irreducibility problem in
[Borisov–Filaseta–Lam–Trifonov, Conjecture 3](https://people.math.sc.edu/filaseta/trifmaterial/papers/noncycl.pdf#page=1).
No priority claim is made here.

## 10. An independent exclusion of the rank-two quartic

The potential quartic in [the nonzero-row analysis, §5](F4_NONZERO_ROWS.md)
is impossible. This exclusion is independent of the size and
direction of the first deformation. Let \(k_i\) be the three
distinct positive commensurable frequencies and
\(S(x)=(\sin(k_i x))_i\). Put \(D=\operatorname{diag}(k_i^2)\).
At the repeated stationary row \(R=S(x)\ne0\), §9 gives
\(R_i=\pm1\). The quartic would require
\(S(z), S'(z)\in\langle R,DR\rangle\) with \(S(z)\) independent
of \(R\). Write \(t=z-x\). Since all \(\cos(k_i x)=0\), this
gives
\[
 \cos(k_i t)=a+b k_i^2,\qquad
 k_i\sin(k_i t)=c+d k_i^2,\qquad b\ne0 .
\]
Write \(s=\sum k_i,\ h=\sum_{i<j} k_i k_j,\ f=\prod k_i\).
At the three distinct squared frequencies the cubic
\(q((a+bq)^2-1)+(c+dq)^2\) vanishes. Its constant term gives
\(c^2=-b^2 f^2\), so by replacing \(t\) with \(-t\) if
necessary take \(c=i b f\). Since
\(k_i^2-f/k_i=s k_i-h\), we obtain
\[
       e^{ik_i t}=A+B k_i,\qquad A=a-bh,\quad B=bs+i d.
\]
The case \(B=0\) would make the cosines equal, so \(B\ne0\).
The reciprocal equation now gives the polynomial identity
\[
 (A+B X)(2(a+b X^2)-A-B X)-1
                  =2bB(X^3-sX^2+hX-f).
\]
Comparison yields \(B^2=2b(A+Bs)\) and
\(A^2+2bAh+2bBf=1\). Thus
\[
  \prod_i(A+B k_i)=(A+Bs)A^2+B^2(Ah+Bf)=A+Bs .
\]
The left side equals \(e^{ist}\). Hence the real function
\(e^{-2\operatorname{Im}(t)y}-|A+By|^2\) has four distinct
zeros at \(k_1,k_2,k_3,s\). If \(\operatorname{Im}(t)\ne0\)
its third derivative never vanishes, contrary to Rolle's
theorem. For real \(t\) the polynomial has degree exactly two.
This proves the exclusion for all supports with the stated
sine-row hypotheses, including \(m(e)=0\).

## 11. Support degree on all eleven mixed supports

The [support-degree proof](F4_SUPPORT_DEGREE.md) passes the
following independent tests. For the primitive-character step I
used a different finite certificate. The
[standalone enumeration](tools/audit_f4_classification_support.py)
starts with the 24 actual positive roots in Euclidean coordinates,
keeps active height one and forms triples. For each exponent it
records all possible contributions to the restricted determinant
\[
      \sum_{\beta_1,\beta_2,\beta_3}
      \det(\beta_1,\beta_2,\beta_3,\lambda)^2 z^{\sum\beta_i}
\]
up to a nonzero constant. At an endpoint it requires a linear
determinant with nonzero coefficient vector of a single weak
sign on the given support. Thus this coefficient survives for
*every* choice of positive labels. The enumeration finds **two**
exposed binomials whose exponent differences have \(2\times2\)
minors of gcd one on each support. For example on support 13
the integral costs \((1,-1,1,2)\), \((1,-1,3,-2)\) in this
homogeneous layer give differences \((1,0,-1,0)\) and
\((1,0,-1,-1)\). Both costs are nonzero on letter 2, so the
removed factor contributes only a monomial in each case.

For each binomial, all integral orders in a relatively open
part of its normal hyperplane occur via the simple-root series
lifting argument. The transcendental free units give an embedding
of the function field since the prime has dimension three.
Divisibility of all these orders for \(z^{\lambda/g}\) would
force \(\lambda/g\) onto both exponent lines modulo a prime,
contradicting primitivity. This avoids the reflection argument.
In the version in the source note, the inactive coroot pairing
gcd one itself already works, since every inactive coroot pairs
to zero with the primitive weight.

On the slice \(z_j=1\) the angular coefficient \(B\) of the
primitive character is invertible even before passage to the
function field. The binomial Kummer argument and freeness
therefore give an integral cover of degree \(A/g\). On its
dominant Gauss map the affine extension adds a transcendental
scalar. Since \(v\cdot dY=0\) on the branch, implicit
differentiation in the full affine normal variables recovers
\(Y\) from \(P\). Leading-slice separation at a general branch
point then recovers the original critical point. Thus the
support degree is the full \(bA/g\), where \(b\) is the
projective Gauss degree. This does not supply the missing
angular comparison when \(m(e)=0\).

## 12. Fixed nonzero angular rows

The [nonzero-row analysis](F4_NONZERO_ROWS.md) has the correct
normalization degree in §1. The two orders of the normalized
ratios at infinity and the order \(2a'\) of their indicated
quotient force the degree to divide 2 and permit 2 only in
odd parity. The moving rank-two case uses a genuine constraint
on the kernel. The tangent to the moving row pair has equal
velocities up to signs, while the projected normal annihilates
no signed root. For fixed first rows the nonzero diagonal
entries already exclude the normal. In the moving rank-one
case the determinants in the changed row have different
parity, with nonzero jets using the triples \(1,K,K^3\)
and \(1,K,K^2\). The rank-two cubic Hessian in §5 has exactly
the displayed determinant up to scalar. The remaining rank-two
quartic has been excluded in §10 of this audit.

For the rank-one cubic in §§6–7, scaling the first entry of
each row in the basis \(R,B,DR\) to one gives second entry
\(t_i=X_i-a_i'X_i^2+\cdots\) and third entry
\(-X_i^2/2+(a_i'/3+C)X_i^3+\cdots\) by \(S'''=-DS'\).
The coefficient of \(t_i^3\) is thus \(-2a_i'/3+C\).
The resulting polar at equal \(t_i\) has nonzero order-three
coefficient when the \(a_i'\) differ. In the quartic axis
case the corresponding coefficient comes from differentiating
the second and third entries of orders one and three, giving
the nonzero factor \(3-1\). Corrections of order \(T\) in
the blowup ratios change the initial nodal value only at
second order, proving the stated length bound in these cases.

I found and checked a correction in §8. With \(d_i'=K-2K_i\)
and \(c_i=K_j-K_l\) cyclically, the Vandermonde kernel for a
zero of order at least four gives
\[
  \sin(d_i'x)=P K_i,\qquad d_i'\cos(d_i'x)=Q K_i .
\]
The entries are **multiples** of \(K_i\) because
\((d_j'^2-d_l'^2)/c_i=-4K_i\). The reciprocal expression
in an earlier draft would not follow. The corrected proof via
§9 of this audit applies since the nonzero absolute frequencies
are distinct, and the case of a zero frequency forces \(P=Q=0\).
For \(P=0\) and no zero frequency three distinct numbers
\(K/K_i-2\) cannot have one absolute value. This establishes
the order-three bound. The remaining order comparisons use
\(r\ge n-(m_0-3)q\), \(m_0\le4\) and \(4q<M\le n\),
giving \(n+3q<n+M,n+r,2r+(m_0-3)q\). The endpoint values
of \(A-4a\) in units of the label gcd are at least 23 and
11 respectively in full support. These length estimates are
verified here in the full-support setting.

## 13. Partial zero rows and a moving stationary line

I checked [partial zero rows](F4_PARTIAL_BASES.md) §§1–8.
With two independent zero-row derivatives, the quartic term
has binary factor \(xy(x^2-y^2)\). Its directional polar
at \((w_x,-w_y)\) evaluates to
\(-2 w_x w_y(w_x^2+w_y^2)\) up to the stipulated scale.
This confirms the isolation test and length 14. In the
proportional derivative case, \(s=2\) genuinely needs a
test. For example the C3 retained frequencies \(30,24,6\)
at \(a=\pi/6,\ b=\pi/2,\ c=5\pi/18\) give both signs
\((-,+,-)\) and \(c-a=2\pi/18\). There is no denominator
wall. After absorbing the signs at \(a\), the third sine
row is proportional to \((-1,1,1)\), and its derivative
is proportional to the frequency vector. The determinant
with columns \(K,K^3\) therefore vanishes to order two by
direct substitution. This is an example of the limiting
angular data only.

In §§4–5 the first shift is the same additive frequency
change in all three columns after doubling the B3 frequencies.
The parity requirements for the retained signed diagonals
use only the indicated long and short coroot lattices.
The transverse polynomial \(P=xy(x^2-y^2)\) satisfies
\(\Delta((x^2+y^2)P)=20P\). In the persistent case, the
second derivative along the radial line of the rescaled
transverse factor is \(-24BP(X,Y)\) by \(4B+C(X^2+Y^2)=0\).
It cannot annihilate a general projected normal with its
direction in a fixed finite list.

The deformation argument in §§6–7 needs the cylinder boundary
and finite length, since the special polar can have a critical
line. In a bounded finite family over the interpolation disc,
each local component has dimension at least one by the three
equations. It cannot be vertical. Lifting an interval and
integrating by parts controls the value error by the norm of
the right side times the cylinder diameter. At parameter zero
the original torus letters and rational log derivatives make
the equations algebraic over the parameter field. The local
solutions tending to the fixed center are Puiseux branches,
and coefficient conjugation preserves that condition. Hence
the degree lower bound applies under the stated boundary
test.

For the upper bound, setting \(x=zX,y=zY\) on the central
fiber gives \(N=(s+2)^2\) transverse solutions with lengths,
four at the axis, and no infinity contribution. Away from
the axis the residual derivative has order \(s+2\), giving
\((N-4)(s+2)\). Near the axis the linear change contributes
four derivatives of order \(t-1\), and the cosine change
four of order \((3t-s)/2-1\), since the binary polar splits
in \(X\pm iY\). The fourfold product is single-valued even
when individual powers are fractional. The bounds in §8
then give at most \(8,23,56\) and \(26,21,52\), respectively.
The only marginal support-degree comparison is the equal-label
case. In that case the two displayed multiple-angle expressions
exclude positive \(s\) for a nonzero third row, as needed.

## 14. The exact Gauss table

The [Gauss calculation](F4_GAUSS_COUNT.md) is consistent with
the [direct original-torus check](tools/audit_f4_classification_gauss.py).
I computed the actual linear-layer matrix \(M\) in the four
simple-root coordinates. With one rational normal \(v\in\ker
\lambda\) per test, the four polynomial equations \(Mv=\lambda\)
already force all four root coordinates nonzero. Only on 13
exclude \(1+z_2=0\). Gröbbner standard monomials and ideal
membership give the quotient lengths and the unit tests for both
\(\det M\) and the Jacobian of \(Mv-\lambda\). For both the
minimum labels and an unequal positive test on each support,
the lengths are \(4,2,10,1,5,1,1,3,2,1,1\) in the displayed
order. These 22 exact tests avoid angular covers entirely and
are checks on the general argument.

The general count in the source note follows by its degree and
simplicity bounds. In §4 on 13 the leading angular equation
\(h m_1+(-1+yC'/C)m_2=0\) after multiplying by \(xs\) is
essential. The active masses alone would not imply the claimed
slope. With that equation (now included) \(m_2=-m_1\) forces
\(yC'/C=h+1\), making \(m_2=h m_1\), impossible. On 14 the
two bidegree \((4,4)\) equations meet with total length 32.
The eight common section zeros and the four distinct corners
leave at most 20 on the angular cover. The nondegenerate points,
including the branch \(t=x+O(x^2)\) near the apparent pole,
give the matching lower bound after simultaneous negation.
In particular the table compares normal degrees on the active
scaling quotient, with the radial factor supplied separately
by §11.

## 15. A short transverse count for the one-wall pair

The following is an additional deduction extending [the polar
review, §§17–18](F4_POLAR_REVIEW.md) to arbitrary mixed
support **when \(m(e)\ne0\)**. The hypotheses are two
proportional sine bases, exactly one angular denominator wall
and a third nonzero sine row. Use the notation there, with
\(h=n_{\rm omitted}\), \(j=1,2\), and denote the longitudinal
displacement by \(T\). The wall need not pair nontrivially
with the limiting target. The count also works for a fixed
center with \(j=0\). A moving center with \(j=0\) must first
be handled separately.

First, the two aligned bases at \(\xi_1,\xi_2\) have the
property
\[
    (E_l-E_{l'})(\xi_1\pm\xi_2)\in 2\pi\mathbb Z
\]
for every pair of retained frequencies, since the old
cosines have the same sign pattern up to overall sign.
A retained gap of one forces both diagonals to be pinned.
If the terminal retained label is zero in ordinary notation,
the smallest frequency is \(1/2\) in B3 or \(1\) in C3 and
both axes are pinned. Thus a single wall here requires all
three retained labels positive. The [degree table](F4_GAUSS_COUNT.md)
gives \(N=bA/g\ge38\), including the weights with omitted
ordinary label zero.

Let \(X,Y\) be the transverse variables and
\(C=XY(X^2-Y^2)/B\) the squarefree binary cubic after removing
the pinned line. Write the normalized potential in the orthogonal
chart up to a unit as
\[
           C\,H(X^2,Y^2,T)+u^h f_1(X,Y,T)+O(u^{h+1}).
\]
Here \(H(0,0,T)\) has order \(j\) and the initial homogeneous
angular term is \(C\) times \(T\) for \(j=1\), or \(C\)
times \(X^2+Y^2-10T^2\) for \(j=2\), up to nonzero constants.
Since \(m(e)\ne0\), the normalized potential and gradient have
order \(D=a-A/p>0\). Thus \(D\ge h\). Indeed the derivative
of the potential along \(u\,d/du\) has order \(D\). Contributions
from angular velocities have higher order, and differentiating
the discarded analytic unit at fixed angles contributes only
\(O(u^{D+1})\). In particular the normal polar has order
\(\gamma=D+1/p>h\).

We check that the old angular gradient has order **strictly
greater** than \(h\). Write \(q\) for the minimum angular
displacement order in \(u\). If \((j+1)q\ge h\), this follows
from \((j+2)q>h\). Otherwise the original Hessian leads at order
\((j+1)q\), and the test of the polar review, §9, forces the
leading projective displacement to the sole triple point,
the \(T\)-axis. With transverse order \(r>q\), the original
transverse Hessian then forces \(jq+r\ge h\), by the invertible
polar Hessian of the binary cubic at a general transverse
normal. Indeed if \(jq+r<h\) it leads alone, since differentiating
in \(T\) instead of a transverse variable gains at most \(q<r\)
in order. Now \(jq+2r>h\) and \((j-1)q+3r>h\), which bound
the transverse and longitudinal derivative orders from below.
Infinite transverse order causes no problem. These estimates
do not require \(q<b\) for the adjacent gap \(b\).

Use the complement \(\ker m\) and general affine normal of
[the deformation comparison](F4_PARTIAL_BASES.md), §6. Passing
to this chart multiplies \(u\) by an angular monomial unit.
Let \(W(T)\) be the coefficient of \(u^h\) in the corresponding
fixed-normal angular polar on \(X=Y=0\). This coefficient uses
only the first shifted determinant and its units, since
\(C\) vanishes to transverse order three on the axis. By the
preceding estimates \(W(0)=0\). In detail the old gradient
is \(o(u^h)\), the leading normal change is \(o(1)\) and the
actual polar has order \(\gamma>h\). The angular center is
fixed since \(j\ge1\) means the old nonzero row belongs to
a fixed proper plane. Thus \(W(0)=0\) holds identically in
the three independent projected normal components.

We need a bound on \(\operatorname{ord}_0 W'(T)\). In this
paragraph the prime is the ordinary derivative with respect to
\(T\). If both shifted sines vanish, the retaining argument of
§17 of the polar review applies unchanged. Otherwise in the
axis-wall case or the diagonal case with nonzero shifted cosine,
the shifted potential on the axis is
\[
 A_1(T)=c_0 e^{c_1T}
     \frac{\det(1,K,w(T))}
      {\sin(\kappa y)(\cos y-\cos\xi_1)(\cos y-\cos\xi_2)},
 \quad y=\xi_3+T,\quad \kappa=1/2\ (B_3),\ 1\ (C_3).
\]
Here \(K_l=E_l+s\), \(w_l(T)=\cos(E_l\xi_1)\sin(K_l y)\)
and \(c_0\ne0\). This follows by the first transverse jets in
§17 and the signed Weyl denominator. Its unpinned factors in
the third argument are exactly the three displayed factors up
to monomials. The denominator is a unit at \(T=0\). Its Fourier
support has at most six terms, with absolute frequencies at most
3. The numerator before the exponential has six nonzero terms
at the distinct signed \(K_l\), since the two other frequencies
differ. As \(\max K_l>3\), multiplying by one exponential
cannot make these supports identical. Thus \(A_1\) is nonconstant.
The coefficient of the longitudinal component of the normal
in \(W\) is \(A_1'\). In particular \(A_1'(0)=0\).
Clearing the denominator of \(A_1(T)-A_1(0)\) leaves a nonzero
sum of at most twelve exponentials, so its order is at most 11
by the derivative Vandermonde. Hence
\(\operatorname{ord}_0 W'\le9\) for the general normal.

For a diagonal wall with zero shifted cosine the potential
on the axis vanishes and its transverse linear term is a
unit in \(T\) times \((X+Y)\det(1,K^2,w(T))\), up to signs.
Thus \(W\) is the determinant times a unit times a nonzero
linear form in the normal. The determinant has six nonzero
exponentials, so \(W(0)=0\) yields
\(\operatorname{ord}_0 W'\le4\).

Finally repeat [the cylinder count](F4_PARTIAL_BASES.md), §§6–7,
with this binary cubic instead of the quartic. The initial polar
has degree \(j+2\), is projectively smooth away from the axis
and restricts to a squarefree form at \(T=0\). The first
assertion follows as in §3 of the polar review, since the
only point of multiplicity at least three of the initial
potential is on the axis. For \(j=1\) the restriction is
a nonzero multiple of \(C\), and for \(j=2\) a general
binary polar of the squarefree \(C(X^2+Y^2)\). It follows
that the transverse equations have rank \((j+1)^2\),
with one simple root at the axis over the punctured longitudinal
disc. The other roots contribute
\(((j+1)^2-1)(j+1)\) by homogeneous rescaling and the residual
derivative test. On a sufficiently small fixed \(T\)-circle
the simple axis root displaces by \(O(u^h)\) by the implicit
function theorem, uniformly for bounded interpolation parameter.
The old polar vanishes to transverse order two, so its
longitudinal derivative there is \(O(u^{2h})\). The residual
equation consequently has leading term \(u^h W'(T)\),
since the interpolation error has order greater than \(h\).
Its winding contribution is at most nine. Thus the actual
deformed length is at most
\[
                ((j+1)^2-1)(j+1)+9\ \le\ 33 <38 .
\]
This contradicts the necessary support degree, including at
\(h=1\). The same argument for a fixed center with \(j=0\)
uses transverse rank one and zero off-axis contribution.

## 16. Unpinned nonzero sine rows with nonzero radial pairing

The same comparison deals with the remaining exact triple line
in [the nonzero-row note](F4_NONZERO_ROWS.md) for every mixed
support when \(m(e)\ne0\). The fixed-center rank-two cases
are covered by the original cubic analysis and §10 here.
For the rank-one cases with no exact triple line the projected
normal is general in three dimensions, so that the same cubic
argument and lengths at most 9 in §§6–7 of the source note
suffice, using \(\min N=14\) by §14 above. The all-stationary
case still requires the separate cosine-center argument.

After the sign changes on an exact triple line, let \(T\)
translate all three angles together, and let \(X,Y\) be a
basis of their sum-zero displacements. The raw face is the
binary Vandermonde \(C(X,Y)\) times a unit or times a function
with first term a nonzero multiple of \(T\). Thus \(j=0\)
or 1 in the notation of §15. If all shifted translations agree
modulo \(\pi\), all terms retain \(C\). For \(j=0\) the
transverse Euler derivative excludes the arc. For \(j=1\)
the derivative in \(T\) of the remaining factor is a unit
while that factor tends to zero, contradicting the bounded
angular logarithmic derivatives.

Otherwise the first shifted determinant vanishes on the exact
line but its angular derivative is the row \(\ell(T)\) in
§3 of the nonzero-row note. The proof in §15 of \(W(0)=0\)
applies to this binary cubic with the same transverse estimates.
Here \(W(T)\) is a unit times \(\ell(T)\) contracted with a
general constant angular normal. By the corrected determinant
bound in §12 above it has order at most three. Consequently
the residual derivative has order at most two. The cylinder
argument applies to the leading forms \(C\) and \(TC\),
yielding length at most
\[
                  ((j+1)^2-1)(j+1)+2\ \le\ 8 <14.
\]
This uses no lower bound on the omitted shifted label.

## 17. Scope of the strict-weight polar arguments on 23, 123, 234

Here is a separate check of the transfer to these three supports
in the connected-facet problem with \(m(e)\ne0\). In applying
the [rescaled cubic obstruction](CUBIC_VERTEX_OBSTRUCTION.md),
replace the simple characters \(\alpha_i\) at the vertex by
the four unimodular first-layer characters \(\beta_i\) of
[the mixed geometry proof, §7](F4_MIXED_GEOMETRY.md).
The only replacement at an inactive end \(i\) adjoining \(j\)
is to use \(\alpha_j,\alpha_j+\alpha_i\) with the common
coefficient \(a_i=a_j/2\). Thus
\(\lambda=\sum b_i\beta_i,\ A=\sum b_i\). Every \(b_i>1\)
already for active middle labels \(1,1\). On the limiting
normal space the support is \(c\prod\beta_i^{b_i/A}\), the
limiting branch is its differential, and the full weighted
support is \(c'u^{1-A}\prod\beta_i^{b_i}\). These statements
follow directly from the diagonal leading Hessian and
\(z^\lambda=1\). The no-line and nonrational-slice arguments
in the cubic obstruction use positive coefficients greater
than one, spanning and the real form. These are unchanged
by this replacement. Repeated pullback uses an actual general
fold on the lifted branch, supplied by the same mixed geometry
proof. In particular the rescaled cubic tests at the ties use
the true transverse support of the wall weight.

The [polar review](F4_POLAR_REVIEW.md) §§4–10 needs only the
positive **shifted** labels for its radial comparison, except
the argument with a unit after division in §9. There at least
three different positive angular roots are pinned, because
\(d=r_0\ge3\). The target can be orthogonal to at most two
positive roots in the entire F4 system on these supports:
its stabilizer root system is conjugate to the subsystem on
the missing ends. Thus some pin has derivative of order
exactly \(D\), enough for both contradictions there.
The same support substitution supplies the cubic tests in
§§13–15. In the initial short-length applications in §§13
and 16, after dividing by at least two pins the angular order
is at most four, giving length at most 8. After one pin in
the one-base and no-base cases it is at most three. On these
supports the available degrees are at least \(24,38,38\),
respectively. The potentially larger one-wall length
comparison is replaced by §15 here. A varying third row
giving a squarefree transverse cubic in §16 uses the fixed
binary cubic up to scalar, so its angular limit need not be
declared fixed. Unpinned nonzero rows are treated in §16 of
this audit.

This verifies which parts of the strict-weight arguments
transfer in the stated chart. It does not infer from the
strict case the separate estimates when \(m(e)=0\).

## 18. A first-shift obstruction when \(m(e)=0\)

This is a new deduction for a **fixed** angular center on any
mixed support. Use [the orthogonal-support note](F4_ORTHOGONAL_SUPPORT.md),
§§1–2, with the convention
\[
 \epsilon=\beta u^\delta(1+o(1)),\qquad
 d=a-A\delta,\quad \gamma=d+\delta,\qquad
 \phi=u^a\chi=\sum_{i\ge0}u^i\phi_i(Z).
\]
Write \(F_i=(\partial_Z\phi_i,(a-i)\phi_i)\), the angular and
radial coefficients of the normalized gradient, and let \(v\)
be the moving conormal with leading value \(v_0=w+se\).
Then necessarily
\[
                 \gamma>1,\qquad F_1(0)\in\mathbb C m .          \tag{A}
\]
In particular if the center has a pinned angular root on
which \(m\) is nonzero, both \(\phi_1(0)\) and its angular
gradient vanish, because each radial layer is invariant under
the pin and \(a>1\).

Indeed, with \(L=v\cdot u^aF\), the radial Hessian equation
at fixed \(v,Z\) gives
\[
      aL=\sum_{i\ge1} i u^i v\cdot F_i(Z),\qquad
              L\sim\beta^{1-A} P\,u^\gamma/A .
\]
Thus \(\gamma\ge1\), and \(\gamma>1\) implies (A) directly
by generality of \(v_0\). Suppose \(\gamma=1\). Set
\(T(v_0)=v_0\cdot F_1(0)\), a nonzero linear form, and
\(c=\beta^{-A}\). Then
\[
    \delta=(a-1)/(A-1),\qquad
    \beta^{1-A}=\frac A a\,\frac{T}{P},\qquad
    a f_0+(a-1)\phi_1(0)=\frac A a\, T\frac{P_s}{P},              \tag{B}
\]
where \(\phi_0(Z)=u f_0+o(u)\) on the arc. This last estimate
follows from the radial gradient equation at order one.

The exact target expansion gives
\(\partial_Z\phi_0=u^{1-\delta} C(u)m+O(u)\) with \(C(0)=c\).
Log differentiation along the arc shows that \(m\cdot Z\)
has order at least \(\delta\), since each displacement has
positive order. Write \(z\) for its coefficient at
\(u^\delta\). Differentiating also in the parameters at fixed
\(u\) gives
\[
                    f_0=\delta c z,\qquad df_0=c\,dz .
\]
Thus \(f_0^{A-a}=c_0(T/P)^A\) for a constant \(c_0\), possibly
zero. The statement follows either by logarithmic
differentiation or by treating \(f_0=0\) separately. All these
functions may be taken on a finite extension of the normal
field, where the only elements with zero parameter differential
are constants.

Substitute \(f_0\) from (B). This is an identity on the
irreducible support function field, and hence on the local
branch at \(s=0\) of §1 of the orthogonal-support note. On
that branch \(P_s=0\) when \(s=0\), \(P\ne0\), and \(P(w,0)\)
is nonlinear in \(w\). For the last point, at the controlled
fold the projective normal map is étale and the critical-locus
map to \(Y=dP\) is immersive. Thus \(D^2P\) has rank two.
The mixed derivatives \(P_{ws}\) vanish on \(s=0\) by the
reflection, and \(P_{ss}\ne0\). Hence the \(w,w\) block has
rank one there. On the three twin-coordinate supports this
also follows from the monomial formula by restriction to
\(s=0\), which identifies one pair of equal-exponent factors.

If \(\phi_1(0)\ne0\), equation (B) makes \(f_0\) a nonzero
constant on \(s=0\), forcing \(P(w,0)\) proportional to the
linear form \(T(w,0)\), impossible. If \(\phi_1(0)=0\), the
linear form \(T\) is independent of \(s\) and nonzero for
general \(w\). On \(s=0\) we obtain \(f_0=0\), so \(c_0=0\)
and \(f_0\) vanishes identically. Equation (B) now contradicts
\(P_s\ne0\) generically. This proves (A).

I separately checked the orthogonal length argument. The
identity \(\partial_\tau B=\beta^{-A}\) follows by
differentiating \(B=r(P/(A P_s)-s)\) and
\(\tau=-(A-1)\beta P/A\) at fixed \(w,r=\beta^{1-A}P_s\).
It recovers \(s\) from \(B\), and
\(\beta^{-A}=(-(A-1)/A)^A P^A/\tau^A\). The valuation of
\(f_s\) at the simple zero proves the binomial irreducibility.
The substitution for the fixed normal must occur after the log
derivative identity, as in that proof. The interpolation estimate
requires orders strictly greater than \(\delta\). The next
application checks this before using the length comparison.

## 19. One wall, two proportional bases and a nonzero third row when \(m(e)=0\)

**Theorem.** A competitor with \(m(e)=0\) cannot have the
one-wall configuration of [the polar review, §§17–18](F4_POLAR_REVIEW.md)
with \(j=1,2\). This proof is a further project deduction.
We work in the original signed angular coordinates of §15 here.
The longitudinal displacement is \(T\), the transverse pair
\(X,Y\), and all orders are in \(u\).

### Reduction and initial polar

Section 15 showed that all three retained ordinary labels are
positive. Since \(m(e)=0\), only support 123 on B3 and 234
on C3 occur, with omitted shifted label one. The angular
target \(m=(m_X,m_Y,m_T)\), up to common scalar and signs
and permutations, has three distinct positive rational absolute
coordinates satisfying the strict triangle inequalities.
For B3 the dominant weight is \((x+y+z,x,y,z)\) with
\(x>y>z>0\). Reflecting in the all-positive short half-sum
takes the inactive root to the first coordinate axis and
the remaining absolute coordinates are \(x+y,x+z,y+z\).
For C3 the dominant weight is \((2x+z+d_4,x,x,z)\) with
\(x>z>0\). A signed permutation taking the inactive root
to \(e_1+e_2\) gives the angular coefficients
\(2x,2x+2z+d_4,2x+d_4\) in the three frequency coordinates.
The stabilizer of the radial root acts by signed permutations,
so these lists suffice. The inverse Cartan coefficients give
\(A>4a\) in B3 and \(A>6a\) in C3, hence \(\delta<1/4\).
The single pin pairs nontrivially with \(m\).
Since \(j\ge1\), the angular center belongs to a fixed finite
list by the plane condition on the third row. Thus §18 gives
\[
                       \phi_1(0)=0,\qquad \phi_1'(0)=0 .         \tag{C}
\]
Here the prime denotes the full angular differential.

Write \(W=\ker(m|_E)\). The initial term \(H\) of the old
face after division, up to constant, is
\[
  H=C(X,Y)T \quad(j=1),\qquad
  H=C(X,Y)(X^2+Y^2-10T^2)\quad(j=2),
\]
where \(C=Y(X^2-Y^2)\) or \(XY(X+Y)\). For general \(w\in W\),
the projective polar \(\partial_w H\) has just one singular
point, an ordinary node on the \(T\)-axis. Its restriction
to \(T=0\) is squarefree. Indeed the transverse projection of
\(W\) is onto, giving the binary tests of §15. To check the
projective singularities when \(w\) is confined to this plane,
first observe that \(H|_W\) is squarefree. For \(j=1\) this
uses the distinct nonzero absolute coordinates. For \(j=2\)
the restricted quadratic is nonsingular by the triangle
inequality, since \(m_T^2\ne10(m_X^2+m_Y^2)\). It does
not vanish on a factor line of \(C\), as the required rational
squared ratio would be \(1/10\) or \(1/5\).

At a projective singular point of the general polar, varying
\(w\) forces \(\nabla H\) proportional to \(m\). Such points
form a finite list. The common projective zero set of these
two partials along \(W\) cannot contain a curve, since a
curve meets the projective line of \(W\) and \(H|_W\) is
squarefree. Thus \(H''\) must kill \(W\) there. When
\(\nabla H=0\), a transverse double point has Hessian of
rank two and only the axial triple point remains. For
\(\nabla H\ne0\), the point is off \(H=0\), by Euler and
the same squarefree restriction. Its Hessian would have
to be a nonzero multiple of \(m^2\). This is impossible
for \(j=1\) by the \(TT\) entry. For \(j=2\), write
\(R=(X,Y)\), \(n=(m_X,m_Y)\), \(t=m_T\).
The \(TT\) and mixed \(T\) entries give
\(T\,\nabla C/C=n/t\), and \(R\cdot n=3tT\) by Euler.
Here \(T\ne0\) by \(H_T\ne0\). Proportionality of the
gradient gives
\[
             2R=-(R\cdot R+10T^2)n/(tT).
\]
Taking the scalar product with \(R\) gives \(R\cdot R=-6T^2\),
whence \(R=-2Tn/t\) and \(3t^2=-2n\cdot n\), impossible.
At the remaining axial point the binary cubic has a
nondegenerate general quadratic polar, proving the node claim.

### The first shift at the axis

Take \(s_*=1/2\) in B3 and \(1\) in C3 and put
\[
   K_l=E_l+s_*,\qquad \eta_l=\cos(E_l\xi_1),\qquad
   V_l(T)=\eta_l\sin(K_l(\xi_3+T)).
\]
We have \(V(0)\ne0\). Indeed if it were zero, the old
nonzero third row after the column signs would be proportional
to a sign vector in \(\langle E,E^3\rangle\). Equal signs
are impossible by independence of \(1,E,E^3\). For two equal
and one opposite sign, the odd cubic with values \(1,1,-1\)
forces the third frequency to be the sum of the other two.
The phases \(e^{i E_l(\xi_3-\xi_1)}\) are the signs times
\(e^{-i s_*\xi_3}\) up to a common sign. Multiplying the
first two then forces \(e^{-i s_*\xi_3}=\pm1\), so the old
row was zero after all.

For an axis wall the second shifted sine cannot vanish, or
the second axis would be pinned as well. For a diagonal wall
the two shifted sines are nonzero for the same reason. The
first shift has the three expansions in §17 of the polar
review. When the shifted cosine is nonzero on a diagonal
wall, its value on the axis is a unit times
\(J(T)=\det(1,K,V(T))\), and its transverse linear term
modulo \(J\) is a unit times
\((X+Y)\det(1,K^2,V(T))\). By (C) we would have
\(J(0)=J'(0)=0\) and \(V(0)\) a constant vector. Then
the signed cosines at these three phases agree up to signs
and \(V'(0)\in\langle1,K\rangle\). A triple
\((\pm K_l)_l\) affine in \(K_l\) must have all signs
equal, since two already agree. Consequently the signed
cosines agree, including if zero. Subtracting \(s_*\xi_3\)
in the arguments makes the old nonzero row constant, impossible
in \(\langle E,E^3\rangle\).

For an axis wall the first shift, up to a common analytic unit,
has no linear terms in \(X,Y\) for any \(T\). Its restriction
to the axis is a nonzero multiple of \(J(T)\). Thus by (C)
the order \(t_0\) of \(J\) is at least two and by the convexity
test of [partial bases, §8](F4_PARTIAL_BASES.md) at most three.
For a diagonal wall with zero shifted cosine the first shift
is a unit times \(X+Y\) times a function even in \(X,Y\),
whose axial restriction is a nonzero multiple of
\(J_2(T)=\det(1,K^2,V(T))\). Here \(1\le t_0=\operatorname{ord}J_2
\le2\) by (C) and the three-square argument in §17 of the polar
review. Terms from the first radial derivative of the denominator
unit multiply the old face, which is divisible by \(C\) and
does not affect any of these axial tests.

### Displacement bound

Let \(q=\min\operatorname{ord}(X,Y,T)\). If
\((j+1)q<1\), the initial polar gradient alone forces the
axial direction by the projective test above. Thus \(T\)
has order \(q\), the transverse order \(r\) exceeds \(q\),
and \(jq+r\ge1\) by the original binary Hessian, as in §15.
In every case, including \((j+1)q\ge1\), the old angular
gradient has order at least \(1+q\) and (C) gives
\[
                         d\ge \min(1+q,2).
\]
An identically zero displacement uses the right-hand bound 2.

We claim \(q>\delta\). Otherwise \(q<1/(j+2)\) and the
previous axial bounds apply. In the longitudinal row of the
angular conormal equation the original mixed Hessian entries
have order at least
\[
                  (j-1)q+2r\ \ge\ 2-(j+1)q>1+q .
\]
The original \(TT\) and radial mixed entries are later still,
by \(r>q\). For the axis wall the first shift now contributes
only its longitudinal second derivative at order
\(1+(t_0-2)q\le1+q\), a nonzero coefficient times \(w_T\).
Indeed the \(X,Y\) dependence before the common unit starts
quadratically and the mixed derivatives are later. For the
diagonal wall the only contributions at
\(1+(t_0-1)q\le1+q\) are its two mixed terms giving a
nonzero multiple of \(w_X+w_Y\) after signs. The \(TT\)
entry is later by \(r>q\), and the radial mixed entry is
later in either case. Unit derivatives only multiply higher
orders of the first gradient and value. Both linear forms
on \(W\) are nonzero, a contradiction.

### Shrinking cylindrical comparison

Choose a rational \(r_0\) with
\[
          \delta< r_0<\min(q,1/(j+2)),\qquad \rho=u^{r_0}.
\]
Use the substituted polar of [orthogonal support, §§2,4](F4_ORTHOGONAL_SUPPORT.md)
and interpolate its gradient error, which is \(O(u^d)=o(u\rho)\).
Take \(|T|\le\rho\), \(\|(X,Y)\|\le R_0\rho\) with a large
fixed multiplier \(R_0\). After rescaling all coordinates by
\(\rho\), the initial transverse equations at this scale are
those of \(\partial_w H\), since \(u=o(\rho^{j+1})\).
The restriction at \(T=0\) is squarefree. Thus no transverse
boundary root occurs for \(R_0\) sufficiently large, and the
transverse length is \(N_0=(j+1)^2\) by preparation at
\((u,T)=0\), as in §15. On \(|T|=\rho\), rescale by the
complex \(T\) itself. Exactly one simple root limits to the
axis by the nondegenerate transverse polar. All others have
nonzero limiting longitudinal derivative after division by
\(T^{j+1}\), by the projective test. Their product has winding
\((N_0-1)(j+1)\) by the same continuity argument as in §15.

At the simple axial root \(X,Y=O(u\rho^{-j})\). Indeed the
unperturbed polar, even with its varying direction, vanishes
to transverse order two on the axis, with transverse Hessian
\(\rho^j\) times a uniformly invertible matrix on the circle.
The first shifted gradient is \(O(u)\). Equivalently after
division by \(T^{j+1}\) the transverse implicit equations
move the simple origin by \(O(u\rho^{-j-1})\).
The longitudinal derivative of the old polar is then
\(O(u^2\rho^{-j-1})=o(u\rho)\), using \((j+2)r_0<1\).
The first shift's error from moving off the axis is also
\(o(u\rho)\). Its leading longitudinal derivative on the
axis is \(u\) times a series of order \(t_0-2\) for an axis
wall, or \(t_0-1\) for a diagonal wall, by the jets above.
The \(u^\delta\) change in polar direction preserves this
order and perturbs its leading coefficient by \(o(1)\).
Both orders are at most one. This excludes all boundary
zeros uniformly in interpolation and bounds the axial winding
by one. The same test on circles of every fixed positive
multiple of \(\rho\) gives a common count. Equivalently any
Puiseux solution in the cylinder has all orders strictly
greater than \(r_0\), since its initial direction at equality
would have to be axial and is excluded by this last test.

By the shrinking comparison a competitor therefore requires
\[
            2a-1=D_e\le ((j+1)^2-1)(j+1)+1 .
\]
For \(j=1\) the right side is 7 and \(D_e\ge11\).
For \(j=2\) it is 25, leaving only \(a\le13\).

### The small-height check

The [rational polynomial certificate](tools/audit_f4_classification_orthogonal.py)
checks precisely these remaining possibilities. The positive
retained labels in frequency-gap order have height coefficients
\((2,4,3)\) in B3 and \((1,2,3)\) in C3. There are 5 and 31
triples respectively of height at most 13. Take the old
frequencies, doubled in B3, and divide by their gcd. Gcd one
before division forces both axes pinned, leaving 4 and 8
triples respectively. For the primitive frequencies \(k_i\),
subtract the first base angle from the third, absorbing the
column signs. In the corresponding primitive angle \(t\)
the old determinant \(\det(k,k^3,\sin(kt))\) is a nonzero
constant times
\[
  \sin t \sum_{\rm cyc}
       (k_j^2-k_l^2)\,U_{k_i-1}(\cos t)/k_i ,
\]
where \(U\) denotes the Chebyshev polynomial of the second
kind. The third row is nonzero, so \(\sin t\ne0\).
For each remaining triple the polynomial in \(\cos t\) has
no repeated root away from \(1,-1\), by the exact gcd check.
This rules out \(j=2\) and proves the theorem.

## 20. Additional checks of the perpendicular-target arguments

I checked the [orthogonal degree estimates, §§3 and 5](F4_ORTHOGONAL_SUPPORT.md).
For the twin-coordinate supports the factors involving \(s\)
have equal powers and distinct zeros, giving derivative degree
\(2a_i-1\) exactly. For 12 the limiting angular equation at
infinity gives \(Z=4(X+Y)\) from the third logarithmic
derivative and \((X-Y)^2=-3(X+Y)^2\) from the difference
of the other two. These intersection points are simple
and away from the zeros of their product. For 34 the height
on the nonconstant attachment is \(6d_3+3d_4\) and the two
varying coefficients have distinct zeros. The bounds for the
terminal inactive directions of 13, 24 and the one-angular-letter
supports 124, 134 come from simple roots of the displayed
limiting angular equations. The tests at infinity concern
solutions of the Gauss equations after deformation. They
allow vanishing of an original attachment at the limit.

For the intermediate directions of 13, 24 one has
\(Q_1=(h+x)t^{-1}+(h-x)t\). The leading term of \(B_\pm\)
in the two cases gives precisely the lost factor \(b'/2\)
in the pole after using \(t^2=\ell z\). The four distinct
values of \(x\) are \(\pm(1\pm y)/j\) for general \(y\).
On 14 in the \((1,1)\) direction differentiation of the
two limiting factors gives
\(2a'(z^2+1)+b'(z+1)^2=0\), with two distinct roots away
from \(0,\pm1\). In the \((1,0)\) direction the finite pole
test at \(x=1\) has leading factors
\(z((h+1)C+yC')\) and \(z-C+yC'\). At \(y=0\) the critical
value in \(z\) is attained at \(a'C/(a'+b')\) and the
remaining power of \(C\) is \(2a'+b'\). This verifies both
nonvanishing and simplicity required for the further pole.

For [the nonzero rows, §§9–10](F4_NONZERO_ROWS.md), the
restriction argument in its no-triples case is valid even
for nodal cubics and quartics since a repeated factor meeting
\(m=0\) would give Hessian rank at most one at an ordinary node.
The two affine row curves in the determinant proof have tangency
equations \(2X_i=c b_i'\) or \(3X_i^2=c\) for a fixed slope.
The resulting intercepts force coincidence, leaving the stated
ordinary nodes. The two triple forms can be treated directly
by their projections to the binary cubic. If a broader
restriction test allowing arbitrary ordinary triples is used,
the following detail supplies the missing local argument.
For degree greater than three, at the intersection of a repeated
factor with \(m=0\) the tangent cubic would also have a repeated
factor, contrary to an ordinary triple. In degree three the
identity \(Q=c m^3+\ell^2 r\), if \(c\ne0\), gives
\[
      6c\|m\|^2 m+2\|\ell\|^2 r+4(\ell\cdot r)\ell=0
\]
by harmonicity. An isotropic \(\ell\) is impossible by
reality of \(m\), and otherwise \(r\) belongs to
\(\langle m,\ell\rangle\). The resulting binary cubic has
a polar in the direction annihilating \(m\) with two distinct
linear factors, since \(Q\) reduced requires the coefficient
of \(\ell^3\) to be nonzero. The sole projective singularity
of this polar is the vertex of the binary form.

In the split triple case the value at the transverse stationary
point has first correction proportional to the difference of
the two relevant normal coordinates, hence nonzero even on the
normal plane. Its length is at most 9. In the equal triple case
the estimates \(q\ge1/2,\ d\ge3/2,\ r\ge1/4\) give the needed
strict inequalities on the shrinking cylinder with
\(\delta<r_0<1/4\). In particular the axial derivative error
from the old polar is \(O(u^{2-2i r_0})\), strictly later than
\(u^{1+(l-1)r_0}\) for \(i\le1,\ l\le3\). The winding
contribution is at most two there, as claimed.

Finally I checked [the partial-zero argument, §§9–13](F4_PARTIAL_BASES.md).
In the signed frequency variant the degree estimate at an odd
prime is \(2B-3\), paired with the stronger lower bound
\(3^B\ge2^{B+2}\). The norm argument of §9 here still works
with the inserted signs. For the projected base test, a
nonunit valuation would force the two consecutive smaller
frequencies to be divisible by the same prime. The strict
convexity for \((\sinh v/v)^2\) in \(\tanh^2v\) follows
from the positive power series in the note. At a root of
unity the bound on \(v_p(1-\zeta)\) then leaves at most
two integer frequencies. The weighted interpolation test
uses the maximum of \(D-\omega_i\) to bound the minimum
displacement order, exactly as required. At contact three the
sine-square interpolation gives \(\exp(i k_j c)=
s(k_j-i t)/(k_j+i t)\), ruled out by the signed lemma.

In the remaining critical-line case with \(s>0,t=2\), the
two transverse Hessians diagonalize in \(x\pm i y\).
Their cancellation gives \(X^2=Y^2\), so the first transverse
quartic gradient \(B_4\) is nonzero. Euler and the Hessian
relation give the quadratic gradient \(-3B_4\).
At \(q=2r\) cancellation of the transverse gradient forces
the linear gradient \(2B_4\), contributing \(4w\cdot B_4/Z\)
to the longitudinal row, hence the contradiction with
\(s+4\ne0\). On the shrinking boundary equality would
require \(\kappa=1/(4+s)\), specifically excluded. I
independently enumerated the small C3 triples with
\(3n_2+2n_3+n_4\le32\) and the required divisibilities.
The six triples give precisely the five primitive Chebyshev
polynomials in the table, all squarefree off the endpoints
after removing the endpoint factors.

## 21. Dependency audit for the direct proof and restriction to a line

The [single-fold proof](F4_SINGLE_FOLD_GUIDE.md) can be read
without an alternating-group, parity, or prior F4 permutation
result. In the determinant table in [the session, §2](F4_CLASSIFICATION_SESSION.md)
use the polynomial conclusions only. For the inner fundamentals
[the ray review, §§1–2](F4_RAY_REVIEW.md) supplies independent
determinant certificates. The line and conic calculations of
its §3 through the critical-value separation, and the lattice
identifications of §4, are the inner angular inputs. There is
no need for the subsequent permutation argument. For the ends
use [the geometric audit, §4](F4_GEOMETRIC_AUDIT.md) through
the two direct angular comparisons and the normal velocities
in [the end argument, §2](WALL_FOLD_F4_END_SYMMETRIC.md).
This avoids relying even on a rank-three group calculation.
The active-slice calculations of [the mixed argument, §§1–3,7](F4_MIXED_GEOMETRY.md)
are independent of its orbital reasoning. The reference to
the classification at the start of [the height reduction](F4_HEIGHT_REDUCTION.md)
can be taken solely as conventions for the torus and coordinates.

Here is my check on the passage from that local comparison to
the global group. Write \(C\) for the residual critical prime and
\(B=\overline{F(C)}\). The chosen deformed fold is an actual
critical germ of dimension three, and the conormal pairs
nontrivially with position. Hence its image is dense in the
irreducible nonconical hypersurface \(B\). Neither assertion
uses monodromy. Excluding a second general ramified inverse
amounts to degree one on \(C\) by separability. The generic
point of \(B\) is outside the [escape hyperplanes](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
and the images of contracted factors. The latter lie in root
lines. The map is thus finite around this generic point. A
generic meridian exchanges just the two local inverse labels,
since every other inverse there is étale. These observations
are essential if one starts from a calculation of some branches
of the inverse in a nonproper chart.

Delete \(B\) and all exceptional hyperplanes through zero,
enlarging the arrangement by hyperplanes containing any root
lines as necessary. The inverse cover is finite étale on
this complement and connected by irreducibility. The quotient
action on orbits of the normal closure of the \(B\)-meridians
extends across \(B\) by transversality of paths and disks.
On the complement of the remaining cones all loops may be
represented near zero by radial contraction. There is a
common fixed sheet there from the holomorphic local inverse
at the identity, even if the loop needs perturbation off \(B\).
Thus a full orbit is fixed in the transitive quotient action.
There is just one orbit. A transitive group generated by
transpositions is symmetric, by the connected graph of their
edges. This uses the elementary [conical argument](CONICAL_INERTIA_THEOREM.md)
and none of the first proof's classification of finite groups.
The regular semisimple restriction then gives the same conclusion
on the simultaneous quotient and Lie algebra. For a list of
distinct branches the same argument on the common complement
gives independent symmetric factors, since the transpositions
of one branch act trivially on every other cover. Here the
geometric distinction of the branches is needed separately.

### Generic affine line

Let \(\Delta=\deg B\) in the ordered affine target. A general
affine line has exactly \(\Delta\) finite transverse intersections
with \(B\), each giving one transposition, and realizes the
entire monodromy. To verify the latter assertion, choose the
line direction off the top form of the reduced equation of
the entire deleted hypersurface. Project parallel to it. The
equation is monic in the fiber coordinate after constant
rescaling. Over the complement of the discriminant in the base,
the punctured lines form a locally trivial bundle. Its fundamental
group surjects onto that of the full complement by perturbing
loops. The bundle has a continuous section extending over the
whole base, using a real fiber coordinate larger than the monic
root bound, for instance two plus the sum of the absolute
values of the lower coefficients. The section kills the base
loops in the full complement since the whole base is contractible.
The homotopy sequence thus gives surjectivity from a general
line. The same proof works for a common deleted hypersurface
for a finite list.

This count records the contributions of the nonconical branch.
Other deleted points can contribute monodromy through escape.
Conjugates of the \(\Delta\) transpositions generate the full
group. The argument does not require all \(\Delta\) permutations
in one choice of meridians to be distinct, or those meridians
alone to generate without conjugation. A line through zero
would need separate treatment.

## 22. Number of nonconical exchanges and boundary corrections

**Deduction.** Write \(P\) for the weight hull and \(V\) for
its normalized volume, with a lattice simplex of determinant
one having volume one. For every nonzero F4 irreducible, the
generic degree \(N\) and the ordered branch degree \(\Delta\)
satisfy
\[
       N\equiv\Delta\equiv0\pmod {24},\qquad
                     4N\le\Delta\le4V .
\]
Both inequalities are equalities when every proper face
polynomial has smooth zero set on its torus. If even one has
a singular zero, both inequalities are strict. Consequently
in the latter case
\[
                4N+24\ \le\ \Delta\ \le\ 4V-24 .
\]
The argument uses the single-fold theorem only to identify the
interior Jacobian count with the degree of the reduced branch.
The boundary estimates apply more generally to logarithmic
gradients with full-dimensional hull containing zero in its
interior and reduced proper faces.

### The graph and the base divisor

Use the normal projective toric variety \(X_P\) of the polytope.
The five sections \(1,F_1,\ldots,F_4\) of its ample polytope
line bundle give a rational map to \(\mathbb P^4\).
On the normalized graph \(Z\) let \(L\) be the pullback of
that bundle and \(M\) the pullback of the hyperplane bundle
of the target. Write \(E=L-M\) for the effective divisor of
the pulled-back base ideal. Indeed on each chart of the graph
one of the sections generates their ideal. We use the standard
toric dictionary \(L^4=V\), also obtained from the leading
lattice-point asymptotics of the multiples of \(P\). We have
\(M^4=N\). The sum \(L+M\) is ample by the finite normalization
map to the graph in the product.

On each boundary orbit the constant section vanishes, and the
other sections reduce in a local frame to the face log gradient.
Its vanishing forces the face value to be zero by pairing
with a supporting covector. This is equivalent to a singular
face zero, since the remaining derivatives are angular. In
particular \(E\ne0\) exactly when such a zero exists, by
surjectivity to \(X_P\) and local principality on the graph.
The face polynomials here are reduced. If a nonunit factor
were repeated, a general normal exposing one of its edges
would expose an edge in the product, all the other exposed
summands being points or parallel segments. A repeated edge
factor is impossible for a translated one-variable root
string with all coefficients one.

Set \(g_i=L^{4-i}M^i\). This is a nonincreasing sequence since
\(E\) is effective and the bundles are nef. It is log-concave
by the ordinary Hodge index theorem, applied to the two
restrictions after taking \(3-i\) general high multiples of
the first class and \(i-1\) of the second, for \(i=1,2,3\).
For this argument add a positive rational multiple of the
ample sum to each class first, resolve the resulting integral
surface if needed and pass to the limit. If \(E\ne0\), then
\(E(L+M)^3>0\), so some decrease is strict. As the consecutive
ratios cannot increase and \(N>0\), the last decrease is
strict. In particular
\[
                  EM^3=g_3-N>0.                       \tag{22.1}
\]
Thus some base divisor is visible over a target hypersurface.
A mere count of dimensions of the base locus would not establish
this assertion.

### Local order calculation

For a boundary prime \(D\) on \(Z\), put \(m_D=M^3D\) and
\(b_D=\operatorname{ord}_D E\). A prime with \(m_D=0\)
is invisible to a general target line. For each visible one
the projection dominates a target divisor. There is a nonzero
valuation vector on the torus characters since zero valuation
would give a torus center, where the graph adds nothing.
Choose a unimodular basis of the characters so that only
\(t_1\) has nonzero order. Use the dual target frame \(y_i\),
where \(d\Phi=\sum y_i\,d\log t_i\). Put
\[
  \Omega=\bigwedge_{i=1}^4 d\log t_i,\qquad
  a_D=1+\operatorname{ord}_D\Omega,\qquad
  J=\det D^2\Phi,\qquad \bigwedge_i dy_i=J\Omega.
\]
Clearly \(a_D\ge0\) by taking one local parameter and units.
Let \(e_D\) be the ramification index over the target divisor,
and \(p_D\) the order of the pulled-back infinity hyperplane
there. Thus \(p_D=e_D\) over infinity and zero otherwise.
At general points both varieties and both divisors are smooth,
and the restriction to the divisor has full rank by separability.
The order of the pullback of a local volume is \(e_D-1\).
The affine target volume has pole order five on infinity.
Consequently
\[
 -\operatorname{ord}_D J
   =4p_D+\eta_D,\qquad
 \eta_D=
 \begin{cases}
 a_D&\text{over infinity},\\
 a_D-e_D&\text{over a finite divisor}.
 \end{cases}                                                \tag{22.2}
\]

If \(b_D>0\), the three leading angular units \(t_2,t_3,t_4\)
modulo \(D\) belong to the singular zero locus of the face
exposed by the valuation. Indeed at the maximal pole height
the gradient must cancel. That face has constant exponent
of \(t_1\), so the leading unit of \(t_1\) contributes a common
nonzero factor. The singular locus in the three other letters
has dimension at most one by reducedness. The wedges of their
three log differentials on \(D\) vanish, so \(a_D>0\).
This settles strict positivity of \(\eta_D\) at infinity over
a base point.

Here is the extra estimate needed over a finite divisor.
Then \(b_D>0\) automatically, since the pole height of a
maximizing monomial is positive and the target is finite.
The residue identity gives \(y_1=0\) on the image and the
image is precisely this hyperplane. Take local analytic
coordinates \(s,y_2,y_3,y_4\) with \(y_1=s^{e_D}\) by
absorbing a root of a unit. Write \(t_1=s^k u_1\) with
\(k\ne0\) and \(u_1\) a unit. The closedness identity
\(\sum dy_j\wedge d\log t_j=0\) gives
\[
      \partial_s\log t_i=
        e_Ds^{e_D-1}\partial_{y_i}\log u_1
                 \quad (2\le i\le4).
\]
Thus each angular unit is its limiting function of
\(y_2,y_3,y_4\) plus \(O(s^{e_D})\). The three limiting
functions have differential rank at most one by the singular
locus bound. In the coframe \(ds/s,dy_2,dy_3,dy_4\) the
wedge of the three angular differentials therefore vanishes
to order at least \(2e_D\). Hence
\[
                 a_D\ge2e_D,\qquad \eta_D\ge e_D .
\]
Without the closedness identity, vanishing of the limiting
wedge would not suffice for this inequality.

For the opposite bound regard \(J\) as a section of \(4L\),
using the monomials of \(4P\). The constant monomial section
of \(L\) has order \(p_D+b_D\) along \(D\), by the graph
construction. The order of this Jacobian section is therefore
\(4b_D-\eta_D\), which is nonnegative. At a base valuation
it is strictly positive. The face Hessian kills the valuation
vector since its product with that vector is a scalar times
the vanishing face gradient. Its determinant is zero, giving
the strict loss at leading monomial height. We have proved
\[
  b_D=0\ \Longrightarrow\ \eta_D=0,\qquad
  b_D>0\ \Longrightarrow\ 1\le\eta_D\le4b_D-1
                              \quad(m_D>0).                  \tag{22.3}
\]

### Counting and congruences

Intersect the Jacobian section with \(M^3\). In the torus
only the residual component contributes, with multiplicity
one and degree one onto \(B\). The contracted primes have
zero intersection. Thus
\[
 \begin{split}
 4g_3&=\Delta+\sum_{m_D>0}(4b_D-\eta_D)m_D,\\
 \Delta&=4N+\sum_{m_D>0}\eta_D m_D .
 \end{split}                                                 \tag{22.4}
\]
This gives the bounds and strictness by (22.1) and (22.3).
It also gives an exact correction formula even if the
singular face locus has curves. It is not a closed expression
in the four labels.

For the congruences any nonzero real covector has Weyl
stabilizer conjugate to a proper standard parabolic. The
maximal orders are \(48\) and \(12\), both dividing \(48\),
and \(|W|=1152\). Thus each boundary prime has Weyl orbit
of size divisible by \(24\), by its nonzero valuation vector.
All intersection numbers and correction orders above are
constant on an orbit. The same orbit argument gives \(24\mid V\)
by summing the normalized volumes of the pyramids from zero
to the facets, each a lattice polytope with integral normalized
volume. Finally
\[
              V-N=E(L^3+L^2 M+L M^2+M^3)
\]
is divisible by \(24\) by summing over boundary primes.
Equation (22.4) gives the remaining congruence.

As checks the two outer fundamental weights have only smooth
proper face zeros. Their facet polynomials are \(1+\sum X_i\)
and \(\sum X_i\) in the respective vector letters
\(X_i=x_i+x_i^{-1}\). Vanishing of the log partials pins all
three to \(\pm2\), which cannot give a zero in either row.
Lower faces are simplex rows of degree one. This gives
\[
  (N,\Delta)_{\omega_1}=(384,1536),\qquad
  (N,\Delta)_{\omega_4}=(96,384).
\]
Here the two volumes are the usual long and short root hull
volumes. In both examples a general affine line therefore
has exactly the displayed number of simple nonconical
exchanges. The projective graph argument, the use of the
closedness identity and the bounds in this section are
project deductions using standard intersection theory.

## 23. Sharp upper bound and equality

The graph calculation admits the stronger bound
\[
            \boxed{4N\ \le\ \Delta\ \le\ N+3V}.
\]
Equality on the left was characterized in §22. Equality on the
right holds exactly when the torus gradient is finite and
all singular face zeros, if any, are Morse zeros on open
facets. This sharpens the volume upper bound even when some
of the zeros give divisorial escape. The method works for
the interior Jacobian count with multiplicities before invoking
single-fold separation.

At a general point of a visible prime \(D\) from §22 choose
a **new** local parameter \(s\) with \(t_1=s^k,\ k\ne0\),
by absorbing a root of the unit, and three other parameters
\(z\) along \(D\). Use \(h=p_D+b_D\), the maximal monomial
pole order. Write \(G=s^hF\). On this chart the scaled
gradient is a polynomial in nonnegative powers of \(s\)
with Laurent coefficients in \(t_2,t_3,t_4\), and \(s^{-b_D}G\)
is regular. Its restriction to \(D\) has rank three. Over
a finite hyperplane this is the generic rank of the projection
to that hyperplane. At infinity its projective direction
already has rank three. It follows that the minimum order
of the \(3\times3\) minors of \(\partial_z G\), holding
\(s\) fixed, is exactly \(3b_D\). Factor the derivative as
\[
  \partial_z G =
   \bigl(s^h D_{2,3,4} F\bigr)
          \partial_z(\log t_2,\log t_3,\log t_4).
\]
The first matrix is regular. The second has determinant
of order \(a_D\), by wedging with \(k\,ds/s\).
Consequently
\[
           \eta_D\le a_D\le3b_D,\qquad
           \Delta\le N+3g_3\le N+3V .                       \tag{23.1}
\]
The difference at the first inequality for \(\eta_D\) is
exactly \(e_D\) on each visible finite boundary divisor.
At a base valuation equality \(a_D=3b_D\) is equivalent to
rank three for the first matrix modulo \(s\). Its radial
row there vanishes. The other three rows form the angular
Hessian of the face polynomial at a singular zero. This
has full rank only on a facet, and precisely at a Morse zero
there. This assertion uses the actual torus or any étale
angular chart.

Here are the details needed to make the equality criterion
global. If \(g_3=V\), the nonnegative terms of
\(V-g_3=EL(L^2+LM+M^2)\) all vanish. In particular
\(EL(L+M)^2=0\). Every component of \(E\) must map to a
point on \(X_P\), since a general high multiple of \(L\)
cuts a nonempty effective divisor on each component with
positive-dimensional image, and \(L+M\) is ample. Thus
the base consists only of isolated points. Every component
over one of them is visible, by finiteness to the graph
in the product. The angular rank test in (23.1) now implies
all such points are Morse zeros on facets. No visible
boundary component can dominate a finite divisor at equality.
This is equivalent to finiteness on the torus by the
[normalization criterion](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Indeed at a divisor of the target the proper graph projection
is generically finite there. Positive-dimensional fibers over
a dense open of such a divisor would require a proper closed
subset of dimension at least four. Hence locally at its generic
point the projection is finite, and the normal graph agrees
with the finite normalization. Conversely, if the base
consists only of Morse facet points and the gradient is finite,
\(E\) lies over isolated points, giving \(g_3=V\), and every
visible correction attains \(3b_D\).

### Explicit Morse correction, including finite escape

When the only singular face zeros are isolated Morse points
on open facets, the count becomes
\[
         \Delta=N+3V-\sum_{D\ {\rm visible,\ finite}} e_D m_D .
                                                               \tag{23.2}
\]
The sum is the total multiplicity of escaping sheets on a
general affine line. Each Morse point gives just one exceptional
prime with \(m_D=1\). In fact take a primitive facet coordinate
\(s\), angular log coordinates \(x\) near the point, and
\(\Phi=s^{-h}f(s,x)\). Solve \(f_x(s,x_0(s))=0\) and put
\(\psi=f(s,x_0(s))\). The angular equations generate
\(x-x_0(s)\) by the Hessian test. Modulo these equations
the remaining sections are \(s^h\) and \(s\psi'-h\psi\).
The ideal is therefore
\[
       (x-x_0(s),s^m),\qquad m=\min(h,\operatorname{ord}\psi).
\]
On its graph the chart with angular displacement \(s^m b\)
has one exceptional affine space, compactifying to
\(\mathbb P^3\) of generator ratios, since these four generators
form a regular sequence. The chart is smooth with parameter
\(s\), and normalization cannot add any divisor over the
smaller complement of this chart in that exceptional fiber.
Their sections give a linear embedding of the ratios at the
base point since the sections generate the ideal. Thus the
degree on this prime is one, \(b_D=m\), and the prime lies
over a finite hyperplane exactly when \(m=h\). This recovers
the [Morse criterion](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
In the latter case \(e_D\) can be obtained without further
blowups. It is the minimum of
\[
 h,\quad
 \operatorname{ord}(x_0(s)-x_0(0)),\quad
 \operatorname{ord}\bigl(s^{-h}\psi(s)-[s^h]\psi\bigr).
\]
To see this hold the general angular target \(y'\) fixed by
solving \(f_x=s^h y'\). The critical value of
\(s^{-h}f-y'\cdot x\) at that solution has expansion
\[
 s^{-h}\psi-y'\cdot x_0(s)
 -\tfrac12 s^h (y')^t f_{xx}(0,x_0(0))^{-1} y'
 + O(s^{h+1}).
\]
Taking \(s\partial_s\) gives the radial coordinate up to
sign. The first nonconstant coefficient cannot cancel
identically in \(y'\), since its contributing polynomials
have distinct degrees and the quadratic form is nonzero.

The earlier [two inner fundamental calculations](F4_FUNDAMENTAL_MONODROMY.md)
and their [residual-curve check](F4_FUNDAMENTAL_AUDIT.md) give
additional numerical controls.

| Weight | \(V\) | \(N\) | \(4N\) | \(\Delta\) | \(N+3V\) |
|---|---:|---:|---:|---:|---:|
| \(\omega_1\) | 384 | 384 | 1536 | 1536 | 1536 |
| \(\omega_2\) | 5568 | 4992 | 19968 | 21696 | 21696 |
| \(\omega_3\) | 1392 | 1128 | 4512 | 4872 | 5304 |
| \(\omega_4\) | 96 | 96 | 384 | 384 | 384 |

In particular the second weight attains the improved upper
bound with genuine volume loss. The third has a curve of
base points and the improved bound is strict. For an
independent check on the latter row, the \(24\) triples
have one divisor each of log order three and target degree
one, and three line divisors each of log order two and target
degree two. Thus the correction to \(4512\) is
\(24(3+3\cdot2\cdot2)=360\).

### The smallest positive lower correction

A further observation from the independent review of §22
rules out a correction of exactly \(24\). In fact
\[
         N<V\quad\Longrightarrow\quad \Delta\ge4N+48 .
\]
For a visible base divisor over infinity, the rank bound of
one on limiting angular units already implies \(a_D\ge2\)
by expanding to ordinary order one in the log coframe. Thus
a correction of \(24\) would require a single Weyl orbit
of \(24\) visible finite base divisors with
\(\eta_D=m_D=e_D=1\). For each one the limiting angular units
must sweep out a curve, since rank zero would give
\(a_D\ge3e_D\) by the finite estimate. The Weyl stabilizer of
\(D\) must be the whole stabilizer of its valuation vector,
of order \(48\) and type B3 or C3. It acts irreducibly on the
three-dimensional Lie algebra of the angular torus, whose
characters are precisely those of valuation zero.

As \(m_D=1\), this divisor is birational to a target hyperplane.
The angular curve is unirational and has smooth completion
\(\mathbb P^1\), by restricting to a general line and applying
Riemann–Hurwitz. The stabilizer acts faithfully on the curve.
Indeed its log tangent lines span a nonzero invariant subspace
of the angular Lie algebra, hence span all of it. A group
element acting trivially on the curve would fix each of these
vectors and thus be identity. But the signed permutation group
of rank three cannot act faithfully on \(\mathbb P^1\).
Its central involution would give an involution with two fixed
points and the subgroup preserving both individually would be
abelian of index at most two. The signed permutation group has
a quotient \(S_4\) by its action on the four body diagonals
of a cube, and that quotient has no such subgroup. This proves
the strengthening.

## 24. The final angular tie checks

For [the tied-polar argument](F4_TIED_POLAR.md), finiteness
over \(s=m(z)\) follows by homogenizing the two tangential
derivatives on each slice. Their leading binary form is the
squarefree restriction \(P|_{\ker m}\), so they have no common
zero at infinity. On a putative curve with \(dG=c m\ne0\)
the stated radial condition gives
\(sc=-((M-l)a-M)G\). The coefficient is strictly negative
after including the displayed minus sign. As \(dG=c\,ds\),
a nonconstant such curve would have a pole of \(G\) over
\(s=0\), impossible by finiteness.

For the case \(q\le\delta,\ dG=0\), the orders
\(d>(M-1)q,\ \gamma=d+\delta>Mq\) force the same radial
cancellation. Euler then gives \(P=R=0\). The relation
\(G''z=(M-l)\nabla P\) rules out a simple root of \(P\)
by the root test on the normal. For a multiple root both
gradients must vanish. In the B3 case with three changed
frequencies, the unpinned coefficients proportional to
\(\cot(\xi_i/2)\) are distinct up to sign, precluding
stationarity on the stated axes and signed diagonals. With
one pinned axis, \(R\) is proportional to \(Y^2-Z^2\).
Its only projective stationary point is the \(X\)-axis where
\(P\) has order four. The rank-two Hessian is then impossible.
With one diagonal pinned,
\(R=-a(XY+Z^2)+c_3 Z(X+Y)\). This Hessian is invertible
since \(a\ne0,\ c_3^2\ne a^2\), with equality introducing
another wall. Further removals leave a linear form or constant.

In [the polar review, §§19–27](F4_POLAR_REVIEW.md) I checked
the two explicit Hessians and the determinant in §25,
including the factor \(-3P_6\). As a check on the two-scale
argument on the \(X\)-axis take the three initial terms
\(X^5YZ(Y^2-Z^2),cX(Y^2-Z^2),X^3\ell\).
With transverse gradients \(U,V,W\) the relations
\(U+V+W=0,\ 3U+V=0\) give mixed derivative proportional to
\(5U+V+3W=8U\). On \(Y=\pm Z\) this is a nonzero root
direction, also after dividing by \(X\). This calculation
uses the stationary equations in addition to the tied
initial value.

**Open check on the lower gap.** A correction of exactly
\(48\) would require either an orbit of size \(48\) with
\(m_D\eta_D=1\) or one of size \(24\) with \(m_D\eta_D=2\).
For a finite divisor with rank-one angular limit, restricting
closedness to the divisor suggests comparing \(m_D\) with
the degree of the dual curve of the affine planes normal to
the log tangents. The rank-zero case suggests a separate
first-variation test at Weyl-fixed angular points. A stronger
gap is not used here.


## 25. Generic polynomial paths and the minimal Lie inertia

I checked [the path calculation](F4_PATH_GENUS.md) against the
ordered bounds here. For an independent check on its most
sensitive local input start with the 24 short weights and two
zero weights. A general Cartan wall target has étale inverse
in the minimal torus map. The Lie meridian becomes a half-turn
in the transverse Cartan parameter on the rank-one slice.
The inverse extends étale over the whole marked disc, so its
permutation is exactly the reflection on the central fiber.
Changing a diagonalizer by its torus factor changes no inverse
there. Thus only the restricted torus gradient degree is needed.
The reflection-fixed torus is connected since the root is
primitive and a coroot pairs to one with some weight.

Here is a computation of both restrictions by their Laurent
characters, independently of the projection-volume formula.
Use \(X=x+x^{-1}\), and likewise \(Y,Z\). The invariant
identification of the hyperplane with its dual can change
the gradient by an invertible constant matrix, harmless for
degrees.

* **Long root \(e_1-e_2\).** Put \(t_1=t_2=x,\ t_3=yz,\ t_4=y/z\)
  in vector letters, taking the character of the all-positive
  half-sum equal to \(xy\). These generate the full lattice
  in \(x,y,z\). The restricted character is
  \(2+2(X+Y+Z)+XY+YZ+ZX\). The hull is the side-two cube
  with eight corner simplices of Euclidean volume \(1/6\)
  removed. A square face has equation \(2+Y+Z\) up to a
  monomial, and vanishing of the two log derivatives pins the
  letters at signs where the value is nonzero. The other
  faces have simplex supports. The normalized volume is
  \(6(8-8/6)=40\).
* **Short root \(e_4\).** Put \(t_4=1,\ t_1=x^2,\ t_2=y^2,\ t_3=z^2\),
  and choose the all-positive half-sum equal to \(xyz\).
  The exponent lattice consists of triples of equal parity,
  of index four. The restricted character is
  \(4+\sum_{u=x,y,z}(u^2+u^{-2})+2XYZ\).
  The hull is the intersection of the twelve half-spaces
  \(\pm v_i\pm v_j\le2\) in these coordinates. Its rhombic
  facets each have two cone simplices of determinant four.
  On \(v_1+v_2=2\) the face equation after translation is
  \(x/y+y/x+2Z\), with no singular zeros by the sign check.
  Edges have simple binomials up to scalars and monomials.
  This gives normalized volume \(12\cdot2\cdot4/4=24\).

Therefore the 96 points at a general wall give \(28,36\)
exchanges respectively. Both permutations are even. The two
Lie discriminants have degree 24 and the leading regular
semisimple coefficient gives no Weyl return at infinity.
The minimal toric map has simple poles at every facet, so
the inverse is unramified at a general point of infinity
also after a pole of order \(m\). The resulting Lie indices
are \(384m+24m(28+36)=1920m\) in the natural action and
\(384m\) in the sign action, giving genera \(960m-95\)
and \(192m-1\).

For the remaining arguments the equal multiplicities of the
two reflection classes give the claimed coset formula even
when the subgroup treats the lengths differently. At index
three equality of the reflection bound forces the entire
signed permutation subgroup, since the sixteen reflections
already generate a group of order 384. The missing-alternating
case uses the lower bound \(N\ge192\) for each nonminimal
factor. Indeed the only mixed support below the height cutoff
eight is \(\omega_1+\omega_4\), and both of its active end
omissions retain a vector face. The case containing all
alternating groups uses centrality only in the quotient by
their product. Each missing pure sign there acts without a
fixed coset, so each contributing puncture gives index
half the coset degree. A nontrivial Weyl twist of the minimal
sign necessarily introduces one or both reflection classes,
by evenness above. These checks recover the equality cases
of the three path thresholds.


### The exact list comparison and general root inertia

For [the path calculation, §6](F4_PATH_GENUS.md) the Lie
meridian at a root \(\alpha\) can be checked without assuming
that every inverse extends in the torus. Let \(D\) range over
visible boundary primes of §22 on the ordered Cartan whose
image is \(H_\alpha\). At a general point of this wall the
number of torus inverses is
\[
               N_0=N-\sum_D e_D m_D .
\]
Here \(m_D\) counts the geometric centers over the wall, since
the wall is a hyperplane. Every torus inverse is étale there.
In particular the number \(f_\alpha\) of inverses fixed by
the reflection is the generic degree on \(\ker\alpha\).
The restricted gradient is dominant because its derivative
at the identity is invertible on the fixed subspace. There
is no presumption that its degree is a projected volume
for arbitrary weights.

Write \(\tau\) for the return along a marked half-turn
followed by the reflection. Equivariance identifies
\(\tau^2\) with the ordered meridian, since the reflected
half-turn is the other half of the circle. On the \(N_0\)
branches the permutation is the reflection on their centers,
of index \((N_0-f_\alpha)/2\). A boundary valuation over
this wall is a nonzero multiple of \(\alpha^\vee\), by
the residue identity. Thus the reflection takes each
boundary prime to a distinct one. Locally the ordered
finite cover splits into the disjoint neighborhoods of
its geometric centers. Continuation along the half-turn
stays in the same such neighborhood before reflection.
Each ordered \(e_D\)-cycle is consequently paired with a
different \(e_D\)-cycle. Together they form one \(2e_D\)-cycle
of \(\tau\), since its square acts transitively on each
half. The total index is
\[
  \operatorname{ind}(\tau)
    =\frac{N_0-f_\alpha}{2}
      +\frac12\sum_D(2e_D-1)m_D
    =\frac{N-f_\alpha+\sum_D(e_D-1)m_D}{2}.
\]
This computation also allows unramified ordered boundary
primes with \(e_D=1\).

For a nonroot orbit the distinct hyperplane product is
invariant, since a scalar \(-1\) under a reflection would
force the corresponding root factor. Its degree downstairs
on the Lie algebra is therefore the size of that orbit,
with no doubling. At a general direction at infinity the
ordered contribution of \(D\) to the index after a pole
of order \(m\) is
\((e_D-\gcd(e_D,m))m_D\). A holomorphic frame near a
regular semisimple leading coefficient gives the same
contribution on the Lie path. These observations give
the stated congruences and the upper comparison
\(2h_i-2\le m(2\Delta_i-4N_i+48)-4\). In the clique
argument the difference of the bound for
\(3\le r\le N_i-2\) from this upper comparison is at least
\(2m\Delta_i(N_i-3)/(N_i-1)-48m+4>0\).
For a missing central sign, the coset degree is even, so
either index two or the stronger degree-four lower bound
applies. Two or more pure signs at index two lose using
the smallest branch degree among them. For a single sign,
the two independent length characters of the Weyl group
cancel exactly its odd reflection classes. This verifies
both list minima with their different independence conditions.
