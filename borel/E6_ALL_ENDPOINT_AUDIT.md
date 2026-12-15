# Review of the endpoint argument for E6 paths

This checks the [endpoint proof](E6_ALL_INTERPOLATION_REVIEW.md)
on its stated hypotheses. Use a finite list of distinct nonzero
dominant integral weights for the split simply connected group
of type E6 over a number field, trace-normalized Springer–Cayley
maps, effective lattices \(Q+\mathbb Z\lambda\) and actual
lattice \(P\). The target \(V\) is the ordered Cartan or the
Lie algebra. Pass to a fixed finite extension containing the
forced constants as in the [arithmetic proof](E6_ALL_ARITHMETIC.md).
No auxiliary isogenies are involved.

**Conclusion of the review.** The same-field finiteness argument
through \(5m\) passes the checks below. Here \(Y\) is the smooth
projective geometrically integral parameter curve, \(L=\mathcal
O_Y(A)\) is base-point-free with \(A\) effective of degree \(m>0\),
and the path belongs to a nonempty Zariski open in
\(\mathcal B=H^0(Y,L)\otimes V\). The assertion uses the general
path and monodromy results and Mordell–Lang as in the cited proof.
Section 5 gives a different verification of the last step on
the Lie algebra. The argument proves neither a uniform effective
exceptional set nor the next range of degrees.

## 1. From arithmetic orbits to the quadratic

For the intransitive case it suffices to use the cover for an
unordered nonempty proper packet subset. An orbit with unchanged
residue field projects to one with unchanged residue field on
an intermediate cover, by the two field inclusions. For the
remaining subgroups use §4 of the
[interpolation proof](E6_ALL_INTERPOLATION.md).
On the subset curve \(f:X\to Y\) of degree \(n\), let
\(q=\sum_{i\in I}\chi(t_i)\) and \(U=\sum_{i\in I}1/J(t_i)\)
as in the endpoint proof. Distinct subsets of the same size give
distinct \(q\)'s. A relation with unequal constant coefficients
on two letters, minus its transform by their transposition,
would force the two character values to agree. Symmetry would
then force all to agree, contrary to the character calculation
in the interpolation proof. Thus \(q\) generates the subset
field over the geometric base field, on the ambient target and
on the general path. In particular its degree exceeds two.

We keep \(r=6,\ d=(r-1)m\), writing \(r\) to track dependencies
in the arguments using
\[
       (q)_\infty\le f^*A,\qquad
       U f^*:\ f^*\omega_Y(rA)\hookrightarrow\omega_X.
\]
All the inequalities in §§1–4 below hold for \(r\ge6\) with
the same hypotheses. If one enlarges the number field once
for these data, infinitely many parameters of smaller degree
are excluded by the strict interpolation range. One can
therefore retain infinitely many full degree-\(d\) prime
divisors when seeking a contradiction. The residue-field
condition persists under this extension.

For such a divisor \(D\) over \(d\) distinct geometric points,
the canonical evaluations are independent after discarding
the finitely many orbits meeting the zero set of the inclusion,
the poles and ramification. Indeed \(d<rm\) suffices by duality
on \(Y\). Thus the divisor is the only effective one in its
class. Mordell–Lang supplies a positive-dimensional translate
\(T\) in \(W_d(X)\) carrying a dense set of the retained classes.
One may take a component of their Zariski closure, applying
Mordell–Lang there. All subsequent geometric open conditions
may be imposed on \(T\) over the algebraic closure. The original
classes remain dense, and one uses their rationality only where
specified. The Abel map gives the rational family \(D_t\) on
an open, since the fibers there are singletons, the map is proper
and the characteristic is zero. No point of \(Y\) belongs to
every \(f_*D_t\), since the finite fiber over a fixed point meets
only finitely many original prime orbits.

For original pairs \(D,E\) with disjoint projections, the sum
linear system moves. In the translate the sum class admits
infinitely many effective decompositions, whereas any fixed
effective divisor admits only finitely many. Thus there is a
canonical dependence. Use the kernel of the dual evaluation
map **over the ground field**, with values in the direct sum
of the fibers over the two closed points, before passing to
geometric coordinates. A zero coordinate would eliminate its
whole orbit and give a dependence on the other orbit, impossible.
This proves full support for this choice of relation. It does
not require the translate or its tangent directions to be
defined over the ground field.

With \(S=f_*(D+E)\) the simple-pole interpolants \(P_j\)
of the proof for \(0\le j\le3\) lie in
\(H^0(Y,S-(r-j)A)\). They are unique given their principal
parts, since \((r-j)m>0\), and descend by the residue pairing.
One may choose compatible local parameters over each closed
point, or use the intrinsic principal parts. Put
\[
   a=P_0P_2-P_1^2,\qquad b=P_1P_2-P_0P_3,\qquad
   c=P_1P_3-P_2^2 .
\]
If \(a=0\), \(R_1=P_1/P_0\) has poles bounded by \(A+B\)
with \(\deg B\le(r-2)m/2\). Since \(P_3-R_1P_2\) has no
remaining pole at \(S\), it belongs to
\(H^0(Y,B-(r-3)A)=0\). Hence \(R_1^3P_0=P_3\), reducing the
bound on \(\deg B\) to \((r-2)m/3\). Two such interpolants
through \(D\) coincide by
\(m+2(r-2)m/3<d\). For fixed \(D\) only finitely many original
\(E\) can give this possibility, by primitivity of \(q\).

If \(a\ne0\), cancellation of double poles gives a nonzero
section of \(S-(2r-2)A\), of degree zero. It trivializes that
line bundle. Substitution gives \(aP_2+bP_1+cP_0=0\), so
\(z^2+(b/a)z+c/a\) interpolates the \(q\)-values, with
coefficients in \(L,L^2\). Two distinct such quadratics
through \(D\) must exist since a fixed one cannot annihilate
\(q\) identically. Their resultant in \(L^4\) vanishes since
\(4m<d\). The unique common linear factor is rational over
the ground function field by the Euclidean algorithm.
The roots are sections of \(L\) by normality in a local frame.
The two other roots can agree at only \(m\) points, so the
common root interpolates somewhere on \(D\), hence everywhere
on it by Galois conjugacy. Thus for a dense set of \(t\) there
is a unique \(r_t\in H^0(Y,L)\) interpolating \(q\) on \(D_t\).
It varies rationally by solving a linear system on an open
where restriction is injective. It cannot be constant, since
an identity on infinitely many points of \(X\) is global.

## 2. The elliptic curve and the fixed residue scheme

For a tangent vector of \(T\) translated to the identity, the
associated functional \(\ell\) on \(H^0(Y,\omega_Y(rA))\)
is supported on \(S_t=f_*D_t\) for every general \(t\).
The map from the tangent space into those functionals is
injective, by the independence on \(S_t\). Considering also
\(qU\) shows that \(\ell\) kills
\((r_t-r_u)H^0(Y,\omega_Y((r-1)A))\). In particular it is
supported on the length-\(m\) divisor \(Z_0\) of \(r_t-r_u\)
when the difference is nonzero.

Take \(S_v\) disjoint from \(Z_0\). A nonzero such functional
gives a dependence on the union of the two schemes. By duality
the dimension of the space of dependences is
\(h^0(S_v+Z_0-rA)\), at most one, and nonzero precisely when
\(S_v+Z_0\sim rA\). A proper subscheme of \(Z_0\) cannot suffice
by strict degree. If a second difference divisor \(Z_1\) works,
restriction to \(Z_0\cup Z_1\) is surjective since \(2m<rm\).
The corresponding supporting subspaces intersect in the subspace
supported on the scheme intersection, so \(Z_1=Z_0\), including
multiplicities. Consequently \(T\) has dimension one,
\(S_v\sim(r-1)A\), and \(r_t=Q_0+R\lambda(t)\) with
\(\operatorname{div}_L(R)=Z_0\). The same argument applied to
a dependence on \(D_t+D_u\), using the common functional
obtained from its two parts, gives dimension one for the
dependences. Indeed each part maps injectively to the space
of restricted functionals. Thus \(|D_t+D_u|\) is a pencil.
The full-support argument of §1 implies it is base-point-free
for general \(t,u\), by openness.

Since \(T\) is now a smooth complete genus-one curve the family
extends by properness. For general \(a\in T\) all divisors
\(D_t+D_{a-t}\) lie in the same base-point-free pencil.
Here the pencil property depends only on the sum class, so
one good pair in the fiber of addition suffices. If distinct
members \(D_t,D_u\) shared a point, uniqueness of the pencil
member through it would imply
\(D_t-D_u=D_{a-u}-D_{a-t}\) for every general \(a\).
A point in the positive part of this nonzero difference would
be fixed throughout the moving family, impossible. The incidence
therefore gives a morphism \(g:X\to T\) of degree \(d\).
The relation for \(q\) implies
\[
            q=Q_0(f)+R(f)\lambda(g).
\]
By primitivity \((f,g)\) is birational onto its image, with
equation \(F\) given by the map \(t\mapsto S_t\) into
\(|(r-1)A|\). Thus \(F\) has class \(L^{r-1}\boxtimes M\)
on \(Y\times T\), where \(\deg M=n\).

The trace calculation in §3 of the endpoint proof gives
\[
       U=-\frac{\rho(t)}{R(y)F_t(y,t)},\qquad
       F|_{Z_0\times T}=C_0\rho(t)
\]
using an invariant differential \(dt\), a section \(\rho\)
of \(M\) and a nowhere vanishing \(C_0\) on \(Z_0\).
The normalization in the second identity matters. The unique
relation over \(S_t+Z_0\) comes from dividing differentials by
\(RF\). The common functional on \(Z_0\) determines
\(\rho/F|_{Z_0}\) by the perfect residue pairing, including
jets at every multiple zero. Restriction onto \(Z_0\) is
surjective by degree. Evaluation at a single geometric point
of \(Z_0\) extends the scalar \(\rho\) to a global section.

These data imply the restriction on any meromorphic \(W\)
with poles bounded by \(f^*A+g^*t_*\) for general \(t_*\).
Tracing \(W U f^*\eta\) to \(T\) for
\(\eta\in H^0(Y,\omega_Y((r-1)A))\) gives a holomorphic
differential because a single allowed simple pole has zero
residue. The same applies with \(q\) inserted and \(r-2\)
in place of \(r-1\). Nonconstancy of \(\lambda\) forces the
first trace to vanish on the sections divisible by \(R\).
Using the first identity, residues along \(S_t\) then put
\(W|_{D_t}\) in the evaluations of \(H^0(Y,L)\).
The full trace and the second identity fix the restriction
of that interpolating section to \(Z_0\), proving
\[
                        W=w_0(f)+R(f)b(g).
\]
In particular this assertion follows from the identities
themselves. It continues to hold when they are spread to
a family without any arithmetic divisors on its fibers.

## 3. Family arguments and variation at fixed evaluation

The data just listed form a bounded algebraic incidence over
an open of \(\mathcal B\). One can use the following construction
to address the distinction between a dense set of exceptional
arithmetic paths and a family of geometric obstructions.

* Normalize the universal pullback of the ambient subset cover,
  projectivizing the target and excluding paths with a zero
  leading coefficient at a prescribed pole. Over the generic
  parameter its curve is normal, thus smooth in characteristic
  zero, and geometrically integral by path monodromy. Shrink
  to a smooth projective family. The maps and functions
  \(f,q,U\) are fixed on this family, with the latter two
  rational. A fixed ample bundle on \(Y\) pulls back to a
  relative ample bundle since \(f\) is finite.
* Choose a plane cubic model of \(T\), a nonzero invariant
  differential, and graphs of \(g,\lambda\) and
  \(T\to |(r-1)A|\). Their degrees are bounded by the fixed
  degree \(d\) of \(g\), the fixed \(n\), and
  \(d\deg\lambda\le nm\) from \(g^*(\lambda)_\infty\le f^*Z_0\).
  The genera are fixed. This bounds the graph Hilbert polynomials
  in the product embeddings, and the conditions of being graphs
  of morphisms are algebraic. One can take \(M\) to be the
  pullback of \(\mathcal O(1)\) by the last map, so \(F\) is
  the pullback of the universal equation.
* The two sections of \(L\) belong to a fixed vector space.
  The divisor \(Z_0\) is finite flat of degree \(m\) after
  restriction to \(R\ne0\). Its jet condition can be imposed
  on the direct image of \(L^{r-1}|_{Z_0}\), with invertibility
  open. One can obtain \(\rho\) from a marked point of \(Z_0\)
  and a scalar. All rational equalities are constructible by
  requiring nonempty domains in the fibers and testing equality
  there after clearing denominators. The identities involving
  \(F_t\) are intrinsic on \(F=0\). The required separability,
  generic reducedness and finite-degree conditions are likewise
  constructible.

If the exceptional parameters are dense, this finite-type
incidence dominates on some component. A closed point of the
generic fiber then supplies the data over a **finite** extension
of the coefficient field. Normalize \(\mathcal B\) in this
extension and work over its étale open. This step does not
require the arithmetic exception set itself to be constructible.
After a further finite extension if needed the zero and pole
divisors in the elliptic family admit locally labeled supports
with fixed multiplicities on a general open.

For independent \(u,v\in H^0(Y,L)\) and \(a\in V\), use
\(\mathcal V=v(y)\delta_u-u(y)\delta_v\) with the constant
directions \(ua,va\). This fixes \(y\) and the evaluation at
\(y\). Its lift to the universal curve has poles bounded by
\(f^*A\). Indeed in a local frame of \(L\) split the evaluation
onto \(L_y\otimes V\). With the kernel coordinates as remaining
parameters, the target map, including the projective chart
at a pole, is independent of them. The finite pullback remains
a product with this affine space after normalization, since
normalization commutes with adjoining free coordinates. Étale
base change preserves the local lift. Returning to the rational
frame costs \(A\). In particular \(\mathcal V U=\mathcal V q=0\).

On an elliptic fiber choose lifts of the two base tangent
vectors with at most one simple pole at \(t_*\), using
\(H^1(T,\mathcal T_T(t_*))=0\). The vertical difference from
the derivative of \(g\) gives a \(W\) as in §2. In local additive
coordinates away from \(t_*\) the coordinate derivative is
\[
       w(y,t)=w_0(y)+R(y)b(t)+v(y)\xi_u(t)-u(y)\xi_v(t),
\]
with \(\xi_u,\xi_v\) regular there. If \(b\) has a pole of
order \(k>0\) at \(t_0\ne t_*\), regularity in the \(L\) frame
forces \(k g^*t_0\le f^*Z_0\) above \(t_0\). Write
\(h=\operatorname{ord}_{t_0}\rho\). The intersection with
\(Z_0\times T\) over \(t_0\) has length \(mh\) by
\(F|_{Z_0\times T}=C_0\rho\). The length equals the sum of
the corresponding orders on the normalization. Indeed the
finite length quotient of the normalized local ring by the
original has kernel and cokernel of equal lengths for
multiplication by a local equation of \(Z_0\), giving equality
of the intersection lengths. Thus \(h\ge(r-1)k>k\).

For the reverse inequality choose local frames over the
parameter family, with \(dt\) the relative invariant
differential, so derivatives of coefficients hold \(y,t\)
fixed. Division by \(F\) gives
\[
       \mathcal V F+w F_t=M_1 F
\]
with \(M_1\) a section of \(L\) in \(y\) for general \(t\).
Indeed the left side vanishes on all \(d\) distinct zeros
of \(F(\cdot,t)\). Differentiating in \(t\) and using
\(\mathcal V U=0\) on the incidence gives
\[
      (\mathcal V\rho+w\rho')/\rho-\mathcal V R/R-M_1+w_t=0 .
\]
After multiplication by \(R\) this has degree at most \(2m<d\)
in \(y\), hence holds on the product. At general \(y\) set
\(\eta=\rho/(RF)\). Then
\[
                      \mathcal V\eta+\partial_t(w\eta)=0 .
\]
The first term has order at least \(h-1\) at \(t_0\) by the
constant multiplicity of the moving zero. The second has exact
order \(h-k-1\), since \(h>k\), a contradiction.

At \(t_*\) the allowed pole of \(b\) is at most simple since
the fiber is general. Hence \(b\) is constant. The two principal
parts of the base lifts must vanish separately since their
combination via \(u,v\) vanishes at \(d>m\) distinct projections.
This proves regularity of the lifts in every tangent direction,
since simple tensors span and \(h^0(Y,L)\ge2\). The Kodaira–Spencer
map is zero. In characteristic zero the \(j\)-invariant is
constant. Marking a pole of \(\lambda\) as origin makes the
pointed family constant after finite extension. In this new
trivialization the derivative of \(g\) is still pulled back
from a section of \(L\), since regular elliptic lifts differ
by constant vertical vectors. The derivative of the identity
for \(q\) extends from the incidence to the product by the
same \(2m<d\) test. At the fixed pole of \(\lambda\) the
term \(R\lambda' w\) has strictly worse order than all the
others unless \(w=0\). Thus \(\mathcal Vg=0\) as asserted.

## 4. Descent and the degree of the ambient elliptic map

There is a genuine connectedness issue after taking a finite
extension of the coefficient field. Let \(\mathcal B'\) be
the normalization of all of \(\mathcal B\) in the final
extension, over algebraically closed constants. A vertical
branch prime of \(\mathcal B'\to\mathcal B\) for evaluation
at \(y\) would be the whole inverse image of an affine divisor
under the linear evaluation. It cannot be vertical also for
another nonproportional evaluation, by joint surjectivity.
Only finitely many primes occur and \(Y\) has nonconstant
projective evaluation. Thus no branch prime is vertical over
a geometric generic \(y\). This applies over the algebraic
closure of the function field of \(Y\), since the original
primes over algebraically closed constants remain irreducible.

Any nontrivial relative algebraic closure of the evaluation
field in the extended coefficient field would give a nontrivial
finite cover of the affine target, by normalization. It must
ramify at an affine divisor by purity and triviality of finite
étale covers of affine space in characteristic zero. Adjoining
the remaining independent coordinates preserves ramification,
using the Gauss extension of the valuation at that divisor.
The tower rule would then force the excluded vertical branch
prime. This proves geometric integrality of the generic
evaluation fiber. It persists after base change by the ambient
subset cover \(Z\to V\). The same universal family over
\(\mathcal B'\) is generically integral because the path
cover was already geometrically integral.

The variations in §3 span the evaluation kernel over fixed
\(y\), by using one section nonzero there to adjust each other
section. Thus the derivative of \(g\) vanishes on a geometrically
integral generic fiber over \(Z\times Y\). In characteristic
zero this puts the rational functions of \(g\) in the relative
algebraic closure, which is the base field of that fiber.
This yields descent. On a smooth projective model \(\widetilde Z\)
resolving the target projection, the morphism to the fixed
elliptic curve extends and splits as \(g_Z+g_Y\) by extension
to abelian varieties and product rigidity. The first summand
is nonconstant since \(q\) is primitive.

Let \(d_Z\) be the degree of the pushforward of a general
fiber divisor of \(g_Z\) to the projective target. Equivalently
it is the degree of \(g_Z\) on the completed inverse of a
general line. Its contribution on the path is \(m d_Z\):
a general such divisor meets the fixed boundary only in
codimension at least two in \(\widetilde Z\), and the general
path has general limiting directions and meets the resulting
finite divisor transversely away from exceptional loci. In
this count one uses the pushforward with multiplicities.
The sum of \(g_Z\) over the ambient sheets is constant, since
the trace is a rational map from a rational variety to an
elliptic curve. Differentiating after restriction to the
unramified open of the path gives zero trace of the pulled-back
invariant differential. Its pairing with the pullback via
\(f\) of the differential from \(g_Y\) is therefore zero,
by integration and the projection formula. Computing the
degree using the invariant area form gives
\[
              (r-1)m=m d_Z+n\deg g_Y,\qquad d_Z\le r-1 .
\]

Finally \(g_Z\) separates all points of a general ambient
fiber. Indeed for general coefficients, a single lift to
\(\mathcal B'\) and a general \(y\), the identity for \(q\)
holds on all sheets over this \(y\), and those \(q\)-values
are distinct. The evaluation map is dominant, so the claim
holds on a dense open of the target. A component of a general
elliptic fiber meets this open upstairs, since only finitely
many divisorial components lie in its fixed complement.
It projects birationally onto a hypersurface of degree
\(1\le s\le d_Z\).

## 5. Adjunction and a direct Lie check

Write \(N=\dim V\), \(H\) for the pullback of a hyperplane.
For \(r=6\) the form
\[
                        \Omega=U\,dx_1\wedge\cdots\wedge dx_N
\]
is a nonzero section of
\[
                K_{\widetilde Z}+(N-r+1)H .
\]
Here \(x\) denotes the affine target coordinates. For the
ordered Cartan this is the log-volume argument of the endpoint
proof. In a common finite extension resolving the inverse
letters, \(J_i^{-1} dh_1\wedge\cdots\wedge dh_6\) is a constant
times the log volume at packet \(i\). At a divisorial valuation
with bounded \(h\), a nonzero order vector forces the face
gradient to vanish on the residue. The face height is positive,
so the face polynomial vanishes too. Its nontrivial angular
equation makes five angular differentials dependent in residue.
The possible pole from one radial logarithm has zero residue.
At infinity a wedge of logarithms has at worst one simple pole.
These valuation arguments apply to every divisor on a smooth
model. For a finite extension with ramification index \(e\)
the top-form order upstairs is \(e\) times the order below
plus \(e-1\), giving descent.

For a Lie target \(N=78\) one can avoid restricting the elliptic
map back to the Cartan. Adjoin a Borel marking of a regular
semisimple element. In a flag chart the element is
\[
                    x=\operatorname{Ad}(g)(h+b),
               \qquad h\in\mathfrak h,\ b\in\mathfrak n
\]
with \(g\) a local section over the flag variety and
\(\mathfrak n\) the 36 positive root spaces. The top differential
of \(x\) pulls back up to a unit to
\[
        \Phi(h)\,dh_1\wedge\cdots\wedge dh_6
                \wedge db_1\wedge\cdots\wedge db_{36}
                \wedge d\mathrm{flag},\qquad
        \Phi(h)=\prod_{\alpha>0}\alpha(h).
\]
Indeed the Cartan and positive columns fill the Borel, and
on the quotient by the Borel the remaining bracket with
\(h+b\) is triangular with root values on its diagonal.
The flag variety is proper, so at any valuation one can take
a local chart containing its center. At finite target \(g\)
and its inverse are regular there, so the \(h,b\) coordinates
are bounded and the preceding log-volume argument gives
regularity. If the largest pole order of \(x\) is \(a>0\),
all \(h,b\) have poles of order at most \(a\), and
\(\Phi(h)\) costs at most \(36a\). Each \(db_j\) costs at
most \(a\) in the logarithmic differential lattice. The six
inverse logarithms and flag differentials lie in that same
lattice. Passing from its top wedge to ordinary differentials
costs just one additional order in total. The pole is bounded
by \(72a+1\le73a\), as required. Descent uses the same finite
extension formula. Thus this proof treats the Lie target
directly with the same effective value \(r=6\).

Restrict the section by adjunction to a component of a general
smooth elliptic fiber and then cut by \(N-2\) general target
hyperplanes. The normal bundle of the fiber is trivial.
Bertini gives a smooth curve birational to the plane section
of degree \(s\), and the resulting nonzero section belongs to
\(K_C+(3-r)H\). This is restriction of a line bundle section
by adjunction. Its degree satisfies
\[
       \deg(K_C+(3-r)H)\le (s-1)(s-2)-2+(3-r)s
                          =s(s-r)<0 .
\]
This contradiction rules out a dense family of the required
incidences and proves the endpoint conclusion on an open.
The finitely many choices of subsets, together with the
separate transitive argument and constants calculation, give
the asserted arithmetic scope.

The fixed-divisor step of §1 uses \(2d-2(r-1)m=0\).
Beyond that degree the minor \(a\) can have zeros, so the
roots of the resulting quadratic can acquire poles. The present
argument alone gives no control of those moving poles.
