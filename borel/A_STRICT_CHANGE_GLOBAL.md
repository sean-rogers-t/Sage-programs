# Strict SL_n. Independent audit of the global reduction

This concerns §§1, 2 and 5 of the [proof guide](A_STRICT_SECOND_GUIDE.md).
It checks the use of earlier results and the passage from a local exclusion
to a classification. The local exclusion in §§3–4 is a separate obligation.
The last part below gives an alternative joint lift proof that does not need
rational rigidity or simultaneous Goursat. All new arguments here are project
deductions. Previous project inputs are linked, and their individual proofs
are not all re-proved here.

## 1. Problem, levels and conventions

Use one \(n\ge2\), one finite list, complex characteristic zero, positive
integer labels \(d_i\) at **every** node, and one target with the trace
scalar for each representation. The published inputs are the trace
projection [Kostant–Michor, §2.1](https://arxiv.org/pdf/math/0109066)
and its [torus formula, Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).
In the trace-zero diagonal frame the trace form of \(d\pi_\lambda\)
has matrix \(\sum_\nu m_\nu\nu\nu^t=c_\lambda I\), using the identity
on that frame. Irreducibility of the permutation reflection representation
and positive trace give \(c_\lambda>0\). The map on the torus is
\(F_\lambda=c_\lambda^{-1}\sum_\nu m_\nu t^\nu\nu\).
Its derivative at 1 is the identity. We consider generic finite étale inverse
covers and geometric monodromy, allowing removal of the union of the bad
sets of all list members. The individual images are unchanged on shrinking
a nonempty base open, equivalently by working in function fields.

For \(n\ge3\) none of these weights is an independent vector model.
The [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md) applies. Write
\(z=e^{2\pi i/n}I,\ b=\sum i d_i,\ g=(n,b),\ q=n/g,\ C=\langle z^q\rangle\).
The effective lattice is \(Q+\mathbb Z\lambda\), since the highest weight
and each first lowering step occur. Indeed \(z\) acts by \(e^{2\pi ib/n}\)
and \(C\) has order \(g\). Modulo \(C\) the sole possible nonidentity deck
operation is inversion translated by the central minus for self-dual \(q=2\).
On the simply connected torus the deck group is \(D=C\), or
\(C\rtimes\langle j\rangle\) with \(j(t)=z/t\) in that case. We number
the free generic \(D\)-orbits and act by shifts commuting with the deck
action. In left deck coordinates these are right multiplications.
In the paired case \(D_{\rm ab}=C/2C\times\langle j\rangle\).
The inverse degree on the effective torus is the number of packets times
two in the paired case and the number of packets otherwise.

The dual has the same trace scalar and
\(F_{\lambda^*}(t^{-1})=-F_\lambda(t)\).
If \(q\) is even, \(b/g\) is odd, so \(z^{q/2}\) undoes this sign on
the dual and \(t\mapsto z^{q/2}/t\) gives the required identification.
If \(q\) is odd no central element acts by minus. For distinct such duals,
actual independence below supplies a stronger separation than this
arithmetic observation alone. Repetitions and even-order duals are
restored by the fixed identifications. Intermediate central levels require
projection of the simultaneous action, keeping the correlations.

## 2. The marked chart and the real reduction

Here \(n\ge7\). The [ADE determinant](ADE_REGULAR_DETERMINANT.md)
applies to strict labels and rank at least three. Its discarded components
have images in root lines, and its remaining critical divisor is irreducible
and reduced. The [escape result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
requires a dominant generically finite logarithmic gradient. The derivative
at 1 verifies this and all escape divisors are linear through zero.

For the marked \(\lambda=\sum a_i\alpha_i\), each \(a_i>0\) and
\(A=\sum a_i=\tfrac12\sum i(n-i)d_i>1\).
In an affine slice of the projective normals in \(K=\lambda^\perp\)
take general \(v\), \(b_i=\alpha_i(v)\), \(\sum a_i b_i=0\).
Choose a mixed sign pattern with \(\prod\operatorname{sgn}(b_i)^{q a_i}=1\).
One negative at an even exponent works. If all exponents are odd take
two negatives with at least one positive. No assertion at rank two
is needed for this construction.

To check the effect of trace scaling, start with \(v+\eta v_1\),
\(\lambda(v_1)=1\), \(x_i=t^{-\alpha_i}\), \(U=t^\lambda\).
Dividing the normal pairing by \(U/c_\lambda\) gives
\(f=\eta-\sum b_i x_i+O((x,\eta)^2)\), and the kernel equations are
\(x_i\partial_i f=a_i f\). The linearization in \(x\) is
\((a{\bf1}^t-I)\operatorname{diag}(b_i)\), invertible as \(A\ne1\).
Thus \(x_i=\eta a_i/((A-1)b_i)+O(\eta^2)\) and
\(f=-\eta/(A-1)+O(\eta^2)\). The Hessian of the logarithm of the
character has diagonal first part \(x_i\) in the log root coordinates.
Passing to the Hessian of the character divided by the character adds
rank one. Its kernel is therefore exactly one-dimensional. The third
directional derivative divided by \(U\) begins with
\(-\eta\sum a_i b_i^2/(A-1)\), nonzero. This is a fold off the
contracted factors, and the normal pairing is nonzero, excluding a
conical branch. Before taking the leading term the projective normals
have dimension \(n-2\) because we also vary \(\eta\). The fold chart
is dominant on its critical component and the image has that same
dimension by the fold condition.

Choose the positive lift \(U^q=\prod x_i^{-q a_i}\) for \(\eta>0\).
With \(P(v)=\prod |b_i|^{a_i/A}\), take
\(\eta=\epsilon c_\lambda^{-1/A}(A-1)P(v)\prod a_i^{-a_i/A}\).
Then \(\epsilon^A F_\lambda=\lambda+\epsilon Y+O(\epsilon^2)\)
and \(v_\epsilon\cdot F_\lambda\) has order \(1-A\). Projection of
\(Y\) onto \(K\) equals the differential on \(K\) of
\(-A c_\lambda^{-1/A}(\prod a_i^{-a_i/A})P\).
The Hessian of \(P\) divided by \(P\) is minus the variance in
\(db_i/b_i\) with weights \(a_i/A\). Its sole null direction is
radial. Differentiating \(v\cdot d_z(\pi_KY)=0\) shows that the
second fundamental form against \(v\) on angular directions is definite.
All the scalings use a fixed real sign chamber. This verifies the
[marked chart](A_STRICT_PARITY.md), (1)–(2), independently.

The nonconical image is the only divisorial image of the critical locus.
At its generic point escape is impossible and the finite map has simple
folds as critical points. Indeed the generic point of the unique residual
divisor has this property by the chart, so the exceptional subset of the
divisor cannot dominate its image. At those generic values deck action
on the whole special fiber is free. Translations have no fixed points,
and translated inversions fix a finite set. A packet of critical points
contributes a transposition of nearby packets. The two local branches
near one fixed critical point cannot be identified by a nonidentity
deck element since that element moves the point. Traversing either
cycle to its end returns near that same point with no shift. This works
on the simply connected torus since its effective projection is étale.
Hence if there are \(b_*\) critical packets the sign is
\((-1)^{b_*}\) with trivial totals.

Take the real closure of the real angular function field ordered in the
chosen sign chamber and use real Puiseux series in positive \(\epsilon\).
The chart is dominant, so the generic counts apply after passing to the
algebraic closure. If \(b_*\) were even, deleting the marked packet
leaves an odd finite set stable under conjugation. If two nonconical
divisors coincide, after establishing individual oddness the other
problem has an odd such set. The fixed packet in either set gives a
real effective representative. The only other possibility is
\(\bar s=z/s\) on a paired effective torus, inconsistent with
\(|s^\mu|^2=-1\). This uses no odd-denominator assumption on the
Puiseux expansions. Nor does it require real diagonal letters upstairs.
Root ratios and logarithmic velocities are real. The conormal is the
same for all such critical points by separability over a general
smooth branch point and symmetry of the log Hessian.

For the comparison mark the larger \(A\), and in the single-input
problem take \(\mu=\lambda\). If \(w=-\operatorname{res}\dot{\log s}\)
and \(H=\max_{\nu\in W\mu}\nu(w)\), then \(H\ge A\) since the target
has pole \(A\). At equality the competing normalized normal pairing
has order exactly one. In a frame exposing a highest monomial the
equations \(x_i\partial_i f=a_i^\mu f\) have bounded derivative factors
\(\partial_i f\). Thus every root-letter order is at most one and
\(A=H\le A(\mu)\le A\). Positivity forces every order to be one.
The leading vertex must be on the marked line. On the positive ray
the dominant representative is \(\lambda\), on the opposite ray its
dual, since their heights are equal. The positive vertex is unique by
the implicit solution and the distinct central scalars on its lifts.
At the opposite vertex invert back, which preserves the Hessian kernel
and negates the target. The same uniqueness forces the central minus
and gives exactly the identified point or packet.

This leaves \(H>A\). The leading face gradient vanishes, and its
pairing with \(w\) is \(H\) times the face value, so that value vanishes
too. There is no identically equal pair of diagonal letters, since equality would give a reflection fixing the target
with distinct leading entries. The local obligation is to rule out
these **real** greater-height families for the same actual target and
conormal, including all fractional orders. This step need not exclude
nonreal critical pairs.

## 3. Supported signs suffice for the joint lift

Assume the real greater-height exclusion. The previous paragraph gives
odd packet sign for each entry and distinct nonconical divisors for
all retained entries. For \(n\ge5\), the individual inputs
[alternating containment](REGULAR_ALTERNATING_THEOREM.md) and
[alternating lift](ALTERNATING_DECK_LIFTS.md) require the one reduced
divisor property, rank at least four, \(p\ge7\) packets and solvable
deck group. Here the determinant input applies, the alternating estimate
gives \(p\ge10\), and the deck groups are cyclic or generalized dihedral.
The lift also requires generators with a fixed sheet, supplied there
by the section near the identity for conical meridians and the
unramified vertex inverse for the unique nonconical meridian.
Consequently the individual ordered group contains
\[
 K_D\rtimes A_p,\qquad K_D=\ker(D^p\longrightarrow D_{\rm ab}).
\]

There is a shorter way to derive independence once we have separated
the branch divisors. For one entry take a meridian at a general point
of its branch avoiding all other branch and escape loci. Its image is
supported on that entry, odd on packets, and has trivial total.
Let \(N\) be its normal closure in the simultaneous image. It remains
supported on this entry and has trivial total. Its packet projection
is normal in \(S_p\) and contains an odd element, hence is \(S_p\)
for \(p\ge5\).

Use ordinary semidirect product coordinates for the shifts, inverting
right multipliers if necessary. Pick distinct \(i,j,u,v\). Take
\(n_0\in N\) moving \(i\) to \(u\) and fixing \(j\). We can commute
with any individual \(k\in K_D\) by using any simultaneous lift of
\(k\), because outside this entry \(N\) is trivial. Use \(k_i=d\),
\(k_j=d^{-1}\) with all other entries identity. Then
\(k n_0 k^{-1} n_0^{-1}\in N\) is a shift supported in
\(\{i,j,u\}\), exactly \(d\) at \(i\) and, in abelianization,
the difference \([d]\) at \(i\) and \(-[d]\) at \(u\).
Commuting it with opposite shifts \(d',d'^{-1}\) at \(i,v\)
gives solely \([d,d']\) at \(i\). Thus \(N\) contains
\([D,D]^p\) and all the abelianized differences. These generate
\(K_D\) together. Removing shifts from lifts of packet permutations
inside \(N\) now gives pure \(S_p\).

Taking these supported subgroups for every retained entry proves
that the simultaneous image is the full inverse image of its attainable
totals. This derivation uses no assumption on common subfields. The
[simultaneous alternating theorem](ALTERNATING_DECK_LIFTS.md)
used in the guide is an alternative. For \(n=5,6\) the earlier
joint sign and lift results below already imply the conclusion.

## 4. Totals, reflection and changing base

We can check the [one-letter rule](A_STRICT_LIFTS.md) without an
extra assumption of separation of diagonal letters. Use the product
**with multiplicities** on the finite generic effective inverse algebra,
\[
   P(Z)=A(h)\prod(Z-a),\qquad a=x_3^g,\quad D_0=P(0).
\]
The degree in \(Z\) is the effective degree. Take \(A\) to make
the coefficients primitive in \(\mathbb C[h_1,\ldots,h_{n-1}]\),
eliminating \(h_n\) by the trace relation. This \(A\) is not the height
of §2. A positive circuit acts by the translation generator \(z^q\)
on the \(g\)-th root of \(a\). In the unpaired case the product of \(x_3\)
over packet representatives has \(g\)-th power \((-1)^{\deg P}D_0/A\).
Its orders give the total modulo \(g\), using actual right multipliers.
Inverting all right multipliers in the group convention in §3 negates
these additive entries consistently.

In the paired case the inversion total vanishes even without a lower
bound. For an ordered meridian an inversion return would fix an effective
limit under central inversion, impossible at a general divisor, or would
preserve a nonzero order vector while negating it. For the translation
when \(g\) is even, let \(v\) be a primitive effective normal to the
escape hyperplane, and \(E(v)\) the sum of positive multiples \(\kappa\)
for order vectors \(\kappa v\) over that divisor, with residue degrees.
Only the two orientations of this line occur by the log residue argument.
Central inversion interchanges them. A packet cycle closes on an effective
representative and contributes its order vector modulo the simply
connected lattice, reduced modulo twice the translation kernel.
This is \(\kappa g v_3\bmod 2\), since \(v_i-v_j\) are integral
and \(e^{2\pi i v_3}=(z^q)^{g v_3}\).
The negative parts of the valuations of the roots \(a\), summed over
all geometric sheets, have total magnitude \(E(v)|g v_3|\).
Indeed the ramification denominator in each valuation cancels against
the number of sheets over that place. Minimum coefficient valuations
add under multiplication by reducing primitive factors, so primitivity
gives exactly \(\operatorname{ord} A=E(v)|g v_3|\). This proves the
paired translation entry. Outside escape both extreme coefficients
are units. With \(g\) odd the paired translation coordinate is absent.

For a common Weyl return take \(s=(1\,2)\), \(H=(h_1=h_2)\).
The affine meridian rows already account for ordered returns.
Here \(x_3\) is fixed by \(s\), and any order vector at \(H\) is
supported on the first two coordinates. Hence both extreme coefficients
are units at \(H\) and the unpaired half-turn has zero total.
For paired \(g\) even put
\(d=x_3^{g/2}+\mathrm i x_3^{-g/2}\). Then \(j,s\) fix \(d\)
and \(z^2\) negates it. The two effective values in a packet are
\(a,-1/a\). Direct multiplication gives
\[
 (-\mathrm i-a)(-\mathrm i+1/a)=\mathrm i d^2,\qquad
 P(-\mathrm i)/A=\mathrm i^p\prod_{\rm packets}d^2.
\]
Thus the product of representative values of \(d\) records the
translation bit. Its square is reflection invariant. In a local
transverse coordinate it is an even power times an even unit,
which has an invariant local square root. A half-turn gives the bit
\(\operatorname{ord}_H P(-\mathrm i)/2\bmod2\), dividing first.

For the paired inversion bit under reflection the
[transfer argument](UNIFORM_MONODROMY_TRANSFER.md) applies since
\(r=n-1\ge3\) and the coroot evaluates primitively on \(Q\).
For clarity, finite limits with inversion return would be fixed by
central inversion possibly composed with \(s\), in dimension at most
one, too small for the wall. At infinity quotient the effective torus by
the coroot torus. Its angular limits exist and \(s\) acts trivially
there. An inversion return gives a label \(l\) with \(l^2=\bar z\),
where \(\bar z\ne1\) by coroot primitivity. These labels are constant
and independent of orientation. Negating the target and translating by
\(z\) pairs cycles of this kind with label \(\bar z l\ne l\).
This comparison is over the generic wall, extending simultaneous
negation of tangential parameters and the transverse coordinate to the
Puiseux field, fixing constants. It commutes with the transverse
half-turn and the reflection. Hence the inversion total is zero. This
does not imply that the translation half-turn bit is always zero.

Rows must be formed jointly for each irreducible divisor. Their span
gives the ordered total image by affine meridian generation. Modulo this
subgroup the enlarged total image is a quotient of \(S_n\), so one
reflection row suffices. This is on the simultaneous quotient, with
the same Weyl element for every entry.

Finally \(\operatorname{Ad}(g)\theta(g)=\theta(g)\) by equivariance.
Over a regular semisimple target this puts all inverses in the centralizing
torus, also scheme-theoretically by the centralizer equation. On choosing
an ordered eigenbasis they are exactly the ordered torus inverses.
Rescaling the eigenvectors has no effect, and changing the order gives
the stated Weyl return. This identifies the covers on a dense Lie open
as pullbacks from the simultaneous quotient. The geometric generic fiber
of the Lie adjoint quotient is a regular semisimple conjugacy orbit
\(\mathrm{SL}_n/T\), geometrically integral. The induced extension is
regular, so every finite splitting field of the simultaneous cover
stays a field of the same degree after base change. This proves equality
of geometric groups, a stronger statement than equality of generic degrees.

## 5. Small ranks against the original statements

* For \(n=2\), the [one-variable proof](A1_IRREDUCIBLE_MONODROMY.md)
  and [joint proof](A1_JOINT_MONODROMY.md) use the same normalization.
  For label \(d\), the \(2d\) sheets have natural pairs by
  \(t\mapsto-1/t\) for odd \(d\) and \(t\mapsto-t\) for even \(d\).
  All pair permutations occur. Ordered flip totals are unrestricted
  for odd labels and zero for even labels. In the two unmarked answers
  the even-label totals may also simultaneously equal one. The
  \(d=2\) ordered group is the four-group on four sheets. There is
  indeed another symmetry \(t\mapsto\mathrm i/t\), visible directly
  in \((t^2-t^{-2})/4\). These natural pairs are not the orbits of
  the entire ordered deck group for \(d=2\).
* For \(n=3\), the two primitive steps are a basis of \(Q\) and
  \(q\in\{1,3\}\). The [polygon result](RANK_TWO_VERTEX_MONODROMY.md)
  gives \(m=2\,{\rm area}_{Q+\mathbb Z\lambda}(\operatorname{conv}W\lambda)\),
  \(p=m\) and trivial translation total. The
  [joint result](RANK_TWO_JOINT_MONODROMY.md) includes distinct duals
  and gives independence on all three bases.
* For \(n=4\), strict labels avoid the \(\omega_2\) vector exception.
  Use the [regular result](A3_REGULAR_MONODROMY.md), the counts
  \(E_i\) in the [degree formula](A3_REGULAR_DEGREES.md), and the
  [rank-three joint theorem](RANK_THREE_JOINT_MONODROMY.md). At \(q=1\)
  the possible nonzero bit is translation by \(2\bmod4\) precisely
  when \(E_3-E_1\equiv2\bmod4\). At \(q=2\) it is translation by
  \(1\bmod2\) precisely for self-dual all-odd labels. In all other
  cases totals vanish. All occurring bits are equal across the list
  on each base, including between these two kinds of factors. Paired
  inversion total is zero.
* For \(n=5\) the [parity theorem](A_STRICT_THREE.md) explicitly allows
  mixing at most three odd labels and all odd labels. These exhaust
  four nodes. The [real-vertex result](REGULAR_REAL_ODDNESS.md) alone
  is an individual sign theorem. For \(n=6=2^2+2\) the
  [two-singleton theorem](A_STRICT_CONTACT.md) gives the joint signs.
  The alternating lift and one-letter inputs then apply in both ranks.

No discrepancy was found in these interfaces. The classification here
is restricted to strictly dominant weights and retains the stated
degrees, totals and central identifications. Neither a closed label
formula for every total nor degree one of the critical map is required.
