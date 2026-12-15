# Two singleton coordinates and opposite ends in type A

## Scope

Take \(n=m+2\), \(m=2^k\) and \(k\ge2\). All highest weights in this note are
strictly dominant. In sum-zero coordinates write them
\(\lambda_1>\cdots>\lambda_n\), with integral gaps. Use the character gradient
\(F=D\chi_\lambda\) on the effective torus of \(\mathrm{SL}_n\), allowing
an arbitrary nonzero complex multiplier on each target. Logarithmic
derivatives are taken after centering the exponents to have sum zero.

**Claim (project deduction).** Every such map has odd packet sign about
its nonconical branch. Two such branches coincide only for
\(\mu=\lambda\) with relative multiplier in \(\mu_q\), or
\(\mu=\lambda^*\) with its negative in \(\mu_q\). Here
\(q\) is the order of \(\lambda\) modulo the root lattice. For positive
trace normalization the distinct dual is therefore identified exactly
when \(q\) is even. This gives independent packet signs in every list
after these identifications, with zero abelianized lift totals.

The character description uses [Rogers](https://arxiv.org/abs/1701.01538)
and the classical Weyl character formula. Use the project deductions
[effective packets](UNIVERSAL_TORUS_DECK_THEOREM.md),
[critical determinant](ADE_REGULAR_DETERMINANT.md) and
[nonproperness](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Thus at the generic point of a nonconical branch critical inverses exist,
are folds, and the critical prime producing such a branch is unique.
Packets on the effective torus are points except if the representation
is self-dual with central order two. Then quotient by the free generic
involution \(t\mapsto z/t\), where \(z\) has central value \(-1\).

We adapt [fixed-subgroup parity](WEYL_PARITY_THEOREM.md) to a plane.
The proof needs the full ambient curvature in addition to the plane
restriction. The power-of-two condition enters through a transitive
elementary abelian group on the middle positions.

## 1. The chosen fold

Fix the first and last positions. Use ratios \(t,1,\ldots,1,s\) in
that order, with common scalar understood. The outputs on the fixed
plane are \(h_t,h_s\), the first and last entries. Put
\[
 a=\lambda_1,\quad b=-\lambda_n,\quad A=a+b,\quad x=t^{-1},\quad y=s.
\]
Here \(a,b\ge(n-1)/2\), by strict dominance. On a monomial cover, with
\(D_0>0\) the dimension of the middle block representation,
\[
 \chi=D_0 x^{-a}y^{-b}\big(1+mx+my+O((x,y)^2)\big).
\]
Indeed the shifted top gaps are at least two, so only the Weyl
denominator contributes to first order. The Hessian on the plane
initially has kernel \(w=(b,a)\) in \(\log t,\log s\) coordinates.
Contraction with \(w\) gives, after removing the common monomial and
a nonzero scalar, \(b^2 x+a^2 y\) to first order. Take the critical graph
\[
 x=\epsilon,\qquad y=-b^2\epsilon/a^2+O(\epsilon^2).
\]
The third derivative along the kernel starts after this normalization
with \(m(-b^3 x+a^3 y)\), nonzero to order one. The transverse block is
the Hessian of the middle character at the identity up to a nonzero
factor, hence invertible by strict dominance. Mixed entries vanish by
symmetry. This is a fold of the full map. Its target \(h\) starts along
\((a,-b)\) at pole order \(A\), with \(w\cdot h\) of exact pole order
\(A-1\). In particular the ratio is nonconstant. The actual normal
can be chosen \(v=w+O(\epsilon)\). Its pairing with \(h\) has exact
pole order \(A-1\), by differentiating the target series with \(v\)
held fixed at the moving point and using \(v\cdot h'=0\).
No cone contains the full local branch sheet as a component. Call its
irreducible algebraic branch \(B\).

## 2. Parity at the plane germ

Let \(S\) act regularly on the \(m\) middle positions by translations
of \(\mathbb F_2^k\). Use a general point of the chosen graph, keeping
\(\epsilon\) variable. Expand the full branch sheet in simultaneous
eigenparameters of \(S\) transverse to this curve in the sheet.
For example use the centered angular target entries. Work over the
algebraic closure of the field of the curve as coefficient field and
successive Laurent series fields in these parameters. The sheet is
stable by the fold and symmetry. Its expansion is dominant since the
curve has nonzero varying radial coordinate and the parameters give
the remaining independent directions.

Count the distinct generic critical packets over the branch, either
for this map or any other map with this branch. Their finite étale
algebra over the iterated field decomposes into factors permuted by
\(S\). Factors in nontrivial orbits contribute even dimension. In an
invariant factor use successive valuations and residues as in
[fixed-subgroup parity](WEYL_PARITY_THEOREM.md). If needed extend
further by adjoining a lift of the packet. Here are details about the
possible action on the lift.

* In the unpaired case the torus values are already in the invariant
  factor. If a paired lift is a nonsplit quadratic extension of it,
  its deck involution preserves the composite valuation, so every
  character has order zero since inversion negates orders. Its residue
  is fixed under this involution since the final residue field is
  algebraically closed. Thus the final torus point is deck-fixed,
  impossible since there are only finitely many such points and the
  target varies.
* Otherwise fix one lift in the factor. Each \(\sigma\in S\) acts on
  it by the position permutation, possibly composed with deck
  involution. The extra operations define a homomorphism to the
  two-element group, since position permutations commute with the
  involution and the generic packet has distinct lifts. Write
  \(\eta\) for the resulting sign character, trivial in the unpaired
  case. Composite orders of torus characters transform by the
  \(\eta\)-eigenspace rule. Indeed a semilinear automorphism preserves
  the successive valuations by uniqueness of extension over complete
  fields. The ordered value group is fixed since that on the base
  has finite index.

For \(\eta=1\), any first nonzero order vector would be in the
two-dimensional fixed space and pair to zero with the final \(h\).
This is the logarithmic residue identity, applied first where an order
is nonzero and then reduced to the curve. A logarithmic derivative of
the Laurent expansion of the character has zero constant term, while
the target is finite and the log velocities have constant terms the
orders. The nonconstant ratio of \(h_t,h_s\) excludes this. All
coordinates therefore specialize to units. In the effective quotient
the two singleton positions force the middle entries to be equal,
since any scalar relating a permutation of a representative to itself
is one.

For nontrivial \(\eta\), a nonzero composite order can only separate
two halves of the middle block with opposite orders, with both
singletons at zero. All ratios inside a half are units with final
residue one by transitivity of \(\ker\eta\) there and the fixed
singletons. The singleton ratio is a unit. The leading face of the
character is the product of the two half-block characters and a
two-letter character at the singletons, up to a monomial. The half
characters are nonzero at equal entries. The two-letter string has
only simple nonzero zeros in the ratio. Thus the leading full
gradient cannot vanish, by the exposing Euler derivative and the
angular derivative. This contradicts finiteness of the target, since
the exposed pole order is positive. Consequently all coordinates
again specialize to units.

The resulting point in either case maps to the chosen \(h\) and its
Hessian kills \(v\), by generic conormality and specialization.
When it is a fold, a generic critical inverse specializing there is
unique. Use the transverse target entries together with the Jacobian
equation, which have nonsingular differential at the fold, and lift
uniquely through the successive valuations. Its local branch sheet
must then agree with the prescribed full sheet, since the critical
inverse exists over the expansion of that sheet. In particular
second derivatives of the branch along angular targets must agree.
We analyze these specializations by Puiseux expansion in \(\epsilon\).

## 3. Untwisted competing points

Write \(\mu\) for the competing weight and assume
\[
                    A'=\mu_1-\mu_n\le A .
\]
The same weight is allowed. The specialized torus point has ratios
\(t,1^{[m]},s\), here using \(t,s\) for the competitor. Its two
outputs are a nonzero common multiple of the selected outputs.

Sort the three blocks by growth, including the middle value one.
Let \(p_i\ge0\) be the two successive differences in pole order.
The leading monomial has pole order \(H=c_1p_1+c_2p_2\) with \(c_i\)
the sums of the top entries of \(\mu\) at those cuts. Both \(c_i>0\).
Normalize the potential by the monomial. The remaining expression is
a polynomial in the two lowering ratios, with possible nonzero units
at order zero. Necessarily \(H\ge A\). At equality each \(p_i\le1\).
Indeed dividing \(v\cdot F\) by the vertex monomial gives a function
\(L\) of order one, and at the critical point
\[
                    x_i\partial_i L=c_i L
\]
in lowering coordinates with \(v\) held fixed. This proves the bound.

If both orders are positive the leading monomial coefficient is
nonzero, so equality holds. The leading output is the pair of
singleton entries of the ordered weight. They must be opposite in
sign and parallel to \((a,-b)\). Both cannot come from the top or
both from the bottom. For example if \(\mu_2<0\), then
\(\mu_1/|\mu_2|>n-1\), while both \(a/b,b/a<n-1\) by strictness.
The bottom case follows by reversing signs. Thus the singletons are
opposite ends and \(c_1+c_2=A'\). Equality forces \(A=A'\),
\(p_1=p_2=1\) and identical endpoint weights in the selected order.
An inverted ordering is converted to this one by replacing \(\mu\)
by its dual and negating the multiplier.

For a fixed weight and this ordering there is at most one lift over
the chosen target. In fact solve the two displayed critical equations
near zero as functions of the projective normal \(v\). At \(w\) their
linear part in \(x,y\) has invertible matrix, up to invertible diagonal
factors, \(I-(a,b)^t(1,1)\) with determinant \(1-A\). Therefore the
two lowering ratios are unique. The central lifts multiply all
outputs by distinct \(q\)-th roots for the central order of this
weight, giving at most one. The same expansion as in §1 proves that
this point is an ordinary fold.

Suppose next that the two singleton entries form the finite-ratio
pair, growing together or tending to zero together. Invert and dualize
as needed so they grow. The leading two-letter string has simple
nonzero zeros, hence its full gradient never vanishes. Necessarily
\(H=A\) and \(\mu_1+\mu_2\ge A\), forcing
\(\mu_2\ge-\mu_n\ge(n-1)/2\). The leading character is nonzero,
since its radial output is a nonzero scalar times the character and
a vanishing character would give leading ratio \(-1\). To justify
this last exclusion even when \(a=b\), the mixed radial and angular
Hessian entry at a simple angular zero is nonzero, while the radial
square entry is zero. This contradicts the limiting kernel equation.

Thus the limiting log slope \(g=D_z\log(1+z+\cdots+z^d)\),
\(d=\mu_1-\mu_2\), is critical in \(z\), by the two-dimensional
Hessian determinant. It is real by the real leading output ratio,
since the sum is nonzero. Such a critical slope lies in
\((-1,d+1)\). To see this, put
\(u=z/(z-1)\), \(V=(d+1)z^{d+1}/(z^{d+1}-1)\). Exclude positive
\(z\) by positive log variance, including \(z=1\).
Then \(g=V-u\) and
\[
                 g(g-d-1)+(2g-d)u=0 .
\]
The midpoint is impossible, hence \(u\) is real and \(z<0\).
For \(0<u<1\) the quadratic in \(g\) is positive at \(-1,d+1\)
and negative at \(d/2\). Both singleton coefficients
\(\mu_2+g,\mu_1-g\) are positive, a contradiction.

## 4. Singular edges by a confluent alternant

It remains that one singleton grows, with the other at a nonzero
finite ratio to the middle. This also covers a singleton tending to
zero by inversion. Interchange singletons if necessary and take
\(t\) growing and \(s\to\zeta\ne0\). Here the height coefficient
is \(\mu_1<A\), so the equal-height case is excluded. The leading
face and its derivative vanish. In particular \(\zeta\ne1\), by
positivity at one.

Set \(\kappa=(n-1)/2\), \(M_j=\mu_j+\kappa+1-j\), and
\[
          B(u)=\sum_j\frac{u^{M_j}}{\prod_{l\ne j}(M_j-M_l)}.
\]
The Weyl formula restricted to this plane is a nonzero constant
times
\[
 \frac{(ts)^{\kappa}\big(DB(t) B(s)-B(t) DB(s)\big)}
      {(t-s)(t-1)^m(s-1)^m}.
\]
Indeed after confluence the other rows have entries \(M_j^d\),
\(0\le d\le m-1\). Their annihilator has basis the barycentric
weights and their products with \(M_j\), by interpolation.
If \(B(\zeta)=0\), the leading face zero implies a multiple zero of
\(B\). The whole expression is then a power of \(s-\zeta\) times
\(t^{\mu_1}\) and an analytic unit at \(t^{-1}=0,s=\zeta\).
The ratio of the angular to radial derivatives is unbounded, or the
radial derivative is zero. Both contradict the target.

For \(B(\zeta)\ne0\) the expression has the form
\[
       t^{\mu_1} U(t^{-1},s)(g(s)+r(t^{-1})),\qquad
       g=D\log B(s)-M_1,\qquad r=M_1-D\log B(t).
\]
Here \(U\) is a unit, \(g\) has a zero of order \(d\ge2\), and \(r\)
has exact order \(l=M_1-M_2\) in \(t^{-1}\). Divide derivatives by
\(t^{\mu_1}U\). Bounded ratio implies
\(D_s g=O(r)\), since otherwise it dominates both \(g\) and \(r\).
The mixed derivative is now \(O(r)\). As the limiting component of
the normal in the \(s\) direction is nonzero, the kernel equation
implies \(D_s^2g=O(r)\). This excludes \(d=2\) and gives
\(D_s g=o(r)\), also if \(s=\zeta\) identically.

The two derivatives divided further by \(r\) now tend to
\[
       \mu_1-l=\mu_2-1,\qquad
       M_1+\kappa-m\frac{\zeta}{\zeta-1}.
\]
The radial output must have a pole, so the first number is strictly
positive. The real ratio forces \(\zeta\) real, hence negative by
positivity on the positive axis. The second number is greater than
\(\mu_1+1\), contradicting opposite signs. This completes the
untwisted specialization.

## 5. Twisted packets

For nontrivial \(\eta\) the competing representation \(\mu\) is
self-dual of central order two. Set \(b_0=m/2\), an even integer.
All its weight entries are half integers outside \(\mathbb Z\).
Up to a scalar, the fixed point has ordered singleton and middle
entries
\[
                    (1,\ u^{[b_0]},\ u^{-[b_0]},\ -1).
\]
Indeed the kernel of \(\eta\) fixes each half transitively and an
element outside it pairs the two halves by inversion up to a common
scalar. Both singletons square to the same scalar and must be distinct
by the target. The common scalar in these representatives is fixed up
to finitely many choices by determinant one. Take \(u\to\infty\) after
swapping halves if necessary. A finite nonzero \(u\) could not give
the prescribed pole.

Use variables \(\ell,d\) for the singleton entries
\(e^{\ell+d},-e^{\ell-d}\). Let the two groups of middle entries be
\(u z_i,u^{-1}w_i\) with products of the \(z_i\) and of the \(w_i\)
one. Use the centered character, i.e. divide out common scalar
dependence. Write
\[
                  P=2\sum_{j=1}^{b_0}\mu_j,\qquad
                  M_i=\mu_i+(n-1)/2+1-i .
\]
The leading \(u^P\) term is a nonzero constant times
\(H(z)H^*(w)J(d)\), independent of \(\ell\). Here \(H\) is the
top block character normalized to be one at the identity, \(H^*\)
is its dual, and \(J(0)=0,J'(0)\ne0\) by the two-letter string
and odd middle label \(2\mu_{b_0+1}\). Constants include the chosen
central lift and multiplier.

On \(d=0\) there is a sharper leading expansion. The two middle
shifted exponents \(M_{b_0+1},M_{b_0+2}\) have the same parity.
Let \(e\) be the least positive odd number
\(M_i-M_{b_0+1}\) with \(1\le i\le b_0\). The low side gives the
same gap by duality. If no such index exists the character vanishes
identically on this slice, including its \(\ell\)-derivative, which
would imply the forbidden constant target ratio. Otherwise let \(C\)
be the normalized upper block character obtained by replacing \(M_i\)
by \(M_{b_0+1}\) and reordering. Then on this slice
\[
 \chi=\gamma u^{P-e}\left(e^{e\ell} C(z)H^*(w)
                        -e^{-e\ell}H(z) C^*(w)\right)
                        +O(u^{P-e-1}),                    \tag{1}
\]
with \(\gamma\ne0\). To see this expand the alternant in the three
row blocks. A contributing pair of singleton columns must have
opposite parities. Moving an opposite-parity high exponent down
costs at least \(e\) at the high cut, with equality exactly when
it replaces the nearest singleton exponent. Any change at the
low cut costs further positive order. The reversed statement gives
the other term. The leading denominator at the cuts has no angular
dependence after the two block Vandermondes are removed, and the
singleton sum of exponents changes by \(\pm e\). The two coefficients
cancel at \(\ell=0,z=w=1\) since deck inversion up to a permutation
negates the character there. The expansion and all fixed-order
derivatives in the remaining variables are valid near equal entries
by cancellation of block Vandermondes.

Write \(h_\ell,h_d\) for the sum and difference of the singleton
outputs. At the proposed point
\[
             h_d\sim c u^P,\qquad
             h_\ell\sim 2e\gamma u^{P-e},\qquad c\ne0 .
\]
Consequently \(a=b\) is necessary and \(\epsilon\) has the same
order as \(u^{-e}\), by the selected pole and transverse ratio.
The kernel normal is proportional to
\(v=\partial_\ell+\tau\partial_d\) with \(\tau=O(u^{-e})\).
In fact orthogonality to the derivative along \(\log u\) gives
\(\tau\sim-(P-e)h_\ell/(P h_d)\) when \(P\ne e\).
At these points the Hessian on the three block-constant directions
has zero \((\ell,d)\) square block and zero \(\log u\) square entry
by inversion and interchange of halves. It has rank two by the
\(d,\log u\) mixed entry. The cubic along \(v\) has leading term
\(2 e^3\gamma u^{P-e}\) by (1), since the \(u^P\) term is independent
of \(\ell\) and \(\tau=O(u^{-e})\). In particular it is nonzero.

We need the angular block as well. Let \(c_H,c_C\) denote the
Hessians of \(H,C\) at the identity in a fixed real unit direction
of the upper centered block. They are distinct. Indeed by the
quadratic Casimir formula, for a normalized character of
\(\mathrm{SL}_{b_0}\) this scalar is a common positive multiple of
the variance sum of its shifted exponents minus the variance sum
for \(\rho\). The variance difference on replacing \(M_i\) is
\[
 -\frac e{b_0}\sum_{j\ne i,\ 1\le j\le b_0}
                (M_i+M_{b_0+1}-2M_j).
\]
The summands are odd integers and their number is odd. The formula
also follows directly by taking the second order of the confluent
alternant, or by tracing the quadratic Casimir on the representation
and using invariance of the trace form.

By symmetry the upper angular space is an eigenspace of the Hessian
with eigenvalue \(K\sim\gamma(c_C-c_H)u^{P-e}\). The lower one has
the opposite eigenvalue. Mixed entries with these spaces vanish by
separate permutation symmetry. The point is thus a fold. Its
curvature in the upper angular direction is computed by
\[
                         D_v K/K^2 .                       \tag{2}
\]
Here curvature means the second derivative of the branch in that
target direction paired with the indicated normal. At a fold the
angular target vector has horizontal preimage its Hessian inverse
on that space. This vector is tangent to the critical locus, since
the first derivative of its invariant Jacobian in the angular
direction vanishes by symmetry. The chain rule then gives (2).

More explicitly,
\[
 D_v K=
 e\gamma u^{P-e}
         \left(c_C-c_H+\frac{2e}{P}c_H\right)+o(u^{P-e}).
\]
In deriving this one must use the derivative along the moving
radial curve when choosing \(\tau\). The parity calculation for
\(c_C-c_H\) does not show that the displayed combination is nonzero.
We use the entire angular germ instead.

### A flat angular limit would force a character power

Hold \(h_d\) at its value at the twisted point and the target
for \(\log u\) at zero. Denote the original large \(u\) by \(U\),
replace \(u\) by \(U r\) and put \(d=U^{-e}D\). Use the potential
\((\chi-h_d d)/U^{P-e}\) with these substitutions. It is analytic
at \(U^{-1}=0\) on a fixed small neighborhood of
\(r=1,D=\ell=0,z=w=1\), by (1) for \(d=0\) and the ordinary
leading expansion for the term linear in \(d\). Higher terms in
\(d\) disappear in the limit. With \(R=H(z)H^*(w)\), its limit is
\[
 cD(r^P R-1)+\gamma r^{P-e}
       \left(e^{e\ell} C(z)H^*(w)-e^{-e\ell}H(z) C^*(w)\right).
\]
The \(D,\log r\) stationary equations have invertible mixed block
at the origin, since its diagonal \(D,D\) entry is zero and its
mixed entry is \(cP\). Eliminate these variables analytically.
The limiting potential, up to \(\gamma\), is
\[
 V= R^{e/P}\left(e^{e\ell}\frac{C(z)}{H(z)}
                  -e^{-e\ell}\frac{C^*(w)}{H^*(w)}\right).
\]
The elimination is legitimate for the remaining gradient and its
critical locus by differentiation and the Schur complement. The
angular Hessian at the origin is invertible by \(c_C\ne c_H\).
The mixed angular entries with \(\ell\) vanish there, the
\(\ell,\ell\) entry vanishes and the \(\ell\)-cubic is nonzero.
Consequently the critical graph in the remaining target variables
has an analytic limit, precisely that of \(DV\).

On the selected sheet this limiting critical graph would be
constant in the scaled angular targets. Indeed at fixed \(h_d\)
the selected transverse output \(h_\ell\) has order
\(h_d^{1-1/A}\) times an analytic function of the angular
outputs divided by \(h_d\) and a finite fractional power of
\(1/h_d\). This follows from the same fold expansion with
nonconstant middle letters in §6 below. Scaled angular entries
of size \(U^{P-e}\) have divided size \(O(U^{-e})\).
Our matching of the singleton targets gives
\(h_d^{1-1/A}\) of order \(U^{P-e}\). Thus the scaled graph
tends to a constant, also coefficient by coefficient in its
Taylor expansion. The two full branch germs agree before taking
the limit by §2, so this conclusion applies to \(DV\).

At the general point of a constant critical graph the image
normal is \(\partial_\ell\). Symmetry gives \(D V_\ell=0\)
on the critical locus. In particular \(V_{\ell\ell}=0\).
The angular source variables range over a neighborhood by the
nonzero cubic and the angular implicit function theorem.
Solving \(V_{\ell\ell}=0\) there and evaluating \(V_\ell\) gives
\[
      R^{e/P}
       \sqrt{\frac{C(z)}{H(z)}\frac{C^*(w)}{H^*(w)}}=1.
\]
Set \(w=1\). This forces \(C=H^{1-2e/P}\) near the identity.
Clear denominators of the exponent and continue as a Laurent
identity. A nonpositive exponent is impossible since both
characters are nonconstant with positive coefficients and full
dimensional weight hulls. For a positive exponent, take leading
terms along any regular dominant ray in the upper block and
compare the coefficient relative to the highest monomial at the
first simple lowering step. Both characters have that relative
coefficient one, since the shifted exponents remain strictly
separated by at least two after replacement. Taking a positive
integral power multiplies this relative coefficient by the
power. Thus the exponent would have to be one, impossible.
This excludes all twisted packets.

## 6. Reading the middle character from the sheet

With the original middle letters \(z\) of product one near the
identity, write \(H\) for their normalized character, \(X=\sum z_i\)
and \(Y=\sum z_i^{-1}\). The potential including the multiplier
has expansion
\[
 C_0 x^{-a}y^{-b}H(z)
       \big(1+x X+yY+O((x,y)^2)\big)
\]
by the same denominator argument. Use
\(f(\xi)=\log H(\exp\xi)\) on centered logarithms and
\[
                  p(\xi)=a\log(X/m)+b\log(Y/m).
\]
The leading angular gradient divided by the radial output
\(R=h_t/a\) is \(g=\nabla f(\xi)\). This is locally invertible
since \(f''(0)\) is a positive scalar. The leading Hessian
kernel is still \((b,a,0)\), since the complementary Hessian
is invertible by the angular log covariance and the nonzero
radial value. The fold equation and transverse output give
\[
 y=-\frac{b^2 X}{a^2Y}x+O(x^2),\qquad
 W=\frac{b h_t+a h_s}{R}
     =-\frac{bA}{a}x X+O(x^2).
\]
The implicit functions used here are analytic near the
identity and \(x=0\) after removing the common monomial.
The angular targets divided by \(R\), and a chosen branch
of \(R^{-1/A}\), serve as analytic parameters there, by
the nonzero leading coefficient in \(R^{-1/A}\) as a function
of \(x\) and the invertible angular derivative.
Replacing \(R\) by any proportional radial target to leading
order, for example \(h_d/A\), is harmless.

It follows that \(W^A R\) tends to a constant times
\(H X^aY^b\). Here \(A\) is integral. For rational \(a,b\)
use analytic powers near the identity, absorbing the initial
choice into the nonzero constant. Divide by the value at
zero angular target and take the logarithm. The branch germ
therefore determines
\[
       \mathcal R(g)=(f+p)((\nabla f)^{-1}g).
\]
In using this at the variable \(\epsilon\) in §2 one may
equivalently take the limit of each angular Taylor coefficient.
Both analytic families use the same output coordinates, up to
initial choices of fractional powers fixed along the expansion.

This determines \(f\) uniquely. Write \(f''(0)=u I,\ p''(0)=v I\),
where \(u,v>0\). Then \(\mathcal R''(0)=(1/u+v/u^2)I\) determines
\(u\). If two germs first differ in homogeneous degree \(j\ge3\)
by \(Q_j\), then their inverse gradients first differ by
\(-u^{-1}\nabla Q_j(g/u)\) in degree \(j-1\). Thus the degree
\(j\) difference in \(\mathcal R\) is
\[
                      \big(1-j(1+v/u)\big) Q_j(g/u),
\]
nonzero by positivity. Hence the normalized middle characters
agree, so their highest weights on the middle block agree.
The trace-zero condition and the two fixed endpoints determine
the common scalar shift of this block. The full weights agree
after the possible dualization of §3.

## 7. Conclusion

For a single weight the exhibited ordinary fold is a fixed
generic packet over the chosen local sheet. All fixed factors
of the critical packet algebra specialize as in §2. The only
untwisted possibilities are the original point and, for a
self-dual weight, its inverted counterpart when negation is
absorbed by a central translation. These are a single packet.
Indeed the critical equations in the lowering ratios are
unchanged under a target scalar and, after orienting by inversion,
the implicit solution and the central lift test in §3 apply.
Twisted possibilities have been excluded. The unique lift of
the fold shows the contributing factor has degree one. All
remaining orbits of factors have even contribution. This proves
oddness.

In a comparison with a common branch choose the weight with
larger \(A\) first. Oddness just proved for the other weight
ensures a fixed factor over this same expansion. The argument
forces identical oriented weights and only a central multiplier
after the possible inversion. Both kinds of identification are
actual substitutions. Thus there are independent nonconical
meridians for every list after these identifications. The
zero-total assertion follows by lifting the meridians in
disjoint neighborhoods of the free limiting packet points,
as in [the general comparison](UNRESTRICTED_VERTEX_COMPARISON.md),
§6.

The result counts parity of generic packets. It leaves open
whether there is exactly one generic critical packet. When
\(n-2\) is not a power of two, this argument does not provide
a transitive 2-group on the chosen middle block. Additional
fixed angular configurations then require a separate argument.

## Independent finite checks

Run [the exact checker](tools/check_a_strict_contact.py) with Python
3.10 or later. It compares the rank-two confluent identity to
Jacobi–Trudi at rational arguments for 17 strict weights. For four
twisted data it extracts the leading power of the entire raw
alternant by subset expansion, then compares the coefficient at
different angular points with (1) evaluated by Jacobi–Trudi.
These checks include nonadjacent exponent replacements. They test
the formulas independently of the parity and deformation arguments.
