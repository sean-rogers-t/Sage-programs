# A nonzero two-primary translation in every member of an asymmetric family

## The theorem and the changing wall

Let \(N\equiv2\bmod4,\ N\ge6\). Use the strictly dominant
\(SL_N\) labels \((1,\ldots,1,d)\) for **any positive even** \(d\),
and the trace-normalized Springer–Cayley map. Write
\[
  m=N-1,\quad C=d+1,\quad H=m(m-1+2d)/(2N),\quad
  g=\gcd(N,NH),\quad q=N/g,\quad
  \alpha=(d-1)/N,\quad T=4+2\alpha .
\]
The central translation kernel is cyclic of order \(g\), with
\(v_2(g)=1\) and \(q\) odd. The weight is unpaired.

**Family theorem.** The image of total translation surjects on the
two-primary part of the kernel, already over the ordered Cartan.
The following walls suffice. Each row specifies the sizes of the
levels of increasing cocharacter orders. Subtract the overall mean
and use the primitive effective normal. For two levels the initial
orders may be taken to be zero and one.

The [final section](#a-second-proof-for-three-levels-and-a-simultaneous-consequence)
also gives the three-level wall throughout both of the first two ranges,
and a simultaneous theorem for certain lists. Its parity argument
bypasses the two-level exceptional-value calculation.

| range | levels | additional prescription |
| --- | --- | --- |
| \(T<N-3\) | \(N-3,3\) | none |
| \(N-3\le T<N-1\) | \(3,N-4,1\) | consecutive gaps in ratio \(((N-5)/2-\alpha):((N-3)(\alpha+1/2))\) |
| \(N-1\le T\) | \(N-1,1\) | none |

In particular the middle range uses a three-level wall while the
singleton meridian itself has even return by the
[threshold result](A_STRICT_LIFT_THRESHOLD.md). At \(N=6,d=2\)
the gaps are \(1,6\). For \(N=6\) the central image is the full
kernel for **every** positive even \(d\). Indeed \(g=2\) except
when \(d\equiv4\bmod6\), where the [integer end counts](A_STRICT_LIFT_ENDS.md)
give the full \(\mu_6\).

These are statements about the translation projection. With independent
nonconical packet signs and the alternating lift, the full individual
wreath product follows whenever the projection proved here exhausts the
central kernel. Different entries in a list can still share translation
relations. This theorem does not determine their odd-primary totals.

The proof uses the project [permutation reduction](A_STRICT_LIFT_REDUCTION.md),
[transfer theorem](UNIFORM_MONODROMY_TRANSFER.md), and
[nearby Euler formula](A_STRICT_LIFT_THRESHOLD.md). The last note
gives the published nearby-cycle input. What follows is a deduction
for this family. In the last range \(C\ge H\), so the assertion
already follows from the [partition parity proof](A_STRICT_LIFT_POLAR.md).

## Normalization for several levels

Write the level sizes \(m_i\) in order of increasing valuation.
Use successive positive integer gaps \(\Delta_j\) with gcd one,
and set \(p_1=0,\ p_{j+1}=p_j+\Delta_j\),
\(L=\sum m_i p_i\). The primitive effective orders are
\(K(p_i-L/N)\), where \(K=q/\gcd(q,L)\). Indeed the root ratios
must have integral orders and the remaining character integrality
condition is \(q\mid K L\). The central class is
\(-KL/q\) modulo \(g\). Thus whenever \(L\) is odd, that class
is odd. In our cuts \(L\) is odd, as checked below.

Pin one letter in an odd-sized level. Reduce modulo two by
identifying letters in each level according to its binary expansion,
taking the pin as that level's mass-one letter. This is valid by
the prime reduction since the invariant character \(x_{\rm pin}^g\)
has odd order. The other members of each level are called positions
with their assigned masses. Every calculation of an order below is
modulo two on this restricted effective torus. Both orientations
allow the same reduction.

Use ratios before determinant normalization. The letters of level
\(i\) have the form \(r^{Kp_i}y_j\), with nonzero angular coefficients.
Use internal ratios in each level, together with the level scalars
modulo common scaling and the one primitive radial direction. There
are \(\#\text{levels}-2\) independent level-scalar parameters. For
this description one can work on an odd-degree cover. Indeed the
compressed effective torus maps to the compressed ratio torus with
degree \(q\), because the determinant condition with a singleton
is connected and common scalar choices differ by the center.
On angular tori the degree is \(q/K\), the radial kernel having
order \(K\). Choose a monomial section of the primitive radial
quotient in the ratio torus. Raising all its parameters to the
\(q\)-th power lifts it to the effective torus. The resulting
angular parametrization has odd degree since its composition to
the angular ratio torus has odd degree. We may integrate Euler
functions on the cover modulo two. This also clears fractional
determinant powers. In local formulas replacing the radial coordinate
by a unit multiple is harmless, by the nearby Euler argument.

For a cut after \(a\) letters set
\[
          H_a=a\big((N-a)/2+\alpha\big),\qquad
          J_a=d-1+2(N-a).
\]
Writing \(c_j=m_1+\cdots+m_j\), define
\[
          B=K\sum_j H_{c_j}\Delta_j,\qquad
          D_i=K\sum_{j\ge i}J_{c_j}\Delta_j .                     \tag{1}
\]
\(B\) is the pole height. The last \(D_i\) is zero.
These formulas follow by sorting weights for \(B\) and by expanding
the exceptional column of the Weyl alternant for \(D_i\).
More explicitly, the scalar up to sign is
\[
 \left(\prod x_j\right)^{C-H}
 \prod_{j<k}(x_j+x_k)
 \sum_j\frac{x_j^{-C}}{\prod_{k\ne j}(x_j^2-x_k^2)} .              \tag{2}
\]
For a summand of level \(i\) its pole exponent before the common
factors, divided by \(K\), is
\(2\sum_{\ell<i}m_\ell p_\ell+
       (C+2\sum_{\ell\ge i}m_\ell-2)p_i\).
The difference to the last level gives (1).

## Local models and a necessary equality

Within each level group the positions by equal limiting square. A
mixed group has both signs. Index these groups by \(j\). Write
\(a_j,b_j\) for the two sign masses, \(t_j=a_j+b_j\),
\(s_j=t_j-1,\ l_j=a_j b_j,\ e_j=l_j-s_j\), and \(i(j)\)
for their levels. Use the polynomials \(R_j,S_j\) from the
[two-end computation](A_STRICT_LIFT_ENDS.md), on the centered
squared offsets \(z_j\) with masses imposed by repetition.
They have homogeneous degrees \(l_j,e_j\). On each angular pattern
the scalar takes the form
\[
 r^{-B}U\left(
        W\prod_j R_j+\sum_j r^{D_{i(j)}} S_j\prod_{k\ne j}R_k
        \right) .                                                 \tag{3}
\]
Here \(U\) is a unit. The choices for \(W\) are as follows.

* If the bottom (last) level has a mixed group, \(W=0\).
* Otherwise use the leading bottom sum, the reciprocal sum in (2)
  on bottom letters alone after removing its radial power and
  nonzero factors from upper levels. Where it is nonzero use \(W=1\).
  At a zero use \(W=u\), one extra smooth angular coordinate vanishing
  at the chosen angle.

Indeed the separated levels in each reciprocal term contribute units
after radial powers are removed. Within a level, mixed-group terms
are the weighted reciprocal products of the two-end proof plus
regular divided differences. If there is a bottom mixed group its
power in the parenthesis is one, so all regular remainders may be
absorbed into one such coefficient as in that proof. Without it,
factor out the regular remainder when it is a unit. At a zero,
this remainder itself can be used as a coordinate. The bottom
leading sum has only smooth zeros off the opposite collisions by the
Hermite derivative argument there. This remains true after imposing
repetitions, because the compressed derivative for an equal-letter
group equals the common original derivative times the mass. The
common scaling direction contributes zero at a zero by homogeneity.
The mixed-group interpolation change now gives (3), retaining \(u\)
if present. All mixed offsets are preserved as blocks under this
change. This also explains why dropping vanishing terms solely
because their radial powers are positive could change the answer.

Use the nearby Euler integral of the scalar graph over the angular
space with finite scalar coordinate \(w\) and with one general
\(c\ne0\) omitted. Remove the unit locally, so that the omitted
value becomes \(c/U_0\), with \(U_0\) the limiting unit. As in
the [threshold proof](A_STRICT_LIFT_THRESHOLD.md), the integral over
\(w\) is constant on a pattern unless this evaluation encounters
exceptional nonzero values of its nearby Euler function. There are
only finitely many for each normalized model. Reversing all signs
within a square group leaves the normalized model unchanged by
choosing the same representative of its relative sign pattern.

A necessary equality for exceptions is
\[
                B=\sum_j D_{i(j)}\,l_j/s_j.                       \tag{4}
\]
In fact give \(r\) weight one and block \(z_j\) weight
\(D_{i(j)}/s_j\), leaving a possible \(u\) unchanged. Unless (4)
holds this action moves between all nonzero values of \(w\).
If \(W=u\) there is the further necessary equality
\(\sum_j l_j/s_j=1\), by giving \(u\) weight one,
\(z_j\) weight \(-1/s_j\) and \(r\) weight zero.

If a mixed group has odd mass \(t_j\), we may negate its centered
offsets after removing \(U\). Both \(l_j,s_j\) are even. The
involution preserves \(r,w\) and the graph. A local Milnor fiber
has the Euler characteristic of its fixed locus modulo two, by
pairing the complement. Set \(z_j=0\) on the nonzero radial fibers.
This leaves zero identically if \(e_j>0\). For \(e_j=0\) it gives
\[
                 \mathrm{const}\cdot r^{D_{i(j)}-B}
                                  \prod_{k\ne j}R_k .              \tag{5}
\]
This product is also independent of the omitted nonzero value in
the nearby Euler calculation if any factor is present, by scaling
that factor. With no factors it is independent of that value unless
\(D_{i(j)}=B\). At equality and with no factors, one evaluates the
limiting scalar on the fixed graph itself. This is where a varying
center can enter.

## Small labels, a two-level meridian

Suppose \(T<N-3\). Use top and bottom sizes \(a,b\) equal to
\(N-3,3\) in either order. The initial gap is one and \(L=b\)
is odd. The sign of \(B-D_{\rm top}\) is the sign of
\[
            H_a-J_a=b\big((a-4)/2-\alpha\big).
\]
Thus neither orientation has equality. We first prove that no
additional exceptional contribution depending on \(U_0\) affects
the parity.

An odd mixed group is already handled by (5). If all mixed groups
are even, (4) needs a top mixed group. A compressed level of size
three has masses two and one, so a mixed group there is odd.
Only \(a=N-3,\ b=3\) is left, with no bottom mixed group.
Every even mixed group has both sign masses even and \(s_j\)
odd. It cannot have \(e_j=0\), since it would require a mass-one
letter and another odd mass among the remaining powers of two.
Thus \(W=u\) is excluded by its second necessary equality.
For \(W=1\) the limiting unit factors as a top function times a
bottom function on odd covers of these two angular strata.
To see this, at \(r=0\) the cross-level factors of (2) become
monomials in the top letters. In each reciprocal term the chosen
level supplies its own divided difference and the others supply
monomial factors. Hence each normalized top coefficient is a top
unit times a bottom unit, the latter from dividing by the nonzero
regular bottom sum. The interpolation changes multiply the limiting
unit by powers of the linear parts of the offset changes. These
linear parts require only \(s_j\)-th roots of the corresponding
units. Taking the top and bottom roots separately, as well as the
original \(q\)-th roots, preserves parity.

Both angular domains of this product have even Euler characteristic.
The top has at least two groups of squares since its mass is odd
and a mixed group is present but even. For fixed relative signs
within groups, the angular ratios form a covering of degree
\(2^{p-1}\) of the space of \(p\) distinct squares up to scaling.
The bottom has one angular ratio \(z\), with the two repeated
letters at one. Apart from \(z=-1\), its leading sum is nonzero
exactly off the roots of
\[
                  ((C+2)z^C-Cz^{C+2}-2)/(z-1)^2 .
\]
This is the confluent three-letter alternant with exponents
\(0,C,C+2\). There are \(C\) simple nonzero roots, none at
\(1,-1\), by differentiating the numerator. The bottom domain
has characteristic \(-1-C\), even.

If two constructible families of nonzero functions on such domains
are written \(F(x),G(y)\), the Euler characteristic of \(FG=c'\)
for general \(c'\) is
\[
       \chi_{\rm gen}(F)\chi(\operatorname{dom}G)
           +\chi_{\rm gen}(G)\chi(\operatorname{dom}F).
\]
Here \(\chi_{\rm gen}\) is the Euler characteristic of a general
fiber. Integrate over \(F=t\in\mathbb C^\times\). The exceptional
values of \(F\) and the reciprocally translated exceptional values
of \(G\) are disjoint for general \(c'\), and
\(\chi(\mathbb C^\times)=0\). Applying this on the odd covers makes
every exceptional correction even. This proves the asserted
independence in the integral.

Now discard every pattern with more than one square in the top
level by the even covering just described. For a single pure top
group, a pure bottom in the sense of no mixed group gives zero.
Indeed either the graph has a pole, or \(W=u\) gives a smooth
coordinate with constant nearby Euler function on the entire finite
line. The integral over \(\mathbb C\setminus\{c\}\) is zero. With
a bottom mixed group, its \(D\) is zero, so (4) is impossible.
More than one bottom square again cancels. For a single mixed
bottom square, (5) applied to this odd bottom mass gives zero for
a singleton sign and one otherwise. The number of unordered mixed
sign patterns with no singleton sign is \(2^{l-1}-2\), even, where
\(l\ge2\) is the binary digit sum of the bottom mass.

It remains to take a single mixed top square. With both sign masses
greater than one the fixed scalar is zero and the number of such
patterns is again even. There is just one singleton-sign pattern.
By (5) its fixed graph is a unit times \(r^{D_{\rm top}-B}\)
times the bottom cross product.

* If \(D_{\rm top}>B\), every bottom angle contributes one. The
  compressed bottom angular torus has positive dimension, giving zero.
* If \(D_{\rm top}<B\), there is a pole without bottom mixed groups.
  For bottom mixed groups the fixed expression is a radial pole times
  a homogeneous cross product. Nonzero scalar values are equivalent
  by scaling. Several bottom squares therefore cancel by the covering
  argument. At one mixed bottom square the product has even degree
  since the total bottom mass is odd. Negating all its offsets
  reduces the contribution to one at the fixed origin modulo two.
  There are \(2^{l-1}-1\) mixed sign patterns, an odd number.

Thus the order is odd with \(N-3\) on top, even with three on top.
Transfer proves the small-label claim.

## The intervening range, a three-level meridian

Suppose \(N-3\le T<N-1\). Put \(M=N-4\) and use the levels
\(3,M,1\). Define
\[
             P=(N-3)(\alpha+1/2),\qquad
             \eta=(N-5)/2-\alpha\in(0,1].
\]
Use relatively prime positive integer gaps \((u,v)\) with
\(u/v=\eta/P\). Indeed \(P=J_3-H_3\) and \(\eta=H_m-C\),
so \(D_{\rm top}=B\). The two integers \(qP,q\eta\) have opposite
parity since \((\alpha+1/2)+\eta=(N-4)/2\) is odd and \(q\)
is odd. Thus \(u+v\) is odd, and \(L=(M+1)u+v\) is odd as well.
There is now one free central angular parameter. Any constant
nearby Euler contribution on a pattern vanishes upon integrating
over this \(\mathbb C^\times\).

First check exclusions for the middle level. Its compressed
positions all have even mass. Any mixed group there has total
mass \(t\ge6\), since the binary expansion has at most one position
of mass two. For its ratio one has
\[
              8/5\le l_j/s_j\le t^2/(4(t-1))\le 3t/10.
\]
The lower bound follows by taking sign masses two and \(t-2\).
For \(N=6\) no such mixed group exists. For \(N\ge10\),
\(\alpha\ge(N-7)/2\ge3/2\). In the forward direction
\[
       B/D_{\rm mid}=1+J_3\eta/(CP)<8/5
\]
since \(P\ge14\) and \(J_3/C=1+2(N-4)/C\le7/3\).
Thus (4) is impossible if only middle groups are mixed.
In reverse order \(1,M,3\), with gaps \(v,u\), one has
\[
 \frac{B'}{D'_{\rm mid}}
   =\frac{H_1 P/\eta+H_{N-3}}{d-1+6}
   >\frac{(N-4)(N-3)(N-6)}{N(N-5)+12}
   >3M/10 .
\]
Use \(H_1\ge N-4\), \(P\ge(N-3)(N-6)/2\) and
\(d-1<N(N-5)/2\). The last inequality follows by expansion for
\(N\ge10\). No collection of middle groups can reach this ratio.
The top singleton in reverse cannot be mixed and the bottom
terms have \(D'=0\). Thus (4) is impossible in reverse, also for
\(N=6\), and the reverse order is even.

In the forward direction the only remaining patterns have a
mixed top triple. It has masses two and one. Negation of its one
offset and (5) reduce the nearby Euler function modulo two to the
actual restriction with these top ratios \(1,1,-1\).
There \(D_{\rm top}=B\) so the graph extends with a finite limit.
Its scalar is a nonzero monomial in the level and internal ratios
times
\[
                     \prod_{i<j\text{ in middle}}(y_i+y_j),        \tag{6}
\]
counting repetitions in the middle. To verify this directly in
(2), first subtract the full divided difference on the three
top squares using the analytic coefficient from the positive
branch. This regular term vanishes after multiplication by the
cross product, as do terms from the other levels at generic angles.
Since \(C\) is odd, the remaining term is **twice** the raw
negative-letter summand, exactly as in the derivation of
[(8) for the end](A_STRICT_LIFT_ENDS.md). Its two opposite factors
cancel and its remaining denominators are units after the indicated
radial powers. The same identity extends across any coincidences in
the other levels. Formula (6) follows, including at its zeros.
The local fixed graph gives
nearby Euler characteristic one at its limiting scalar and zero
elsewhere.

The limiting scalar has **odd degree** on the remaining central
parameter wherever (6) is nonzero. In fact its bidegree in the
two successive level ratios is \((P,-\eta)\). This follows from
the radial order \(D_{\rm top}-B\) for arbitrary positive gaps in
(1), or directly from (2) on the restricted triple. On the odd
power cover use the integral bidegree \((qP,-q\eta)\) and choose
a complementary integer vector to \((u,v)\) of determinant one.
The pairing of the bidegree with that vector is odd. It annihilates
\((u,v)\) and is nonzero modulo two. The complementary vector
parametrizes the angular level scalar.

The torus of all angular parameters in this fixed graph has Euler
characteristic zero. Deleting the general scalar value \(c\) thus
gives modulo two the Euler characteristic of the locus where (6)
is nonzero, by its odd degree on the level scalar. On the internal
middle ratios this is the complement of the arrangement of opposite
pairs of distinct positions. Same-position factors merely supply
a nonzero monomial. Its Euler characteristic is odd. For a single
position the space is a point. Otherwise the arrangement theorem
gives up to sign the sum of the graphical coefficients over all
unordered nontrivial sign partitions. Each is odd by evaluating
the chromatic polynomial at two modulo four, and the number of
partitions on \(l\) positions is \(2^{l-1}-1\). Passing through the
odd cover preserves parity.

This proves odd forward order and even reverse order. In particular
the three-level construction uses an actual finite scalar on the
fixed graph, including the regular term missed by keeping only the
highest face. It proves the claimed two-primary total by (1) of the
two-end note and its general cocharacter version.

## Independent checks

Run [the checker](tools/check_a_strict_lift_family.py) using Python
and SymPy. It computes Schur polynomials by Jacobi–Trudi with
division-free determinants, independently of the exceptional-column
expansions.

* For \(N=6,d=2\) take the forward ratios \(1,1,v,a,a,t a^7\).
  Before determinant normalization the first coefficient is
  \(4v^4(v+1)^2 a^5\). Only \(v=-1\) can support finite gradient.
  At that value all coefficients and their first \(v\)-derivatives
  through order 29 vanish. The [independent audit](A_STRICT_LIFT_REVIEW.md)
  and the checker give the entire restricted Schur polynomial
  \[
          2t^3a^{30}(1+a)^2(1+ta^7)(1+ta^6)^2 .
  \]
  This checks the factor two above. The determinant factor is
  \((vta^9)^{-10/3}\).
  Thus on this compressed torus the normal equation solves
  \(v+1=O(a^{25})\) uniquely by its nonzero linear derivative after
  removal of the pole. The remaining angular output has the
  nonzero leading monomial proportional to \(t^{-1/3}\). More precisely
  in the effective torus \(a\) and a cube root of \(vt\) are coordinates,
  since the determinant contains \(a^9\). This gives degree one.
  In reverse ratios \(1,a^6,a^6,ta^7,ta^7,vta^7\) the first coefficient
  is \(2t^5(3v^3+6v^2+4v+2)a^{89}\). Its polynomial in \(v\)
  has only simple nonzero roots. Hence
  the compressed orders are exactly one and zero. The small parameter
  \(a\) here uses the primitive *ratio* gaps. Their sum with masses
  is nine in the forward case and a multiple of three in reverse,
  so \(K=1\) here.
* At \(N=10,d=2\) the top masses \(4,2,1\) and bottom masses
  \(2,1\) present an actual exceptional case of (4), with \(B/D=8/5\).
  Take top ratios \(1^{[4]},v^{[2]},x\) and bottom ratios \(1,1,y\).
  The leading bottom shifted exponents are \(0,3,5\). The lowest
  choice omitting zero is \(3,5,7\). Intermediate
  minors retaining zero below have the top square Vandermonde
  and at least eight powers of \(v+1\). The two displayed choices
  give terms of order eight and three in \(v+1\). The script
  checks both leading coefficients directly. After balancing, the
  nonzero critical values of \(A z^8+G z^3\) have fifth power
  proportional to \(G^8/A^3\), which is a constant times
  \[
            x^9(x+1)^{12}(x-1)^2
                     \frac{(y+1)^{16}}{y^3(3y^3+6y^2+4y+2)^3}.
  \]
  This calculation includes the determinant and the cross Vandermonde.
  The two angular domains have Euler characteristics \(-2,-4\)
  and the degrees are \(23,16\), so the general product fiber has
  characteristic \(-124\), even as required.
* The scalar-height and gap checks use ordinary partition heights
  and the ordered alternant exponents through \(N=154\), with
  \(73{,}741\) small-label checks, \(1{,}518\) intervening checks
  and \(114\) checks at or above the end threshold.

The computations check decisive effects, including a genuine
exceptional set. The proof in arbitrary rank uses the Euler and
scaling arguments above.

## A second proof for three levels and a simultaneous consequence

The three-level witness works for **every** even \(d\) with \(T<N-1\),
independently of the small-label proof. It also gives a joint
statement. Select any distinct last labels all congruent modulo four,
with at most one satisfying \(T\ge N-1\). Then the ordered translation
image surjects onto the product of their two-primary quotients. This
says nothing about independent odd-primary translations.

Choose the positive coprime gaps \(u,v\) from any one of the labels
below the threshold. The opposite-parity proof for \(qP,q\eta\)
used only \(T<N-1\). On this wall \(B=D_{\rm top}\) is odd. Indeed
\(K(J_3u+Cv)\) is odd since \(K,J_3,C,u+v\) are odd.
The reverse pole order \(B'\) is odd too. At the same gaps
the unscaled height coefficients in the two orientations differ by
\[
          H_3-H_{N-3}=(6-N)\alpha,\qquad
          H_{N-1}-H_1=(N-2)\alpha .
\]
Both are even in the localization at two, since \(4\mid N-2\)
and \(v_2(N)=1\). The primitivity multipliers are odd.
When changing the last label by a multiple of four each \(H_j\)
again changes by an even element in this localization.
Therefore all selected pole orders on this wall are odd, including
in reverse.

All compressed middle masses are even. Hence each middle ratio
\(l_j/s_j\) is even in the localization at two, since the numerator
is even and the denominator odd. Equality (4) is impossible in
reverse, where the triple lies at the bottom and contributes zero
to its right side. In the forward direction it is impossible when
the top triple is unmixed. For a mixed triple (5) reduces the calculation
to its fixed graph, and a nonconstant contribution requires
\(B=D_{\rm top}\). The equation is \(Pu=\eta v\). Here \(\eta/P\)
is strictly decreasing in \(\alpha\) while positive, and nonpositive
thereafter. Hence exactly the originally chosen label gives this
return. For that label the odd-degree central calculation and the
middle arrangement count above apply unchanged, as they use no
lower bound on \(T\). This gives one coordinate row for each
selected label below the threshold. For the possible remaining
label the singleton wall has odd return, supplying the final
independent coordinate.

This parity argument also checks the exclusion of extra resonances
without the inequalities in the intervening range. It gives no
comparison between different even residue classes modulo four.
The checker independently recomputes the two pole orders and the
selective equality on 189,274 pairs of labels through \(N=42\).
