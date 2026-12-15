# Provisional route for the seven remaining F4 supports

**Subsequent result, 11 December 2026.** The
[complete proof and audits](F4_CLASSIFICATION_SESSION.md)
give full symmetric inverse groups on all 15 supports in F4,
without exceptions, and their independent joint actions.
The historical bounds below are superseded.

**Research draft, awaiting independent verification.** Do not use this
as a completed monodromy argument. The candidate lemmas here concern
the critical determinant. The general width step and the
monodromy step are incomplete. Section 6 does give a provisional
irreducibility argument on support 14. The argument is internal work based
on the [trace map](https://arxiv.org/abs/math/0109066), the
[weight formula](https://arxiv.org/abs/1701.01538), the Weyl
character formula, Cauchy–Binet and earlier project deductions
linked below. The displayed small matrix computations should be
replayed separately, especially the smoothing on support 13.

## Scope

Work on the complex F4 root torus in Bourbaki order. Take the irreducible
character \(\Phi\) of highest weight \(\lambda\) with positive
**ordinary** Dynkin labels exactly on one of
\[
             12,\quad34,\quad124,\quad134,\quad13,\quad24,\quad14 .
\]
Use \(D\) for logarithmic derivatives. Here are the proposed steps.

1. One simple global prime \(K\) of \(J=\det D^2\Phi\) carries
   every nonmonomial factor of the first layer at cost one on the
   active nodes and zero elsewhere.
2. Such \(K\) is Weyl stable. The complementary product \(A_0\)
   has a centered orbit hull with zero inactive labels.
3. Its edge at any active node contains **no curvature root**.
   The possible edge roots are restricted further in §6. Their
   number still needs control as the labels vary.

Sections 3–6 use only the hypothesis in step 1 and can therefore
be audited independently of the candidate ownership calculations
in §§1–2.

## 1. Ownership by primitive determinants

Scale the active lowering letters by a common \(s\). Strip the
highest monomial so that the character begins \(1+sU+s^2V+\cdots\).
Center the active letters perpendicular to the inactive root system,
on an angular cover when needed. The highest monomial now only uses
active coordinates. Its exponents in lowering coordinates are minus
the positive **simple-root coefficients** of \(\lambda\). Write
these positive heights as \(a,b,c\) in displayed active-letter order.
The first layer \(U\) is the sum of each centered active letter
times its inactive attachment character. Indeed the shifted numerator
starts after first grade and the roots of grade one give these
characters. All attachment lists below can also be read off by
reflecting the simple roots in F4 and collecting the positive roots
of active grade one.

After stripping the corresponding monomial the first determinant
term has degree three in \(s\). Up to constant it is
\(\det (D^2 U|_{\lambda^\perp})\), where the restriction is to log
directions killing the highest monomial. This is the
[first-layer formula](WALL_DET_NEWTON.md). An irreducible nonunit
first term on the angular cover suffices, since the normalized Laurent
initial of a product is the product of the initials, and nonmonomials
stay nonmonomial under injective lattice changes. Thus if the initial is irreducible, exactly one
global prime contributes to that initial and its multiplicity is one.
For now irreducibility always means in a Laurent ring over \(\mathbb C\).

### 12 and 34

Let \(p\) be the active end, \(y\) the other active letter. The
inactive diagram is A2. Put \(U=p+yB\) with \(B=h_k(X,Y,Z)\)
the complete symmetric polynomial in the three weights of the
attachment vector representation, \(XYZ=1\). Here \(k=2,1\)
respectively. Use \(bD_p-aD_y\) and the two angular logs. Up to a
unit the restricted determinant is
\[
 p b^2\det H + y a^2(B\det H-DB^t\operatorname{adj}(H)DB),
 \qquad H=D^2B
\]
in angular derivatives on the right. The two coefficients are
coprime by the [internal-ray gcd calculation](WALL_FOLD_F4_INNER.md),
§1. Thus it is primitive linear.

### 124 and 134

The letter \(p\) is the active node not touching the inactive node.
Use \(y,z\) for the others, taking \(y\) at node 2 on support 124.
On the inactive A1 put \(T=u+u^{-1}, C=T\). Then \(U=p+yB+zC\),
where \(B=T^2-1,T\) respectively. Primes denote angular log
derivatives. In the basis
\(D_y-(b/a)D_p,D_z-(c/a)D_p,D_u\) the matrix is
\[
 M+pvv^t/a^2,\qquad v=(b,c,0)^t,\qquad
 M=\begin{pmatrix}
 yB&0&yB'\\0&zC&zC'\\yB'&zC'&yB''+zC''
 \end{pmatrix}.
\]
Writing \(W_B=BB''-(B')^2\), we have \(W_T=4\) and
\(W_{T^2-1}=4(T^2+2)\). Now
\(\det M=yz(y C W_B+z B W_C)\).
Over the angular field the linear bracket is coprime to
\(v^t\operatorname{adj}(M)v\), as at its generic zero the kernel
\((-B'/B,-C'/C,1)\) pairs nontrivially with \(v\).
There is no angular content since the \(z^2\) coefficient of this
adjugate contraction is the constant \(4b^2\). Again the determinant
is primitive linear.

### 14

On the inactive B2 take variables \(u,v\) corresponding to the two
independent spin weights, and put \(T=u+u^{-1}, C=v+v^{-1}\).
Then \(U=p(1+TC)+q(T+C)\) in order 1,4. Use
\(hD_p-D_q,D_u,D_v\), with \(h=b/a>0\), and put \(q=1\) by
homogeneity. Direct expansion gives a cubic in \(p\) with coefficients
in ascending order
\[
\begin{aligned}
 &4(T+C),\\
 &(h+2)^2 T^2 C^2-8(h+1)(T^2+C^2)+(h^2+8)TC+32,\\
 &(T+C)[4(h+1)^2(T^2+C^2)-(3h^2+8h)TC-32h-16],\\
 &4h^2 (T^2+4TC+C^2-4).
\end{aligned}
\]
The constant and leading coefficients are coprime. The last
quadratic is irreducible (the projective conic is nonsingular).
A rational root over \(\mathbb C(T,C)\) has numerator dividing
\(T+C\) and denominator dividing the quadratic. Under simultaneous
generic scaling to infinity the four term degrees for a root of
degree \(d\) are \(1,4+d,3+2d,2+3d\). Ties at the maximum require
\(d=-3\) or \(1\). Only \(p=l(T+C)\) is possible. The linear term
at the origin would give \(l=-1/8\). The degree-five coefficient
with \(T=0\) forces \(l=-(h+1)^2/h^2\), impossible. This irreducible
cubic stays irreducible under the extension to \(u,v\) of degree a
power of two, since a reducible cubic has a root. The coefficients
remain primitive as the finite angular map cannot contract a divisor
to the intersection of the coprime first and last coefficients.

## 2. Supports 13 and 24, including a proposed smoothing

In these two cases \(p\) is the active end and \(q\) the other
active node. Put \(T=u+u^{-1}\) for the inactive A1 between them
and \(C=v+v^{-1}\) for the remaining A1. We have
\[
 U=pT+qBC,\qquad B=T,\ T^2-1
\]
respectively. Take \(bD_p-aD_q,D_u,D_v\). Use \(q=1\) for the
first determinant, which is homogeneous. A prime on \(B,T\) uses
\(u\), one on \(C\) uses \(v\). The matrix is
\[
 \begin{pmatrix}
 b^2pT+a^2BC & bpT'-aB'C & -aBC'\\
 bpT'-aB'C & pT+B''C & B'C'\\
 -aBC' & B'C' & BC
 \end{pmatrix}.
\]
Its determinant is quadratic in \(p\), with leading, middle and
constant coefficients
\[
 4b^2 BC,\qquad
 b^2T(C^2 W_B+4(B')^2)+8abT'B'B+4a^2 T B^2,\qquad
 4a^2 BC W_B.
\]
For 24 the polynomial is primitive. Neither \(C\) nor a zero
of \(B=T^2-1\) kills the middle coefficient identically, using
\((T')^2=T^2-4\). For 13 remove the common factor \(T\), leaving
a primitive quadratic by the same test at \(C=0\).

In both cases the quadratic is irreducible over the angular field.
Indeed its discriminant has form
\[
              (l C^2+m)^2-k C^2.
\]
Here \(lmk\ne0,\ k-4lm\ne0\) in \(\mathbb C(u)\). For 24 use
\(k=64a^2b^2 B^2 W_B\) and specialize \(B=0\) to test the
inequality and \(lm\ne0\). For 13 divide the quadratic first by
\(4T\), obtaining \(l=b^2,\ m=(a+b)^2T^2-4b(b+2a),\
k=16a^2 b^2\). Thus the two roots in \(C^2\) are distinct and
nonzero. One of them differs from 4, giving simple roots even
after \(C=v+v^{-1}\).

It remains to join the extra \(T\) on support 13. Its two roots
on the angular cover are simple. At \(T=0\) the second character
layer is
\[
 V=-[d_1>1]p^2+pq C+
                  q^2(1+[d_3=1] (C^2-1)),
 \tag{1}
\]
with ordinary labels \(d_i\). Here is a way to check the formula.
The grade-two roots give \(pq C+q^2(C^2-1)\).
Their simple coefficients in chain order are
\( (1,1,1,j)\) for \(j=0,1\) and \( (0,1,2,j)\) for \(j=0,1,2\).
The remaining denominator contribution is the symmetric square
of the first layer. Its three coefficients in \(p^2,pq,q^2\)
are \(T^2-1,T^2 C,(T^2-1)(C^2-1)+1\). For each active node of ordinary label one,
subtract the corresponding Cartan square (highest-weight
summand of the symmetric square), of character \(T^2-1\) or
\((T^2-1)(C^2-1)\). These are the only numerator corrections,
since a minimal left inactive-Levi representative begins with
an active reflection of shifted cost at least two, and every
further step costs at least one.

At \(T=0,q=1\), the primitive quadratic after dividing by \(4T\)
becomes
\[
 b^2 C p^2+(b^2 C^2-4b(b+2a))p+4a^2 C .
\]
Along \(v\to\infty\) take its small root
\(p\sim-4a^2/(b^2 C)\). For general finite \(v\) this gives a torus
intersection with \(T=0\). The restricted first matrix has rank
two there. A kernel direction is
\[
 N=bD_p-aD_q+\eta D_v,\qquad
 \eta=(a C-bp)/C'=a+O(v^{-2}).
\]
It kills \(U\) there. The next coefficient of the restricted
Schur complement on this kernel, after eliminating the nonzero
highest-monomial direction and dividing the three-dimensional
block by \(s\), is \(N^2 V\) with the coefficients of \(N\)
held constant. Indeed the first mixed entry with the eliminated
direction also vanishes on \(N\). Take that direction purely
radial, so every radial derivative of the first layer at \(T=0\)
still has the factor \(T\) and \(N\) differentiates only in
radial and \(v\) coordinates. The removed highest monomial has
zero \(N\)-derivative.

In (1), the \(p^2\) term tends to zero also after this differentiation.
The \(pqv\) term has \(N\)-weight tending to \(b\) and \(pv\) tends
to a nonzero constant. Keeping that contribution gives
\[
 \lim N^2 V
   =-4a^2+4a^2(1+[d_3=1]) .
 \tag{2}
\]
Here \(q^2v^2\) has negligible second derivative because its
\(N\)-weight is \(O(v^{-2})\). Thus (2) settles \(d_3=1\).

If \(d_3>1\), instead take the large root \(p\sim-C\), so
\(\eta\to a+b\). The two potentially order-\(v^2\) terms
\(-[d_1>1]p^2,pqv\) now both have limiting \(N\)-weight \(2b\).
Consequently
\[
           \lim v^{-2}N^2V=-4b^2(1+[d_1>1])\ne0 .
\]
In either case there is a point over each root of \(T\) where the
radial derivative of the normalized determinant is nonzero since
the restricted first matrix has rank two. Two distinct global
factors dividing the intersecting initial factors would make
that derivative zero. This is the same smoothing logic as on
the [internal rays](WALL_FOLD_F4_INNER.md). Thus subject to
rechecking this calculation, all initial factors belong to
one simple global prime.

## 3. A common edge calculation

Assume from now on that one simple global prime \(K\) carries
the whole nonmonomial first layer. By
[the Newton support proof](WALL_DET_NEWTON.md), every other
prime has a unique maximizing vertex throughout the open
dominant chamber. More precisely, any dominant cost positive at
every active node exposes a subface of the first layer. Indeed
subtract a small constant times the active indicator. All shortest
paths to a node use one active position, so the minimum costs
simultaneously decrease by that constant. The support function
is additive for this decomposition. Thus every other prime has
monomial initial at each such cost, by Minkowski addition.
The inactive Weyl group preserves \(K\) by uniqueness.

Fix an active \(i\). Give cost zero to \(x=t^{-\alpha_i}\).
Assign cost one to each other active node and each inactive
neighbor of \(i\). Call these the charged nodes. The remaining
nodes form an inactive Levi \(R\) disjoint from \(i\) with no bond
to it. Center charged variables \(Y_j\) perpendicular to \(R\),
using angular variables \(u\) there. The lower monomial of the
highest weight uses exponents \(-a\) at \(x\) and \(-a_j\)
at the charged variables, the negatives of the ordinary simple
coefficients. Scale \(Y\) by \(\epsilon\). With \(d=d_i\),
\(S_h=1+\cdots+x^h,\ S=S_d\), the normalized character is
\[
 S(1+\epsilon U_1+O(\epsilon^2)),\qquad
 U_1=\sum_j Y_j L_j(x)P_j(u).
\]
Here \(P_j\) is the character on \(R\) with highest weight
the restriction of \(-\alpha_j\), and with \(h=-C_{ij}\)
for coroot rows we have
\[
 L_j=\begin{cases}
 S_h & j\text{ active},\\
 S_h-S_{d+h}/S=(S-1)S_{h-1}/S & j\text{ inactive}.
 \end{cases}
\]
This follows by grouping the Weyl formula over the Levi
\(\{i\}\cup R\). The roots with charged grade one at \(j\)
give \(S_hP_j\) in centered coordinates. For these small diagrams
one can verify the list directly by generating roots by simple
reflections and selecting those with the prescribed charged
coefficients. Equivalently the grade-one space is the Levi module
generated from the negative simple root space by the negative
Levi generators. Indeed Jacobi moves every bracket word with
one charged generator into this form. The highest line has the
displayed labels. The only numerator correction of grade one
comes from the simple reflection at an inactive charged node,
increasing the free label by \(h\) and supplying \(P_j\).

Let \(z\) denote all transverse logs \(Y,u\), let \(A\) be the
column of charged heights extended by angular zeros, and put
\(T_1=D_z^2 U_1\). This matrix is generically invertible. In
the variables \(Y_j L_j\) the weight moments have positive
coefficients, and the contributing weights span the transverse
space since each connected component of \(R\) is attached and
its Weyl group acts irreducibly there. The matrix determinant
lemma applied to
\(D^2\Phi/\Phi=D^2\log\Phi+(D\log\Phi)(D\log\Phi)^t\)
gives the determinant initial after stripping monomials as
\[
           W\, S^2\, A^t\operatorname{adj}(T_1)A,\qquad
           W=S D_x^2 S-(D_x S)^2 .                              \tag{3}
\]
Indeed the free entry of the log Hessian is \(W/S^2\) to order
zero, while the other block starts at \(\epsilon T_1\). The
gradient square supplies one of its three directions, so the
least order is two. The adjugate contraction is generically
nonzero by positivity.

The following pole observation will serve twice.
\[
                  (A^t T_1^{-1}A)^{-1}
                  \quad\text{is not Laurent in }Y,u              \tag{4}
\]
whenever all \(L_j\) are finite and nonzero. With two or more
charged nodes specialize \(u=1\). Angular first derivatives vanish
by symmetry, and the matrix stays generically invertible. Thus
the inner scalar becomes
\(\sum_j a_j^2/(Y_j L_j P_j(1))\), whose reciprocal is not Laurent.
The only cases with one charged node are supports 12,34 at the
active end. Here \(P_j=B=h_2,h_1\) as in §1. The reciprocal is
proportional to \(Y_j L_j(B-DB^t H^{-1}DB)\).
See [the end-ray pole computation](WALL_FOLD_F4_END.md), §3,
on \(X=Y=t,Z=t^{-2}\). The rational term has a pole at a finite
nonzero value. This proves (4) also in these cases.

## 4. Propagation to adjacent chambers

By (4), \(A^t\operatorname{adj}(T_1)A\) is nonmonomial in the
transverse variables. Over \(\mathbb C(x)\), replace the charged
letters by \(Y_j L_j\). The polynomial in those letters and the
angular variables is independent of \(x\). This argument can be
made on the original lattice throughout by undoing the angular
centering, a monomial change independent of \(x\), and using
ordinary charged letters times \(L_j\). The log matrix transforms
by the same constant basis change as the height column, so only
a scalar changes. Thus factor in these uncentered letters over
\(\mathbb C\) and extend to \(\mathbb C(x)\). Every irreducible
factor stays irreducible there. Every factor is fixed up to units
by \(s_i\), because \(x^h L_j(1/x)=L_j(x)\) and the angular
variables are fixed.

Perturb the valuation of §3 by giving \(x\) cost \(\delta>0\)
small and lowering the costs at each charged inactive node to
\(1-\delta\). The letters multiplied by \(L_j\) all have cost
one, as \(L_j\) starts with \(x\) at charged inactive nodes and
with one elsewhere. Each factor is homogeneous for this common
grading, because the contraction is. Its full transverse support
therefore survives in the further initial, with only a monomial
shear of exponents. There is no cancellation on taking products,
by the Laurent domain property. The perturbed cost is dominant
and positive on all active nodes. By the start of §3 every
nonmonomial transverse factor in (3) must consequently belong
to \(K\), with all its copies. Reflection preserves the original
wall cost and the transverse factors individually. Thus \(s_i K\)
also carries them and \(s_iK=K\) up to units.

The complement \(A_0=J/K\), normalized by its highest vertex
and coefficient, is a polynomial in ordinary lowering letters
with constant one. Its centered hull is an orbit hull, by Weyl
stability up to units and uniqueness of its maximizing vertex
in each open chamber. Its inactive labels are zero since its
initial at the active indicator is a monomial. In particular on
the wall cost of §3 its exposed polynomial is just the edge
polynomial in \(x\). Its degree is the corresponding dominant
label of the centered hull. These statements use the usual
orbit-face description by the stabilizer of a dominant cost.

## 5. Excluding every nonzero curvature root

Let \(\xi\ne0\) kill \(W\). It is simple and off the unit circle
by the geometric-string calculation in the
[end proof](WALL_FOLD_F4_END.md) and its cited preliminaries.
In particular \(S\) and all \(L_j\) are units there. By (3)
it occurs simply in the initial over the transverse function
field. If it belongs to the edge of \(A_0\), its continuation
\(x=\xi\exp(\epsilon H+O(\epsilon^2))\) has \(H\) Laurent in
the transverse variables. Indeed the initial of \(A_0\) is
independent of them and the simple-root formula divides by a
nonzero constant.

Let \(\ell_j=D_x\log L_j\) on charged entries and zero on
angular ones. Then \(D_zD_x U_1=T_1\ell\). Eliminate the
transverse block of the log Hessian and apply the rank-one
update as in §3. The first equation on the lifted root is
\[
 (H D_x^3\log S +D_x^2 U_1-\ell^t T_1\ell)
           (A^t T_1^{-1}A)+\Delta^2=0,\qquad
 \Delta=D_x\log S-a+A^t\ell                                      \tag{5}
\]
at \(x=\xi\). Explicitly the transverse inverse starts with
\(\epsilon^{-1}T_1^{-1}\). Its contraction with the gradient
supplies the pole multiplying the first-order free Schur entry.
The adjusted free gradient tends to \(\Delta\). All terms in
the first parenthesis are Laurent. By (4), necessarily
\(\Delta=0\).

Put \(n=d+1,\ v=S(\xi)/n,\ B=\sum a_j\) over inactive neighbors.
The usual curvature formulas give
\[
 v^2=\xi^{n-1},\quad
 \xi=(1-nv)/(v^2-nv),\quad |v|\ne1,\quad
 D_x\log S=(nv-1)/(v+1),\quad
 D_x\log((S-1)/S)=1/(v+1).
\]
No pair of active neighbors here uses a double bond. Thus every
nonconstant factor \(S_h\) at an active neighbor is \(1+x\).
At an inactive neighbor the extra \(S_{h-1}\) is one or \(1+x\).
Using the Cartan row at \(i\), equation (5) requires
\[
 0=\frac{nv-1+B}{v+1}-a+(2a-d-B)\frac{\xi}{1+\xi}.
\]
Consequently
\[
       (a-n)(v+v^{-1})+2a+n^2+1-(n+1)B=0 .
\]
There are no curvature roots for \(d=1\). Otherwise \(a\ge
2d>n\) by inverse Cartan. The rationality argument in
[the effective proof](WALL_EFFECTIVE.md), §3, now gives
\((n,v+v^{-1})=(3,4),(5,7)\) as the only possibilities.
It uses reality of \(v\), rational integrality of
\(\xi+\xi^{-1}\), and the geometric-string equation. We obtain
\(3a-2B=1,3\) respectively, both impossible.

* If \(2a-d-B=0\), the previous displayed rational equation
  before clearing denominators reduces directly to
  \((n-a)(v-1)/(v+1)=0\).
* At an end the remaining case has \(B=0\).
* At node 2, node 3 is inactive. Unless both neighbors are
  inactive (the first bullet), the Cartan equations give
  \(3a-2B=d_1+2d\).
* At node 3, node 2 is inactive. Write \(a_4\) for the fourth
  simple coefficient. Then \(3a-2B=a+a_4+d\) if node 4 is
  active and \(3a-2B=a/2+d\) otherwise.

This establishes the proposed curvature exclusion, conditional
only on step 1 and the computations above.

## 6. What remains

In (3) the transverse adjugate contraction is homogeneous of
degree two. Therefore the possible edge roots after removing
curvature are among
\[
       S=0,\qquad S-1=0,\qquad 1+x=0
\]
away from zero. Indeed the contraction is a fixed nonzero
Laurent polynomial with independent charged variables rescaled
by \(L_j\), so cannot vanish identically while these are units.
Each coefficient after multiplication by \(S^2\) involves two
factors drawn from \(S,\ S(1+x),\ S-1,\ (S-1)(1+x)\) and
an angular polynomial. Thus away from the sign the multiplicity
is at most two and at the sign at most four. Keeping the actual
monomials of the adjugate instead of this union can sharpen
the bound, by taking the minimum multiplicity across them.

Here is a sharper proposed table. Its entries bound the multiplicities
on a genuine upper string \(S=0\) and a lower string \(S-1=0\)
respectively, before counting any explicit factor \(1+x\) from the
\(L_j\) separately. Read both columns in increasing active-node order.

| Support | Upper | Lower |
|---|---|---|
| 12 | 2,0 | 0,1 |
| 34 | 0,2 | 1,0 |
| 124 | 2,1,1 | 0,0,0 |
| 134 | 1,1,2 | 0,0,0 |
| 13 | 1,0 | 0,1 |
| 24 | 0,1 | 1,0 |
| 14 | 0,0 | 0,0 |

To derive the entries, view \(A^t\operatorname{adj}(T_1)A\)
as the determinant of the moments on the two log directions
perpendicular to \(A\), up to constant. By Cauchy–Binet its
terms come from pairs independent modulo the height column.
There is no cancellation for a fixed pair of charged variables
before inserting their \(x\)-dependent scalar factors. This follows
from positivity of the squared determinants and multiplicities.
The maximum number of charged inactive letters in a contributing
pair equals the rank of their projected span, since any independent
subset extends to a basis. Thus the upper bound is two minus this
rank. Likewise the lower bound is two minus the projected rank
of the charged active letters. If one group is empty its rank is
zero and the other has rank two. Otherwise the rank of a group
is its number of letters plus the sum of ranks of components of
\(R\) touched by them. Indeed the height column has a nonzero
entry outside the group, and differences of attachment weights
span precisely the touched angular directions.

**Provisional corollary on support 14.** On either active edge
the charged letters are its inactive neighbor and the opposite
active end. Each touches the remaining angular A1. Thus both
pure squares occur. Their scalar factors after multiplying by
\(S^2\) are \((S-1)^2\) and \(S^2\), since the inactive neighbor
meets the given end by a single bond and the opposite end is
nonadjacent. They have no common nonzero zero, including at
minus one. Consequently the curvature exclusion leaves no
possible edge root. Both active labels of the centered
complementary hull vanish. The complement is constant, so
\(J\) is reduced irreducible if the above arguments check out.
This would give primitivity by the
[Jacobian criterion](ESCAPE_JACOBIAN_AND_BLOCKS.md), without yet
proving the full symmetric group by this route.

For the other six supports the two string orders \(d+1,d\) can grow without bound.
The [exact binomial result](WALL_F4_BINOMIAL_EXACT.md)
does not exclude a nonbinomial component whose *edge* has those
zeros. The next issue is whether moving such roots into a
higher face or computing their transverse lift excludes all but
a bounded number. Even an effective width estimate for \(K\)
would require a separate monodromy argument. In particular the
simple-vertex packet collision equations cannot simply be copied
to these supports. No finite list of possible exceptional
representations follows from this draft.


### Partial independent check

The [smoothing check](tools/check_wall_f4_smoothing.py) derives
the first two layers on support 13 by Freudenthal for all four
combinations of labels 1 and 2. It also checks the kernel, rank,
quadratic and both limiting contractions symbolically in the
heights. These checks pass. The all-label layer argument, other
supports, propagation and curvature reasoning require further
review before using this route in the classification.
