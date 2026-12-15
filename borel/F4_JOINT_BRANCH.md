# Oddness and joint independence in F4 via a signed plane

## Theorems

Take any strictly dominant highest weight of \(F_4\), with every
Dynkin label positive. Multiply its character by any positive real
constant \(c\), and let \(F\) be the log gradient of this scalar
potential on the torus. We identify target frames once throughout.
This includes the usual Springer–Cayley normalization.

1. A specified real ordinary fold gives a nonconical branch with
   odd generic critical degree and odd meridian permutation.
   This is another proof of [oddness](F4_WEYL_PARITY.md), independent
   of the compact moment estimates and of the determinant proof.
2. These specified divisors are pairwise distinct for distinct
   pairs of weight and scale. A branch determines even the two
   highest-weight coordinates invisible at leading planar order.
3. Consequently for **any finite list of distinct such pairs**
   the simultaneous inverse permutation monodromy is the product
   of the full symmetric groups, on each of the three bases in
   [the simultaneous theorem](REGULAR_LIFT_AND_SIGN.md).

For 3, the [unrestricted determinant](F4_UNRESTRICTED_DETERMINANT.md)
gives one nonconical branch. There is no deck or central factor.
Take a meridian for each divisor avoiding all the others and any
conical loci, including divisorial escape. These give the separate
signs on the ordered base. Use the simultaneous alternating lower
bound and passage to the other bases as in that theorem.

These are project deductions. We use the
[torus formula](https://arxiv.org/abs/1701.01538),
the classical weight polytope and Weyl character formula, and
the [weighted parity](WEYL_PARITY_AUDIT.md),
[integer signed plane](INTEGER_MIXED_PLANE.md) and
[branch recovery](SIGNED_JOINT_BRANCH.md) arguments in this project.
For independent exact controls see
[the full-orbit check](tools/check_f4_joint_branch.py).

## 1. A real vertex fold

Use Bourbaki order
\[
 \alpha_1=e_2-e_3,\quad \alpha_2=e_3-e_4,\quad \alpha_3=e_4,\quad
 \alpha_4=(e_1-e_2-e_3-e_4)/2.
\]
Write the weight \((a,b,h,k)\), so \(a>b+h+k,\ b>h>k>0\).
Consider the group \(S\) of sign changes of the last two positions.
The entire fixed torus has tail vector letters one. Indeed differences
of half roots with their reflected images include each of \(e_3,e_4\),
and these generate the intersection of the character lattice with
the tail. The quotient character lattice has basis
\[
          -\beta_1=(e_2-e_1)/2,\qquad -\beta_2=-e_2 .
\]
Use its letters \(z,w\). For general small tail logarithms \(t=(t_3,t_4)\),
use pure plane projections in this chart, so \(z\) is the letter
of \(-\alpha_4\) multiplied by \(\exp(-(t_3+t_4)/2)\).

Set \(d_1=2a,\ d_2=a+b,\ A=d_1+d_2\), positive integers.
The projected polygon is the signed permutation octagon of \((a,b)\).
Indeed a plane functional can be put in decreasing nonnegative
order by the Weyl signed permutations, then lies in the full dominant
chamber. Write \(U=z^{-d_1}w^{-d_2}\). At the indicated vertex the
character times the scale has expansion
\[
 P=c\,U\,H(t)\big[1+zV_1(t)+wV_2(t)+O((z,w)^2)\big].             \tag{1}
\]
Here \(H\) is the \(B_2\) character of weight \((h,k)\).
The two functions \(V_1,V_2\) are the spin and vector characters
of \(B_2\), of dimensions four and five respectively. Indeed the
tail is the subsystem on nodes 2,3. In either outside degree one
no additional numerator orbit occurs because the shifted label is
at least two. In projected degrees \((1,0),(0,1)\) the positive
roots giving the first denominator corrections have tail projections
respectively \((\pm1,\pm1)/2\) and \(0,\pm e_3,\pm e_4\).

Take a nonzero plane normal \(v_0\) perpendicular to \((a,b)\),
and \(v=v_0+\epsilon v_1\) with \((a,b)\cdot v_1=1\).
Solve \(D^2P\,v=0\) on the fixed torus, where derivatives are
logarithmic. There are only two equations by symmetry. After division
by \(U\), the solution through the corner is simple, real and analytic,
with
\[
 \beta_1(v_0)V_1(0)z=\frac{d_1\epsilon}{A-1}+O(\epsilon^2),\qquad
 \beta_2(v_0)V_2(0)w=\frac{d_2\epsilon}{A-1}+O(\epsilon^2).
\]
As in §1 of the integer signed plane proof this follows by linearizing
(1). The determinant is nonzero since \(A>1\) and both evaluations
are nonzero. The normalized third derivative along \(v\) has nonzero
linear term proportional to \(\sum_i d_i\beta_i(v_0)^2\). The plane
Hessian has rank one after adjoining \(\epsilon^{-1}\), and the
normalized tail block has invertible constant term by positivity
of the second moment. Thus the fold is ordinary also in the ambient
space.

The resulting planar target \(T=DP\) has pole order \(A\), limiting
line \((a,b)\), and precisely first-order departure from that line.
For example the two normalized simple components divided by \(d_i\)
differ to first order because \(\beta_i(v_0)\) have opposite signs.
The pairing \(v\cdot T\) has pole order \(A-1\), with first relative
term \(-\epsilon/(A-1)\). Hence the specified branch is nonconical.

## 2. Comparing the folds by odd specialization

For clarity, first allow the possibility that either proposed odd
count fails. In the parity test put \(\mu=\lambda\), the selected
weight including its chosen scale. For separation suppose oddness
already proved and the specified branch of \(\lambda\) also belongs
to \(\mu\). Select the order with \(A_\lambda\ge A_\mu\).

Use \(K=\mathbb R((\epsilon))\), with independent variations in one
plane output and the two tail outputs giving the smooth formal
graph at \(T\) prescribed by the fold of \(\lambda\). Embed into
the iterated Laurent field in these variations over \(K\). This
is a general point of the algebraic branch by independence of three
coordinates. In the parity test count critical inverses simply or
with divisor weights \(e-1\) for ramification index \(e\). The
weighted count gives meridian parity by
[nonconical no escape](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Discard the selected simple section of weight one. In separation
count all critical inverses for \(\mu\). In both tests oddness of
the resulting count forces an \(S\)-invariant field factor of odd
degree in the finite generic critical fiber. Here \(S\) acts
semilinearly on the graph parameters by signs and preserves
the chosen section in the parity test.

We recall the specialization details from §2 of the integer proof.

* Descend the Laurent flag. Each extended valuation is unique and
  residue degrees remain odd. Any escape order vector is invariant,
  hence planar. A log uniformizer derivative of the scalar has
  zero constant term, so by the chain rule such a vector must be
  annihilated by the reduced finite target. This would still hold
  at \(T\), impossible since its plane direction varies. Thus we
  stay in the torus throughout.
* The final extension of \(K\) is odd and admits real Puiseux
  coordinates. The 2-group must act trivially on this residue
  extension. Hence the surviving point lies on the fixed plane.
  Its potential \(P\), now using \(\mu\), satisfies
  \[
                    DP=T,\qquad D^2P\,v=0.                      \tag{2}
  \]
  The second identity specializes from generic conormality,
  using the regular derivatives of the prescribed graph.
* An ordinary fold reached this way must give the **same ambient
  graph germ**. Indeed the independent output equations and
  critical determinant are implicit coordinates at that fold.
  At each reverse step the resulting critical inverse lifts
  uniquely, so the remaining output agrees with the given graph
  over the iterated Laurent field, hence formally. In particular
  the discarded simple section cannot be reached again.

## 3. Comparing heights

By signed permutations of the candidate plane take \(z,w\) of
nonnegative order, transforming the target and normal in the same
frame. Its height, the pole order of the candidate's \(U\), is
at least \(A_\lambda\). At equality the normalized function
\(v\cdot DP/U\) has exact order one. By (2) its two chart log
derivatives are \(d_i\) times this same value since the normal
is held fixed. As the normalized function is polynomial in \(z,w\)
with bounded coefficients, both variables have order at most one.
Then \(A_\lambda\le A_\mu\) and equality is necessary, with both
orders one. Matching limiting target lines in the octagons forces
\[
                   a_\mu=a_\lambda,\qquad b_\mu=b_\lambda
\]
by the common height and positive ordered coordinates. Only original
and opposite orientation remain. In the latter the normal changes
by an overall minus which we remove. Thus in both cases the first
chart solution in §1 is forced. In particular the leading monomials
agree with their actual signs, since \(z,w\) form a basis. Opposite
orientation is impossible as both scales and both tail dimensions
are positive, whereas inversion negates the target.

At equal height in the parity test this is already exactly the
selected point by implicit uniqueness, impossible. In separation
it is an ordinary fold with common ambient graph. We recover its
weight in §6 after excluding strictly greater height.

## 4. Edge conditions at strictly greater height

The leading face gradient must vanish, hence the face itself vanishes
by pairing with the growth vector. The vertex is impossible by
\(H(0)>0\). One chart variable \(\tau\) tends to zero and the other,
\(Y\), tends to \(Y_0\in\mathbb R^\times\). Put
\[
 u=\log(Y/Y_0),\quad D_r=-\tau\partial_\tau,\quad D_u=\partial_u ,
 \qquad L=
 \begin{cases}
 2a_\mu &\tau=z\quad\text{(axial edge)},\\
 a_\mu+b_\mu &\tau=w\quad\text{(diagonal edge)} .
 \end{cases}
\]
Measure orders in \(\tau\) and take \(\beta=\operatorname{ord}\epsilon\).
The target has pole order \(d=\beta A_\lambda<L\), with
\[
                 0<\beta<L/A_\lambda\le L/A_\mu<2/3.
\]
Its radial component has the full pole since the limiting selected
line, even after signed permutation, has nonzero pairing with both
axial and diagonal growth. The slope \(P_u/P_r\) changes from its
finite limit with **exact order** \(\beta\).

Along the arc differentiate by \(-\tau\,d/d\tau\), denoting the
result by a dot. Then
\(\dot P=P_r+\dot u P_u\), where \(\dot u\to0\). Thus \(P\) itself
has pole order \(d\). All entries of the plane Hessian divided by
\(P\) are bounded. Indeed on \((1,\dot u)\) the Hessian gives
the derivative of the target, and it kills the normal \(v\).
These directions stay independent because the limiting normal
annihilates the limiting target whereas \(D_r\) does not.

Let \(m\) be the angular vanishing order of the leading face at
\(u=0\). The orders just obtained imply \(m\ge3\), by taking
limits of \(\tau^L P,\tau^L P_u,\tau^L P_{uu}\).

## 5. Both high multiplicity pins

Write \(p_i=\langle\mu+\rho,\alpha_i^\vee\rangle\ge2\). Remove
the radial pole \(\tau^{-L}\) and a local analytic unit. The
remaining function has leading angular term given, up to a unit,
by the character of a rank-three Levi at letters \((t,1,1)\).
Here \(t=Y^{-1}\) is the free vector letter. Local powers are harmless.
The axial edge retains \(1,2,3\), of type \(B_3\). The diagonal
retains \(4,3,2\), of type \(C_3\) in this order. The letter
description follows by evaluating the simple roots, using the
lift with both pinned letters one in \(C_3\).

More generally group the Weyl numerator by left cosets of this
Levi Weyl group and divide first by the Levi denominator. Each
term is, up to sign and a nonvanishing angular monomial, such a
character times an integral nonnegative deficit power of \(\tau\).
Its shifted Levi labels are the pairings of the Levi-dominant
representative of the shifted Weyl orbit with the retained simple
coroots. This division works through angular denominator zeros.
All remaining denominator factors are units. If \(j\) is the
omitted node, the first coset after the leading one is represented
by \(s_j\), at deficit \(p_j\), uniquely. For instance the
deficit is \((\mu+\rho,\omega_j^\vee-w^{-1}\omega_j^\vee)\)
in pairing notation. Lowering the dominant fundamental coweight
along an increasing-length orbit path, the first change must be
the simple coroot at \(j\), with every further change strictly
increasing deficit.

Use the following elementary angular calculation in each coset.
Let \(E_1>E_2>E_3>0\) be its shifted Levi vector coordinates.
They are integers in C and all integers or all half-odd-integers
in B. Put \(x_i=E_i^2,\ c_i=1/\prod_{\ell\ne i}(x_i-x_\ell)\).
By the rank-three sine determinant, confluent on the pinned
letters, the angular character is proportional to
\[
 \frac{\sum_i(c_i/E_i)(t^{E_i}-t^{-E_i})}
 {(t+t^{-1}-2)^2\, b(t)},\qquad
 b(t)=
 \begin{cases}
 t^{1/2}-t^{-1/2} & B,\\
 t-t^{-1} & C.
 \end{cases}                                                     \tag{3}
\]
Indeed the pinned numerator rows are the powers one and three,
giving the displayed cofactors. Positive \(t\) is excluded by
character positivity. At \(t=-\exp s,\ s\in\mathbb R\), up to
constant the numerator is real even or odd, with six exponential
terms. It has at most five real zeros with multiplicity, by
successive Rolle after removing one exponential each time. Thus
off \(s=0\) neither of the paired zeros can have order three.

At \(s=0\) use the signs from (3).

* For half-odd-integer \(E_i\) this is a signed cosh sum, with signs
  \(\sigma_i=(-1)^{E_i-1/2}\). Order at least three would give
  \(\sum c_i\sigma_i/E_i=\sum c_i x_i\sigma_i/E_i=0\).
  This forces \(\sigma_i/E_i\) constant, impossible.
* For integer \(E_i\) this is a signed sinh sum with
  \(\sigma_i=(-1)^{E_i}\). In B, order three of the **character**
  requires just \(\sum c_i\sigma_i=0\). Even this forces all signs
  the same, since \(\sum c_i=0\) and no \(c_i\) vanishes.
  In C the denominator has one simple zero, so order three
  likewise forces all signs the same. In either case common signs
  give exact numerator order five, by
  \(\sum c_i x_i=0,\ \sum c_i x_i^2=1\).

The following distinction between **persistent** zeros and the
single changing pin finishes the height test.

### Diagonal

Here \(E_1-E_2=p_4,\ E_2-E_3=p_3\) in the leading term.
Thus \(p_4,p_3\) are even. The shifted weight pairs evenly with
**all short coroots**. In vector coordinates it is integral of
even sum, and those coroots are \(2e_i\) up to sign and all the
full sign vectors. Hence the same parity condition holds in every
coset. Every coefficient therefore vanishes at least to order
four in \(u\). The leading one has exact order four. Locally
\(\tau^L P=u^4\) times a unit, contradicting bounded \(P_u/P\).

### Axial

Now \(E_1-E_2=p_1,\ E_2-E_3=p_2,\ 2E_3=p_3\).
Thus \(p_1,p_2,p_3\) are even. If \(p_4\) is even as well,
all cosets again retain the condition. This gives a persistent
order five, impossible as before.

Suppose \(p=p_4\) is odd. In the nearest coset \(s_4\) the
shifted labels are \(p_1,p_2,p_3+p\). All half-odd frequencies
have a common cosh sign by the two even gaps. Its value at the
pin is nonzero since \(\sum c_i/E_i\) is the strictly positive
second divided difference of \(x^{-1/2}\). Consequently for
analytic functions \(V,C,B\) nonzero at the origin we have
\[
           P=\tau^{-L} V(\tau,u)
               [u^5 C(u)+\tau^p B(u)+O(\tau^{p+1})].
\]
Bounded \(P_{uu}/P\) forces \(u^3=O(\tau^p)\) by the nonzero
leading second derivative. Thus the \(\tau^p\) term controls
the value, and in particular \(d=L-p>0\). Since \(p\ge3\), the
slope \(P_u/P_r\) now differs from its limit by \(O(\tau)\).
Indeed \(u=O(\tau)\) and \(u^4/\tau^p=O(\tau)\), and after
division by \(\tau^{p-L}\) the radial derivative has nonzero
constant. This contradicts the precise order \(\beta<2/3\).

This excludes every case of greater height, and proves both
odd counts.

## 6. Recovering the rest of the weight

It remains to identify the coincident ambient germs at the same
projected vertex. We give the adaptation of the signed joint
branch recovery, as here **both** first coefficients depend on the
tail. Use simple plane outputs \(F_i'\), the negatives of the log
derivatives in \(z,w\). Set
\[
 Y_*=F_1'/d_1,\qquad W=F_2'/(d_2Y_*)-1,\qquad
 \xi=F_{\rm tail}/Y_*,\qquad
 X=zV_1/d_1,\quad Z=wV_2/d_2.
\]
Then
\(W=X-Z+O((z,w)^2)\) and
\(\xi=\nabla\log H(t)+O(z,w)\).
Using \(dY_*/Y_*,dW,d\xi\) and log chart derivatives, the leading
critical equation is, up to sign,
\[
               (d_1 Z+d_2 X)\det D^2\log H(t)=0 .
\]
The dependence of the two \(V_i\) on the tail does not affect
this term, since the \(dW\) row has order at least one and the
plane columns of \(d\xi\) also have order at least one.
Strict dominance gives a nonzero determinant at zero. Hence
\(W,\xi\) are analytic local coordinates on the critical closure,
with
\[
 X=d_1 W/A+O(W^2),\qquad Z=-d_2 W/A+O(W^2),\qquad
 t=t_H(\xi)+O(W),\quad t_H=(\nabla\log H)^{-1}.
\]

In these coordinates \(W^A Y_*\) extends analytically to \(W=0\),
and the two extensions agree. Indeed the equal-height ordinary folds
have identical graph germs by §2 and approach these corners. One
can also work formally. Substitution of the independent coordinates
translated by their values at the selected point is injective on
the completed corner ring, by translating back over
\(\mathbb C[[\epsilon]]\). This comparison is valid since \(W\ne0\)
over the Laurent field and \(W,\xi\) are local coordinates there too.
Removing their common nonzero constant, the values at \(W=0\)
give the same analytic function
\[
          c H(t_H(\xi))\,
              V_1(t_H(\xi))^{d_1} V_2(t_H(\xi))^{d_2}.
\]
On real logs this function diverges at every boundary point of
the convex hull of the weights of \(H\). Indeed zero is interior
and the strictly convex log character has gradient diffeomorphic
onto the interior by coercive minimization. Its inverse leaves
compact sets at the boundary, so \(H\) tends to infinity and the
two other positive characters are bounded below by their dimensions.
Continuing along rays therefore gives equality of both hulls.
The dominant vertices give the two remaining coordinates of the
weights. Finally the common value at zero determines the scale.
