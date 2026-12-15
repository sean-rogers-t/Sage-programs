# Lifting inverse permutations to every connected torus isogeny in E6

This note extends the [E6 theorem](E6_ALL_CLASSIFICATION.md).
It also gives an independent proof of its lift step. The key
obstruction to a hidden common translation comes from orders
along **facets of the weight polytope**. It works without
irreducibility of the critical determinant, an isolated
transposition, or self-duality.

## 1. The lifts and their full group

Use the complex simple simply connected group of type E6 and
any finite list of distinct nonzero integral dominant highest
weights \(\lambda_i\). Use the same ordered Cartan target \(V\)
and trace normalization. Put \(M_i=Q+\mathbb Z\lambda_i\),
\(N_i=\operatorname{Hom}(M_i,\mathbb Z)\), with \(Q\) the root
lattice. For **each** effective torus choose a connected finite
isogeny
\[
       T'_i\longrightarrow T_{M_i},\qquad N'_i\subset N_i,
               \quad A_i=N_i/N'_i .
\]
Identify \(A_i\) with the translations of its fiber by lifting
loops in \(T_{M_i}\) from the identity. Let \(p_i\) be the
effective degree and write \(P_i(h)\in T_{M_i}\) for the product
of the \(p_i\) effective inverse points over a generic target.
These products are rational. Write \(n_{i,L}\in N_i\) for their
order vectors along affine prime divisors \(L\), meaning that
pairing with \(m\in M_i\) gives the order of the norm of \(t^m\).
Define
\[
             B=\big\langle (n_{i,L}\bmod N'_i)_i:\ L\big\rangle
                                \subseteq \prod_i A_i .
\]
Only finitely many homogeneous rational hyperplanes can contribute,
by the [norm and residue theorem](GENERAL_ROTATION_FORMULA.md).

**Theorem (project deduction).** On the ordered Cartan the
geometric group on *all* the lifted points is exactly
\[
 \left\{(a,\sigma)\in\prod_i (A_i^{p_i}\rtimes S_{p_i}):
                    \big(\textstyle\sum_j a_{ij}\big)_i\in B\right\}.
                                                               \tag{1}
\]
If all \(N'_i\) are Weyl stable, on the simultaneous Weyl quotient
choose origins suitably and adjoin just the common diagonal
linear action of the image of \(W\) on the \(A_i\). In particular
for the simply connected group itself the added action is trivial.
A self-dual entry has zero total on every such cover.

For copies of one and the same original weight with different
isogenies, first use the connected isogeny given by intersection of
their cocharacter sublattices and then project its sheets to each
cover. The resulting action on their union is faithful, by the
injection of the common deck group into the product. In general
these extra covers are auxiliary torus problems. Only the
appropriate central lattices describe covers coming from groups
of the given type.

## 2. An obstruction from valuations and the zero fiber

Suppress the index and use \(F=D\chi_\lambda\), absorbing the
constant trace identification. Write \(K=\mathbb C(V)\) and
\(L=\mathbb C(T_M)\). **For every prime \(\ell\)**, if
\[
       t^m=f(F(t))\,u(t)^\ell,\qquad
            m\in M,\quad f\in K^\times,\quad u\in L^\times,
                                                               \tag{2}
\]
then \(m\in\ell M\). Thus even modulo powers no nontrivial
torus character can be obtained from the base.

First let \(v\in N\) be a primitive outward facet normal of the
weight polytope with height \(h_v>0\). For the valuation
\(\operatorname{ord}_v(t^\mu)=-\langle\mu,v\rangle\), every nonzero
polynomial \(b\) on the target has
\[
                 \operatorname{ord}_v b(F)=-h_v\deg b .
\]
Indeed the face gradient has dominant image. Its log derivative
at the identity is the positive definite second moment, since
the facet spans affinely in a hyperplane of nonzero height.
Thus no nonzero highest homogeneous part vanishes on it. This
is a valuation of the torus **before** applying the map, so it
requires no finiteness hypothesis at the boundary.

Take the difference of the orders of (2) at \(v\) and at \(wv\).
Their heights coincide, so
\[
                 \langle m,v-wv\rangle\equiv0\bmod\ell
                          \qquad(w\in W).
\]
In E6 the differences in a single suitable orbit generate the
coroot lattice \(Q^\vee\). If \(M=Q\), deleting an end with a
nonempty remaining support gives a facet whose primitive normal
is the fundamental coweight. If \(M=P\), delete node two.
The remaining diagram is connected with a nonempty support,
since a multiple of \(\omega_2\) would lie in \(Q\).
The coweight \(\omega_2^\vee\) belongs to \(Q^\vee\) and is
primitive there. In both cases the reflection difference is one
simple coroot and all roots are Weyl conjugate. This proves
\(m=\ell\mu\) with \(\mu\in P\). Only \(\mu\in P\setminus M\)
could cause a problem.

Here is a zero-fiber argument for that final step. By étaleness
at the identity, the order of \(f\) at every affine prime
through zero is divisible by \(\ell\), since it pulls back with
order one on a component through the identity. This component
dominates the prime by local quasi-finiteness. Absorb powers
from \(f\) into \(u\) so \(f\) is a unit at zero. Then \(u\)
is a regular unit over the entire zero fiber by normality. Let
\(w\) be a Coxeter element. It has no nonzero fixed vector on
the reflection space. The difference
\(\delta=w^{-1}\mu-\mu\) belongs to \(Q\subset M\).
Equation (2) gives
\[
          \big(t^\delta u(t)/u(wt)\big)^\ell=f(wF(t))/f(F(t)).
\]
The expression in parentheses already belongs to \(K\). Indeed
there is no proper cyclic subfield of \(L/K\), since its
symmetric normal closure has point stabilizer \(S_{p-1}\)
whose conjugates generate \(S_p\). The base rational function
in parentheses is a unit at zero by its power, with value one
by evaluation at the identity. For every \(t\in T_M^w\) one
has \(F(t)=0\) by equivariance. Hence \(t^\delta=1\) there.
But
\[
          T_M^w=\operatorname{Hom}(M/(w^{-1}-1)M,\mathbb C^*).
\]
Thus \(\delta\in(w^{-1}-1)M\), forcing \(\mu\in M\) by
injectivity of \(w^{-1}-1\). This proves the obstruction.
Equivalently lift to the simply connected torus and solve
\(wt=zt\) for a suitable central element \(z\), as in the
[cubic argument](E6_ALL_JOINT.md).

## 3. Recovering opposite translations without simple branching

For a single entry let \(H\le A^p\rtimes S_p\) be the lifted
group and \(R=H\cap A^p\). Its action on the packets is symmetric.
It is transitive on all lifts since the covering torus is connected
and the inverse problem may be restricted to a common étale open.

Suppose the differences of coordinates of all members of \(R\)
do not generate \(A\). Take a prime quotient \(A\to\mathbb F_\ell\)
killing those differences. In the resulting lifted action, the
kernel of the packet permutation consists only of constant vectors.
The following elementary observation works also when \(\ell=2\)
or \(\ell\mid p\).

Take a transposition \(\tau\) and a lift with shift \(b\).
Commute with a lift of any disjoint transposition \(\sigma\).
The difference of the shifts in the two possible products is
constant, since their permutations agree. It equals
\((1-\sigma)b-(1-\tau)b_\sigma\), supported on at most four
points. Since \(p\ge5\), it is zero, and both terms vanish by
disjoint support. Thus \(b\) is constant, say \(c\), off \(\tau\).
The square is constant too, so the two moved entries sum to
\(2c\). Modulo constant vectors, this lift is a swap with
opposite shifts. Choose origins along the transpositions at one
fixed packet to cancel each such pair of shifts independently.
These transpositions generate \(S_p\), so in the new origins the
whole image lies in \(S_p\times\mathbb F_\ell\) with common shifts.
Whether it is a graph (the possible binary sign coupling)
or the full product, the
**common shift is an onto character** by transitivity. Let \(L'\) denote the field of the intermediate cover of prime
degree over \(L\) defined by this quotient. The common shift's
cyclic field lies in \(L'\) since a point
stabilizer has zero shift. It is not contained in \(L\), by the
point-stabilizer argument of §2. Thus \(L'=L(\sqrt[\ell]{f})\)
for a base rational function \(f\) by Kummer theory and the degree
\([L':L]=\ell\). But the latter isogeny has
\(L'=L(\sqrt[\ell]{t^m})\) for \(m\in M\setminus\ell M\).
Equality of the fields gives equality of the two nonzero
Kummer lines, precisely (2) after taking a suitable power of
\(f\). This contradicts §2.

Consequently all differences generate \(A\). Subtract a conjugate
by a transposition from a shift in \(R\). This puts that coordinate
difference and its negative in a chosen pair of positions and
zero elsewhere. Thus \(R\) contains all sum-zero shifts. The
argument has not assumed that every lift of an odd packet
permutation can already have zero total.

## 4. Lists, totals and the unmarked base

The joint group maps onto the full product of packet permutations
and onto each individual lifted group. For any pair difference
\(a(e_i-e_j)\) in one entry take a joint lift of it. Commute with
an element lifting a single transposition in that entry moving
\(i\) and fixing \(j\), with all other packet actions trivial.
The resulting element is a vector of shifts in every entry,
with the desired difference on a new pair in the specified
entry. Repeat this operation once on that pair to remove all
other shifts. Thus every independent sum-zero vector is present.

Modulo this subgroup the image lies in the direct product of
the packet groups and the total translation group. It projects
onto the packet groups, so its commutators give the independent
alternating groups with trivial totals. For the signs one needs
an additional argument, since \(A_i\) need not have odd order.
The [nonconical sign meridians](WALL_E6_JOINT.md) have trivial
totals in **every** isogeny, since the order vectors of the products
are supported only on homogeneous hyperplanes. Their signs span
all sign tuples. Thus all permutations are available with zero
totals. Finally the product of a choice of one lift per packet
lifts \(P_i(h)\). Its variation around each affine meridian is
\(n_{i,L}\bmod N'_i\). Such meridians normally generate by
transversality, proving (1).

To pass to Weyl-stable covers, collect the cocharacters in one
column \(n_L=(n_{i,L})_i\). These are integrally equivariant
under \(W\). On each orbit of a nonzero column choose rational
equations \(\ell_L\) equivariantly. No stabilizer can reverse a
contributing normal. In the product of effective tori one has
\[
               (P_i(h))_i=\prod_L n_L(\ell_L(h)).
\]
Indeed the constant ratio is Weyl fixed and defined over the
rationals. For the adjoint torus the fixed subgroup is trivial.
For the simply connected torus the fixed points are central,
since each simple root is a reflection difference. The split
central group \(\mu_3\) has only the trivial real point. This
settles the constant even for faithful entries.

Put \(T'=\prod T'_i\). In the intermediate torus \(T'/B\),
each \(n_L\) lifts to a unique integral cocharacter by the
definition of \(B\). The lifted product is a Weyl-equivariant
rational function. Choose packet origins whose products agree
with this lift modulo \(B\), possible by changing one origin
per entry. On a Weyl return the linear part on each torsor is
the induced Weyl action on \(A_i\), and the shifts have total
vector in \(B\) by the lifted identity. The ordered group
removes all these shifts and all packet permutations. The full
Weyl group occurs by connectedness of the ordered open. This
proves the unmarked assertion, retaining only the image of
\(W\) on the deck groups when the marking is forgotten.

## 5. Two consequences and the limits of the hypotheses

**Arithmetic on finite covers.** For split data over a
characteristic-zero field take the isogenies between split
tori. Let \(e\) be the exponent of \(\prod A_i\). The ordered
arithmetic group is obtained by adjoining the common multiplier
from the Galois action on \(\mu_e\). Over the simultaneous
quotient include also the diagonal Weyl image as before if the
covers are Weyl stable. The two linear images
in E6 have trivial intersection, as shown by the root argument
in the independent review.

Indeed \(B\) is stable under the cyclotomic multipliers and
the product lift of §4 is defined over the ground field even
when there is no Weyl action on the covering lattices. Only the
construction of the final Weyl returns needs such an action.
Choose origins over the geometric generic point with their
products equal to that lift modulo \(B\). The arithmetic action
is affine with linear part the cyclotomic multiplier, and
the total of its shifts is in \(B\). Remove the shifts and
packet permutations using the geometric group. Every constant
action occurs on the ordered base by geometric integrality.
The same argument with Weyl returns gives the unmarked answer.
On the ordered base the forced constant field is exactly
\(k(\mu_e)\), since a common multiplier is visible on the
torsor differences. This recovers the original cubic case.

**Full logarithms.** Over \(\mathbb C\) take all logarithms
of every effective inverse, using \(2\pi i N_i\) as periods.
Ordered topological monodromy satisfies (1) with \(A_i=N_i\)
and \(B\) the **integral** span of the order columns. To see
this, reduce modulo \(mN_i\) for every \(m\). This is precisely
continuation on the common power covers. The kernel of packet
permutations reduces onto the corresponding kernel at every
level because the packets are retained in the reduction.
Every subgroup of a finitely generated free abelian group is
closed under these simultaneous congruence tests by Smith
normal form. Thus the actual translation subgroup equals the
one predicted by the integral totals. Each permutation coset
also agrees, by the same argument after translation. This
describes an infinite topological action, distinct from the
finite geometric permutation action on the group itself.

**What the argument uses.** The single-entry proof of opposite
translations works for a symmetric action on at least five
effective points, an étale identity over zero, a facet orbit
whose primitive normal differences generate the coroot lattice,
and an elliptic Weyl element acting trivially on \(P/M\).
The face estimate needs dominance of the face gradient, supplied
by positivity and spanning here. The joint conclusion also
requires the independent packet permutations and nonconical
sign test. The argument is uniform in every E6 weight. These
conditions have not been asserted for arbitrary groups or
arbitrary Laurent polynomials.
