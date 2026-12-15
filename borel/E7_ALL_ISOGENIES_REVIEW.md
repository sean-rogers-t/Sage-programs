# E7 independent check of lifting through connected torus isogenies

## 1. Scope and conclusion

This reviews the ordered and unmarked **geometric** groups in
[the isogeny argument](E7_ALL_ISOGENIES.md). I assume the
[actual classification](E7_ALL_CLASSIFICATION.md) and the
independent packet signs from nonconical divisors, in the common
trace frame. These are the inputs concerning the original maps.
I give a different obstruction at the prime 2, using the whole
two-torsion of the effective torus. A single facet suffices for
the remaining odd-order question.

For each entry of a finite list of distinct nonzero dominant
weights use the following notation, temporarily dropping the
entry index.
\[
       M=Q+\mathbb Z\lambda,\quad N=M^\vee,\quad
       T'\xrightarrow{\ \pi\ }T_M\xrightarrow{\ F\ }V,\quad
       A=N/N'.
\]
Here \(M^\vee=\operatorname{Hom}(M,\mathbb Z)\), and \(N'\)
is the lattice of the connected isogeny \(\pi\). The field of
the ordered target is \(K=\mathbb C(V)\), and
\(L=\mathbb C(T_M)\). Identify a loop in \(T_M\) with its
integral vector in \(N\), so lifting this loop gives its image
in \(A\). The number \(p\) counts packets as in the
classification. In particular \(p\ge5\).

* For \(M=Q\), the central case, each effective inverse gives
  one packet. On \(T'\) the deck group used for the packet is
  \(D=A\).
* For \(M=P\), the faithful case, write \(z\) for the
  nonidentity element of the center, choose \(z'\) over it,
  and put \(j(t')=z'/t'\). Now \(D=A\rtimes\langle j\rangle\)
  with inversion action. An effective packet has members
  \(t,z/t\). The lift of this packet is one free \(D\)-orbit.

Choose one origin in every lifted packet. On the ordered
target continuation commutes with the left deck action.
Thus it acts by right shifts and permutations of packets.
This convention gives the usual wreath group after inverting
right labels if necessary. The argument below uses only
conjugation on translations, which acts by permutations and
in the faithful case by the corresponding changes of sign.

**Ordered answer.** Allow all permutations in each \(S_p\).
For central entries allow every vector of shifts in \(A^p\)
with total zero. For faithful entries allow all even vectors
of flips in \(\mathbb F_2^p\), and all translations in \(A^p\)
subject to one joint rule. In the product of \(A_i/2A_i\) over
the faithful entries, the vector of the translation totals
must lie in the span of the columns
\[
                     \big(E_i(v)\,v\bmod (N'_i+2N)\big)_i
                        \qquad (v\ \text{primitive in }N=Q^\vee).
                     \tag{1}
\]
The \(E_i(v)\) are the **one-orientation** orders in
[the boundary theorem](BOUNDARY_EULER_ROTATIONS.md), in the
faithful lattice. All targets use trace normalization, so the
same \(v\) gives the same hyperplane. This follows since the
invariant trace forms of a simple Lie algebra are proportional.
The sum of translations modulo \(2A\) is well defined because
\(D^{\rm ab}=A/2A\times\langle j\rangle\) in the faithful case.
Changing the lift \(j\) does not affect this total when the
flip parity is zero.

For Weyl-stable covers §6 checks the unmarked extension, including
the possible translation in the Weyl action on \(j\).

## 2. An obstruction detected at two-torsion

The effective inverse field \(L/K\) has no quadratic subfield.
In the central case the group is \(S_p\), with point stabilizer
\(S_{p-1}\). In the faithful case it is
\(H_p=V_p\rtimes S_p\), where \(V_p\) is the even subspace of
\(\mathbb F_2^p\), with point stabilizer
\(V_{p-1}\rtimes S_{p-1}\). Each group has only the packet sign
as a nontrivial binary character, and this sign is onto already
on the stabilizer. For the signed group the commutator check
is in the [lift audit](E7_ALL_LIFTS_REVIEW.md), §5.

Suppose for \(m\in M\) we have
\[
                       t^m=a(F(t))u(t)^2,
                         \quad a\in K^\times,\quad u\in L^\times .
                         \tag{2}
\]
Replace \(a\) by a squarefree polynomial by absorbing a rational
square into \(u\). Then \(a(0)\ne0\). Indeed \(F\) has an étale
branch through 1, so near zero a smooth point of any component
of the reduced divisor \(a=0\) would give odd order in (2).
This uses only a local inverse, and still applies if the full
fiber over zero is not finite. By (2) and normality, \(u\) is
a regular unit on the inverse image of \(a\ne0\).

Use the identity \(F(t^{-1})=-F(t)\) on **either** effective
torus. Multiplication of the equations gives
\[
                 \big(u(t)u(t^{-1})\big)^2
                         =\frac1{a(F(t))a(-F(t))}.
\]
The expression inside the square already lies in \(K\),
by the absence of quadratic subfields. Write it \(b(F(t))\).
Then \(b\) is a regular unit at zero by the displayed equality
and normality on the target. Every point of \(T_M[2]\) has
output zero. Evaluate at these points to get
\[
              t^m=a(0)b(0)=1\qquad(t\in T_M[2]),
\]
where the last equality follows at 1. The full two-torsion
pairs perfectly with \(M/2M\), so \(m\in2M\).

This argument uses inversion, local invertibility, the torus
structure and the absence of a quadratic field. It needs no
facet with a particular stabilizer and no estimate on local
inertia.

For an odd prime \(\ell\) only the central case will need the
analogous assertion. Here \(M=Q\). The facet proof of
[the E6 isogeny result](E6_ALL_ISOGENIES.md), §2 applies as
follows. Choose an end \(i\) whose deletion leaves nonempty
support on the connected complementary diagram. The exposed
face for \(v=\omega_i^\vee\) contains the orbit of the highest
weight under the complementary Weyl group. Its differences span
the six-dimensional reflection space there by irreducibility
and nontriviality of this orbit. Its height is positive. Hence
it is a facet and its weights span the seven-dimensional space.
The top part of \(F\) on this face is dominant, since its log
derivative at 1 is the sum of positively weighted outer products
of a spanning set, followed by the invertible trace identification.

Consequently the valuation with orders
\(\operatorname{ord}_v(t^\mu)=-\langle\mu,v\rangle\) sends
each nonzero polynomial in \(F\) to minus its degree times
the facet height. A top homogeneous polynomial cannot vanish
identically on that dominant face map. Thus for any \(a\in K^\times\)
the orders of \(a(F)\) agree at \(v\) and \(wv\), for all \(w\).
In the odd-prime version of (2), subtracting orders shows that
\(m\) pairs to a multiple of \(\ell\) with every difference
of two vectors in this orbit. The differences include
\(v-s_i v=\alpha_i^\vee\) and its Weyl translates. Thus
\(m\in\ell P\cap Q=\ell Q\), since \([P:Q]=2\).

## 3. Recovering the translations in one entry

Let \(G_0=S_p\) or \(H_p\) be the effective group and
\(\Gamma\) the lifted group, with kernel \(R\subseteq A^p\)
over \(G_0\). In the faithful case this kernel is over the
**oriented effective points**, so all its flips are zero.
Every action remains transitive on the lifted points by
connectedness of the source.

Suppose the coordinate differences \(r_i-r_j\) for all \(r\in R\)
generate a proper subgroup of \(A\). Pass to a quotient
\(A\to\mathbb F_\ell\) annihilating them for some prime \(\ell\).
This is a connected intermediate isogeny, stable under inversion
in the faithful case. The reduced action still maps onto \(G_0\)
and its kernel over \(G_0\) is the image of \(R\), now contained
in the constants. Keeping the effective points in this reduction
is essential.

### Faithful entries at odd primes

A constant vector stable as a subgroup under changing any two
signs must be zero for odd \(\ell\) and \(p>2\). Thus the
reduced action is isomorphic to \(H_p\). The stabilizer of one
effective point must be transitive on its \(\ell\) lifts, acting
by translations. Yet \(V_{p-1}\rtimes S_{p-1}\) has no quotient
of odd prime order. Its vector subgroup has exponent two and
its symmetric quotient has abelianization of order two.
This is a contradiction.

### Faithful entries at the prime two

On this reduced cover the deck group is \(\mathbb F_2^2\).
Take the kernel of the permutation on the \(p\) packets.
In flip and shift coordinates it is a subgroup of
\(\mathbb F_2^p\oplus\mathbb F_2^p\), projecting onto \(V_p\)
in flips. For given flips the shifts are well defined modulo
the constant line \(\Delta\) by the hypothesis on \(R\).
This gives an \(S_p\)-linear map
\[
                       V_p\longrightarrow\mathbb F_2^p/\Delta .
\]
The image of \(e_i+e_j\) has a representative constant on
\(\{i,j\}\) and on its complement. Indeed each transposition
preserving these subsets fixes the representative modulo a
constant. Its difference is supported on at most two entries,
so it fixes the representative itself. Thus the map is zero
or the natural projection, since all pairs are conjugate and
generate. In the second case replace \(j\) by its product
with the nonzero translation, adding the flips to the shifts.
In both cases all shifts are now constant on the kernel of
packet permutations.

Forget the flip coordinate, retaining the shifts and packet
permutations. This is a homomorphism at the prime two. We are
left with the common-shift problem below. It is important here
that the change of \(j\) leaves \(T_M\) unchanged.

### Common shifts force Kummer descent

For a central entry at any prime or for the preceding binary
action, the shift and permutation image in
\(\mathbb F_\ell^p\rtimes S_p\) has only constants in the
permutation kernel. I check the origin choice explicitly.

Take a lift \((b,\sigma)\) of a transposition. Compare products
in the two orders with a lift \((c,\tau)\) of a disjoint
transposition. The shift difference, up to the consistent
choice of right or left convention, is
\[
                           (1-\tau)b-(1-\sigma)c.
\]
It is constant and supported on at most four entries, hence
zero. The terms have disjoint supports. Using all such \(\tau\)
shows \(b\) equals a constant \(d\) off the moved pair.
Squaring the lift shows its two remaining entries sum to \(2d\).
Modulo constants its shifts are therefore opposite on the pair.
Choose origins using the star of transpositions \((1\,i)\).
Fix origin 1 and adjust origin \(i\) to kill both of the
opposite shifts for this lift. Each adjustment is independent
since the other packets are fixed by this transposition.
The chosen lifts and the permutation kernel generate the image,
so every element now has a common shift.

The common shift defines a homomorphism to \(\mathbb F_\ell\).
On the stabilizer of an effective point it is onto by transitivity
on the lifts. On the stabilizer of one lifted point it is zero.
For the binary action with a forgotten flip this still holds,
since fixing the effective point forces zero flip there. In the
normal closure the character cuts out a cyclic degree-\(\ell\)
field contained in the field \(L'\) of one lifted inverse, and
not contained in \(L\). Thus \(L'=L(\sqrt[\ell]{a})\) for some
\(a\in K^\times\). Indeed over \(\mathbb C\) a cyclic extension
of prime degree is generated by a nontrivial eigenvector whose
\(\ell\)-th power lies in the base. On the other hand this
isogeny gives \(L'=L(\sqrt[\ell]{t^m})\) for a nonzero class
\(m\in M/\ell M\), by the index-\(\ell\) character over-lattice.
The two radicals are eigenvectors for the same cyclic group
over \(L\). Taking a suitable nonzero power of the first
and dividing shows \(t^m=a^j u^\ell\) for some \(u\in L^\times\).
This contradicts §2.

### Conclusion for the kernel

The differences therefore generate \(A\). Subtracting a
permuted vector in \(R\) from itself now gives every opposite
shift \(a(e_i-e_j)\). In the central case these generate the
whole total-zero subgroup. In the faithful case flipping \(i\)
and a spare packet gives \(a(e_i+e_j)\) as well. We thus also
have every single-coordinate shift by \(2a\). Together these
generate all translations of total zero in \(A/2A\), by moving
the total into a single coordinate.

## 4. Joint group and oriented orders

Take the product of the effective groups as given by the
classification. To isolate translations in one entry, lift
any element of its individual \(R\) to the joint group, and
commute with a joint lift of a transposition on this entry
alone, with no flips. The commutator is in the joint translation
kernel. Its indicated coordinate is the difference from §3.
Its other coordinates can still have translations. Commute once
more with a lift of a transposition in that one entry alone,
moving one end of the difference to a fresh packet and fixing
the other. This produces another opposite shift with the same
coefficient and clears **all** other entries. Conjugation,
addition and, for faithful entries, two sign changes, give the
independent subgroups from §3.

The translation totals now suffice. For a central entry the
product of the effective inverses is 1 by the
[product check](E7_ALL_LIFTS_REVIEW.md), §3. Thus the product
of all chosen lifts is a point of \(A\), fixed under continuation,
giving zero total. For a faithful entry take a meridian at a
general affine divisor. Each packet cycle returns on its
effective representative without inversion, by the same audit.
In fact a return to the mate would force order vector zero
and a fixed limiting torus point, giving only finitely many
possible targets.

At a prime of the effective normalization, take a uniformizer
\(u\) along the corresponding transverse branch. If the
character orders are \(m v\) with \(v\) primitive and \(m>0\),
one full traversal of that branch winds by \(m v\). The
ramification index counts the turns on the target needed to
close this cycle and is **not** another multiplier of \(m\).
There is one geometric cycle per residue embedding at a
general point. The other representative has opposite order.
Thus in \(A/2A\) a packet cycle contributes \(m v\) regardless
of its orientation. A cycle with zero vector contributes
nothing. Summing only the positive orientation gives exactly
(1), since the two oriented branches are interchanged by the
involution. This also proves that using the difference of
opposite orders would lose the required information.

By the [log residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
only homogeneous hyperplanes can contribute. Affine meridians
normally generate, so the image of totals is exactly the span
in (1). Modulo the independent shifts already obtained the
joint group embeds in
\[
            \prod_i G_{0,i}\times\prod_{i\ {\rm faithful}} A_i/2A_i .
\]
Its commutators project onto the product of the derived groups
with zero totals. Each effective group has abelianization the
packet sign. The [sign proof](WALL_E7_LAST_RAY.md) supplies
all sign combinations from nonconical divisors, which have
zero totals for every entry. Hence every effective tuple is
available with totals zero. This removes any possible coupling
to signs and proves the joint description.

## 5. Checks on the residual columns

There is a direct way to recover the orders without a boundary
resolution. For a character \(m\in P\) and an indeterminate
\(X\), compute the norm of \(X+t^m\) over **all** faithful
effective points of one entry. At the prime with primitive
normal \(v\), the pole order of this rational function with
independent \(X\) is
\[
                       |\langle m,v\rangle| E(v).
\]
Indeed on each normalization branch the order of \(X+t^m\)
is the minimum of zero and the order of the monomial. The
opposite orientations are exchanged, and the valuation of
the field norm uses residue degrees. Taking the pole orders
on a basis recovers the finite list of hyperplanes and the
integers used in (1), even when the original Laurent equations
are degenerate on the boundary. This is also the norm test in
[the earlier transfer rule](UNIFORM_MONODROMY_TRANSFER.md).

The span has an additional restriction specific to E7.
Start with the full double cover for each faithful entry.
Put \(U=Q^\vee/2Q^\vee\) and \(b=(0,1,0,0,1,0,1)^t\)
in simple coroot coordinates. Write \(r(v)=(E_i(v)\bmod2)_i\)
over these entries. Define
\[
        R_1=\operatorname{span}\{r(v):v\not\equiv b\bmod2\},\qquad
        R_0=\operatorname{span}\{r(v):v\equiv b\bmod2\}.
\]
Identifying a tuple of vectors with a tensor, the span is
\[
                         U\otimes R_1+\langle b\rangle\otimes R_0 .
                         \tag{3}
\]
Indeed \(v\) primitive reduces to a nonzero vector in \(U\).
The Cartan matrix modulo two has radical \(\langle b\rangle\).
Off that radical some simple reflection changes \(v\) by
a simple coroot modulo two. The span of the Weyl orbit
contains every simple coroot by conjugacy. On the radical
the orbit is constant modulo two. Finally \(r(v)\) is Weyl
invariant by equivariance of the effective maps. This proves
(3). Projection to arbitrary \(A_i/2A_i\) recovers (1),
even for isogenies without any Weyl action. In particular
a single full double cover admits only three possible
translation-total subspaces, \(0,\langle b\rangle,U\).
This observation does not assert occurrence of all three.

## 6. Independent check after forgetting the marking

Suppose all the covering lattices are Weyl stable. In the
central case choose origins with product 1 in \(T'\), possible
by adjusting a single lift. Then every continuation followed
by Weyl return has zero total.

For faithful entries first pass to full double covers
\(T\to T\) by squaring. We use \(U=T[2]\) via evaluation at
\(-1\). With \(\iota^2=-1\) set
\[
       z'=(2\omega_7^\vee)(\iota),\qquad
       \kappa_w=(w-1)\omega_7^\vee\bmod 2Q^\vee .
\]
This square root of \(z\) is well defined since
\(2\omega_7^\vee\in Q^\vee\). The deck group
\(D=U\oplus\mathbb F_2 j\) is abelian. Weyl return acts on it by
\[
                    \alpha_w(a+\epsilon j)
                    =w a+\epsilon\kappa_w+\epsilon j ,
\]
as follows by taking the ratio \(wz'/z'\). For a simple
reflection \(s=s_i\), the image of \(1-\alpha_s\) is contained
in the line \(\langle\alpha_i^\vee\rangle\). Thus the
total modulo this line does not depend on the origins,
and the line can safely be discarded for the following
**local reflection test**.

### Angular labels at a reflection

Consider a generic meridian downstairs at the image of the
mirror of the root \(\alpha\). In a marking this is a half-turn
in the transverse parameter followed by \(s_\alpha\).
One can work formally at the generic point of the mirror.
The tangential parameters are independent, and the transverse
half-turn is a compatible substitution on Puiseux powers.
An order vector at such a point, if nonzero, is along
\(\alpha^\vee\) by the log residue identity. Thus both effective
and lifted angular limits exist in
\[
             T_{\rm ang}=T/\alpha^\vee(\mathbb C^\times).
\]
This includes the interior case. The reflection acts trivially
on this torus. The image \(\bar z\) is nonidentity because
the coroot torus meets the center trivially. To see this for
a simple root use the neighbor with Cartan entry \(-1\),
then apply Weyl conjugacy. Also
\(T_{\rm ang}[2]=U/\langle\alpha^\vee\rangle\) since the coroot
is primitive.

On a packet cycle take a lifted representative with angular
limit \(d\) and effective limit \(a=d^2\). After the full cycle
the limit \(d\) is unchanged by continuation and reflection.
If the effective member returns without a flip, the accumulated
translation is therefore zero modulo \(\alpha^\vee\).
If it returns with a flip then
\[
                a^2=\bar z,\qquad
                \text{translation modulo }\alpha^\vee
                       =d^2/\bar z'=a/\bar z' .
                       \tag{4}
\]
Indeed the accumulated deck operator acts by multiplying
\(\bar z'/d\) by this translation. The label \(a\) is the
same for the two choices of effective member and is constant
along the cycle. In particular the contribution (4) does not
depend on the chosen square root \(d\). The total for a cycle
is the sum of its shifts modulo the line because the Weyl
linear operator is trivial there. Thus no extra factor of
cycle length occurs.

The Weyl subgroup on the roots perpendicular to \(\alpha\)
is of type D6. To see this, move \(\alpha\) to the highest
root \(\omega_1\). The roots perpendicular to it are exactly
those supported on nodes \(2,\ldots,7\), by the coefficient
of \(\alpha_1\). Their Weyl group acts on the labels preserving
their cycle counts. Explicitly an element fixes the normal
coordinate, acts on the independent tangential parameters,
and commutes with the reflection. Extend its inverse parameter
substitution to the algebraic closure of the coefficient field
and keep the fractional powers of the transverse coordinate
fixed. Together with the forward torus action this identifies
the packet cycles over the original generic disk, preserving
lengths and transforming the labels as claimed. Algebraic
extension choices need not constitute a group action on
series for this equality of multiplicities.

The central negative identity of the D6 reflection space
acts on \(T_{\rm ang}\) by inversion, and has no fixed label
since \(\bar z\ne1\). To see the required divisibility take
the 2-subgroup of signed permutations of six coordinates
generated by all even sign changes and the three disjoint
swaps \((12),(34),(56)\). In this subgroup changing the signs
of a swapped pair is a commutator. Commute that swap with
a sign change on the first position of the pair and an
outside position. The product of the three resulting flips
is the negative identity. No orbit of labels has size one
or two, since this commutator subgroup would act trivially
on such an orbit. Every orbit therefore has size divisible
by four. Each pair \(a,a^{-1}\) in an orbit contributes
\((\bar z')^{-2}=\bar z\) in multiplicative translation notation.
Equal multiplicities and divisibility by four make the combined
translation trivial and the number of flips even. This proves
that the total lies in \(\langle\alpha^\vee\rangle\), with
no flip term.

### Choosing origins at all mirrors simultaneously

Choose one based lift of each simple reflection by transporting
the local tests to the common starting point. The line conclusion
persists under that transport. In deck coordinates a change of
origins alters a total by an element of
\((1-\alpha_s)D\), and transport only adds such a change and a
permutation. Denote the seven remaining line coefficients by
\(c_i\in\mathbb F_2\). Adjust the origin in **one** packet of
the entry by \(x+\epsilon j\). This changes the column of all
seven coefficients by
\[
                             C x+e_7\epsilon \pmod2 .
\]
The matrix is onto after adjoining this last column, since
\(C\) is symmetric with radical \(\langle b\rangle\) and
\(b_7=1\). Consequently the same origins make the totals
of these seven based lifts zero, independently in each
faithful entry. Allowing a change by \(j\) is necessary to
justify surjectivity.

The ordered action already realizes all packets and shifts
allowed by their totals. It can remove the permutations and
shifts in each normalized reflection lift, leaving pure
simultaneous \(\alpha_s\). As the simple reflections generate
the marking group, the only extension in the unmarked action
is by its resulting diagonal linear image. With the marking
retained the full \(W\) acts. In the unmarked action the
kernel of its linear representation disappears.

For general stable \(N'\), use the common refinement
\(N'\cap2N\) and compatible choices of \(z'\) over \(z\).
A choice on the full double cover lifts to the refinement
by surjectivity. Its image in the desired cover gives an
origin and a lift of inversion there. Translation totals are
read in \(A/2A=N/(N'+2N)\), hence are projections from the
double cover. The flip total does not change. In particular
the normalized simple lifts still have trivial totals in
these quotients. Now the same ordered result removes their
shifts. The Weyl action on \(D\) is the ordinary action on
\(A\), with \(j\) sent to \((wz'/z')j\) in multiplicative
notation. The argument makes no assumption that the full
deck group at the desired level is abelian.

## 7. Reproduction and limits

Run with assertions enabled from this directory.

~~~sh
python -B tools/check_e7_all_isogenies_review.py
~~~

As a check independent of the 2-subgroup argument, the script
enumerates the solutions \(a^2=\bar z\) in the angular 4-torsion,
working modulo the highest coroot over \(\mathbb Z/4\). The
simple reflections on the six complementary nodes split the
64 labels into orbits of sizes **12, 20 and 32**, each with
translation sum zero by (4). The three nonzero Weyl orbits on
\(U\) have sizes **1, 63 and 63**, spanning spaces of orders
**2, 128 and 128** respectively. All 128 columns of simple
reflection coefficients occur under the indicated origin
changes.

For repeated copies of one weight with several covers, take
the intersection of their covering lattices first and project
the common generic lifts. An element acting trivially on all
projections acts trivially on the common lift by injectivity
of its translation group in the product. These isogenies
concern tori. No group isogeny is required, and there is no
quotient claim for a lattice without a Weyl action. The field
and group arguments are deductions in this project. The
arithmetic behavior of the auxiliary covers is a separate
question.
