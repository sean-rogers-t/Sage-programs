# Independent review of the four-active projection in E

**Outcome.** I find the exclusions in
[the four-active test](tools/check_wall_four_active.py) and
[the end test](tools/check_wall_end_finish.py), including the A3 and
D5 refinements in [the full sieve](tools/check_wall_four_sieve.py),
valid as necessary
conditions, given the residual-factor conclusions of
[the effective proof](WALL_EFFECTIVE.md), including
[the fourth-root exclusion](WALL_FOURTH.md). This is an internal
review of that reduction, the finite ranges and the algorithms.
I independently recovered the whole set of 64,138 input label
vectors counted with their supports. I compared actual characters,
their derivatives and the divisor tests on representative inputs.
I did not repeat the full modular sweep. A completed sweep by the
main program is the separate final finite step.

The setting is the complex Springer–Cayley map of
[Kostant and Michor](https://arxiv.org/abs/math/0109066), using
[Rogers's weight formula](https://arxiv.org/abs/1701.01538).
The classical algebraic inputs to this check are the Weyl character
formula, restriction to a highest face, Gauss's lemma and unique
factorization. The reductions below are project deductions.

## 1. Exactly what must be excluded

Use the [simple vertex basis](WALL_SIMPLE_VERTEX.md). For each
active node \(j\) there are \(K_j\) lowering letters, one ordinary
simple root and the others obtained by successively adding the
roots on its inactive chain. Write \(d_j>0\) for the ordinary label.
The effective argument separates a distinguished reduced determinant
component from the residual product \(A\). It gives this product
in the lowering polynomial ring with constant one. Its centered
hull is a Weyl orbit hull, each active edge restricts to
\((1+x_j)^{q_j}\), and inactive labels are zero. The distinguished
initial determines that component uniquely, hence the complementary
normalized product is rational by Galois invariance. We take these
properties and the strict adjunction inequality as inputs.

We study the product on the root torus. In the effective proof the distinguished
root-torus component stays irreducible after passage to the effective
torus. Also a residual product taken after that passage is the full
complement, including all sheets over every other component. Thus
the tests here never project an arbitrarily chosen individual
factor on a larger character lattice.

At the edge of \(j\), the curvature numerator has no zero at
\(-1\). Each other letter in the same group contributes
\([d_j\text{ even}]\), each in a different group contributes
\([d_j\text{ odd}]\), and every letter attached to an active neighbor
contributes one more. For each omission of a transverse letter one
gets a bound by the sum over the remaining letters. Omitting a neighbor
therefore gives the smallest such bound, also when a same-group letter
ties it. With \(V_j=\sum_{i\sim j}K_i\) over active neighbors this
recovers precisely
\[
 b_j=
 \begin{cases}
 K_j+V_j-2 & d_j\text{ even},\\
 r-K_j+V_j-2 & d_j\text{ odd}.
 \end{cases}
\]
In particular \(0\le q_j\le b_j\).

For the ambient Cartan matrix \(C\) and opposition permutation
\(\iota\), use the three end rows of \(3C^{-1}(1+\iota)\),
restricted to the four active columns. These are positive integral
rows \(h\). Multiplication by three also clears the denominators in
E7 for these **sums**. The effective graph and adjunction proof
finishes whenever one \(h(q-d)\le0\), using the actual widths in
place of the bounds. Hence a missed obstruction requires
\(h(q-d)>0\) for **every** row. The enumeration first replaces
\(q\) by its upper bound \(b\). For fixed parities write
\(d=e+2z,\ e_j=1\) or \(2,\ z_j\ge0\). The limits in the main
program are exactly \(2hz\le h(b-e)-1\). This explains the minus
one and why equality with a target width presents no problem.

For an independent check I formed the orbits of the active roots by
the inactive reflections in Sage's Cartan matrices and required a
unimodular basis of size \(r\). I computed opposition by bringing a
negative regular vector to the dominant chamber, transporting the
coordinate columns. I recomputed the bounds by testing **all**
omissions. To enumerate without parity recursion, for each row
bound every other contribution by its maximum over labels one and
two. This gives a finite ordinary interval for each label. I took
the Cartesian product of the two halves, compared all three row
sums, and checked equality of the entire resulting label and cap
sets against the main generator, including the absence of duplicates.

The five supports in each rank are written below in the projection
order, with one-based Bourbaki indices.

| Support | E6 | E7 | E8 |
|---|---:|---:|---:|
| \(1,3,4,2\) | 1,376 | 4,076 | 11,248 |
| \(1,3,4,5\) | 1,307 | 3,432 | 8,634 |
| \(2,4,3,5\) | 1,178 | 3,134 | 7,454 |
| \(2,4,5,6\) | 1,376 | 3,176 | 7,212 |
| \(3,4,5,6\) | 1,307 | 2,908 | 6,320 |
| Total | 6,544 | 16,726 | 40,868 |

Only the middle row uses D4. Its second position is central. The
others are A4 paths. The largest input label in the union is 43.

## 2. Extracting a genuine divisibility

Keep one ordinary letter at each active node, the four variables
\(x\). Call the other \(r-4\) letters extra. At all extra letters
zero, the normalized character is the normalized active character
\(f=f_d\). Write \(D\) for log derivatives in the four variables and
\[
 M(f)=\begin{pmatrix}D^2 f&Df\\(Df)^t&f\end{pmatrix},\qquad
 G=\det M(f)/(x_1 x_2 x_3 x_4).
\]
Each of the \(K_i-1\) extra letters at \(i\) has the same first
coefficient
\[
                  H_i=(f_d f_{\omega_i}-f_{d+\omega_i})/x_i
\]
in this chart. Indeed the tail permutations fixing the ordinary
letter permute these other letters transitively. For the first
one, retain the adjacent inactive simple root exactly once.
In the inverse Weyl denominator the roots with that coefficient
one give the attachment representation. Here the retained diagram
plus that inactive root presents the corresponding fundamental
module. The grade-one roots are one Weyl orbit on restriction,
with highest label \(\omega_i\). To see this directly, a root with
coefficient one can be lowered to the extra simple root by
subtracting active simples. Unless already there, its squared norm
two forces a positive pairing with an active simple (its pairing
with the extra root is at most one). In a simply laced system such
a lowering is a reflection. The attachment is minuscule here,
as is also clear from the A4 ends or interior and the D4 outer
nodes, the only attachments in the table. The sole grade-one
numerator correction is the extra simple reflection, giving
the increased label since the omitted ordinary label is zero.
Equivalently group by minimal left Levi representatives, whose
prefix roots have positive extra grade, so a longer word costs at
least two. Finally converting to the extra **letter** removes one
copy of \(x_i\). Both \(G,H_i\) have constant one. For \(G\) use
Cauchy–Binet on the affine weight moments. Every contributing
independent tuple uses each variable at least once and the leading
coefficient comes just from the vertex and the four unit deficits.
For \(H_i\) use the first string.

Fix one extra letter to omit and take the coefficient in the
normalized ambient determinant using every other extra letter
once. Up to nonzero scalar and the displayed active monomial this
is \(G\) times the product of the corresponding \(H_i\)'s.
Indeed use the basis consisting of \(\lambda\) and all lowering
roots except the omitted one. The omitted height is positive.
Every extra direction still included requires its own weight in
a nonzero squared determinant, since its **total** exponent is
just one. Expanding there leaves five affine face weights.

There is a divisibility point in passing to this coefficient.
After setting just the omitted letter to zero the ambient determinant
is divisible by **each** included extra letter. If another were
absent, the weights would span at most \(r-1\) dimensions. Thus
all these variables divide the complementary factor to \(A\)
because \(A\) has constant one. Divide them out *before* setting
the rest to zero. The active restriction \(B=A(x,0)\) consequently
divides the indicated product. It is coprime to monomials.
This works independently for every possible omission.

## 3. Why separate label vectors are necessary

Each \(G,H_i\) is stable under the active Weyl group up to a
monomial. For \(G\) the affine frame changes by determinant
\(\pm1\) before squaring, and for \(H_i\) the two highest weights
used to normalize the subtraction are identical. The same applies
to \(B\) by restriction to the active face, since the active Weyl
group preserves that face. In the Laurent ring successively take
the gcd of the remaining part of \(B\) with each factor of this
product, including copies. Every such gcd is stable up to a unit,
as is the quotient. Choose polynomial versions with constant one,
possible since \(B\) has constant one. There is no undetermined
scalar sign in their Weyl actions. At the identity \(G\ne0\)
by full affine span and positive moments, and \(H_i\ne0\) since
the tensor product has dimension strictly exceeding its Cartan
summand by the Weyl dimension formula. Evaluation there forces
every scalar to be one.

Each normalized divisor has pure-edge powers \((1+x_j)^{v_j}\)
because its edge restriction divides the original power. Translation
to a centered invariant body is justified, for example by taking
its centroid. The origin of the normalized polynomial maximizes
throughout the open chamber, so the centered hull is the orbit hull
of one weight. Reflection across a simple wall exchanges the
endpoints of its exposed edge or fixes a point. The corresponding
dominant label is therefore precisely \(v_j\). The opposite vertex
has coefficient one and exponent vector
\[
                 e=C_0^{-1}(1+\iota_0)v
\]
for the active diagram. These label tuples add in the product.
They need not be the same for different copies of the same layer
or for different omissions. The code correctly sums independently
within each omission, then intersects sets of **total** labels.

For the individual caps on these labels, let \(S=1+\cdots+x^{d_j}\).
The edge of \(G\) is the normalized edge curvature numerator times
\(S^3(1+x)^{\deg(j)}\), up to a Laurent unit. This follows by taking
each other active letter once in the bordered moment, expanding
in those three directions. The edge of \(H_j\) is
\(1+\cdots+x^{d_j-1}\), and that of \(H_i,\ i\ne j\), is
\(S(1+x)^{[i\sim j]}\). For the last identity take grade one
at \(i\) in the three characters defining the layer. The two
terms with first ratio \(1+x\) at neighboring nodes, or one
otherwise, give two contributions less one. Thus the multiplicities
at \(-1\) are exactly the local caps used in `choices` before
intersecting with \(b_j\). The curvature factor is a unit at
\(-1\). Indeed \(S D^2 S-(DS)^2\) there equals \(a(a+1)\) for
\(d_j=2a\) and \(-a^2\) for \(d_j=2a-1\), by pairing adjacent terms.

## 4. The modular projection

All the normalized divisors above are integral by Gauss's lemma.
Indeed they divide integral polynomials with constant one. After
primitive clearing any factor's constant must be a unit. This is
why a rational divisor can be processed by an ordinary modular
test here.

Substitute \(x_j=c_j t\) modulo a prime, with all \(c_j\) nonzero.
The unique highest total degree term comes from the opposite
vertex since total simple height is strictly dominant. Hence no
cancellation or degree loss is possible for the proposed divisor.
The three necessary invariants are
\[
             \sum e_j,\qquad \prod c_j^{e_j},\qquad
                                  \sum v_j c_j .
\]
They are degree, top coefficient and linear coefficient after
normalizing the constant to one. This gives exactly `inv`, also
in A4 where opposition reverses the order. These invariants combine
by addition, multiplication and addition. The code normalizes each
modular factor at zero and includes its full available multiplicity.
Univariate collisions between different factors and varying choices
between primes can only leave additional survivors. Discarding a
power of \(t\) is harmless since all sought factors have unit constant.

The largest possible separate degrees under the local caps, even
without the ambient cap, are 92 in A4 and 132 in D4. I checked this
using the opposite-wall matrices and the edge polynomials in all
sixteen parities. The program's cutoff 260 is therefore safe **on
each separate divisor**, where it is used. If the signature table
exceeds 6,000 entries the code skips that prime test altogether.
It never treats an incomplete table as an exclusion. Early stopping
at a singleton is safe since zero always survives in each separate
candidate box.

## 5. The end projection

In one-based numbering the initial end routine deletes node 1 if node 2
is active and uses the reverse order on the remaining D diagram.
Otherwise it deletes node 2 and uses the remaining A chain. The
[full sieve](tools/check_wall_four_sieve.py) uses **both** choices
for every support. I checked both retained diagrams throughout. The
omitted label can be positive. In either case one retains the
restricted label vector on the whole end diagram. The projected
factor divides the end bordered moment by the same affine argument,
now with no extra directions. For every support I checked that the
remaining diagram has a unimodular simple vertex basis. In those
letters the bordered moment has the product of all letters times
an integral polynomial with constant one, as above. Thus integrality
and degree preservation apply there too. Equivalently one can do
the degree calculation directly on the retained orbit face in
ordinary simple letters. For retained labels \(v\) the required
degree is twice the sum of the entries of \(C_{\rm end}^{-1}v\).
This equals the sum of the opposite exponents since opposition
preserves total height. Subset sums of modular degrees with
multiplicity give the necessary bit test.

Both routines compute the normalized characters by alternants.
In type D, twice the orthogonal coordinates are used, followed by
the cumulative sums and the two half-sums at the fork. The signed
permutation group uses an even number of sign changes, so its sign
character is permutation parity. In both types the moment entries
use simple-root deficits and the extra constant coordinate.
Differentiating numerator \(=\) denominator times character before
specialization gives the two successive divisions for first and
second moments in `determinant`. This distinguishes the different
log derivatives even after all variables become multiples of the
same parameter. The quotient remainder is checked. The largest
Weyl group here has order 322,560. Every shifted label, even with
the unit increment, is at most 45. The opposite-exponent bound puts
each deficit below 10,000 on all these diagrams. Thus even summing
\(322560\cdot1021\cdot10000^2\) in the fixed-width integer part
would fit signed 64-bit arithmetic. The polynomial operations are
in exact finite fields.

## 6. The A3 prefilter

The [local test](tools/check_wall_local.py) retains the chain
\(T,P,B\). Here \(P,B\) are adjacent active nodes and \(T\) is
the first inactive node on the tail of \(P\). Let \(f\) have
labels \((0,u,v)\) there. The retained vertex letters in ordinary
lowering variables are \(x_P,x_Tx_P,x_B\), again unimodular.
After omitting any one of the remaining \(r-3\) letters, the
coefficient argument of §2 gives divisibility into the bordered
determinant times the remaining first layers. In this paragraph
all harmless monomials have been dropped. Write
\[
 L_j=f_{\omega_j},\qquad
 T_j=f L_j-f_{(0,u,v)+\omega_j}.
\]

* The \(K_P-2\) additional letters at \(P\) use \(T_0\), numbering
  the retained chain from zero. The first root **beyond** \(T\)
  has zero label and attaches to \(T\). In vertex normalization
  the layer divides by \(x_T x_P\).
* The \(K_B-1\) additional letters at \(B\) use \(T_2\), divided
  by \(x_B\) in vertex normalization.
* Every group at a different active node contributes \(fL_j\)
  if adjacent to retained position \(j\), and \(f\) otherwise.
  Indeed the outside ordinary label is positive, so its shifted
  numerator cannot contribute at grade one. Inactive tail reflections
  permute **all** letters of that outside group while fixing the
  retained letters. The two adjacency totals are \(V_P-K_B\)
  and \(V_B-K_P\). There is no cycle or extra attachment.

The same reasoning handles a tail longer than the displayed one.
Reflections beyond the retained part permute its remaining letters,
and the first extra simple root gives the stated first-layer
calculation. In each inactive case the monomial removed is precisely
the lowest monomial with coefficient one from the corresponding new
vertex letter. In particular all the products admit the integral gcd
argument of §3. At \(G\) the removed product of retained letters
is \(x_T x_P^2 x_B\). These normalizations explain why dropping
the initial parameter power in the code loses no proposed divisor.

An invariant gcd taken from \(L_j\) can have labels at most those
of the fundamental weight, by restriction to simple edges. Thus
allowing zero or that single label one is conservative. The other
four types \(G,f,T_0,T_2\) use the same three invariants as §4.
An individual divisor has labels \((0,i,j)\), since the total
inactive label is zero and no summand can contribute negatively.
The opposite exponent is
\((i+j,2i+j,i+j)\). The ambient caps never exceed 12 in these
batches, so every needed degree is at most \(4\cdot12+3\cdot12=84\).
A table larger than 8,000 admits the whole box for that test. After
each local comparison the code retains only coordinatewise maxima
consistent with the current box. This can forget correlations but
cannot discard an actual solution. The all-zero pair is always
available. Early exit is valid by positivity of the width rows.

## 7. One more inactive node in D5

The [extended test](tools/check_wall_four_extend.py) considers the
ordered D5 diagrams \((1,3,4,2,5)\) and \((6,5,4,2,3)\) in
one-based notation whenever they contain the active set. Their
omission from a test would only weaken the sieve. Each retained
diagram has four active nodes plus a leaf \(t\) from one inactive
tail. If that tail starts at \(v\), there are now \(K_v-2\)
remaining attachments at **\(t\)** and no further attachment there
at \(v\). All other active positions \(j\) contribute \(K_j-1\)
attachments at \(j\). The first extra root on each tail gives the
same character difference as in §2, with the fundamental character
at the attachment. Its first monomial is removed. All outside
nodes here are inactive, so there is no additional active layer.
Omit one letter in every possible attachment group.

In this test the modular divisor signatures come from the **whole**
product after omission. Testing them directly loses no necessary
condition. D5 opposition swaps its two terminal fork leaves and
fixes the others, giving the exponent in the routine. The degree
ceiling is the actual largest needed degree among the proposed
label tuples. Candidate removal uses a completed table only. A
table larger than 30,000 returns the input candidates unchanged.

The complete sieve processes A3 before rank four, then the D5
extension and both end diagrams. A rejection at any stage suffices,
and the last assertion in each batch requires no case to remain.

## 8. Independent replay

Run the [review checker](tools/audit_wall_four_active.py).

~~~sh
sage -python tools/audit_wall_four_active.py
~~~

Besides the exhaustive input check in §1, it computes the full
weight multisets in rank four from Sage characters and separately
by Demazure operators. From those it sums actual affine moments,
compares the entire projected bordered determinant and each first
layer with the alternant code, and checks the divisor signatures
by enumerating polynomial divisors. The samples are A4 at labels
\((1,2,1,1)\) modulo 1009 and D4 at \((2,1,1,1)\) modulo 1013.
The D4 all-ones test separately checks the large-table fallback.
Direct divisor enumeration there would be prohibitive because of
many repeated factors.

It also reconstructs the end bordered moments in A5 and D5 by
Demazure weight sums, including a D5 case with one fewer retained
active label. On the two end examples with four retained actives
it independently checks the actual first missing-root layer against
the rank-four character difference. All these checks passed. They
test the reduction by a separate route.

For the additional filters I reconstructed each tail from the
ambient diagram and compared the full multiset of outside attachments
for each chosen A3 or D5. At both A3 primes the checker reproduces
the individual candidate sets for the positive pairs
\((1,2),(2,1),(2,3)\) using actual polynomial divisors. It takes
the first layers directly from larger A4 and D4 weight sets,
including attachment through the retained inactive node and both
active-neighbor cases. For D5 it compares the degree, top and
linear data and multiplicities of the modular factors against
direct weight sums at labels \((1,1,1,1,0)\), including a further
attachment at the inactive leaf. Both end choices have their
diagram, unimodularity and width tests checked in every support.

None of the tests treats survival under modular projection as
evidence that a rational factor exists. Only exclusions are used.
