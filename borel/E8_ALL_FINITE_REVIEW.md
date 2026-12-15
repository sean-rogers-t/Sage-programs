# Second check of the E8 reduction and power statistics

These checks take the [complex classification](E8_ALL_CLASSIFICATION.md)
as input. They concern the reductions of the specified integral
trace maps. We separately audit the [group reduction](E8_ALL_REDUCTION.md)
and the [probability model](E8_ALL_FINITE.md). The lattice argument
below is a different derivation of the extension test and shows why
ordinary orders alone can miss a divisibility obstruction.

## 1. Reduction

The adjoint trace separates the generic inverses in
characteristic zero. Two unequal values above zero suffice
because the branch at 1 is étale and the one-inverse field
has no strict intermediate field by the symmetric action.
On reduction a maximal minor preserves nullity one at the
least total degree of a relation, since larger minors already
vanish. A lower relation would give independent multiples.
A factorization would give a lower relation because the
Laurent algebra is a domain. Localized monic root algebras
therefore inject by freeness and generic minimality. The
coordinate recovery formulas, for both signs of every
Laurent generator, give surjectivity there even when the
original torus map is nonfinite elsewhere.

For the four-point resolvent the closed-form test only
needs characteristic zero to obtain nullity one. In reduction
distinct absolute factors still give independent logarithmic
derivatives by residues, and the degree and discriminant
tests exclude a repeated sole factor. A repeated-index
orbit has size at most \(N^3\), too small. The group step
then uses the [classification of four-transitive groups,
Theorem 3.3](https://link.springer.com/article/10.1007/s00009-025-02924-0).
For joint signs, a rational factor witnessing odd valuation
may split after reduction. Every resulting component still
witnesses the same parity because the entire product of
distinct factors stays squarefree.

The total product of inverses specializes by the localized
norm identities. The equal valuation proof excluding hidden
Kummer characters uses dominance of the same top face gradient
at Weyl translates of one leaf coweight. Neither test uses
the power level, so no additional exceptional integer is
needed for prime-to-characteristic powers.

## 2. Integer coordinates for one Frobenius cycle

Fix a Weyl return and use \(H=qw\) on the cocharacter
lattice \(\Lambda\), with \(w\) acting in the convention of
the finite-field note. Over the algebraic closure choose
compatible roots of unity to identify torus points with the
prime-to-characteristic part of \(\Lambda\otimes(\mathbb Q/\mathbb Z)\).
Then
\[
 T_b \simeq \Lambda/(H^b-I)\Lambda,\qquad
 v\longmapsto (H^b-I)^{-1}v \pmod{\Lambda}.
\]
The determinant is prime to the characteristic. Under these
coordinates extension \(T_a\hookrightarrow T_{ar}\) is
multiplication by
\(S=I+H^a+\cdots+H^{a(r-1)}\), and the norm in the opposite
direction is reduction of lattice representatives. In particular
the norm is onto and its composition with extension is \(r\).
Thus a choice \(v\) for the representative of an \(a\)-cycle
admits an \(m\)-th root over that extension exactly when
\[
                S v\in m\Lambda+(H^{ar}-I)\Lambda.             \tag{1}
\]
Every point in the cycle passes or fails together. Each
passing point contributes \(|T_{ar}[m]|\), given by the product
of the gcds of \(m\) with the eight Smith factors of \(H^{ar}-I\).
A cycle of length \(a\) cannot contribute over an extension
of degree not divisible by \(a\), since the \(m\)-th power of
a rational point is rational.

For a prime power \(m=l^k\) the norm shows that extending by degree
coprime to \(l\) cannot change (1). Indeed divisibility of
a prime-to-\(l\) multiple implies divisibility of the
element by Bézout. Take \(s=v_l(r)\), \(L=\operatorname{ord}(w^a)\).
If \(s\ge v_l(L)\), use this invariance to test (1) at
\(r'=l^s L_{l'}\). The new lattice matrix is the scalar
\(q^{ar'}-1\). Writing \(e=v_l(\operatorname{ord}(t))\),
the test is automatic for \(e=0\), and otherwise is
\[
                  k+e\le v_l(q^{ar'}-1).
\]
This includes \(l=2\) without a lifting-the-exponent
convention. Below this threshold each residual test asks
membership in a subgroup of \(T_a\), namely the inverse image
of \(l^k T_{al^s}\) by the extension map. A finite list
of depths suffices, allowing infinity for the zero primary part.
All statements here count points. Inseparability of a
characteristic power can affect the scheme length.

**Why a small depth can matter.** Let \(a=1\), \(w\) a
simple reflection in \(\alpha\), and \(q\equiv3\bmod8\).
For the negative \(u\) of a neighboring simple root, \(w\)
swaps \(u\) and \(wu=u-\alpha\). Replacing each remaining
simple root \(\beta\) by \(\beta-(\beta,\alpha)u\) completes
these two vectors to an integral basis with six fixed
directions. Thus the 2-part of \(T_1\) is
\(C_8\oplus C_2^6\). An element of order two in the first
factor is divisible by two. An element of order two in
one of the six smaller factors fails divisibility.
Multiplying each by the same odd-order point preserves the
order agreement and the different answers. This is a check
of the torus test and does not presume realization of a
particular torus tuple as an actual inverse fiber.

## 3. A second finite-level consistency check

For a fixed labeling and packet permutation tuple \(\sigma\),
let \(P\) be the product-one torus of the finite-field proof.
The twisted Frobenius \(\Psi\) acts by \(\phi\) on the packet
points with the accompanying index permutation making the
prescribed labeling rational. For every power \(m\) prime
to the characteristic, there is an isomorphism
\[
             P(\mathbb F_q)/mP(\mathbb F_q)
                 \ \longrightarrow\ P[m]/(\Psi-I)P[m].
\]
In additive notation send \(t\) to \((\Psi-I)y\) for any
\(my=t\). The class is independent of the lift. Its kernel
before taking the quotient is \(mP(\mathbb F_q)\), since a
change by a torsion point can make the lift rational
precisely for that subgroup. Surjectivity follows by Lang
surjectivity of \(\Psi-I\) on the connected torus.

Thus uniform constrained marks induce exactly uniform
translation classes in the [arithmetic power group](E8_ALL_POWERS.md).
Changing representative in such a class just changes packet
origins by conjugation. The distribution therefore agrees
for every fixed collection of powers, and for extension counts
of all orders at those levels, by taking one least common
multiple. This checks the product-one restriction even when
the prime divisors of the power divide some cycle lengths.

For example, take \(w=1\), odd \(q\) and \(m=2\) for a single
entry. The maximum rational count \(2^8N\) requires the
identity permutation and all \(N\) points to be squares.
Conditional on that permutation its probability in the model
is \(2^{-8(N-1)}\), since the last point is forced by the
others. Unconstrained marks would give \(2^{-8N}\). For a
strictly partial tuple, however, an unused packet permits
compensating every translation. This is the distinction
used in the growing-weight limit.

## 4. Uniformity checks

For the estimate over arbitrary powers, the Lang covering
is needed only on the mark torus. Its pullback is connected
because multiplication by the order of its kernel dominates
it, and that multiplication still gives a connected pullback.
Equivalently, the pullback is a quotient of a connected
Kummer torsor. Thus a nontrivial character contributes
nothing in top compact cohomology. For the Lang construction
see [Forey, Fresán and Kowalski, §1.6](https://people.math.ethz.ch/~kowalski/convolution-equidistribution.pdf#page=32).

I checked the geometric bound against [Sawin et al.,
Theorem 6.8](https://arxiv.org/pdf/2101.00635#page=30),
[Proposition 6.21](https://arxiv.org/pdf/2101.00635#page=38)
and [Proposition 7.5](https://arxiv.org/pdf/2101.00635#page=54).
An ordered tuple of \(n\) points can use just \(8+16n+1\)
affine variables, including the inverse of the full product
encoding the open. After splitting the torus geometrically
one uses coordinate projections and a bounded number of
Kummer tensor factors. The large degree of the Lang cover
does not enter these projection degrees. For varying labels
the polynomial cost in \(D\) applies for **each fixed**
\(n\). Taking the full labeling is justified only in the
fixed-weights argument.

On the record space each subgroup indicator has Fourier
coefficient sum in absolute value one, also after restriction
to the product-one group. The divisor and depth counts are
subpolynomial for bounded cycle lengths. The resulting
summed errors therefore control the whole finite record
space. For the Poisson passage, an outcome with \(b\) unused
cycles makes the alternating truncation at order \(k\)
err by at most \(\binom b{k+1}\), by the binomial identity.
Integrating this bound against the ordered factorial
measure gives exactly the remainder bound in the finite-field
proof. The limiting factorial masses permit taking limits in
the order stated there, without uniformity in moment order.
The deterministic map from records to the whole requested
count array preserves the resulting total variation bound.

Finally the condition on Weyl type uses all markings with
the chosen return. Their number per quotient point is
\(|C_W(w)|\). On the Lie algebra the orbit size is constant
at fixed type, since the torus order is
\(|\det(qw-I)|\). Thus this change of base introduces no
extra weighting within a type. The conclusions concern
rational counts on the indicated good open, and event
probabilities up to the stated exceptional-set error on
the whole target. They supply neither pointwise equidistribution
on a fixed small field nor a moment estimate for arbitrary
exceptional fibers.

## 5. Which depths can be necessary?

**Additional deduction.** Across all Weyl types the only
possible positions \((l,s)\) for the supplementary depth
tests are
\[
             (2,0),(2,1),(2,2),(3,0),(3,1),(5,0),(7,0).
\]
There are at most seven depths per cycle besides its order.
None of the seven positions can be removed uniformly from
this particular record. The claim is about the positions
used in the finite-field note. It does not preclude a different
encoding.

For \(l^j\mid\operatorname{ord}(w^a)\), take an element of
order \(l^j\) in its cyclic group. The rational representation
has dimension eight, so \(\varphi(l^j)\le8\). It remains
to exclude 16. An order-16 element \(g\) would have
characteristic polynomial \(X^8+1\), so \((g-I)\Lambda\)
would have index two. The pairing on its cokernel
\[
           (x,y)\longmapsto
             (x,(g-I)^{-1}y)\pmod{\mathbb Z}
\]
is well-defined and perfect by unimodularity and
\((g^{-1}-I)\Lambda=(g-I)\Lambda\).
It is alternating since
\((g-I)^{-1}+(g^{-1}-I)^{-1}=-I\) and the lattice is even.
A group of order two has no such pairing.

For necessity it suffices to use \(a=1\). The reflection in
§2 witnesses \((2,0)\). For \(l=3,5,7\) take an ordinary
\(l\)-cycle in the coordinate permutations of the \(D_8\)
subsystem and take \(q\equiv1+l\bmod l^2\). At odd primes
the lattice agrees locally with the integer vector lattice.
The cycle contributes a cyclic group of order \(q^l-1\)
and the fixed coordinates cyclic groups of order \(q-1\),
on taking primary parts. The respective valuations are two
and one by binomial expansion. Thus points of order \(l\)
can differ on depth at \(s=0\).

The three remaining witnesses use Weyl elements of orders
4, 8 and 9. For orders 4 and 8 use \(q\equiv3\bmod32\)
and the basis
\[
  \tfrac12(e_1+e_8-e_2-\cdots-e_7),\quad e_1+e_2,\quad
                         e_{j-1}-e_{j-2}\quad (3\le j\le8).
\]
On consecutive coordinate blocks take negative cycles of
lengths \((2,2,1,1)\) and \((4,2)\), respectively, fixing the
untouched coordinates. A negative cycle sends each vector to
the next and the last to the negative of the first. Each list
has an even number of sign changes. For order 9 take
\(q\equiv4\bmod9\) and the nine-cycle in the \(A_8\) model,
sending \(e_1\) to \(e_2\) and so on. The basis is
\(e_i-e_9\ (1\le i\le7)\) followed by
\(h=(2,2,2,-1,-1,-1,-1,-1,-1)/3\).
Indeed this lattice is the \(A_8\) lattice extended by \(h\),
with basis of type E8 given alternatively by the first seven
consecutive differences and \(-h\). The transpositions are
root reflections.

The table takes two order-\(l\) points \(y/l,z/l\) in
additive coordinates modulo \(\Lambda\). Both are in \(T_1\),
as seen by applying \(qw-I\). All strings encode eight
coordinates, one hexadecimal digit per coordinate.

| Order of \(w\) | \(l\) | \(y\) | \(z\) | Missing \(s\) |
|---:|---:|---|---|---:|
| 4 | 2 | 01000001 | 01001000 | 1 |
| 8 | 2 | 01001010 | 01100000 | 2 |
| 9 | 3 | 22200001 | 10210210 | 1 |

Here are direct integer certificates for the question
of divisibility by \(l^k\) in \(T_b\). Put
\(M=(qw)^b-I\), \(d=-My/l\), and use \(z\) in the
second column of tests. A lift is equivalent to
\(Mv=d\bmod l^k\), since the lifted torus point can be
written \((y+lv)/l^{k+1}\). Each Y supplies a solution
column \(v\). Each N supplies a row \(v\) with
\(vM=0,\ vd\ne0\bmod l^k\). Thus the data can be checked by
matrix multiplication alone. They were computed by integral
Smith reduction and checked separately using the coordinate
actions.

| Order | \(b\) | \(k\) | Test for \(y\) | Test for \(z\) |
|---:|---:|---:|---|---|
| 4 | 1 | 1 | N10010110 | N00010010 |
| 4 | 2 | 1 | N11101001 | Y11101000 |
| 8 | 1 | 1 | Y10101000 | Y00011101 |
| 8 | 1 | 2 | N32222221 | N32222221 |
| 8 | 2 | 3 | Y54756477 | Y64716341 |
| 8 | 2 | 4 | N50000880 | Ne0080c09 |
| 8 | 4 | 4 | Nf0080190 | Yee55e797 |
| 9 | 1 | 1 | N12012011 | N21021021 |
| 9 | 3 | 1 | N22211100 | Y00000000 |

In each pair the order and all other required depths agree.
The omitted position changes at least one root test. This
distinction persists in the complete product-one model.
Condition on the identity permutation and assign these primary
components and their negatives to two positions, with all
remaining primary components zero. Keep the prime-to-\(l\)
parts arbitrary subject to product one. Replacing the pair
preserves the shorter record and changes the count at the
indicated power and extension because both tests change in
the same direction. This tests the model without assuming
any particular tuple occurs at an individual target.

In fact for one fixed entry of degree \(N\) each of the
two primary assignments just described has model mass
\(1/(N!\,|T_1|_l^{N-1})\), including the identity permutation,
where \(|T_1|_l\) denotes the order of the primary subgroup.
This number is independent of \(q\) along the specified
congruence class. For orders \(4,8,9\) the primary sizes are
\(2^8,2^4,3^2\), respectively, by the characteristic
polynomials of the displayed cycles. They are \(2^9\) for
the reflection and \(l^{10-l}\) for the ordinary \(l\)-cycle.
The two assignments can be coupled with identical remaining
primary parts. Thus any deterministic prediction from only
the shortened records and permutation fails with probability
at least that mass in the model. For fixed weights the
finite-field proof transfers the obstruction up to \(o(1)\)
through its total variation bound for the full records.
This lower bound can be extremely small.
