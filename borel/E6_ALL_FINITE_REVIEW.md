# Full cycle polynomials and extension counts for the E6 inverse groups

## 1. Audit and scope

Use the [finite-field theorem](E6_ALL_FINITE.md) for the split
simply connected group of type E6 with any fixed finite list of
distinct nonzero dominant weights and their trace-normalized
Springer–Cayley maps. These calculations apply on its ordered,
quotient, and Lie targets. For the diagram twist use the stable
list of tagged entries and the Lie target as in §5 of that note.
The exact formulas here concern the **limiting permutation law**.
They also describe the probabilities and bounded expectations
on the good open over \(\mathbb F_q\) up to \(O(q^{-1/2})\)
for the fixed list outside the excluded characteristics.
All extension counts are for a target originally drawn over
\(\mathbb F_q\). Drawing a new target over a larger field would
change the experiment.

I found no gap in the split and tagged probability statements.
The following details are useful for checking the reduction.

* The geometric distribution is the uniform **arithmetic coset**
  of the geometric group for this \(q\). More explicitly, on
  the chosen geometric component of the labeling torsor, the
  labelings of a rational target form a principal homogeneous
  set for the geometric group \(G\). For each such labeling
  \(z\), its Frobenius return \(g\) determined by
  \(\operatorname{Fr}(z)=zg\) belongs to the one specified
  coset. Changing \(z\) there conjugates \(g\) by \(G\). This
  gives precisely the multiplicity \(|G|\) per target when
  summing the twist counts in §2 of the cited proof. Keeping
  the constants is essential here. The finite étale component
  over the required cyclotomic ring has geometrically integral
  generic fiber, which is the input for spreading the geometric
  group. The cover, inverse-set projections and the identities
  for the marking are one fixed finite system. No assertion
  about irreducibility of a representation modulo every prime
  is required.
* Changing the labeling of the points in individual packets by
  translations \(u\mapsto u+t_j\) changes the displacement on
  arrival in \(j\) by \(t_j-\epsilon t_{\sigma^{-1}j}\), in the
  convention of conjugation by these translations. The total
  changes by \((1-\epsilon)\sum_j t_j\). At \(\epsilon=-1\)
  this identifies **any** two total fibers at the same packet
  permutation, since \(2\) is a unit modulo three. The bijection
  need not preserve the original total code. It preserves every
  cycle length, which suffices for the stated independence.
* The ternary reconstruction argument applies to labeled columns
  even with zeros or repeated projective columns. Single
  exchanges determine support after a common pivot choice.
  A chordless bipartite cycle gives exactly two nonzero terms
  in its square determinant. The ratios of corresponding terms
  agree precisely when its vanishing status agrees in the two
  matrices, since the nonzero field elements are \(1,-1\).
  Taking chord splittings and then a spanning forest is valid
  separately on each component, including isolated vertices.
  Thus only independent column signs remain after row changes.
  The test in §6 below also compares the projection dimensions
  with direct reduction under all coordinate signs.

Two consequences are derived below for the split case with
\(q\equiv1\bmod3\). First, all joint probabilities of having
no solutions after a **fixed extension degree** \(r\) detect
exactly the projected total code on the entries satisfying
\(3^{v_3(r)}\mid p_i\), up to coordinate signs. Second, if the
extension degree can depend on the entry, choose \(r_i=p_i\).
Then first powers of shifted counts in mixed products give the
dual support coefficients directly.

## 2. Complete cycle distributions

Let \(p=p_i\) be the packet degree of one entry. For the cycle
lengths of the actual permutation, attach to each cycle of
length \(l\) a formal variable \(x_l\), and take the product over
cycles. Each entry gets its own variables when taking joint
products. Write \([t^p]\) for coefficient extraction. Define
\[
\begin{aligned}
 A_p^*&=[t^p]\exp\sum_{l\ge1} \frac{x_l t^l}{l},\\
 P_p^*&=[t^p]\exp\sum_{l\ge1}
                    \frac{x_l^3+2x_{3l}}{3l}t^l,\\
 Z_p^*&=[t^p]\exp\sum_{l\ge1}
                    \frac{x_l^3-x_{3l}}{3l}t^l,\\
 R_p^*&=[t^p]\exp\left(
            \sum_{l\ {\rm odd}}\frac{x_l x_{2l}}l t^l
           +\sum_{l\ {\rm even}}\frac{x_l^3+2x_{3l}}{3l}t^l
                         \right).
\end{aligned}                                                  \tag{1}
\]
Only terms through \(l=p\) need be used. The exponential identity
follows by counting permutations with cycle multiplicities
\(m_l\), whose proportion is \(\prod_l(l^{m_l}m_l!)^{-1}\).

Singleton entries give \(A_p^*\). For triples with multiplier
\(-1\), drop the total conditions by the conjugation just
checked. Odd packet cycles return an involution with a fixed
letter and a two-cycle in the packet. Even cycles give a
translation uniform in \(\mathbb F_3\). The translations on
the different cycles are independent under the unconstrained
choice. This gives \(R_p^*\).

For triples with multiplier \(+1\), a packet cycle of length
\(l\) contributes \(x_l^3\) for zero return shift and \(x_{3l}\)
otherwise. For unrestricted shifts the return shifts are
independent uniform variables. Weighting by a nontrivial
additive character of the **total** replaces the cycle
average \((x_l^3+2x_{3l})/3\) by \((x_l^3-x_{3l})/3\), since
the total is the sum of the cycle returns. The two nontrivial
Fourier coefficients thus coincide. Conditioning on total
\(b\) gives
\[
                  P_p^*+\beta(b)Z_p^*,\qquad
                    \beta(b)=3[\,b=0\,]-1 .                    \tag{2}
\]
With \(J\) the set of triples and \(B\subset\mathbb F_3^J\) the
total subspace, put
\(c_S=\#\{u\in B^\perp:\operatorname{supp}u=S\}\).
Independence conditional on the totals and character orthogonality
then give the full cycle polynomial on the triple entries
\[
                 \sum_{S\subseteq J} c_S
                      \prod_{i\in S} Z_{p_i}^*
                      \prod_{i\notin S} P_{p_i}^*.              \tag{3}
\]
The second product is over \(J\setminus S\). In particular,
setting \(x_1=x\) and all others to one recovers the fixed-point
formulas, including \(Z_p^*=(x^3-1)^p/(3^p p!)\) in that
specialization.

## 3. Visibility at an extension degree

Write \(N_i(r)\) for the number of inverse points rational
over \(\mathbb F_{q^r}\) for the same base target. A cycle of
length \(l\) contributes \(l\) exactly when \(l\mid r\).
Thus \(x_l=x^{l[\,l\mid r\,]}\) gives the count polynomial.
Assume the multiplier is \(+1\). Under this substitution
\(Z_p^*\) becomes
\[
    Z_{p,r}(x)=[t^p]\exp\sum_{l\in L_r}
                           \frac{(x^{3l}-1)t^l}{3l},
       \qquad L_r=\{l:l\mid r,\ 3l\nmid r\}.
                                                                    \tag{4}
\]
Write \(r=kh\) with \(k=3^{v_3(r)}\), \(3\nmid h\). Then
\(L_r=\{k d:d\mid h\}\). In particular the polynomial vanishes
identically if \(k\nmid p\).

**Even its value at zero is nonzero whenever \(k\mid p\).**
Put \(p=kn\). This value is
\[
     \sum_{\substack{\sum_{d\mid h} d m_d=n\\m_d\ge0}}
        \ \prod_{d\mid h}\frac{(-1)^{m_d}}{(3kd)^{m_d}m_d!}.
\]
The term \(m_1=n\) has strictly least 3-adic valuation. Indeed
all divisors \(d\) are prime to three. Every other term uses
\(s=\sum m_d<n\), with \(\prod m_d!\mid s!\mid n!\). Thus its
denominator has strictly lower 3-adic valuation. There can be
no cancellation of the unique least term.

Allow a separate positive degree \(r_i\) for each entry and put
\[
                 I=\{i\in J:3^{v_3(r_i)}\mid p_i\}.
\]
The entire joint count law for the \(N_i(r_i)\) depends only
on \(B_I=\operatorname{pr}_I B\), by (3)–(4). Conversely, the
probabilities that all entries in a specified subset have zero
count recover \(c_S\) for every \(S\subseteq I\). Indeed use
(3) with count variables set to zero on that subset and one
elsewhere. In the triangular system the new diagonal is the
product of the nonzero \(Z_{p_i,r_i}(0)\). The dual of \(B_I\)
is precisely the part of \(B^\perp\) supported on \(I\), by
extension by zero. The projection dimensions and then \(B_I\)
up to coordinate signs follow as in §4 of
[the finite-field theorem](E6_ALL_FINITE.md). This proves
exactly the claimed scope of recovery. If multiple extension
degrees are recorded on one entry, take the smallest 3-adic
valuation among those degrees. The same statement holds because
substitution of \(x_l=\prod_{r:\,l\mid r}x_r^l\) in (1) leaves
only multiples of this smallest 3-power in its Fourier exponent.
Recovery uses one degree attaining that minimum.

## 4. The first detectable factorial moments

In the visible case define \(j(p,r)\) as the least length of
an ordered list of elements of \(L_r\) summing to \(p\), with
repetitions allowed. Such a list exists by using copies of \(k\).
All derivatives of (4) at 1 below order \(j(p,r)\) vanish.
The derivative of that order equals the **number** of such
ordered lists of minimum length. In fact each factor
\((x^{3l}-1)/(3l)\) starts with \(x-1\). The exponential
coefficient \(1/j!\) cancels the derivative factor \(j!\).
For invisible entries all these derivatives vanish. Thus the
minimal factorial moment order capable of distinguishing the
two conditional laws in (2) can fall from \(p\) at \(r=1\)
to just one at \(r=p\).

Let \(\tau(a)\) be the number of positive divisors for a
positive integer \(a\), zero for nonintegers. For entry \(i\)
choose \(r_i=p_i\) and define
\[
                       m_i=\tau(p_i)+2\tau(p_i/3).
\]
The first derivative of \(P_{p_i}^*\) under the count
substitution at \(x=1\) is \(m_i\). Indeed differentiating
its exponential gives the sum over \(l\le p_i\) of
\([l\mid p_i]+2[3l\mid p_i]\), since the exponential at 1
is \(1/(1-t)\). The derivative of \(Z_{p_i,p_i}\) equals
one, from the single summand \(l=p_i\). Consequently
\[
     \boxed{\displaystyle
        \mathbb E_{\rm model}
            \prod_{i\in S}\big(N_i(p_i)-m_i\big)=c_S
                    \qquad(S\subseteq J).}                    \tag{5}
\]
The centering is by the unrestricted-shift mean. It may differ
from the actual marginal mean when the code forces zero in
a coordinate. The equality follows immediately by taking
conditional means \(\beta(b_i)\) in (2), and then averaging
over \(B\). For example a pair of dual entries with individually
unrestricted totals has this mixed expectation equal to two.
For independent unrestricted totals it is zero.

Using only ordinary cycle counts, if \(L_i\) indicates that
the permutation has a single \(3p_i\)-cycle, an equivalent
identity is
\[
                  \mathbb E_{\rm model}\prod_{i\in S}
                                 (2-3p_i L_i)=c_S .
\]
This follows from \(\Pr(L_i=1\mid b_i)=[b_i\ne0]/p_i\).
Neither identity implies efficient sampling. The weighted
events can have large variance and (5) uses large extension
degrees.

## 5. Tag exchange and the diagram multiplier

The simultaneous choices of lifts in
[the diagram descent proof](OUTER_E6_MONODROMY.md) are compatible
with the [all-weight product formula](E6_ALL_ARITHMETIC.md),
§2. The only data needed there are the Weyl-equivariant integral
cocharacter orders, oriented equations, and the zero sum of
the cocharacters. These hold at chamber walls as well. The
sign change in the target lifts to a sign in each cube root
and cancels in the product by the zero sum. The inner twist
acts by conjugation on a marking and contributes no additional
action on the centralizing torus once that marking is fixed.

Take the diagram sign \(-1\) and the cyclotomic sign
\(\epsilon=q\bmod3\), represented by \(1,-1\). For a dual pair
of triple entries \(i,i^*\), the displacement totals in destination
order are \(b_i,-b_i\), and the multiplier is
\(\mu=-\epsilon\). Write \(g\) for the Frobenius map from tag
\(i\) to tag \(i^*\) and \(f\) for the return map. Then \(fg\)
has multiplier one and total
\[
                        b_i+\mu(-b_i)=(1+\epsilon)b_i.
\]
It is uniform on **all** permutation and shift words with this
total. Indeed conditional on the first map, composition is a
bijection from the allowed second maps to that fiber. The other
tag has the conjugate action \(gf\). Every cycle on the first
tag for \(fg\) gives one cycle of twice that length on the
tagged union for the original Frobenius. This proves the
paired law without assuming independent second powers on the
two tags. A pair of singleton entries uses the same argument
for ordinary uniform permutations with no total restriction.

Self-dual entries have total zero. For the tagged pairs choose
one representative per pair of triple entries, and project the
total code onto these representatives. Since the omitted
coordinates were zero or the negatives of specified coordinates,
this loses no information.

* For \(\epsilon=-1\), all paired second-power totals vanish.
  The cycle laws, including the tagged counts at every extension,
  are independent of the original total space.
* For \(\epsilon=1\), the paired second-power totals are the
  negatives of the chosen coordinates. Apply §§2–4 to this
  projection, replacing the paired cycle lengths by their
  doubles. Counts on a single tag at extension \(2r\) are exactly
  the counts for \(fg\) at \(r\). Counts on the tagged pair are
  twice those counts and odd extension degrees give zero.
  Thus (5) applies using one tag at extension \(2p_i\), or
  half the corresponding tagged-pair count. The compressed
  code is recovered up to pairwise choices of cyclic sign.

The statements concern cycle and count statistics. They do
not identify descent of an individual unpaired label.

## 6. Exact checks and limits

Run the [independent Python checker](tools/check_e6_all_finite_review.py)
from the borel directory.

~~~sh
python -B tools/check_e6_all_finite_review.py
~~~

* Directly applying all affine words on the \(3p\) geometric
  letters for both multipliers and \(1\le p\le6\) checks
  1,112,334 words. It compares every conditional cycle histogram
  against the recurrence obtained from (1) by exposing a first
  packet cycle. It also tests the fixed-point and mean formulas.
* Enumerating all paired words of opposite total for
  \(1\le p\le3\) tests 17,718 tagged actions. It checks every
  second-power word and its frequency, the multiplier ordering,
  and the full doubling of cycle lengths.
* The exact visibility, zero-count contrast, and first factorial
  derivative tests cover 1,620 pairs \(p\le18,\ r\le90\).
* For all 2,912 ternary row spaces of lengths one through five,
  the checker compares all projection ranks against coordinate
  sign reduction, obtaining 495 labeled sign classes. It computes
  the dual support counts directly and recovers them independently
  from no-solution probabilities on every subset. Inclusion-exclusion
  for full cycles and the shifted first moments are tested as well.

The small packet sizes are exhaustive controls for the permutation
model. They are not a finite-field computation of any E6 monodromy
group. The spread and point-count estimate use the inputs cited
in [the finite-field theorem](E6_ALL_FINITE.md). The cycle,
visibility and moment formulas are project deductions.
