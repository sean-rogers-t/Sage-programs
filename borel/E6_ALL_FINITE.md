# What counts of rational E6 inverses can detect

## 1. The inverse questions over finite fields

Fix **any** list of distinct nonzero dominant weights in E6.
Use integral models of their characteristic-zero irreducible
representations and the trace-normalized Springer–Cayley maps.
Start with the split simply connected group. For entry \(i\) write
\(p_i\) for the degree on the effective torus of lattice
\(Q+\mathbb Z\lambda_i\). A packet is its fiber of lifts to
the torus of weight lattice \(P\). Let \(J\) index the triple
entries, equivalently the weights in \(Q\). Write
\(B\subset\mathbb F_3^J\) for the subspace of allowed total
rotations in the [classification](E6_ALL_CLASSIFICATION.md).

We vary a target over \(\mathbb F_q\), away from finitely many
characteristics depending on the fixed list. Use any of

* the ordered Cartan for the torus equations,
* the simultaneous Weyl quotient for inverse orbits,
* the Lie algebra for actual group inverses.

Work on a common dense good open where the actual generic number
of geometric points occurs and the inverse sets are étale.
The results for probabilities of events also hold when sampling
the whole target, allowing any treatment of the excluded points.
Those have probability \(O(q^{-1})\). Unbounded statistics on
exceptional fibers need not obey the good-open moment formulas.

**Theorem (project deduction).** Up to error \(O(q^{-1/2})\)
in any probability the joint Frobenius permutations are given
by the following model for cycle types. The implied constant
may depend on the list.

1. Draw the packet permutations independently and uniformly in
   their symmetric groups \(S_{p_i}\). At a singleton entry
   these are already the actual permutations.
2. Draw \(b\) uniformly from \(B\). Given \(b\), independently
   assign uniform shifts \(a_{ij}\in\mathbb F_3\) subject only
   to \(\sum_{j=1}^{p_i}a_{ij}=b_i\) in each triple entry.
   On a move to packet \(j\) apply
   \(u\mapsto\epsilon u+a_{ij}\) to the position in the packet,
   where \(\epsilon=q\bmod 3\in\{1,-1\}\).
3. On the quotient and Lie targets the Weyl return, recorded up
   to conjugacy, has the law of an independent uniform element
   of \(W\).

There is an exact distinction between the **limiting laws**.

* For \(q\equiv1\bmod3\), even the list of joint densities for
  which specified entries have **no rational inverse** determines
  \(B\), up to independent reversals of the cyclic numbering of
  the entries. Joint single-cycle densities give another test.
* For \(q\equiv2\bmod3\) the **entire joint cycle type** is
  independent of \(B\). This includes the counts over all
  extensions of the same base targets. In particular the numbers
  of rational inverses of the different entries become independent.

Section 5 gives the corresponding rule for outer E6. The error
term and excluded characteristics are for a fixed list. We do not
claim uniform reduction as the highest weights grow with \(q\).

## 2. Passing from characteristic zero to Frobenius

Use the [split arithmetic theorem](E6_ALL_ARITHMETIC.md), §§1–2.
The only extra constant is the cube root of unity action when
there are triples. Take a common affine open over \(\mathbb Q\)
with its finite étale arithmetic labeling cover and all the
inverse and marking projections. One may take the normal
closure and the connected component of the labeling space
corresponding to its actual permutation action. Spread this
finite system of equations, projections, actions and torsor
isomorphisms over a localization of the integers. The
identifications with the **full inverse schemes** on the
open also spread, by finite presentation. Invert the trace
denominators and all required primes. Over the ring with any
required cube roots adjoined each geometric component stays
geometrically integral in every remaining fiber after deleting
finitely many more primes. For irreducibility see
[Stacks, §37.27](https://stacks.math.columbia.edu/tag/0553).
Smoothness here follows from the étale charts. The permutation
of these components by Frobenius is the indicated action
on constants. Thus the same geometric group acts and the
arithmetic Frobenius coset is exactly the one in §1.

For precision, the finite-field input is the twist argument of
[Meagher, Theorem 1.1 and §2](https://doi.org/10.1017/S0004972718000448)
with the following component version when constants intervene.
Let \(G\) be the geometric group including any marking. Choose
one geometric component of the torsor and an element \(g\)
in the arithmetic coset carrying it to the Frobenius component,
with the convention that the torsor action is on the right.
The fixed points of \(\operatorname{Fr}_q(-)g^{-1}\) on this
component are points of its descended twist. This descent is
effective, for example by affine descent over a finite constant
extension trivializing the permutation. Each twist is geometrically
integral of the dimension \(n\) of the base. Lang–Weil gives
\(q^n+O(q^{n-1/2})\) such points. Bounded presentation for the
twists follows by choosing an embedding with coordinate functions
closed under the finite group, so the twisted ambient linear
space descends and the geometric degrees are unchanged. For an
event invariant under conjugation by \(G\), sum over the coset
elements giving that event. Each suitable base point is counted
exactly \(|G|\) times, once for every labeling on the chosen
component. This gives the asserted probability law, including
the direct Weyl factor. This argument does not infer a
characteristic-zero group from a few residue fibers.

## 3. Exact calculation of the limiting probabilities

Use \(A_p(z)=\sum_{k=0}^p(z-1)^k/k!\). For a uniform permutation
on \(p\) letters this is the probability generating polynomial
of its number of fixed letters. Indeed its expected number of
fixed \(k\)-subsets **pointwise** is \(1/k!\).

Write \(N_i\) for the number of rational inverse points. The
following generating polynomials are exact for the model and
hence give the limits on the good open. Singleton entries have
independent factors \(A_{p_i}(x_i)\) throughout.

**When \(\epsilon=-1\).** Each fixed packet contains exactly
one fixed point. Thus \(N_i\) has polynomial \(A_{p_i}(x_i)\)
for triples as well. For the stronger assertion about cycles,
changing origins independently by translations of the packets
conjugates the affine permutation. Its total in each entry
changes by \(\pm2\) times the sum of these translations. For
any fixed packet permutation this gives a bijection between
any two prescribed total fibers, preserving cycle type.
Thus we may drop all total conditions when computing the law.
For a packet cycle of length \(l\), the return map has linear
part \((-1)^l\). An odd cycle lifts to cycles of lengths
\(l,2l\). An even cycle lifts to three \(l\)-cycles with
probability \(1/3\) and a single \(3l\)-cycle otherwise.
These choices are independent because the unconstrained
shifts on different cycles are independent.

**When \(\epsilon=1\).** In a triple entry put
\[
        z_i=(x_i^3-1)/3,\qquad
        P_i=\sum_{k=0}^{p_i} z_i^k/k!,\qquad
        Z_i=z_i^{p_i}/p_i! .
\]
Given \(b\), the factor for \(N_i\) is
\[
                         P_i+(3[\,b_i=0\,]-1)Z_i .
\]
Indeed any proper selection of \(k\) packets is fixed pointwise
on all its lifts with probability \((p_i-k)!/(3^k p_i!)\).
For the full selection, fixing all shifts at zero requires
\(b_i=0\), in which case the conditional probability of those
shifts is \(3^{1-p_i}\). Expand by the subsets contributing
\(x_i^3-1\) to get the formula. In particular, any joint
factorial moments of the numbers \(N_i/3\) of fixed triples
of orders **strictly below** \(p_i\) in each entry are
independent of the total space.

For \(S\subseteq J\), define
\(c_S=\#\{u\in B^\perp:\operatorname{supp}u=S\}\).
The generating polynomial on the triple entries is exactly
\[
 \boxed{\displaystyle
        \sum_{S\subseteq J} c_S
             \prod_{i\in S} Z_i\prod_{j\in J\setminus S}P_j .}    \tag{1}
\]
To see this, average the product of the conditional factors.
With \(\zeta\) a primitive cube root,
\(3[b_i=0]-1=\zeta^{b_i}+\zeta^{-b_i}\).
Orthogonality on \(B\) gives precisely the coefficient \(c_S\).

For example, two distinct dual entries with individually
unrestricted totals have \(B=\langle(1,-1)\rangle\) for this
pair. Their polynomial is \(P_1P_2+2Z_1Z_2\). Independent
totals would give just \(P_1P_2\). The difference between
their two joint no-solution probabilities has absolute value
\(2/(3^{p_1+p_2}p_1!p_2!)\). This explains the poor numerical
sensitivity of this test even at moderate degrees.

## 4. What can be recovered

For each subset \(U\subseteq J\), evaluate (1) with \(x_i=0\)
on \(U\) and 1 elsewhere. This is the no-solution probability
for \(U\), with no condition on its complement. Only \(S\subseteq U\)
survive and the coefficient of \(c_U\) is nonzero. Increasing
subset size therefore recovers all \(c_S\). For the projection
\(B_U\) onto the coordinates of \(U\),
\[
                  \sum_{S\subseteq U} c_S
                       =3^{|U|-\dim B_U}.                        \tag{2}
\]

There is a second formula with larger differences in probability.
For \(\epsilon=1\), let \(a_U\) be the limiting probability that
each entry of \(U\) has one Frobenius cycle of the **full** length
\(3p_i\). One needs one packet cycle in each, and the shift on
return is its total. Thus
\[
      a_U\prod_{i\in U} p_i
                =\Pr_{b\in B}(b_i\ne0\ \text{for all }i\in U),
      \qquad
      3^{-\dim B_U}=\sum_{S\subseteq U}(-1)^{|S|}
                            a_S\prod_{i\in S}p_i .               \tag{3}
\]
In particular the two dual entries above have joint full-cycle
probability \(2/(3p_1p_2)\), compared with \(4/(9p_1p_2)\)
for two entries with independent unrestricted totals.

These dimensions are the rank function of the labeled columns
of any generator matrix for \(B\). The remaining input is
**uniqueness of ternary matroid representation**, due to
Brylawski and Lucas, see [Oxley, Corollary 14.6.1](https://www.math.ens.psl.eu/~benoist/refs/Oxley.pdf#page=563).
Here is the short argument in this situation. Choose a common
basis of columns and put both matrices in the form \([I\mid A]\).
Which entries of \(A\) are zero is determined by single basis
exchanges. In the bipartite support graph of the remaining
entries compare corresponding nonzero entries by their ratios
\(\pm1\). On an induced cycle the square minor on its vertices
has exactly two nonzero determinant terms. Over \(\mathbb F_3\)
whether the minor vanishes distinguishes their two possible
relative signs. This vanishing is known by exchanging the
corresponding basis columns. Therefore the product of the ratios
around the cycle is one. Splitting cycles at chords proves the
same for every cycle. Propagating signs on a spanning forest
now gives row and column signs explaining all ratios. Absorb
row signs into the basis columns as well. The row spaces then
differ only by coordinate signs, as claimed. Conversely these
changes conjugate the actions by reversing the cyclic numbering
entry by entry. No permutation-cycle statistic can distinguish
them. The reconstruction is exact for limiting probabilities,
without a claim of an efficient sampling procedure.

## 5. Outer forms

For an arbitrary characteristic-zero form use a list stable
under its diagram action and descend the **tagged union**.
The [diagram descent proof](OUTER_E6_MONODROMY.md) applies to
all such weights. Its only strict-weight inputs are the split
geometric theorem and the rational oriented product formula,
now available without strictness. In detail write \(\delta=\pm1\)
for diagram action, \(\epsilon=\pm1\) for cyclotomic action.
On the marked lattice the transport is \(\delta w\), \(w\in W\).
Opposition sends a label to its dual. Its product orders are
opposite since inversion in the source negates the target for
the dual and the sum of the order cocharacters vanishes.
Choose the lift of each product using common cube roots of
oriented hyperplane forms as in the cited proof. The extra
minus sign on a linear form has a rational cube root \(-1\),
and these signs cancel by that same zero sum. Thus the
displacement totals still lie in \(B\) and the common linear
part is \(\epsilon\delta\). After stripping the geometric
action only the label permutation and this common multiplier
remain. This proves the same semidirect product with the image
of these two actions, including the case when they detect a
single quadratic field.

For the diagram-twisted finite-field Lie problem take
\(\delta=-1\) in this rule. To justify the estimate one may
spread a pinned diagram involution together with the split
maps and twist the tagged family over \(\mathbb F_{q^2}/\mathbb F_q\).
On the geometric labeling component the same twist count of
§2 applies with diagram transport composed with Frobenius.
The rational product computation is unchanged at the remaining
primes since it uses identities in the spread function fields.
For self-dual labels use zero total and multiplier \(-\epsilon\).
Non-self-dual pairs have no fixed **tagged** inverse over
\(\mathbb F_q\). On one entry of a dual pair the second
Frobenius power has uniform packet permutation. At a triple
entry its total is \((1+\epsilon)b_i\), because the other
entry has total \(-b_i\). Given the totals these second-power
shifts are uniform subject to the stated sum, by composing
two independent uniform conditional assignments. Thus
\(\epsilon=-1\) forces zero second-power total even when
the geometric projection was unrestricted. For either sign
the description keeps both the label action and the action
on points within each packet. It makes no assumption that
a single unpaired non-self-dual representation descends.

The geometric inverse classifications in these applications
are internal project results. The fixed-point and reconstruction
formulas are deductions combining them with the cited published
counting and representation facts. No priority claim is made.
