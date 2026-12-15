# Joint monodromy for strictly dominant weights and even-label intervals in type A

## Theorem

Use \(G=\mathrm{SL}_n(\mathbb C)\), \(n\ge5\), with the
[trace projection](https://arxiv.org/pdf/math/0109066)
normalized to have derivative the identity, so that in
ordinary diagonal coordinates the restriction is
\(c_\lambda^{-1}D_{\log}\chi_\lambda\) by the
[weight formula](https://arxiv.org/pdf/1701.01538).
Take any finite list of irreducibles with either

* all Dynkin labels positive, or
* a consecutive interval of at least two positive Dynkin
  labels, each even, and all other labels zero.

There is no bound on the lengths of the zero strings at
the ends. Lists mixing the two families are allowed.

**Project theorem.** The joint answer of
[the strict theorem, §1](A_STRICT_SECOND_GUIDE.md)
holds unchanged. In particular on a common general target,
after repetitions and duals of even central order are
identified, the packet action is the direct product
of the full symmetric groups. On the simply connected
inverse points take the full preimage of the simultaneous
deck totals. The statement applies over the ordered
Cartan, common Weyl quotient and Lie algebra, with the
base choice in the indicated total test.

Explicitly let \(g_\lambda=\gcd(n,\sum i d_i)\),
\(q_\lambda=n/g_\lambda\) and \(z=e^{2\pi\mathrm i/n}I\).
A new wall entry has only central translations
\(D_\lambda=\langle z^{q_\lambda}\rangle\) of order
\(g_\lambda\). Even labels imply that a self-dual
wall entry has \(q_\lambda=1\). Its \(p_\lambda\)
packets are the individual effective inverses with
character lattice \(Q+\mathbb Z\lambda\), where
\(Q\) is the root lattice. The actual torus has
character lattice \(P\), the weight lattice.
For these entries add the translation column
\[
   \operatorname{ord}_L
    \left(\prod_{t\in F_{\lambda,\mathrm{eff}}^{-1}(h)}
                 x_3(t)^{g_\lambda}\right)
                    \pmod{g_\lambda}
\]
to the ordered divisor rows of the strict theorem.
Use zero in the extra reflection row. Preserve
the common row index to compute correlations. The
answer on the full inverse set is the subgroup of
the product of \(D_\lambda^{p_\lambda}\rtimes S_{p_\lambda}\)
with joint total in this row span. As before project
for intermediate central levels. The formula is a
finite computation in the labels and allows joint
relations among translations.

## 1. Proof on packets

The simple-vertex condition means the lowering roots
are a basis of \(Q\). A tail of \(b-1\) zero labels
adds the successive extensions of the first active
root into the tail. Each additional letter is thus
a root, and the triangular change of basis preserves
the root lattice. The two ends attach to different
active positions by the length hypothesis.

1. The [complex edge argument](A_WALL_COMPLEX.md) and
   [real edge argument](A_WALL_EVEN_DETERMINANT.md)
   prove irreducibility and generic reducedness of the
   log Jacobian. The [independent review](A_WALL_REAL_REVIEW.md)
   checks the local matrix, the restrictions to the
   degenerate eigenvalue cases and the orbital transfer.
   This gives double transitivity. The use of a
   transposition in the orbital argument by itself
   only shows that this exchange preserves all pair
   relations.
2. The [second local permutation construction](A_WALL_SIZE.md)
   supplies large independent symmetric actions on
   selected disjoint subsets. The number of them
   contains an exponential factor \(k^{b-1}\) from the
   angular inverse of a complete homogeneous polynomial,
   with \(k\) the adjacent even positive label.
   The [dimension tests](A_WALL_CONFIGURATION.md),
   using the finite doubly transitive classification,
   force alternating containment. The second construction
   is useful precisely when a long tail makes the
   ordinary vertex test weak.
3. The [real face proof](A_WALL_EVEN_SIGNS.md) makes
   the nonconical inertia odd. Real nonvanishing suffices
   to compare even inputs by marking in height order.
   For the comparison with a strict input of arbitrary
   parity, instead mark the strict one even when its
   height is lower. This requires the rational-gradient
   fiber estimate and the confluent column comparison.
   Consequently the nonconical branch divisors are
   distinct throughout the retained list.

## 2. Lifts and the simultaneous conclusion

Each wall entry has at least seven packets. Indeed in
the long and short tail estimates and the finite range
in the second construction at least one of the available
configurations has at least that many points. For
the [alternating lift](ALTERNATING_DECK_LIFTS.md),
ordinary meridians about conical divisors have a fixed
sheet near zero by the inverse at the identity. The
nonconical meridian also has a fixed sheet, since on
the vertex chart the polynomial of degree \(qH\ge r\)
has a single double root and otherwise simple roots
at a general finite nonzero collision. These simple
roots persist at the perturbed actual fold. This
is the same implicit lifting used to realize the
vertex actions. Thus generators fixing a sheet exist
on the actual torus, including central lifts.
The cited lift result gives all zero-total shifts
and all even permutations independently on each entry.

For any entry a private nonconical meridian therefore
acts with odd permutation and zero total. The other
entries are unramified and finite over its general
point by §1 and the
[escape theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The [supported commutator proof](A_STRICT_CHANGE_GLOBAL.md)
now gives the whole kernel of the total map in that
entry alone, so these kernels occur simultaneously.

The total calculation on the new entries is direct.
Choose a lift for each effective point and multiply
their third ordinary diagonal coordinates. This product
has \(g_\lambda\)-th power the indicated norm. Translation
by \(z^{q_\lambda}\) multiplies a single coordinate by
the positive primitive \(g_\lambda\)-th root of unity.
Thus the divisor orders detect the translation total.
At the reflection \(h_1=h_2\) the third coordinate is
fixed, and any escaping valuation has support only
on the first two letters by the escape theorem. Hence
the norm is a unit there and the reflection half-loop
adds zero. Use the remaining columns and the
[one-letter calculation](A_STRICT_LIFTS.md) for strict
entries. The pullback to the Lie algebra preserves the
group by the geometric integrality of the generic orbit.

## 3. Independent check of the numerical proof

For the large-rank argument, the two height bounds have
different origins. Concavity of the partial sums gives
\(U\ge b v(j-1)/j\) from the chord through zero and
the last active endpoint. In the other range subtract
the quadratic \(h(s-1-h)\) from the sequence of active
partial sums, indexed by \(0\le h<s\). The second
differences remain nonpositive by the lower label
bound two, giving the improvement
\(\sum h(s-1-h)=\binom{s}{3}\). The inequality
\(\log_2 n\le n/5\) is strict at \(24\) and improves
thereafter. These give the bounds of §6 of the second
construction, including the endpoints \(b=n/3\) and
\(\min(u,v)=1\).

The small-rank result was recomputed using a different
cutoff and different indexing in
[the width checker](tools/check_a_wall_width.py).
Use §7 of that construction for \(c_i,c_*,z_*\).
For a given total width \(W=\sum d_i\) bound \(nH\)
from below by
\[
 A_{\min}=2\sum c_i+c_*(W-2s),\qquad
          t=(r-1)A_{\min}/(rn z_*) .
\]
The vertex dimension test works uniformly above the first
even \(W\) at which all the following hold.
\[
 \begin{gathered}
 n\ge14\quad\text{or}\quad A_{\min}\ge56n,\qquad
              (r-1)c_*W\ge 2r^2 n z_*,\\
              64n r!\,W^r<7\cdot2^{\lfloor t\rfloor}.
 \end{gathered}
\]
Indeed the power in the vertex test is at least
\(\lfloor t\rfloor\), and \(2^t/W^r\) increases from
that threshold by the derivative. Rounding the real
exponent down costs a factor at most two, covered by
the factor \(64\) in place of \(32\).

Below that cutoff enumerate by choosing the distinct
positive parts of the partition from the positive even
integers strictly below \(W\). The largest part repeats
\(a\) times and the zero part \(b\) times. All other
parts are simple. There is no reversal pruning at
\(a=b\). The two bounds from the box and translated
simplex alone on these 198,842 partition choices recover
precisely the four final
configurations of the original calculation. These
counts verify a finite inequality used in the proof.
They are not computations of individual monodromy
groups.

## Limits

This does not prove that the complex fold count on
packets is one. For arbitrary parities see the
[later interval theorem](A_WALL_INTERVAL_GUIDE.md)
with its precise limits on packet signs. All audits are
internal, with no claim of priority or external review.
