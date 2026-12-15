# Monodromy on a consecutive interval of type A labels

## Theorem

Use complex \(\mathrm{SL}_n,\ n\ge5\), with diagonal torus
and ordinary numbering of \(A_{n-1}\). Fix \(n\) and use a
finite list of nonzero irreducibles. For each one require
that the support of the Dynkin labels \(d_i\) be
**a consecutive interval of length at least two**.
Allow arbitrary tails of zeros on both ends, including
empty tails. The full interval is the strictly dominant
case. For instance the hypothesis includes
\((0,3,1,8,0,0)\), but excludes \((0,3,0,8,0,0)\)
and a single supported node.

Use the trace-normalized Springer–Cayley map to the Lie
algebra, and the same general target for the whole list.
The published trace construction
[Kostant and Michor, §2.1](https://arxiv.org/pdf/math/0109066)
and weight formula [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538)
give on the ordered Cartan
\[
   F_\lambda(t)=c_\lambda^{-1}
        \sum_\nu m_\lambda(\nu)t^\nu\nu,\qquad
                        dF_\lambda(1)=I .
\]
We consider the geometric monodromy of their simultaneous
generic inverses. The following statements are project
deductions.

**A. All such lists.** After repetitions and the even-order
dual identifications, the joint group contains the product
of alternating groups on packets. On actual inverse points
it contains their lifts with **every** set of deck shifts of
trivial total in each member. The exact group on all three
bases is the preimage of an explicitly computable subgroup
of the simultaneous signs and totals. Use the single
diagonal letter prescription below. This is a terminating
decision even for unrestricted labels on the interval.
Within this decision **any entry with at most three odd
labels has a free sign**. Omit its sign even when computing
alongside entries for which the sign test is still needed.
Retain its deck total.

**B. Independent full symmetric groups.** Suppose each
entry is strict or has at most three odd Dynkin labels.
For \(n=5,6\) drop this additional condition. Then the
joint group on packets is the product of the **full
symmetric groups**. On actual inverse points one may
omit every sign column and keep just the joint deck
totals. In particular this covers all two-node and
three-node intervals with arbitrary positive labels,
simultaneously with the strictly dominant entries.

Results A and B apply on the ordered Cartan, on the common
Weyl quotient and over the Lie algebra. They do not assert
that a general complex branch value has only one fold
modulo deck. Part A alone does not assert universal oddness.

## 1. Explicit answer on inverse points

Use
\[
  z=\exp(2\pi \mathrm i/n)I,\qquad
  g=\gcd(n,\sum i d_i),\qquad q=n/g,\qquad
  C=\langle z^q\rangle .
\]
The simply connected character lattice is \(P\) and the
effective lattice is \(M=Q+\mathbb Z\lambda\), with
\(Q\) the root lattice. Use \(D=C\) unless the weight
is self-dual and \(q=2\). In that case adjoin
\(j(t)=z/t\) inverting \(C\). A packet is one free
\(D\)-orbit in the general inverse on the simply connected
torus, and \(p=\deg F_\lambda/|D|\) is the number of packets.
Identify the dual when \(q\) is even using
\(t\mapsto z^{q/2}/t\). The central character at this
power is minus one because \((\sum i d_i)/g\) is prime
to \(q\). Keep distinct duals of odd order separate.

Choose origins in the packets. In
\[
         \prod_\lambda \left(D_\lambda^{p_\lambda}
                            \rtimes S_{p_\lambda}\right)
\]
where the semidirect product is taken separately in each
factor, record the sign of the packet permutation and the
product of shifts after abelianizing \(D_\lambda\).
Use [the one-letter theorem](A_STRICT_LIFTS.md), including
the sign columns for A. Here is the full prescription to
avoid any reliance on a choice of lift conventions.

For each input compute the multiplication polynomial of
\(x_3^g\), the third ordinary diagonal letter to this power,
on the general effective inverse. Clear denominators and
make the polynomial primitive over the target, with
leading coefficient \(A\) and constant coefficient \(D_0\).
In this paragraph \(A\) is a polynomial. Write
\[
 P(Z)=A\prod_{t\in F_{\rm eff}^{-1}(h)}(Z-x_3(t)^g),\qquad
 P(Z)/A=
 \begin{cases}
    R(Z)&D=C,\\
    Z^p R(Z-Z^{-1})&D\ne C.
 \end{cases}
\]
Count the degree of \(P\) on this effective inverse before
dividing by two in the paired case. The orders in the
following table are of rational functions in \(h\).
Take a common row for every irreducible affine divisor \(L\)
of the ordered target, using zero where appropriate.
For the quotient and Lie answers add the last column
as **one joint row**, using \(H=(h_1=h_2)\).

| Coordinate | Ordered row | Additional row |
| --- | --- | --- |
| Packet sign | \(\operatorname{ord}_L\operatorname{disc}R\bmod2\) | \(\tfrac12\operatorname{ord}_H\operatorname{disc}R\bmod2\) |
| Unpaired translation | \(\operatorname{ord}_L(D_0/A)\bmod g\) | \(0\) |
| Paired translation for even \(g\) | \(\operatorname{ord}_L A\bmod2\) | \(\tfrac12\operatorname{ord}_H P(-\mathrm i)\bmod2\) |
| Paired inversion | \(0\) | \(0\) |

Use \(z^q\) as translation generator and assign translation
zero to \(j\). Omit the paired translation if \(g\) is odd.
Divide in integers before reduction. Take the full preimage
of the span of these rows. In B drop the first row of the
table entirely and use arbitrary packet permutations. In
A one may drop its entries for inputs with at most three
odd labels on the same principle. For any intermediate
central form to which the representation
descends, project this answer. The joint rows matter even
if every individual column is easily understood.

## 2. Proof of A

For the strict entries see [the strict guide](A_STRICT_SECOND_GUIDE.md).
Here is the proof for the walls and their joint use.

1. The lowering roots at the highest vertex form a basis
   of the root lattice. Each zero string extends its
   adjacent active root along the string, giving one new
   lowering letter per inactive node. The two ends attach
   to different active nodes. The normalized character
   has initial part one plus the sum of these letters,
   and the coefficients of the vertex in this root
   basis are positive. See [the vertex setup](A_WALL_COMPLEX.md).
2. The log Hessian determinant on the torus is a single
   reduced irreducible divisor up to units. For the
   global obstruction to an extra component use
   [the genus estimate](A_WALL_ADJUNCTION.md).
   The [edge proof including §8](A_WALL_COMPLEX.md)
   leaves only powers of \(1+x\) after the simple vertex
   factor. Use [the even center proof](A_WALL_MIXED_CENTER.md)
   with the [full even pencil](A_WALL_EVEN_DETERMINANT.md)
   to remove those powers at every even active node,
   allowing both parities at the neighbors.
   [The odd center proof](A_WALL_ODD.md) propagates
   zero between neighbors and handles intervals of
   only odd labels, including two adjacent nodes with
   tails at both ends. Thus every edge degree of the
   residual orbit polytope vanishes. It is a point.
   This argument includes multiplicities.
3. The vertex provides a nonconical fold. The
   [orbital argument](A_WALL_REAL_REVIEW.md), §4, now
   gives double transitivity. When effective inversion
   pairs occur the rank is odd and the proof uses the
   invariant log forms one below top degree. The
   exchange extracted by taking residues at the fold
   preserves pair relations. On its own this gives no
   odd element in monodromy.
4. For the actual local permutations use
   [the vertex and second block](A_WALL_SIZE.md) and
   [the arbitrary-label extension](A_WALL_SIZE_MORE.md).
   A large terminal multiplicity is useful here. With
   last positive label \(k\ge2\) and \(b\) equal terminal
   slots, the angular inverse gives \(k^{b-1}\) choices.
   At \(k=1\) this count is only one. Including another
   active letter gives a hook Schur polynomial with
   exponentially many separated angular choices.
   Each choice supplies symmetric permutations on a set
   of selected points, independently of other selected
   sets. The [dimension bounds](A_WALL_CONFIGURATION.md)
   and the finite doubly transitive classification cited
   there give alternating containment. Details of the
   independent finite check appear below.
5. There are at least seven packets. Indeed the configurations
   used for the alternating tests all have at least seven
   selected points, including the direct degree-170 case.
   A conical meridian has an unramified lift near zero
   by the identity section. The nonconical meridian
   also fixes a sheet. In the vertex chart the polynomial
   at a general selected nonzero critical value has a
   double root and otherwise simple roots. Its degree
   is the sum of the positive integral exponents \(q a_i\)
   in that chart, at least \(n-1\). Any other simple
   root persists near the perturbed actual fold. These
   lifts also work after the central isogeny. Thus the
   [alternating lift lemma](ALTERNATING_DECK_LIFTS.md)
   applies with generators fixing some sheet each,
   since [escape is conical](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
6. To apply the simultaneous part of that lemma use the
   [rational comparison](JOINT_MONODROMY_RIGIDITY.md).
   The connected weight condition holds here. Indeed
   the Weyl orbit of the vertex spans the sum-zero
   representation. If the nonzero weight configuration
   split as a nontrivial direct sum, its indecomposable
   spans would be permuted transitively by \(S_n\) by
   irreducibility. A transposition swapping two of them
   has negative eigenspace of dimension at least their
   common dimension. Thus they would have to be lines.
   The resulting action on \(n-1\) lines kills \(A_n\)
   by simplicity and the order bound, so \(A_n\) acts
   trivially on each line by perfectness. This is
   impossible. If no transposition moves the spans,
   irreducibility already gives a contradiction.
   Thus the individual lower groups occur independently.
7. The one-letter calculation uses only this lower bound,
   the deck action, symmetric coordinates and the escape
   and transfer theorems. In particular, with \(p\ge7\)
   the alternating action with independent compensating
   shifts is enough to prove separation by \(x_3^g\)
   on the effective inverse. Equality across packets
   would imply constancy on the fiber. All conjugate
   letters would then be obtainable by solvable radicals,
   contradicting the alternating lower bound. In the
   paired case apply this argument to \(x_3^g-x_3^{-g}\)
   and use distinctness within a general pair separately.
   The ordered rows and the reflection fixing the third
   letter are therefore exactly those of §1, including
   when \(q=2\) on a genuine wall. On the regular
   semisimple locus every inverse commutes with its
   target by equivariance. The Lie problem is pulled
   back from the common quotient with geometrically
   integral generic orbit, so no group shrinks there.

## 3. Proof of B

Use [the three-odd-label theorem](A_WALL_THREE.md).
Its proof goes through the [rank bound](A_WALL_RANK_TWO.md),
[cubic test](A_WALL_CUBIC.md), [exponent exchanges](A_WALL_TRANSFER.md)
and [exterior proof](A_WALL_EXTERIOR.md). The
[earlier branch comparison](A_WALL_EQUAL.md) gives an
independent route through two odd labels on each wall and
arbitrary strict entries. The [five-letter argument](A_WALL_FIVE.md)
gives the remaining intervals in that size, with
[direct character checks](tools/check_a_wall_five.py).
For a single input the
proof counts critical packets at the nonconical branch
modulo two. To get independence, the proof also rules out
a common nonconical branch between inequivalent inputs.
For a strict member versus a wall one marks the strict
member, even in the reverse height ordering. The distinct
branch meridians act on their own packets with odd sign
and trivial total. Part A now gives the entire inverse
image with those signs omitted. The stronger deletion
within A uses §4 of [the sign theorem](A_WALL_THREE.md).
It rests on the general [equal-height theorem](A_WALL_EQUAL.md)
and the [weighted identity](A_WALL_JET.md), §8, which
allows any multiplicities of real letters.

In six letters the extra case is a wall with four odd
labels. The [six-letter argument](A_WALL_SIX.md) handles
the additional sixth-order contact, including when its
Hessian and the exchanged quadratic have equal order.

For comparison [the even-label proof](A_WALL_EVEN_GUIDE.md)
uses positivity at the real leading points. That proof
does not need the arbitrary-label fourth-root and
odd-center arguments or the larger angular constructions.

## 4. Independent review of the finite size reduction

The [second width enumeration](tools/check_a_wall_interval_width.py)
does not call the recursive label checker. In the notation
of [the size proof](A_WALL_SIZE.md) use §3 of the
[even guide](A_WALL_EVEN_GUIDE.md) with minimum positive
label one, so the lower envelope now reads
\[
          A_{\min}=\sum c_i+c_*(W-s).
\]
Advance the integer width \(W\) by one and retain exactly
the same inequalities there for the uniform cutoff.
Indeed the bound for all larger widths uses the linear
slope \(c_*\), and the rounding allowance was independent
of the step size. For each \(5\le n\le23\) and \(a,b\)
as in the size proof, choose the \(s\) distinct positive
parts of the partition below the cutoff. Only the largest
part can repeat. Its multiplicity is \(a\) and there are
\(b\) zero parts. There is no dual pruning in the
enumeration.

Write \(x_i=q\lambda_i\) in the centered diagonal frame.
Compute the scaled vertex height from its partial sums.
The translation simplex and the box suffice for the
first pass. Where necessary use the third bound in (10)
of the size proof by computing twice the ordinary height
as \(\sum_i(n+1-2i)x_i/q\). Test both orientations
of the block construction, including the hook when
available. For the paired case use one chart and halve
the effective volume bound, as required there.

This gives **9,210,843** partition choices, recovering
precisely the same 26 residual lists after identifying
duals as the recursive search through 1,148,033 lists
with its different cutoff. No such count enters the
large-rank proof. The remaining arguments in
[§§4–8 of the arbitrary-label proof](A_WALL_SIZE_MORE.md)
are mathematical exclusions. In particular the ternary
degree uses the vertices and the multiple points of a
plane alternant. The special degree 170 uses sixty
simple base points on normalized volume 230. Neither
calculation assumes that the generic degree always
equals normalized volume.

For the independent determinant checks see the
[orbital and fourth-root audit](A_WALL_REAL_REVIEW.md)
and [review of the real centers](A_WALL_CENTER_REVIEW.md).
For the signs see [the angular review](A_WALL_SIGN_REVIEW.md),
[the review of higher contacts](A_WALL_CUBIC_REVIEW.md)
and the [direct character test](tools/check_a_wall_transfer.py).
All such checks are internal. No priority claim or external
review is implied.
