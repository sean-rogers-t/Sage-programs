# A sharp packet comparison for E6 coset covers

## 1. Statement and scope

Use the [E6 joint group](E6_ALL_CLASSIFICATION.md) on the ordered
Cartan over \(\mathbb C\). The entries are the trace-normalized
maps of distinct nonzero dominant integral weights, on the simply
connected torus with character lattice \(P\). Entry \(j\) has
\(p_j\) effective inverses, called packets, on the torus of lattice
\(Q+\mathbb Z\lambda_j\), where \(Q\) is the root lattice. Its lifts
are triples for \(j\in J=\{j:\lambda_j\in Q\}\) and singletons
otherwise. Only the following abstract group is needed. Write
\[
 \Gamma=R\rtimes\prod_j S_{p_j},\qquad
 R=\left\{(u_j)\in\prod_{j\in J}\mathbb F_3^{p_j}:
               \left(\sum_a u_{ja}\right)_{j\in J}\in B\right\}
\]
for any subspace \(B\subseteq\mathbb F_3^J\). Put \(U_j\) equal
to the sum-zero space supported in entry \(j\), or zero for a
singleton entry, and \(D_j=U_j\rtimes A_{p_j}\) with pure even
permutations supported there.

**Comparison.** Take \(H\le\Gamma\), \(X=\Gamma/H\), \(n=|X|\).
Fix **any** \(j\) with \(D_j\not\subseteq H\) and \(p=p_j\ge162\).
Let \(\sigma\) be the packet permutation of \(g\in\Gamma\) there.
For the number \(b\) of moved letters and the permutation index
\(i=\text{degree}-\#\text{cycles}\), including fixed points, one has
\[
 \frac{b_X(g)}n\ \ge\
 \left(1-\frac{1}{p-1}\right)\frac{b_p(\sigma)}p,\qquad
 \frac{i_X(g)}n\ \ge\
 \left(1-\frac{1}{p-1}\right)\frac{i_p(\sigma)}p .             \tag{1}
\]
This strengthens the factor \(1-3/(p-1)\) in the earlier
[subset argument](ORDERED_LOG_RAMIFICATION.md). The entry stays
fixed over every branch value. The index inequality follows from
the motion inequality by averaging over powers of \(g\), since a
cycle contributes one to the average fixed count. Equivariant
surjections of transitive sets have equal fibers, so passing to
such an image can only decrease moved proportions.

For every even \(p\) in range both constants are sharp in this
group problem. Take \(H\) to be the preimage of the stabilizer of
a two-element set and take a pure fixed-point-free involution. Its
fixed fraction on pairs is \((p/2)/\binom p2=1/(p-1)\). Its two
indices are half the respective moved counts. This example makes
no assertion about which permutations occur as actual meridians.

If every \(D_j\subseteq H\), the action factors through just the
packet signs and the total space \(B\), since the kernel of that
quotient is \(\prod_jD_j\). Every proper such subgroup kills a
nonzero binary or ternary character, by the coprime primary
decomposition. Thus when all \(p_j\ge162\), (1) and these two
abelian tests cover all proper subgroups, including subgroups
with linked projections.

## 2. Invariant subsets

Write \(f=p-b_p(\sigma)\) and let \(F_k\) be the fraction of fixed
\(k\)-subsets, \(0<k<p\). For \(p\ge2\) one has
\[
 F_k\le
 \begin{cases}
 f/p & f\ge1,\\
 1/(p-1)& f=0 .
 \end{cases}                                                 \tag{2}
\]
For \(f=0\) and \(3\le k\le p/2\) there is a useful refinement
\[
                      F_k\le\frac3{(p-1)(p-3)}.              \tag{3}
\]

By complements take \(k\le p/2\). The case \(k=1\) is immediate.
First suppose \(f\le1\). Encode a fixed set by the nonsingleton
cycles it contains. This determines it, since at most one fixed
letter is available. The encodings form an antichain, as adding a
cycle costs at least two letters. They have sizes at most
\(s=\lfloor k/2\rfloor\) in a ground set of size at most
\(m=\lfloor(p-f)/2\rfloor\). Embed this ground set in an \(m\)-set.
A uniformly ordered maximal chain meets the antichain at most
once, and contains a given \(t\)-set with probability
\(1/\binom mt\). As \(s\le\lceil m/2\rceil\), this gives
\[
                      F_k\le\frac{\binom ms}{\binom pk}.
\]
The bound at odd \(k\ge3\) is at most the preceding even bound.
From \(k=2s\) to \(2s+2\le p/2\) its ratio is
\[
     \frac{2(m-s)(2s+1)}{(p-2s)(p-2s-1)}
          \le \frac{2s+1}{p-2s-1}<1.
\]
At \(k=2\) this proves (2). At \(k=3,4\) it gives respectively
\(3/((p-1)(p-2))\) and \(3/((p-1)(p-3))\) as upper bounds for
derangements, proving (3). Finally if \(f\ge2\) and \(k\ge2\),
condition on whether one particular fixed letter was chosen.
Both resulting sizes on the other \(p-1\) letters are nonempty
and proper. Induction gives \(F_k\le(f-1)/(p-1)\le f/p\).

If the packet image of \(H\) is intransitive, use an invariant
nonempty proper subset. Its full orbit is the set of all subsets
of its size, so (2) gives (1).

## 3. Partitions into equal blocks

A transitive imprimitive packet image preserves a partition with
\(r=p/k\ge2\) blocks of size \(k\ge2\). Use the uniform distribution
on all such partitions. If \(f\ge1\), the block through a fixed
letter must be preserved by any permutation preserving the
partition. Its remaining \(k-1\) letters are uniform on the other
\(p-1\) letters. By (2) the fixed fraction is at most
\((f-1)/(p-1)\) when \(f\ge2\), and at most \(1/(p-2)\) when
\(f=1\). The latter is at most \(2/p\), the allowed fixed fraction
in (1) for \(f=1\).

Suppose \(f=0\) and \(k\ge3\). Mark a uniformly random block \(S\).
The chance it is invariant is bounded by (3). Otherwise a fixed
partition requires that \(\sigma S\) be disjoint from \(S\) and
be another block. For \(r\ge3\) the conditional chance given \(S\)
of having a specified disjoint block is
\[
 \frac{r-1}{\binom{p-k}k}
      =\binom{p-k-1}{k-1}^{-1}
      \le \binom{p-k-1}{2}^{-1}<\frac8{p^2}.
\]
Here \(3\le k\le p/3\). For \(r=2\), exchange of the two blocks
requires alternating colors along every cycle. The chance is at
most \(2^{p/2}/\binom p{p/2}\le(p+1)2^{-p/2}<8/p^2\) in range.
In both cases adding (3) gives less than \(1/(p-1)\).

It remains to treat perfect matchings under a derangement.
On \(d\) letters, expose the partner \(y\) of a chosen \(x\).
The edge is invariant only if \(y=\sigma x\). Otherwise, for
success, its image must be a disjoint specified edge in the
remaining matching. The chance of passing this first test is at
most \(q_d=1/(d-1)+1/(d-3)\).

Starting at \(d=p\), condition on the one or two edges just
exposed in a successful test. The remaining matching is uniform.
If the exposed vertices are invariant as a set, the complement
still has a derangement, so apply the first test there. Otherwise
one image edge meets the complement. An edge crossing to an
already matched vertex is impossible, and an entirely unexposed
image edge has probability at most \(1/(p-5)\). This bounds
the overall fixed fraction by
\[
                q_p q_{p-4}\le\frac4{(p-3)(p-7)}
                                      <\frac1{p-1}.
\]
Thus every imprimitive case satisfies (1).

## 4. Primitive groups and conjugation by swaps

Suppose the packet image \(L\) is primitive and misses \(A_p\).
We need that every nonidentity element of \(L\) moves at least
seven points. For the primitive, non-doubly-transitive case
this follows from [Babai, Corollary 9.6](https://people.cs.uchicago.edu/~laci/papers/uni-update.pdf#page=10).
Here is a direct verification in the required range, using his
orbital counting argument.

Let \(D(x,y)\) count letters \(z\) such that \(x,y\) lie in
different orbits of \(L_z\). This satisfies the triangle inequality.
For any off-diagonal orbit of ordered pairs containing \((x,y)\),
of outdegree \(d\), one has
\[
                            dD(x,y)\ge p-1.                   \tag{4}
\]
Indeed the underlying graph is connected by primitivity. Fix \(z\),
collapse the \(L_z\)-orbits, and take a spanning tree rooted at
\(\{z\}\). For each tree edge at least as many directed pairs
cross between its two orbits as the size of the child orbit, by
transitivity there. Thus \(z\) distinguishes at least \(p-1\)
pairs in this orbital. Sum over \(z\) and use the \(pd\) pairs.

If an element of \(L\) supported on at most six letters sends
\(x\) to \(y\ne x\), then every fixed letter has a stabilizer
joining \(x\) to \(y\). Thus \(D(x,y)\le6\) and \(d\ge(p-1)/6\).
The undirected orbital graph has diameter at most two. Indeed
two vertices at distance three have disjoint neighborhoods of
size at least \(d\) each. Each neighbor distinguishes the two,
since adjacency is invariant under its stabilizer. This gives
\(2d\le18\) by the triangle inequality, impossible. Consequently
every \(D\le12\). By (4) each nondiagonal suborbit has size at
least \((p-1)/12\). If there are at least two such suborbits, the
largest \(L_z\)-orbit has size \(M\le p-1-(p-1)/12<p-12\).
Each \(z\) then distinguishes at least \(p(p-M)>12p\) ordered
pairs, contradicting the bound \(12p(p-1)\) after summing over
all \(z\). Hence \(L\) is doubly transitive.

Now a support of size \(l\le6\) through \(z\) has a translate
meeting it in exactly \(z\), since under a uniform element of
\(L_z\) the expected extra intersection is \((l-1)^2/(p-1)<1\).
The commutator of two permutations meeting in one moved point
is a three-cycle. Its conjugate triples form a connected hypergraph
by primitivity, and generate \(A_p\). To see this, a triple
meeting a current alternating set in two points extends it by
one, by conjugation and inversion. If it meets in just one,
conjugate a current triple through that point by the new cycle
to get the two-point overlap first. This contradiction proves
the small-support exclusion.

Take a moved \(a\) of \(\sigma\) and put \(t_b=(a\,b)\) for
\(b\ne a\), \(t_a=1\). Among \(t_b\sigma t_b^{-1}\) there are
at least \(p-1\) distinct results. A collision with the original
requires a two-cycle of \(\sigma\) through \(a\). A collision
between two different swaps requires a three-cycle through \(a\)
commuting with \(\sigma\), so \(\sigma\) itself cycles just those
three letters on that triple. There can be only one collision.
Any two results differ by a permutation supported on at most
six letters, since their quotient is conjugate to a commutator
with \(t_c^{-1}t_b\). Thus each conjugate of \(L\) contains at
most one distinct result. These results have disjoint fixed sets
of equal size on \(S_p/L\), giving fixed fraction at most
\(1/(p-1)\). This proves (1) in the last case where \(L\) misses
\(A_p\).

## 5. Rotations and linked projections

Write \(P_H\) for the image of \(H\) in the product of packet
groups, \(L\) for its projection to entry \(j\), and now assume
\(L\supseteq A_p\).

**Missing rotations.** If \(U_j\not\subset H\), then
\(K=H\cap U_j\) consists of constant vectors. Indeed \(K\) is
\(L\)-stable, since conjugation on \(U_j\) depends only on
the packet permutation there. Given a nonconstant vector, subtract
its translate by a three-cycle through two unequal entries. This
gives a nonzero vector supported on at most three letters.
Subtract its translate by a three-cycle on
one nonzero and two outside positions to get a nonzero multiple
of a pair difference. The alternating translates span \(U_j\).
This also works if \(3\mid p\), when the constant line lies
inside the sum-zero space.

For a fixed coset in \(X\) and uniform \(u\in U_j\), consider
the event that \(ugu^{-1}\) fixes the coset. Two successful
choices imply \((1-\sigma)(u-u')\) belongs to the intersection
of its stabilizer with \(U_j\), hence is constant by conjugacy.
The probability is at most \(3^{-a}\), where
\[
 a=\operatorname{rank}\big(U_j\xrightarrow{1-\sigma}
            \mathbb F_3^p\longrightarrow
            \mathbb F_3^p/\langle\mathbf1\rangle\big).
\]
Average over cosets. All conjugates of \(g\) have the same fixed
fraction, so \(3^{-a}\) bounds it. On the full module the rank
is \(i_p(\sigma)\), by counting one kernel dimension per cycle.
Input restriction and output quotient cost at most two in all.
If \(f>0\) the rank stays exactly \(i_p(\sigma)\), since one can
correct any input sum at a fixed point and the image vanishes
there. For \(0<b_p(\sigma)\le p/2\) this gives fixed fraction
at most \(1/3\). For \(b_p(\sigma)>p/2\) use
\(a\ge b_p(\sigma)/2-2>p/4-2\), giving less than \(1/(p-1)\).
Both bounds imply (1). The identity packet permutation requires
no estimate.

**Missing pure permutations.** Suppose \(U_j\subseteq H\).
The intersection \(N=P_H\cap S_p\), using the independently
supported \(S_p\), is normal in \(L\). If \(N\supseteq A_p\),
lift pure even permutations to \(H\). Their commutators have
rotations only in \(U_j\), as all other packet permutations
are trivial and the commutator has zero totals. Remove those
rotations in \(H\). Perfection of \(A_p\) now gives \(D_j\subseteq H\),
contrary to hypothesis. Thus \(N=1\) by simplicity of \(A_p\)
and its trivial centralizer in \(S_p\). In detail,
\([N,A_p]\subseteq N\cap A_p=1\), and a permutation commuting
with all three-cycles fixes every three-element set.

Consequently, in \(P_H\) or any conjugate, fixing the other
packet permutations determines at most one permutation at \(j\).
Conjugate \(g\) by the swaps from §4 supported there. For
\(\sigma\ne1\), the \(p-1\) distinct packet results selected
therefore have disjoint fixed sets on \(X\). This completes
(1), without assuming joint surjectivity of packet projections.

The proof of (1) works also in \(\Gamma\times W\) with any
independent finite group \(W\). Keep \(W\) among the other
coordinates in \(P_H\), so the lifts in this last argument
are trivial in \(W\). When all \(D_j\) lie in \(H\), the
remaining quotient then includes \(W\).

## 6. A minimum genus consequence

For the group in §1 on a general ordered line, assume the
[packet estimate](E6_ALL_ARITHMETIC.md) \(R_j\ge6p+27\) with
infinity included. Write \(g_j\) for the genus of this packet
curve and \(g_X\) for that of the connected coset curve.
For every deficient entry \(j\), meaning \(D_j\not\subseteq H\),
we claim
\[
      g_X\ge g_j,\qquad
      \text{with equality exactly for a packet point stabilizer
      in entry }j.                                           \tag{5}
\]
Consequently the minimum genus among actions not factoring
through signs and totals is exactly the minimum of the packet
genera, attained by choosing one packet in a minimizing entry.

First, either \(H\) is the full preimage of a packet point
stabilizer there, or \(n\ge2p\).

* If the packet image fixes a letter, the index is a multiple
  of \(p\), with equality only for that full preimage. Otherwise
  an intransitive image gives at least \(\binom p2\) subsets.
* In the imprimitive case there are at least
  \(\binom{p-1}{k-1}\ge\binom{p-1}{2}\) partitions if \(k\ge3\),
  by specifying the block through one letter. For \(k=2\) the
  first two matching choices give \((p-1)(p-3)\) possibilities.
* In the primitive case of §4, the identity and all transpositions
  have distinct cosets modulo \(L\) by the support exclusion.
* In the two cases of §5, respectively,
  \(n\ge[U_j:K]\ge3^{p-2}\) and \(n\ge p!\) since \(N=1\).

Sum the index estimates (1) over the same branch values to get
\[
             R_X\ge 6n+\frac{(21p-54)n}{p(p-1)} .
\]
If \(n\ge2p\), this gives \(R_X>6n+40\). If \(n=p\) the curve
is the packet curve and \(R_X\ge6n+27\). Ramification degrees
are even by Riemann–Hurwitz, so \(R_X\ge6n+28\) throughout.
Keeping \(R_j\) itself in the sum gives the stronger comparison
\[
 g_X-1\ \ge\ \frac np
 \left(1-\frac{R_j}{(p-1)(R_j-2p)}\right)(g_j-1)
 \ \ge\ \frac np\left(1-\frac3{2(p-1)}\right)(g_j-1).
\]
For \(n\ge2p\) the last multiplier exceeds one, proving (5).
This consequence uses the geometric packet bound as input.
The sign and total covers require their separate branch estimates.

## 7. Exact checks

Run the [exact checks](tools/check_e6_all_coset_review.py) with
Python from this directory.

~~~sh
python -B tools/check_e6_all_coset_review.py
~~~

The checks cover 368382 subset comparisons through \(p=30\),
18709 equal-block comparisons for \(12\le p\le24\), 6718 choices
of moved letter in cycle representatives through \(p=15\) and
2710 rotation ranks for \(3\le p\le20\). The equal-block count
uses the fraction of the conjugacy class lying in a wreath
subgroup. A cycle of \(d\) blocks multiplies the cycle lengths
of its return permutation by \(d\), with \((k!)^{d-1}\) ways
to realize each return permutation. This gives an independent
count of fixed partitions. The comparison fails for \(p=10\)
with a fixed-point-free involution on two blocks of size five.
For \(p=162\) the rotation ranks for cycle types \(2^{81}\) and
\(3^{54}\) are respectively 81 and 106, so the possible rank
loss of two is real. The finite checks supplement the uniform
proof. No optimal lower threshold on \(p\) is asserted.
