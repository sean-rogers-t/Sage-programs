# The second marking genus bound for subgroups containing no reflections

This completes the zero-reflection case for the [second genus calculation](WEYL_SECOND_GENUS.md). Use the [marking curve and branch-cycle notation](WEYL_LINE_GENUS.md). The argument is elementary and does not require maximal subgroup tables.

**Claim.** Let \(H<W\) be proper, contain no reflection, and differ from the Weyl sign kernel. Then the genus of the coset curve is strictly greater than
\[
                         4,\quad 6,\quad 49
\]
in E6, E7 and E8 respectively. In E8 we use the independently proved positive-reflection estimate only when adjoining the central involution creates reflections in a larger subgroup.

Let \(d=[W:H]\). Every reflection acts without fixed points on cosets. If \(c\) is the Coxeter element and \(\kappa\) its number of cycles there, the Riemann–Hurwitz formula from the marking note gives
\[
                2g-2=d(r-2)/2-\kappa\ \ge d(r-4)/2 .
\]
In particular \(d\) is even.

Different root lines give **different** permutations in this action. Indeed equality for one pair would imply equality for every pair of the same kind (orthogonal or nonorthogonal), by transitivity on such ordered pairs. In the nonorthogonal case the simple diagram already connects the generators. In the orthogonal case the complement graph of the simple diagram is connected. For the latter, a partition into two nonempty parts with all cross edges present would make the tree a star or contain a four-cycle, impossible in these diagrams. Hence equality for one pair would collapse the action to the sign quotient. This is excluded.

There are only fifteen fixed-point-free involutions in \(S_6\), and fewer still in smaller degrees. Every system here has more root lines. Thus \(d\ge8\), enough in E6 and E7.

## E8 and the eight orthogonal roots

We may assume \(H\) contains the central minus identity. If it does not, adjoining it doubles the subgroup. The larger subgroup cannot be the whole group or the sign kernel by \(d\ge8\). If the larger subgroup has reflections, use the genus lower bound \(49\) for it from the positive-reflection calculation. The degree-two map to that curve gives strict inequality by Riemann–Hurwitz. Otherwise apply the argument below to the larger subgroup and again use the map of curves.

In standard Euclidean E8 take the eight mutually perpendicular roots
\[
                 e_{2j-1}\pm e_{2j},\qquad 1\le j\le4 .
\]
Call their span of commuting reflections \(B\simeq(\mathbb Z/2)^8\). Its normalizer permutes the eight roots at least two-transitively. Here is a direct check. Label the four pairs by \(x\in\mathbb F_2^2\), and the choices within each pair by a bit \(b\), one for the minus sign. In this orthogonal frame all remaining roots, apart from the signed frame vectors themselves, are the arbitrary signed half sums on affine planes in the eight-point space of \((x,b)\). Indeed a vertical plane takes both choices at two pairs, giving two signed integral unit entries. A nonvertical plane chooses one per pair by an affine bit function. This gives four pairs of half entries with an even total number of negative signs. These are roots, and \(16+14\cdot16=240\) exhausts them. The affine linear group preserves this description, and every automorphism of the root system is Weyl since there is no diagram symmetry.

Restrict the complex permutation representation on the \(d\) cosets to \(B\). Its characters are indexed by subsets of the eight frame roots according to which reflections act by minus one. Multiplicities are constant under the indicated normalizer action. Only even subset sizes occur, since minus identity acts trivially. Write \(N_i\) for the **total dimension** at size \(i\). The constant character occurs. Summing the traces of the eight fixed-point-free reflections gives
\[
              \sum_i(8-2i)N_i=0,\qquad
                    2N_0+N_2=N_6+2N_8 .                        \tag{1}
\]
Assume for contradiction that \(d<56\). First we show that at least one of sizes two or six occurs.

A size-four subset is either a plane or an affine basis. The orbit sizes under the affine group are \(14\) and \(56\). Thus only planes can occur at size four. Suppose neither size two nor size six occurs. All the remaining characters of sizes zero, four and eight are affine bit functions on the eight-point space. Their common kernel contains the group element flipping all four axes of **any** affine plane, since two affine planes meet evenly and the full set also meets a plane evenly. This is impossible in a nonsign action, as follows. Pick a vertical plane comprising two whole pairs. The element flips four ordinary Euclidean coordinates, those in the two selected pairs. Conjugating by arbitrary ordinary coordinate permutations (in the D8 Weyl subgroup) would then put **every** four-coordinate sign change in the kernel. Taking products would put a two-coordinate sign change there. But such a sign change is the product of the two distinct reflections in \(e_1+e_2,e_1-e_2\) up to conjugacy, contrary to the distinctness already proved. Consequently some size two or six does occur.

By two-transitivity either such size requires at least 28 dimensions. Therefore exactly one occurs and it has total dimension 28. Suppose it is size two. Then (1) gives \(N_8=N_0+14\), impossible since each orbit contributes the full character at most once and the constant exactly once. If it is size six, then \(N_0=N_8+14\). Already \(N_0+N_6\ge42\), leaving no room for a size-four orbit of at least 14 dimensions. Thus the only possible nonzero characters besides the full one have size six. Two distinct six-subsets have symmetric difference of size two or four, forbidden. Also a six-subset and the full subset have difference of size two. Therefore each orbit admitting any six-subset admits just one of them and no full subset. This forces \(N_0\ge N_8+28\), again impossible.

It follows that \(d\ge56\) in the reduced E8 case. The genus inequality at the start gives \(2g-2\ge112>96\), as desired.

The [independent check](tools/check_low_genus_inverse.py) verifies the frame and its orbit combinatorics, the ordered-pair test and relevant numerical bounds. This is a project deduction.
