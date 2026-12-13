# Every even permutation on the deck orbits

**Later results.** See the [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) for subsequent proofs of oddness, including all strictly dominant E7 and E8 weights.

## The statement

For any strictly dominant weight in rank \(r\ge4\) under the one-divisor hypothesis of the [double-transitivity theorem](DOUBLE_TRANSITIVITY_THEOREM.md), the geometric group on its \(p\) deck orbits contains \(A_p\). Hence it is **alternating or symmetric**. In particular this holds for **every regular highest weight of A, D and E** by the [critical determinant theorem](ADE_REGULAR_DETERMINANT.md). Rank three has a stronger [direct symmetric result](RANK_THREE_ALL_MONODROMY.md). One need not establish separation of all the folds to obtain this conclusion.

The theorem is a deduction using the classification of finite doubly transitive groups. We explain the passage from a limiting equation to a large action on **actual subsets**, which is stronger than just having a group of a given order as an abstract section. We then give the numerical exclusions, including the small ranks. See also the [lift argument](REGULAR_LIFT_AND_SIGN.md) for the exact sign test and passage to individual inverses.

## Large symmetric actions visible in a single degeneration

Use the notation of the double-transitivity proof. Put
\[
 g=\gcd_i A_i,\qquad d=\sum A_i/g=qH/g,\qquad
 b=\begin{cases}
       2g &\lambda\text{ self-dual and }q=1,\\
       g &\text{otherwise}.
    \end{cases}
\]
Here \(q\) is the order of \(\lambda\bmod Q\), \(a_i\) are its positive simple-root coefficients, \(A_i=qa_i\), and \(H=\sum a_i\). Both \(H\) and \(d\) are at least \(H_\rho\), the height of the Weyl vector. Indeed the primitive positive integral vector \((A_i/g)\) is also a regular weight in \(Q\). Each Dynkin label is at least one. In particular \(d\ge10\).

**Local action.** There are \(b\) disjoint sets of \(d\) orbit labels such that a subgroup preserving the sets induces the entire product \(S_d^b\) on them. Its behavior on the remaining letters is unrestricted by this assertion.

Indeed the limiting vertex equation from that proof, on substituting \(z=c w\), separates into
\[
          P(w)=\eta c^{-d},\qquad
          P(w)=\prod_i [a_i(w+b_i)]^{A_i/g}.
\]
The \(b_i\) are general fixed direction parameters and \(\eta^g=1\). When the opposite vertex is present and unpaired, include \(\eta^g=-1\). A paired opposite vertex has already been identified on deck orbits. Thus there are precisely the indicated sets among the vertex lifts.

Over variable right side \(v\), the polynomial \(P(w)=v\) has symmetric group. Its branch values away from zero and infinity are simple and distinct, even up to multiplication by any of our finitely many phase ratios, by the log derivative test in the double-transitivity proof. The normal closure of those simple swaps is transitive. Otherwise its orbits define a nontrivial connected cover ramified only at zero and infinity, hence a power cover, forcing \(P\) to be a rational power of exponent greater than one, impossible by the gcd. Thus the swaps generate symmetrically. The cyclic substitution \(v=\eta c^{-d}\) leaves this group unchanged. Indeed the image after base change is normal and still contains a simple swap by étaleness away from zero and infinity. In the simultaneous problem a small loop about each such critical value in the \(c\)-line acts only in one of the displayed sets, since all other critical values are disjoint. Conjugate by the individual surjections to obtain the product.

These permutations are seen on the actual labels. Take finitely many compact based loops giving the displayed action, off the discriminants and zero and infinity. All their vertex solutions are simple, stay in the open scaled charts and persist by the implicit function theorem for one common small nonzero \(\epsilon\). Any extra discriminants or nonproper values of the full problem can be avoided by arbitrarily small perturbations of the base point and paths in the full target, leaving this continuation unchanged. The other labels need not stay fixed. Opposite vertices are distinct charts, and the only identifications by the deck quotient are exactly the ones specified. This gives the local action claimed.

## A linear dimension bound from the actual subsets

Suppose a permutation set is embedded in a projective space over a field and its action is induced by projective linear transformations. Suppose some subgroup acts on \(b\) disjoint \(d\)-point subsets, inducing at least \(A_d^b\) independently there, \(d\ge8\). The ambient **vector** dimension is at least
\[
                              T=b(d-1).
 \tag{1}
\]

First consider one such configuration of \(d\) points. Let \(k\) be its span dimension in vector terms. The configuration is uniform. The alternating group is transitive on subsets of each size and some \(k\) representatives are independent. Thus any \(k+1\) points for \(k<d\) form a projective frame. If \(2\le k\le d-4\), a three-cycle on remaining points would fix the frame, impossible. To exclude \(k=d-3,d-2\), take the Gale dual. Concretely choose a \(k\)-by-\(d\) column matrix and use a basis of its kernel as the rows of a new \((d-k)\)-by-\(d\) matrix. Complementary maximal minors give uniformity again. A permutation realized on the original columns by an invertible linear transformation and column scalings preserves that kernel up to the corresponding permuted scalings. Hence it acts projectively on the new columns too. Now \(2\le d-k\le d-4\), excluded. We conclude \(k\ge d-1\).

Adjoin the configurations successively. Use the subgroup fixing all earlier points individually and still inducing \(A_d\) on the new ones. On their previous vector span its linear lifts act diagonally in a basis chosen among the fixed points. No new point can be in that span. Otherwise they all are, giving a nonsolvable permutation group from a solvable group. Project modulo the previous span. The new points either remain distinct or all project to one point, by double transitivity. In the latter case the action on the enlarged span is again solvable, triangular with just one new dimension. The former case contributes at least \(d-1\) dimensions by the single-configuration bound. This proves (1).

In using the bound one may first intersect the local subgroup with any normal subgroup of solvable quotient. Its induced image still contains \(A_d^b\), by perfectness. Thus semilinear field automorphisms and solvable outer extensions cause no difficulty below.

## Published group input

We use the finite doubly transitive classification in [Cameron, *Permutation Groups*, Chapter 7, especially §7.4](https://www.cambridge.org/core/books/abs/permutation-groups/tables/AE6E9C25412917E510F18055816F8E52), also listed in [Buekenhout et al., Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16). We spell out which features of the actions matter. The usual structural facts used with the list are the affine description, the natural geometries of the classical actions, solvability of outer automorphism groups and solvability of rank-one Borel subgroups. This is the classification-dependent part of the proof.

* Affine degree \(\ell^a\) has the natural homogeneous-coordinate representation in vector dimension \(a+1\) over the prime field. Hence \(p\ge2^{T-1}\).
* The projective point action in dimension \(a\) needs \(a\ge T\), hence \(p\ge2^T-1\). The dual hyperplane action has the same bound.
* The symplectic actions of \(\mathrm{Sp}(2e,2)\), \(e\ge3\), on one type of quadratic form have degrees \(2^{e-1}(2^e\pm1)\). The forms with a given symplectic polarization form an affine space of dimension \(2e\), since their differences are linear over the binary field. Thus \(2e+1\ge T\).
* The unitary three-dimensional, Suzuki and Ree natural actions (including the small degree-28 Ree action when listed separately) have solvable point stabilizers (the rank-one Borel subgroups and possible outer extensions). Our subgroup fixing one of the selected points still induces at least \(A_{d-1}\) on its companions, impossible.
* The sporadic and remaining isolated actions cannot occur. Here either \(b\ge2\), requiring divisibility of the group order by \(7^2\), or \(b=1\) and \(d\ge13\), requiring 13. To see the latter size condition use the bounds below for \(r\ge5\). In rank four with \(b=1\), a self-dual weight needs \(q=2\), giving \(d=2H\ge20\). The only nonself-dual possibility is A4, where \(\rho\) is in \(Q\), and adding at most two units of height can only leave \(\rho\) or add one end fundamental weight, the latter giving \(q=5\). Thus \(d\ge13\). The orders in the small list (including the automorphism extensions in those actions) meet neither divisibility requirement. For the two largest degrees compare the [HS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/HS/) and [Co3](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Co3/) entries of the ATLAS. The smaller exceptional degrees are \(11,12,15,22,23,24\), with socles \(\mathrm{PSL}_2(11), A_7\) or Mathieu groups as in the table.

Consequently any remaining alternative to the natural alternating or symmetric action requires
\[
                        p\ge 7\cdot2^{T-5},
 \tag{2}
\]
using \(1-2^{-e}\ge7/8\) for the smallest of the three numerical bounds. The sharper three bounds can be used separately.

## Why the inverse degree is too small

The effective degree is at most normalized volume in \(M\) by the toric degree bound (see the [face note](FACE_NONDEGENERACY_CLASSIFICATION.md)). The orbit polytope lies in a box in simple-root coordinates with widths \(a_i+a_{i^*}\), where \(*\) is opposition. Indeed every vertex is below the highest and above the lowest in root order. By the arithmetic-geometric mean inequality
\[
        p\le q\, r!(2H/r)^r .
 \tag{3}
\]
The index \(q=[M:Q]\) multiplies the normalized volume. A second bound, useful in A, comes from the dominant-chamber simplex cut out by height \(\le H\). In fundamental weight coordinates its intercepts are \(H/h_i\), \(h_i=\mathrm{ht}(\omega_i)\). Thus
\[
        p\le q\,\frac{|W|H^r}{[P:Q]\prod h_i}.
 \tag{4}
\]

Write \(h_*=r(r+1)(r+2)/12\). Then \(H_\rho\ge h_*\), with equality in A. For instance sum the positive coroot heights and divide by two. In A one counts intervals. In the other diagrams each simple path is the support of a coroot with all coefficients one (grow it by the root-string rule). This gives the needed lower bound on chains. For branched types use the following direct data. In D the height is \(\sum_{j=1}^{r-1} j^2\), from the signed \(\rho\)-coordinates. In E6, E7, E8 the heights are respectively \(78,399/2,620\) by the inverse Cartan matrices. In B,C and F4 the diagram is a chain so the interval comparison applies.

Let \(f=2\) for unpaired self-duality, and one otherwise. Then
\[
                        T=fqH(1-1/d)\ge fqH(1-1/H_\rho).
\]
Comparing (3) with (2) using this lower bound only improves as \(H\) grows above \(H_\rho\), by the derivative of the logarithm. When \(fq\ge2\) it suffices to check the comparison at \(fq=2,\ q=2,\ H=H_\rho=h_*\), since the exponential dominates the linear dependence on \(q\). For \(r\ge7\) even \(fq=q=1\) suffices at \(H=h_*\). Here are details for verifying the numerical ranges.

* At \(4\le r\le7\) substitute in (2) and (3) directly. For \(r\ge8\) use \(r!\le((r+1)/2)^r\), so at \(h_*\) the box bound for \(q=1\) is at most \((r^3/4)^r\). Already \(h_*-1>r\log_2(r^3/4)+5-\log_2 7\) at eight, and the difference increases by differentiation.
* The only remaining possibility is nonself-dual \(q=1\), in A4, A5, A6, D5 or E6. D5 has \(H_\rho=30\) and E6 has 78, both more than sufficient in (3).
* In type A put \(h_i=i(r+1-i)/2\) in (4), giving \(p\le r! H^r/\prod h_i\). Enumerate the few label vectors satisfying this upper bound together with (2). The following explicit recipe suffices. In ranks four through six, \(H\ge40\) is excluded by direct substitution at 40 using \(T\ge H(1-1/H_\rho)\) and monotonicity. Below 40 enumerate positive labels \(l_i\) with \(\sum l_i h_i<40\), omitting palindromes and requiring \(\sum i l_i=0\bmod(r+1)\). Compute \(g\) as the gcd of the partial sums of the sum-zero vector with consecutive differences \(l_i\). Use \(T=H-g\). Up to duality the candidates are contained in
\[
                 (2,3,1,1),\ (3,1,2,1),\ (4,2,1,1),\
                 (2,2,1,1,1).
\]
  All four have \(g=1\). For them use the exact permutohedron volumes and the original three degree inequalities. The [small-degree proof](REGULAR_SMALL_DEGREE_BOUNDS.md) excludes all four by two independent volume calculations.

This contradicts every remaining bound. The classification therefore gives \(A_p\) or \(S_p\) in its natural action. The argument first applies on the ordered base. Enlarging the group cannot invalidate the alternating lower bound.

## Limits

The numerical comparison would be unjustified from an abstract quotient of a linear group without knowing the action on the distinguished points. It is the vertex calculation, including its simultaneous phase choices, that supplies those points. Conversely, the subgroup used here may permute many **other** sheets. A swap detected on one of its distinguished sets need not be an odd permutation globally. The remaining sign question is addressed by a separate exact test.

The [exact checker](tools/audit_regular_alternating.py) verifies the small label enumeration, compares the bounds with rational exponents by integer powers, and independently tests the distinct critical levels by eliminating the logarithmic derivative at fixed directions. Run it with `sage -python tools/audit_regular_alternating.py`. The uniform dimension argument and group classification above are needed beyond these checks.
