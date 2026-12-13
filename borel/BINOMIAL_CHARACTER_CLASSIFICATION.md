# Exactly which irreducible characters are products of torus binomials?

## Classification

Let the group be simple and simply connected over \(\mathbb C\), and take a nontrivial irreducible character \(\Phi\), restricted to a maximal torus. The question here is about an actual factorization of its Laurent polynomial. Allow a monomial and scalar times a product of binomials, with arbitrary complex coefficients, even after passing to a connected torus isogeny. Write \(S_d(x)=1+\cdots+x^d\) and let \(\rho\) be half the sum of positive roots.

**Theorem (project deduction).** Such a factorization occurs precisely in the following cases.

* All types, \(\lambda=d\rho\) with \(d\ge1\).
* In the nonsimply laced types let \(l=2\) or \(3\) be the squared ratio of long to short root lengths. For any integer \(d\ge0\), assign Dynkin label \(d\) to every long simple root and \(l(d+1)-1\) to every short simple root.

For each positive root \(\beta\), write \(d_\beta\) for the label of its length. In either case the actual character is
\[
                 \Phi=t^\lambda\prod_{\beta>0}S_{d_\beta}(t^{-\beta}).
                                                               \tag{1}
\]
In particular no additional cases arise from allowing a cover or arbitrary complex factors. The factors are unitary in the sense that the nonzero zeros of each string lie on the unit circle. The proof uses standard highest-weight theory and the Weyl denominator formula. We have not investigated priority for this classification.

## Necessity

Newton polytopes add under products, so the weight hull is a sum of segments and a translation. Every segment direction occurs as an edge direction. In rank at least two expose this segment by a general functional perpendicular to it. Only parallel summands can then contribute positive dimension. In rank one there is just one direction. Every weight-hull edge is parallel to a root, with difference vector an integral multiple of the root. To see the direction assertion, the support function is linear in each Weyl chamber by the extremal-weight theorem. The relative interior of an edge normal cone thus lies in the Weyl walls, hence in one root hyperplane by its dimension. This argument is independent of the lattice used for factoring.

Orient the segment factors away from the highest-weight vertex, collecting their product into one normalized factor with constant term one per positive root direction (one for an absent direction as well). On exposing by a general point of the dominant wall for \(\alpha_i\), all factors except that direction reduce to their constant terms, after removing the highest monomial. The remaining polynomial is exactly \(S_{d_i}(t^{-\alpha_i})\), by the extremal simple string, with \(d_i=\langle\lambda,\alpha_i^\vee\rangle\). This includes the case of an absent edge with \(d_i=0\). The same test at a general point of any wall perpendicular to that root still sees the whole string up to translation and reversal. Indeed all other directions again reduce to endpoint monomials. By Weyl invariance and transitivity on roots of a given length the label must be constant on that length, and every positive-root factor is the corresponding normalized string. This proves (1) as a necessary condition even on arbitrary covers.

Suppose there are two lengths. Put \(A=d_{\rm long}+1\), \(B=d_{\rm short}+1\). Multiplying (1) by the Weyl denominator shows that the alternating numerator would be
\[
                t^{\lambda+\rho}
                 \prod_{\beta>0}(1-t^{-(d_\beta+1)\beta}).       \tag{2}
\]
For adjacent long \(\alpha\) and short \(\beta\) consider the deficit \(A\alpha+B\beta\) from \(\lambda+\rho\). This cannot occur in the alternating numerator. In fact subtracting that deficit decreases squared length by \(-2AB(\alpha,\beta)>0\), using the two Dynkin labels of \(\lambda+\rho\). The alternant is supported on just its Weyl orbit.

In (2) the two simple factors contribute coefficient \(+1\). No subset using a root outside this rank-two subsystem can give the same deficit. Besides the pair of simples, one can only use a single mixed root with the precise scaled coordinates \((A,B)\). Explicitly the double-bond system has mixed scaled roots \((B,B),(A,2A)\), and the triple-bond system has \((B,B),(B,2B),(A,3A),(2A,3A)\), in the order long, short for the simple coordinates. Each mixed candidate meeting both coordinate bounds already exhausts at least one bound. Hence cancellation requires \(A=B\) or \(B=l A\), as claimed.

## Sufficiency

For \(A=B\) the factors in (2) are the Weyl denominator factors of the root system scaled by \(A\). For \(B=l A\) they are those of the coroot system scaled so its roots associated to the original long roots are \(A\alpha\). In either case the simple reflections and positive signs agree with the original system. Half the sum of these new positive roots has simple pairings \(d_i+1\) against the **original** coroots: reflection in \(\alpha_i\) subtracts the new simple root \((d_i+1)\alpha_i\). Thus that half-sum is exactly \(\lambda+\rho\). The denominator formula proves (2) is the required alternant. Dividing by the original denominator proves (1).

## Consequences for the inverse map

Use the [trace-normalized Springer–Cayley map](https://arxiv.org/abs/math/0109066) or equivalently its [logarithmic-gradient coordinates](https://arxiv.org/abs/1701.01538). We consider the geometric inverse group. The [rank-one](A1_IRREDUCIBLE_MONODROMY.md) and [rank-two](RANK_TWO_VERTEX_MONODROMY.md) results and their [remaining singular vertices](RANK_TWO_SINGULAR_MONODROMY.md) already handle these ranks.

For rank at least three and **regular** weights in the list, all determinant, ordinary-fold and ordered monodromy conclusions of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md) hold verbatim with \(\lambda\) as above. Thus if \(m\) is the degree on the effective torus the ordered group there is \(S_m\), except when \(\lambda\) has order two modulo the root lattice. Then it is all even total flips and all permutations of its \(m/2\) pairs. The critical determinant is \(\Phi^{r-2}\) times a reduced irreducible factor even on any connected torus cover. Its general nonconical branch has one ordinary fold per deck element. The lower group on each lift is the full kernel of the total shift with all block permutations, as in that proof. In the unpaired case inversion gives zero total on the ordered base. Degree, remaining totals and return comparisons can be treated by the separate arrangement calculation.

Here are all changes needed to the proof for the second family, where now \(l=2\) and \(d\ge1\).

* Self-duality follows from the Weyl-stable length labels, so \(2\lambda\in Q\). Every string still contributes first-step coefficient one. Use its own length label for all higher terms. Thus the vertex argument, the lifting loops, and the exclusion of all competing limiting faces apply unchanged, including the positivity step because every string still has simple zeros.
* Along edge \(i\) use \(S=S_{d_i}\). The neighboring coefficient \(L_j\) is unchanged since it only sees first steps in positive-root directions. The real-part comparison in the nonunit-circle test uses \(2a_i-\sum_j m_j a_j=d_i\) in place of the common-label equation.
* At the \(-1\) test, take \(\tau=1\) for \(d_i\) odd and \(\tau=1+4/(d_i(d_i+2))\) otherwise. For each neighbor with \(m_j=1\), the two strings at \(\alpha_j\) and \(\alpha_i+\alpha_j\) have the same length label, since simple reflection in \(i\) interchanges them. Thus in formula (6) of the linked proof take
  \[
       c_j=4(e_j-\delta_j)+2,\qquad
       e_j=\begin{cases}-1&d_j=1,\\1&d_j\ge2.\end{cases}
  \]
  As there, \(\delta_j=1\) only for the other side of a double bond. The mixed product terms are unchanged, as they also only see first steps.
* If all relevant neighbor bonds are single, their \(c_j\)'s coincide and the previous estimates hold for both two and three neighbors. In the remaining case there are two neighbors, one short across a double bond and one long across a single bond. Denote their \(\lambda\)-coefficients by \(a_s,a_l\). This situation only occurs at the penultimate node of \(B_n\), or the second node of \(F_4\) counting from its long end. Always \(0<a_s<3a_l\). In \(B_n\) the simple-root coefficients are \(i[d(2n-i+1)+1]/2\), giving ratio
  \[
                   \frac{n[d(n+1)+1]}{(n-2)[d(n+3)+1]}<3 .
  \]
  In \(F_4\) the first two label equations read \(2a_1-a_2=d,\ 2a_2-a_1-a_3=d\), giving \(a_s=a_3=3a_l-3d\).
* If \(d\ge2\) the exceptional two-neighbor test has \(c_s=2,c_l=6\) and the equality obstruction would require \(a_s=3a_l\), excluded. If \(d=1\) we instead have \(\tau=1,\ c_s=2,c_l=-2\). The tested quantity becomes
  \[
       a_s^2-2a_sa_l-3a_l^2=(a_s-3a_l)(a_s+a_l),
  \]
  still nonzero. Thus the local factor argument survives this mixed-sign case.

## The singular second family

Take \(d=0\) in the second family. In rank at least three (1) is precisely the Weyl-vector character of the **short-root subsystem** with the inherited positive roots. Indeed this subsystem is closed under its root reflections, all its roots have the same length, and \(\lambda\) is half the sum of its positive roots by the denominator calculation. Its root lattice equals the ambient root lattice: a long simple root next to a short one occurs as a difference of two short roots by reflection, and the short roots are Weyl stable. Consequently the effective torus and character are literally the same for these two descriptions, and the invariant trace-form target normalizations are related by an invertible linear map. The ordered inverse problems coincide.

* In \(B_n\) this is the [spin character](SPIN_MINUSCULE_MONODROMY.md), a **product** of rank-one factors. The map is its full log gradient.
* In \(C_n\) the short subsystem is \(D_n\) with \(D_3=A_3\). The ambient weight is \((n-1,n-2,\ldots,1,0)\) in vector coordinates. Thus the ordered effective theorem is the Weyl-vector theorem for \(D_n\) at multiplier one. The weight has order two modulo the root lattice precisely for \(n\equiv2,3\bmod4\), by parity of \(n(n-1)/2\). In this paired case the ambient simply connected torus is already effective. Otherwise its translation kernel has order two and its ordered lift has the sum-zero shifts with all permutations.
* In \(F_4\) the short subsystem is \(D_4\). Its Weyl vector is in its root lattice, and \(P(F_4)=Q(F_4)\). The effective and simply connected groups are therefore the same full symmetric group. The larger unmarked group cannot enlarge it.

Changing the ambient system can enlarge the Weyl group used in a return, so ordered identifications alone should not be used to decide any residual return sign. These conclusions use the actual characters. Merely sharing a zonotopal weight hull would not imply the string factorization or the Hessian argument.
