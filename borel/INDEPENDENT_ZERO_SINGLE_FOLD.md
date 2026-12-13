# Single folds for inactive chains meeting the active diagram at a common end

## Result

Fix an irreducible simply laced root system of rank \(r\ge5\). Write \(I\) for the nodes with zero Dynkin label, \(J\) for those with positive label. Assume the following.

* Each connected component of \(I\) is an A-chain.
* All edges from a given chain to \(J\) meet **one common end** of that chain. Different chains can attach to the same active node. The common end may touch several active nodes.

For all but finitely many nonzero dominant weights with this diagram condition, a specified nonconical vertex branch has exactly one effective critical inverse over a general point, modulo the usual deck identification. It is an ordinary fold. The only second effective point allowed by this count is the central twisted inverse in the self-dual case of even order modulo the root lattice.

This includes **every independent set of zero labels**, every one-wall family, and longer inactive arms, for instance a weight supported only at the trivalent node of an exceptional diagram. The filename retains the original independent-set case. The proof below consolidates these cases.

This is a project extension of [the one-wall theorem](ONE_WALL_SINGLE_FOLD.md). It uses the [bounded target curve](SINGLE_FOLD_GENERIC_WEIGHTS.md), [successive numerator truncations](SINGLE_FOLD_SURROGATE.md) and [unit estimate](SINGLE_FOLD_UNIT_PROPAGATION.md). It extends geometric separation rather than proving that all these transpositions generate a symmetric group. There is no useful numerical threshold here and no assertion that exceptions occur.

## 1. Chain coordinates and the leading inverse problem

Write \(\lambda=\sum a_j\alpha_j\) and \(A=\sum_{j\in J}a_j\). Give each active simple height one and each inactive simple height zero. Let \(q\) be the central order. Assume \(A>1\), since only finitely many weights have bounded \(A\). Write \(C\) for an inactive chain with \(d_C-1\) nodes, \(N_C\subset J\) for its active neighbors and \(B_C=\sum_{j\in N_C}a_j\). For a single chain suppress the subscript \(C\) on \(d_C\). Number its nodes \(c_1,\ldots,c_{d-1}\) from the attachment end. The zero Dynkin labels mean
\[
                     a_{c_l}=B_C(d-l)/d .
\]
Set \(\delta_{Ck}=\alpha_{c_1}+\cdots+\alpha_{c_k}\) for \(0\le k<d\), including zero. Write \(m_C\) for their arithmetic mean, \(\eta_{Ck}=\delta_{Ck}-m_C\), and
\[
         \beta_j=\alpha_j+\sum_{C:\,j\in N_C}m_C\qquad(j\in J).
\]
Then \(\lambda=\sum_{j\in J}a_j\beta_j\). Together the \(\beta_j,\eta_{Ck}\) span the root space with just the relations \(\sum_k\eta_{Ck}=0\) per chain.

We may henceforth omit the open chamber and [simple vertex configurations](SIMPLE_VERTEX_SINGLE_FOLD.md) already treated there. Also use the [one-wall proof](ONE_WALL_SINGLE_FOLD.md) for the configuration of just one inactive singleton. The weight cannot be parallel to a root. Indeed a dominant root has squared length two and thus at most two positive labels. With two, both labels and the corresponding two coefficients are one. Integrality of the chain coefficients for that root would require each \(d_C\) to divide the number of its active neighbors. This forces each chain to be a singleton adjacent to both active nodes, with at most one such chain by the tree property. With one active label, the corresponding root coefficient is at most two, forcing every chain to be a singleton and hence the whole diagram a star. Both cases are impossible in these ranks.

In the lowering letters \(x_j=t^{-\alpha_j}\) put \(x_j=\epsilon z_j\) at active nodes and \(x_i=z_i\) at inactive nodes. Write
\[
         t_{Ck}=z^{\delta_{Ck}},\qquad
         P_C=\sum_{k=0}^{d-1}t_{Ck},\qquad p_{Ck}=t_{Ck}/P_C .
\]
In particular \(t_{C0}=1\); \(t_{C1},\ldots,t_{C,d-1}\) are independent torus coordinates on the chain. The first layer of the normalized character is
\[
                     \epsilon\sum_{j\in J} z_j\prod_{C:\,j\in N_C}P_C .
\]
Indeed the height-zero numerator cancels the inactive Weyl denominator \(D_0\), and other numerator terms have active height at least two by the reduced-word test. The positive roots of active height one are precisely an active simple plus a choice of one interval \(\delta_{Ck}\) on each incident chain. To check this, write the coefficients on a chain as \(u_l\) with \(u_0=1\) if incident and zero otherwise, \(u_d=0\). Its contribution to squared length beyond the active simple is
\(\sum_{l=0}^{d-1}(u_l-u_{l+1})^2-u_0^2\).
Every contribution is nonnegative and equality forces exactly those intervals. The inactive reflections realize them all.

Use the one-wall conventions \(K=\ker\lambda\), bars for restriction there, and scaled target \(\epsilon^{-A}(R\lambda+\epsilon Y)\) with \(Y\) in a fixed complement. The parameter-zero map is
\[
 \begin{aligned}
  R^q&=\prod_j z_j^{-q a_j},&
  U_j&=R z_j\prod_{C:\,j\in N_C}P_C,&
  S_C&=\sum_{j\in N_C}U_j,\\
  T_{Ck}&=S_C(p_{Ck}-1/d_C),&
  Y&=-\sum_{j\in J}\bar\beta_j U_j
            -\sum_{C,k}\bar\eta_{Ck} T_{Ck}.
 \end{aligned}                                                        \tag{1}
\]
Work for now away from all zero denominators, including \(S_C=0\). The linear target fixes every \(T_{Ck}\) using \(\sum_k T_{Ck}=0\), and determines \(U_j\) up to simultaneous addition of \(a_j b\). Then \(p_{Ck}=1/d_C+T_{Ck}/S_C\) determines each \(t_{Ck}\). Thus the inverse graph has again a **single displacement** \(b\), constrained by
\[
       \prod_{j\in J}U_j^{q a_j}
            \prod_{C,k} p_{Ck}^{q B_C/d_C}
                              =R^{q(A-1)}.                             \tag{2}
\]
The exponents are integral by the chain formula. Conversely (2) and the recovered coordinates give exactly the power lift and (1).

Log differentiation in \(b\), divided by \(q\), gives the critical equation
\[
 H=\sum_{j\in J}\frac{a_j^2}{U_j}
               +\sum_C\frac{B_C^2 h_C}{S_C}=0,\qquad
 h_C=\frac1{d_C^2}\sum_k\frac1{p_{Ck}}-1
     =\frac{(\sum_k t_{Ck})(\sum_k 1/t_{Ck})}{d_C^2}-1 .              \tag{3}
\]
The full branch normal is \(((A-1)/R,v)\) with
\[
 \beta_j(v)=\frac{a_j}{U_j}
             +\sum_{C:\,j\in N_C}\frac{B_C h_C}{S_C},
 \qquad
 \eta_{Ck}(v)=\frac{B_C}{d_C S_C}
            \left(\frac1{p_{Ck}}-\frac1{d_C}\sum_l\frac1{p_{Cl}}\right).
                                                                         \tag{4}
\]
These are the derivatives of (2) on the \(U,T\) coordinates, and (3) is precisely \(v\in K\). The normal pairs to \(-1\) with the scaled target, also clear from simultaneous scaling of \(U,T\). This gives the same nonconical test on lifting a simple fold as for one wall.

## 2. The support and its normals

All checks in this section apply also to positive real limiting tuples \(a\) with the indicated inactive averages. Obtain the support in the \(z\)-torus from (3) by setting \(U_j=z_j\prod_{C:\,j\in N_C}P_C\), since the common radial factor is irrelevant. Denote by \(\mathcal H_a\) its hypersurface closure from the open with \(S_C P_C\ne0\). In arguments using freely variable \(U,t\) this substitution with common radial factor one is understood. For an actual source point the lift by \(R\) merely scales every \(U_j\) and scales \(v\) inversely. Write \(\widetilde v=R v\) for the formulas on the bare \(z\)-torus.

### Irreducibility

We show (3) is a reduced irreducible equation on this open. In particular the projection onto the freely varying \(U\) before radial lift is dominant.

If every chain has \(d=2\), there are at least two chains by our earlier reductions. The variable part of \(h_C\) is \((t+t^{-1})/4\). Over the field of the remaining variables solve for two chain letters in the form
\[
                 t+t^{-1}=c+b(s+s^{-1}).
\]
For chains \(C,D\) giving \(t,s\), the coefficient \(b=-B_D^2 S_C/(B_C^2 S_D)\). The quadratic discriminant in \(t\) is not a square as a rational function of \(s\). Indeed the two factors from setting the right side to \(2,-2\) have disjoint nonzero roots; both quadratics would have to be repeated. This requires \(b=\pm1,\ c=0\). If the neighbor sets differ then \(b\) is nonconstant. Equal neighbor sets must be a common singleton by the tree property. Then \(c\) depends on any third inactive variable if present. With just these two singleton chains there is another active node, since a one-active diagram in this case would be a star. Thus \(c\) varies through the other active terms in \(\sum a_j^2/U_j\).

Otherwise choose one chain with \(d\ge3\). Solve (3) for
\[
    (\sum t_{Ck})(\sum 1/t_{Ck})=c
\]
with \(c\) depending on \(U\) and the other chain variables. It is nonconstant. A second chain suffices, and otherwise \(|J|\ge2\), giving variation through \(S_C\sum a_j^2/U_j\). The excluded single-chain, single-active geometry is already a simple vertex. We can work over the algebraic closure of this coefficient field. Singling out the last chain letter, the quadratic discriminant up to squares is
\[
              (c-1-PQ)^2-4PQ,
\]
where \(P,Q\) sum the remaining letters and their reciprocals, including the fixed one. Here \(PQ\) is a nonconstant function of at least one variable. The two roots as a polynomial in \(PQ\) are distinct general levels \((\sqrt c\pm1)^2\). Either has a simple preimage; for example specialize the other remaining letters to general nonzero constants, giving an ordinary nonconstant Laurent function in one letter with constant complex critical values. Thus the discriminant cannot be a square. This quadratic is primitive too: a common divisor of its extreme coefficients would divide \(P,Q\), whereas the middle coefficient \(1+PQ-c\) cannot vanish there.

In both arguments clearing denominators introduces no vertical factor in the open. As a Laurent polynomial in the chosen chain variables, (3) has a nonconstant monomial coefficient that is a unit after localizing the \(U_j,S_C\). Removing the \(P_C=0\) loci does not remove the generic solutions, by the displayed equations and variation of the remaining parameters. In the two-singleton test with at least two chains the right side varies already with the second letter. Thus the hypersurface assertion holds.

### Simple folds

On the smooth graph (2), equation (3) cuts out the critical set with multiplicity one. This follows from its reducedness before the power lift, which is étale. At a general point of every lift the second derivative in the displacement \(b\) is nonzero. Otherwise the constant displacement direction would be tangent everywhere along an open of a critical component, since it already kills the first graph equation there and would kill its reduced derivative equation too. Integrating locally, the whole displacement line with \(R,Y\) fixed would satisfy (2). This is impossible: as \(b\to\infty\), the \(p_{Ck}\) tend to \(1/d_C\), while the active product grows with degree \(q A>0\). This proves ordinary folding on a dense open. Its smooth image germ continues for the actual scaled map.

### Spanning normals

For \(|J|\ge2\) start with uniform \(p_{Ck}=1/d_C\) and general \(U\) satisfying \(\sum a_j^2/U_j=0\). All \(S_C\) can be nonzero except in the special configuration treated below. For proper neighbor subsets solve in a complementary coordinate. For a full subset, \(\sum U_j\) does not vanish identically on the reciprocal hyperplane when there are at least three coordinates (vary one reciprocal towards zero with the others bounded away from zero). With two coordinates it fails only at equal \(a_j\). The uniform configurations thus supply the whole span of \(\beta\) evaluations with the one relation imposed by \(\lambda\), and zero \(\eta\) evaluations.

For every chain, independently permuting the \(p_{Ck}\) at fixed \(U\) preserves (3). These permutations are realized in the parameter space by normalizing the new first letter to one. They fix the \(\beta\) evaluations and permute the corresponding \(\eta\) evaluations, whose sum is zero. On a general point these are not all equal. Indeed the identity \(p_{Ck}=p_{Cl}\) for one pair would force equality for every pair by symmetry. This is impossible since the level \(h_C\) is nonconstant on the support: use another chain if present, and otherwise the active variations as in the irreducibility proof. Thus by differences the normal span contains every chain direction. This argument alone suffices when \(|J|=1\).

The special configuration has two active nodes with identical coefficient \(a\) and a shared chain \(C\) with both neighbors. There is only one such chain. For each active node set
\[
                 A_j'=1+\sum_{D:\,N_D=\{j\}}h_D .
\]
Calling the two positions \(1,2\), put \(u=U_1/U_2\). Then (3) gives
\[
         A_2' u^2+(A_1'+A_2'+4h_C)u+A_1'=0.                           \tag{5}
\]
Both roots are admitted generically and are distinct, since the shared variable function \(h_C\) varies independently. The difference of the \(\beta\) evaluations in (4) is \(a(A_1'/U_1-A_2'/U_2)\), nonzero on a general solution. Thus this missing dimension is present too.

We have proved that the \(\widetilde v\) span \(K\). In particular we can start the vertex comparison at a fold with \(v\) killing no root. We may also take all \(p_{Ck}\) distinct within each chain, all entries \(T_{Ck}\ne0\), the \(U_j/a_j\) distinct, and \(S_C/B_C\) distinct whenever the neighbor sets differ. For the last two conditions use dominance onto \(U\). For a possible identically zero entry of \(T\) use the same permutation argument as for a pair equality.

### Newton dimension

The irreducible Laurent equation of \(\mathcal H_a\) has Newton dimension \(r-1\). Simultaneous scaling of active \(z_j\) preserves it. We prove this is its entire connected torus of diagonal stabilizers. The Lie algebra of that torus annihilates exactly the differences of the Laurent exponents, in the sense of being the common kernel of those differences.

First suppose \(|J|\ge2\) and we are outside the special configuration. Consider infinitesimal diagonal scaling in the original \(z_j,t_{Ck}\), with chain velocities \(b_{Ck}\), \(b_{C0}=0\). At uniform chain letters the relative variations of all \(U_j\) must have one common value \(d_0\), by tangency to (3) and the general reciprocal hyperplane test. Now vary one chain by \(t_{Ck}=\exp(\theta h_k)\), \(h_0=0\), and follow (3) smoothly starting at any general uniform point. The coefficient of \(\theta\) in the scaling derivative of (3), after adding \(d_0 H\), is
\[
       \operatorname{Cov}(b_C,h)
        \left[-\sum_{j\in N_C} a_j^2/U_j + 2 B_C^2/S_C\right].
\]
The covariance is for the uniform distribution on the \(d\) positions. This formula follows by differentiating \(\log P_C\) twice at uniform letters, giving covariance, and \(h_C\) twice, giving twice covariance. The bracket is not identically zero. For a proper subset take \(U_j=a_j\) there and solve in the complement, or perturb to a general such point. For the full subset the sum is zero. Therefore \(b_C\) is constant, hence zero. The active velocities are now all equal.

In the special configuration a diagonal action rescales both roots of (5) by the same factor as the chain variables change. Hence the connected stabilizer preserves
\[
                (A_1'+A_2'+4h_C)^2/(A_1'A_2')
\]
as a rational function of the chain letters. Each nonconstant \(A_j'\) contributes its entire zero divisor to the poles because the numerator varies also in the shared variables. This divisor must therefore be preserved by the connected action. Thus \(A_j'\) is a semi-invariant. Its nonconstant monomials include the individual chain letters of those chains and their inverses, forcing all those velocities to be zero. Now preservation of the displayed invariant gives preservation of \(h_C\) by connectedness, forcing the shared velocities to be zero by the same exponents. Preservation of the finite root set then makes the active velocities equal.

Finally with one active node, (3) just gives \(1+\sum_C h_C=0\), independent of that node's variable. Its irreducible Laurent polynomial again uses each chain letter and its inverse. This proves the Newton dimension in all cases. In particular no nonconstant Laurent monomial is constant on \(\mathcal H_a\), and a general point avoids the inactive Weyl denominator.

## 3. The equality-height competitors

Use the [one-wall comparison](ONE_WALL_SINGLE_FOLD.md), now with several inactive chains. For excess height or a nonmonomial face at height equality, the same dimension loss holds. The Newton proof there needs only simple strings and the cut at active height one, which applies at any orbit vertex. The single-edge case uses that \(v\) kills no root. Thus we need only handle a competitor of equal height with the same or opposite monomial vertex.

Take first the same vertex and measure simple growth orders \(b_j\) in a chamber making them nonnegative. This choice can be made by \(W_I\). Every active order is positive and, by the normalized pairing equations in the one-wall proof, all simple orders are at most one.

### A first correction arriving too early

Suppose the minimum active order \(p\) is less than one. After dividing by the competitor vertex monomial, the order-\(p\) correction to the gradient modulo the vertex line must vanish since transverse targets change only at order one. Before projection, ignoring multiples of the vertex, it is the root gradient of the following sum:
\[
          Q=\sum_{j:\ b_j=p,\ j\in J} u_j
                              \prod_{C:\,j\in N_C}P_C^0 .
\]
Here \(u_j\) are the leading active units. Each \(P_C^0\) sums the initial chain intervals of zero growth, evaluated on the leading inactive units. Thus each is \(1\) plus successive initial letter products up to the first positive cost (stop before that node). Higher layers cost at least \(2p\). The root gradient means the ordinary logarithmic derivative with the simple-root frame for the output. This vector cannot give a nonzero multiple of \(\lambda\): its simple-root support omits some index, since otherwise all active orders are \(p\) and all inactive orders zero, giving height \(pA<A\). All simple-root entries of \(\lambda\) are positive. Thus the root gradient itself vanishes.

This imposes at least **two independent conditions** on the leading source. Each active derivative forces the corresponding product to vanish. Two vanishing chain factors cost at least two dimensions since their coordinates are disjoint. If just one vanishes, it occurs in every summand. Each nontrivial \(P_C^0\) has a smooth zero locus in its own torus, directly by its independent interval coordinates. Differentiating in that chain then forces the sum of remaining products times their active units to vanish as well, a nonzero linear equation on those independent units. Empty alternatives only strengthen the exclusion.

This gives the required dimension loss also on the selected piece of the total special graph. On that piece the growth vector is fixed and the transverse correction again only starts at one. To justify taking the leading terms, approach each general special point along a Puiseux arc in the chosen total component, keeping the translating source of the graph construction fixed as a function of the parameter and varying its torus multiplier with nonzero limit. Thus the projection of the special piece to source has dimension at most \(r-2\). This bound on the selected component suffices. At a general point away from all other special components its positive-dimensional target fiber is an actual component of the full special fiber over that source.

### All active orders equal one

Equality of heights forces every inactive order zero. The stabilizer \(W_I\) preserves this growth vector, so read the following comparison in the original chart. At first assume no competing \(P_C\) vanishes. General nonzero \(T\) entries force \(S_C\ne0\). As in the one-wall proof the common scaled normal persists on (2), so (4) holds there even if the competing critical restriction has not been shown simple. The radial component fixes the normalization.

If any chain has \(d\ge3\), take differences of its normal entries in (4). Dividing each difference by the corresponding nonzero \(T\)-difference gives a fixed nonzero constant times
\[
           \frac{1}{(S_C/d+T_{Ck})(S_C/d+T_{Cl})}
\]
for every pair \(k,l\). Ratios using three distinct indices therefore determine \(S_C\). This fixes the common displacement. If all chains have \(d=2\), equality of (4) instead forces all competing \(S_C^2\) to agree with the originals, by direct substitution of \(p_{Ck}=1/2+T_{Ck}/S_C\). A nonzero common displacement would then have to be \(-2S_C/B_C\) for **every** chain. This is impossible at general choices if any two neighbor sets differ. If all sets coincide and there are at least two chains, they are the same singleton. In this case some active node touches none of them, since a single active node with such chains would give a star. Its \(\beta_j\) evaluation in (4) fixes \(U_j\) directly. Thus there is no displacement in any case under consideration. All original letters and the lift are now fixed by (1). The implicit fold test excludes any additional inverse there.

A competing zero \(P_C=0\) would make every neighboring \(U_j\) zero, impossible for two neighbors by distinctness of the original ratios. Thus any such chain has just one active neighbor. There can be only one such zero, since any two would either kill distinct \(U_j\)'s or kill the corresponding \(T\)-entries by the first-layer product. For a single zero with neighbor \(j\), the relations
\[
  S_C/d+T_{Ck}
       =R z_j t_{Ck}\prod_{D\ne C:\,j\in N_D}P_D,\qquad S_C=U_j
\]
continue regularly and recover all \(t_{Ck}\) and \(z_j\) using the nonzero entry for \(k=0\). Every other \(S_D\) is nonzero by its \(T\) entries. In (2) the factor \(U_j^{qa_j}\) cancels the denominator \(S_C^{q B_C}\) exactly. This gives the same smooth inverse graph description with nonzero radial derivative across the zero. The chain normal **differences** therefore still have the formula above by direct differentiation in \(T\). For \(d\ge3\) this would again identify \(S_C\). For \(d=2\) it identifies its square. Either contradicts the original nonzero choice.

If there is an opposite vertex, invert and repeat with target negated. This negates the normalized conormal and the \(U_j,T_{Ck}\), leaving the same leading torus letters. The negated power lift is available precisely for even \(q\), giving the known mate.


## 4. Why all high-degree corrections are still detected

It remains to exclude all competitors giving the dimension loss, outside a finite set of weights. Use the special component and the isolated approximation argument exactly as for one wall. The lift to \(U,t,z\) of the uniformly bounded target curve has uniformly bounded degree. Substitute \(p_{Ck}=1/d_C+T_{Ck}/S_C\) into (3), which becomes a bounded-degree rational equation in the common displacement. It is simple at the selected fold. The remaining variables are recovered rationally. The large power relation is true on the lift but unnecessary for this degree bound.

At each positive active height the correction is
\[
                       -D_{\widetilde v}(B_h/D_0)
\]
in the one-wall notation, where \(B_h\) is the signed sum of Weyl numerator monomials of that height and \(D_0\) is the inactive Weyl denominator. Take the log derivative holding \(\widetilde v\) fixed, before restriction to (3). Indeed the radial coefficient of the normal is still \((A-1)/R\), the transverse one is (4), and all numerator truncations retain \(D_0\) at degree zero. The bounded-chart argument therefore gives a uniform pole-degree bound for this derivative sum provided all lower monomials are already controlled.

For the unit argument we record how to replace the line in a rational chart, since (3) need not be solved linearly. In an invisible group (a vanishing subsum without the aggregate correction term) the identity holds on the whole support \(\mathcal H_a\), by choosing our initial point away from all subsum zeros not identical there. As before all rational coefficient factors have bounded degree and there are a bounded number of terms.

**Curve test on the full support.** Take the normalization of the projective closure of \(\mathcal H_a\) in the ordinary affine \(z\)-coordinates. The valuation vectors of those coordinate functions at its prime divisors span the full rational tuple space. Otherwise a nontrivial monomial has zero divisor and is constant by properness and normality, contradicting the Newton dimension \(r-1>1\). Choose a general complete-intersection curve by hyperplanes in the projective embedding pulled to the normalization. Equivalently take a general projective linear curve section and its smooth model. By Bertini this is an irreducible curve and has bounded degree and genus since the support equation has bounded degree. It detects each of the finitely many required prime orders. Indeed normalization is finite, so a prime divisor is met, at general smooth points transverse to the cuts. In characteristic zero use generic smoothness of that divisor over its image and transverse intersections on the image. The singular locus of the normalization and the nongeneric loci on these divisors are avoided by the general cuts. Thus even if the image has a nonnormal divisor, the orders on the smooth curve still detect the full rank. The cuts also preserve the required open nonvanishing conditions of the finitely many subsums.

Apply the curve unit estimate there. The ratios of monomials within a minimal invisible group have bounded height. A full-rank matrix of the detected orders has bounded integer entries because the coordinates have bounded pole degrees on the section. Its determinant has absolute value at least one. Hence all individual exponent differences within the group are bounded. Singleton cancellations already have this property.

As before, pass to a subsequence with fixed differences if any monomial height were unbounded. In the limit after dividing weights by \(A\), the coefficients are all positive and still satisfy the chain averages. Factor the invisible numerator group by one monomial. If the differences span at most \(r-2\) dimensions, the remaining fixed Laurent polynomial cannot vanish identically on the limiting support of Newton dimension \(r-1\).

The compactness argument in the one-wall proof now works verbatim in this case. In passing to the limit on (3), use general smooth points away from all denominators, which lift to the nearby hypersurfaces by the implicit theorem. Formula (4) with the common radial factor removed depends linearly under common scaling of all \(a_j\). Its limiting directions span the full kernel of the limiting weight by Section 2, including in the special configuration. Hence the common exponent differs by a bounded vector from a bounded real multiple of the current weight. Taking curve orders in the product \(R^q\prod z_j^{q a_j}=1\) bounds its monomial height.

The only other possibility is that the bounded equal-height differences span dimension \(r-1\). They lie in a Weyl translate of a proper parabolic root span by the limiting stabilizer argument. Hence the active height kernel is spanned by roots. Its only roots are inactive, so there is just one active node. Then \(\lambda\) lies on a fixed ray perpendicular to the inactive root span, and the chosen Weyl element must stabilize that span. Hence it takes \(\lambda\) to \(\pm\lambda\). Its deficit is zero or \(2\lambda\) up to a bounded Weyl-vector term. The corresponding monomial again has bounded pole degree by the product.

This controls all invisible groups, completing the induction. Every Weyl monomial now has uniformly bounded height on a nonconstant lifted target curve. A nonzero order vector and the orbit differences rule out an unbounded sequence of weights by the same orbit-spanning argument as before. There are finitely many supports, proving the result.


## Independent checks of the leading map

There is a direct moment calculation confirming the normal and critical support. Use all positive roots \(\gamma\) of active height one and put
\[
 W=\sum_\gamma Rz^\gamma\gamma,\qquad
 M=\sum_\gamma Rz^\gamma\gamma\gamma^t .
\]
Then \(Y=-\bar W\). Each active group of terms has mass \(U_j\), and its inactive intervals are independent choices with weights \(p_{Ck}\) summing to one. These are algebraic moment identities, valid also with complex weights. Subtract the corresponding conditional mean inactive coordinates from each active column by congruence. The main diagonal block of \(M\) becomes \(\operatorname{diag}(U_j)\), and the other blocks are \(S_C\) times the interval covariance matrices. The nonzero interval vectors form unimodular triangular bases. In that basis a covariance is
\(\operatorname{diag}(p_{Ck})_{k>0}-(p_{Ck}p_{Cl})_{k,l>0}\), of determinant \(\prod_{k\ge0}p_{Ck}\). Thus
\[
 \det M=\prod_j U_j\ \prod_C\left(S_C^{d_C-1}\prod_k p_{Ck}\right).
\]
Also (4), without imposing criticality, gives \(Mv=\lambda\). To check it, the conditional mean of \(\gamma(v)\) in group \(j\) is \(a_j/U_j\), since the interval shift terms cancel the \(h_C\) corrections. Its covariance with the chain vector, multiplied by \(S_C\), equals minus \(B_C\) times the mean of the centered intervals by (4). This cancels the mean interval part in \(Mv\), leaving exactly \(\sum a_j\beta_j\). It follows that \(\lambda(v)=H\) and \(W(v)=A\). Since
\(dW=M\,d\log z+W\,dR/R\), restricting to constant \(R\) gives the critical test \(\lambda(M^{-1}\lambda)=0\) and the kernel line directly. The differential without that restriction gives the stated normal.

The [exact check](tools/check_chain_single_fold.py) independently constructs all positive roots in E6, E7 and E8, filters by active height, checks the interval descriptions against those lists, and evaluates the three moment identities and the determinant over the rationals at two choices of letters per accepted support. It passes. The common-end hypothesis covers respectively \(44/63,\ 78/127,\ 133/255\) nonempty labeled supports, including the open chamber. These counts describe which diagrams meet this sufficient condition. They say nothing about exceptions among individual weights or the status of supports handled by other proofs.

