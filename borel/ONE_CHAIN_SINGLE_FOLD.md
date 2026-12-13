# Only one inactive chain needs to meet the active diagram at a common end

## Result

Fix an irreducible reduced crystallographic root system of rank at least four. Write \(J\) for the positive Dynkin labels and \(I\) for the zero labels. Assume the weight is **not parallel to a root**. Suppose that **at least one connected component of \(I\)** is an A-chain, all of whose attachments to \(J\) meet one common end by single bonds. A singleton with single bonds counts. There is **no restriction on the other inactive components**.

For all but finitely many dominant integral weights as above, the specified nonconical branch of the logarithmic gradient of the irreducible character has just one general effective critical inverse modulo deck. It is an ordinary fold. A second effective point occurs only as the central twisted inverse when the weight is self-dual of even order modulo the root lattice.

This is a project deduction, strengthening the [common-end proof](INDEPENDENT_ZERO_SINGLE_FOLD.md) in the indicated range. It combines that proof's explicit chain coordinates with the [moment comparison and weighted separation lemma](ADJACENT_ACTIVE_SINGLE_FOLD.md). No explicit finite bound is given. The result concerns the indicated branch, with no claim of transitivity for its meridians alone. If two positive labels are adjacent, the latter reference already proves the conclusion with no restriction on inactive components. The new case of interest has separated positive labels, possibly only one.

## 1. Splitting out one chain

Retain the adjacent-active note's definitions of \(a,A,q,\Gamma_j,\beta_j,U,W,M,H,v\), now **without cutting the diagram**. Thus \(\lambda=\sum a_i\alpha_i=\sum_{j\in J}a_j\beta_j\), \(A=\sum_{j\in J}a_j\), \(q\) is the central order and \(\Gamma_j\) is the set of positive roots with active height one using \(j\). The first layer in the lowering letters \(z\) gives
\[
 W=\sum_{\gamma}z^\gamma\gamma,\quad
 M=\sum_{\gamma}z^\gamma\gamma\gamma^t,\quad
 U_j=\sum_{\gamma\in\Gamma_j}z^\gamma,\quad
 v=M^{-1}a,\quad H=a^tv.
\]
The scaled leading map has \(R^q=z^{-q\lambda}\), \(Y=-R\bar W\), with bars denoting projection modulo \(\lambda\). Take \(A>1\). We can omit the simple vertex case already proved [separately](SIMPLE_VERTEX_SINGLE_FOLD.md), in particular the single active node with no inactive components beyond this one chain.

Let the selected chain have \(d-1\) nodes, \(N\subset J\) its neighbors, \(B=\sum_N a_j,\ S=\sum_N U_j\). Number the chain from the common end and use its independent initial interval monomials \(x_k\), \(0\le k<d,\ x_0=1\), as in the common-end proof. Set
\[
 P_C=(\prod x_k)^{-1/d}\sum_k x_k,\quad
 p_k=x_k/\sum_l x_l,\quad
 h=\sum_k\frac1{d^2p_k}-1
    =\frac{(\sum x_k)(\sum 1/x_k)}{d^2}-1 .
\]
Write \(\eta_k\) for the centered interval roots, so \(\sum\eta_k=0\). The chain contributes exactly the factor \(P_C\) to the centered first layer of each \(j\in N\). To see this in arbitrary ambient type, take a root in \(\Gamma_j\) and reflect within the chain until its restriction there is antidominant. It is still positive since the active coefficient remains one. Its chain part in the simple basis is a nonnegative integral vector \(\delta\). For an incident \(j\), antidominance gives
\(\|\delta\|^2\le\delta_1\)
in the chain's squared-root-length-two normalization, since the sole bond within this root's support to the chain is simple at its first node. But
\(\|\delta\|^2=\delta_1^2+\sum_{k=1}^{d-1}(\delta_k-\delta_{k+1})^2\)
with \(\delta_d=0\), forcing zero. Its chain orbit supplies precisely the initial intervals, independently of the other coordinates. For a nonincident \(j\) the chain does not occur by connectedness.

Let \(t\) be the **remaining** inactive letters and \(P_j(t)\) the centered first-layer sums with the selected chain factor removed. Their exponent differences generate the remaining inactive lattice, by successive partial sums on shortest paths to active nodes as before. Write
\[
 U_j=z^{\beta_j} P_j(t) P_C^{\mathbf1_{j\in N}},\qquad
 m_j=D\log P_j,\quad C_j=D^2\log P_j,\quad
 C_U=\sum U_j C_j,\quad m_a=\sum a_j m_j .
\]
The derivatives refer only to \(t\). Empty remaining matrices and vectors cause no problem. Use \(U,t,x\) as independent coordinates on the open where all factors and masses are nonzero. This is a rational change in the original root torus, since one reads each active lowering letter from \(U_j\) with the inactive letters known. Fractional centerings cancel there.

By conditional means and covariances as in the two preceding notes, \(M\) is invertible also requiring \(S\ne0\) and \(C_U\) invertible. Indeed besides the mass diagonal and \(C_U\) the remaining congruence block is \(S\) times the interval covariance with determinant \(\prod p_k\) before this scaling. On this open,
\[
\begin{aligned}
 W&=\sum U_j(\beta_j+m_j)+\sum T_k\eta_k,\qquad
       T_k=S(p_k-1/d),\\
 \eta_k(v)&=\frac B{d S}\left(\frac1{p_k}-\frac1d\sum_l\frac1{p_l}\right),
 \qquad v_{\rm rem}=-C_U^{-1}m_a,\\
 \beta_j(v)&=a_j/U_j-m_j(v_{\rm rem})+\mathbf1_{j\in N}Bh/S,\\
 H&=H_0+B^2 h/S,\qquad
 H_0=\sum_j a_j^2/U_j +m_a^t C_U^{-1}m_a.
\end{aligned}                                                        \tag{1}
\]
Here \(v_{\rm rem}\) is the restriction of the log tangent to the remaining inactive coordinates. We use the closure \(\mathcal H_a\) of \(H=0\) from this open.

## 2. Irreducibility, normals and Newton dimension

These statements apply also to every limiting positive real coefficient tuple satisfying the same inactive averaging relations. All sums over active labels henceforth mean \(j\in J\).

**Irreducibility.** Set \(L=S H_0/B^2\). It is nonconstant as a function of the free \(U,t\). If there are at least two active nodes take \(t=1\) and vary the masses. If there is just one, the remaining inactive space has positive dimension and \(L=1+m_j^t C_j^{-1}m_j\) has a nonzero quadratic variation at the identity by positive covariance.

We must solve \(h=-L\). For \(d\ge3\) use the quadratic discriminant argument of the common-end note. Explicitly the equation is
\((\sum x_k)(\sum 1/x_k)=c\) with nonconstant \(c=d^2(1-L)\). Leave the final letter free and denote the preceding sums by \(P,Q\). The discriminant has simple zeros at the two general levels \(PQ=(\sqrt c\pm1)^2\). Each has simple preimages already with the other letters specialized to general constants and one left varying. The quadratic is primitive since a divisor of both \(P,Q\) cannot divide \(1+PQ-c\). This proves irreducibility.

For \(d=2\) the equation is quadratic with discriminant up to squares \(L(L-1)\). This too is nonsquare. Here are the details, including resonant coefficients.

* For a single active node, the initial form of \(L-1\) at the identity is a positive definite quadratic of rank \(r-2\ge2\). Thus the initial form of the product is nonsquare even over \(\mathbb C\).
* With at least two active nodes and \(N\ne J\), take \(t=1\) and use a coordinate \(U_j\) outside \(N\). At uniform letters \(L\) is a nonconstant affine function of \(1/U_j\), hence its product with \(L-1\) is nonsquare. Here one must account for possible singular \(C_U\) when varying \(U_j\). To justify specialization algebraically, take successive residues at the coordinates \(t_i=1\) over the field of rational functions in \(U\). The successive functions have nonzero finite values as rational functions there, since \(C_U\) is invertible for positive masses and uniform letters. A square would therefore specialize to a square. This argument applies even if a specialized zero happens to lie on \(\det C_U=0\).
* If \(N=J\), every remaining inactive component is private to exactly one active node by the tree property. Thus \(H_0=\sum_j a_j^2(1+g_j)/U_j\), \(g_j=m_j^t C_j^{-1}m_j\) on that node's private space, zero for an empty space. A general zero in the reciprocal masses is simple and avoids \(S=0\) for at least three active nodes. Indeed let one reciprocal tend to zero with all others nonzero. For two nodes avoidance only needs \(a_1^2(1+g_1)\ne a_2^2(1+g_2)\). This holds generically since at least one remaining space is nonempty by the rank bound, and each nonempty space gives an independent nonconstant \(g_j\) by its positive quadratic variation.

These discriminant arguments give a reduced irreducible graph relation over generic \(U,t\). There is no extra vertical component on the indicated open, since the coefficient of a nonconstant chain monomial in \(h+L\) is a nonzero constant. The generic solutions have \(P_C\ne0\), by nonconstancy of \(L\). Thus \(\mathcal H_a\) is irreducible, and its \(U,t\) are freely generic.

**Normals.** By (1) the \(v\)'s on this support span \(\ker\lambda\). First, put the remaining inactive letters at one. The \(\beta_j\) evaluations become
\[
                 a_j/U_j-\frac{\mathbf1_{j\in N}}{B}
                                      \sum_l a_l^2/U_l.
\]
For at least two active nodes general masses are allowed there and these evaluations fill the required hyperplane. For just one there is no such direction to supply. Second, the inactive Weyl group preserves the support. Averaging removes all inactive contributions while keeping the \(\beta_j\) evaluations. On each irreducible inactive component the \(v\)'s have some nonzero projection. This follows on the selected chain from nonuniform \(p\), and elsewhere from \(v_{\rm rem}\) by varying \(t\) near one with positive masses. Its derivative \(-C_U^{-1}\sum a_j C_j\) is invertible there. Taking differences under each component separately supplies its full reflection representation.

**Newton dimension.** The connected diagonal torus preserving the support has just the simultaneous active scaling. To prove this, its Lie algebra is stable under the inactive Weyl group. If any velocity has a nonzero inactive projection, the whole corresponding reflection space belongs to that Lie algebra. Such directions hold all centered active letters \(z^{\beta_j}\) fixed.

There can be no free scaling in the selected chain. When \(N=J\), holding the remaining letters fixed and varying the chain with centered active letters fixed, every mass has a common factor \(P_C\). Multiplying \(H\) by it leaves a constant plus a generically nonzero multiple of \(h\). When \(N\ne J\), set the remaining letters uniform as in the normal test and vary the chain in the same way. Now \(P_C H\) is a constant plus a nonzero multiple of \(h\) plus a multiple of \(P_C\). These cannot cancel identically, since the centered interval monomials have a nonintegral shift in the chain lattice, while \(h\) has nonconstant integral powers.

Nor can there be free scaling on any other inactive component. Choose \(U_j=a_j\) and uniformly set the remaining letters to one, at first allowing nearby generic masses. Keep the chain and centered active letters fixed and vary \(t\). At uniform letters all \(m_j=0\), and a log variation of a remaining letter changes \(\log U_j\) first at second order, by \(C_j\). The second derivative of \(H\) on such velocities has matrix
\[
 -\sum_j (a_j^2/U_j) C_j+2 C_a C_U^{-1} C_a
       +\left(\sum_j a_j^2/U_j\right)
                          \frac{\sum_{j\in N}U_j C_j}{S},
 \qquad C_a=\sum a_j C_j,
\]
using \(H=0\) for the chain term. At the specified masses this is positive definite. For at least two active nodes one may take nearby masses with valid chain solutions and obtain the contradiction.

For one active node the same exclusion is immediate without specializing the chain. Multiplying \(H\) by the sole mass gives, up to \(a_j^2\), the function
\[
                    1+m_j^t C_j^{-1}m_j+h .
\]
Since \(t\) is free on the support, any free scaling in one component, with the chain fixed, would annihilate the middle rational function identically on the whole \(t\)-torus. Its positive definite quadratic term at one excludes this.

Only active velocities remain. With \(t,x\) fixed, preservation requires \(S H_0\) invariant under that scaling, identically as a function of \(U,t\), since these are freely generic. At \(t=1\) every \(U_i/U_j\) with \(i\in N\) and \(i\ne j\) occurs. Thus all the velocities are equal. As in the adjacent-active proof, the stabilizer calculation proves Newton dimension \(r-1\). In particular no nonconstant monomial is constant on the support.

## 3. Ordinary folds

The same bordered determinant calculation applies. The conormal is \(((A-1)/R,v/R)\), pairing to \(-1\) with the limiting target. We must check \(D_vH\ne0\) generally. When this holds, the nonconical ordinary branch continues to the true map and the map from the support to \(\bar W\) is generically étale.

First use \(t=1\). These uniform remaining coordinates are preserved infinitesimally by the kernel, by (1). Along the kernel, \(D_vW=Mv=a\), so
\[
         \dot U_j=a_j,\qquad \dot T_k=0,\qquad D_v z^{q\lambda}=0 .
\]
The specialized equation \(h=-S(\sum a_j^2/U_j)/B^2\) is smooth at general chain solutions when there are at least two active nodes, since the right side varies with \(U\). With one active node and \(d\ge3\), it amounts to \(\sum 1/x_k=0\) away from the zero sum of the \(x_k\), again smooth and nonempty. Thus in these cases identically vanishing \(D_vH\) would integrate locally along the critical set to a displacement line in \(U,T\) preserving \(z^{q\lambda}\). But \(p_k=1/d+T_k/S\) tends to \(1/d\) at large displacement and all the masses grow linearly. Since \(t=1\),
\[
     z^{q\lambda}=\text{constant}\cdot
                     \prod_j U_j^{q a_j}\prod_k p_k^{q B/d}.
\]
The exponents are integral since \(a_i=B/d\) at the far chain end. Thus the function cannot remain constant.

With one active node and \(d=2\), take \(t=\exp(\epsilon g)\) for a nonzero real log direction \(g\), and \(x_1=-\exp(\delta)\). Write \(c=g^t C_j(1)g>0\). The last displayed critical function of Section 2 is
\[
                      -\delta^2/4+c\epsilon^2+
                                      O((|\epsilon|+|\delta|)^3)
\]
since \(1+h=-\sinh^2(\delta/2)\). It has a branch \(\delta=2\sqrt c\,\epsilon+O(\epsilon^2)\). From (1), after scaling the kernel by \(U_j/a_j\), its \(\delta\) component is \(\delta+O(\delta^2)\) and its remaining log component is \(-\epsilon g+O(\epsilon^2)\). Differentiation of the critical function therefore gives \(-4c\epsilon^2+O(\epsilon^3)\), nonzero. This completes the fold test.


## 4. Leading competitors and the sign of the chain mass

The [adjacent-active proof, Sections 4–5](ADJACENT_ACTIVE_SINGLE_FOLD.md) applies without a cut to all preliminary competitors. Its tests before comparing equal orders need only a regular leading normal, nonparallelism of \(\lambda\) to a root, and reducedness of face and first-layer polynomials. The regular normal is available by Section 2, and those reducedness proofs use no cut. Thus an additional competitor either gives the dimension loss needed in the last section or must have the same vertex and orders. An opposite vertex is treated by inversion with negated target, requiring the usual comparison of power lifts at the end.

Use primes for competing leading coordinates in this latter test. As in the adjacent-active proof, the common target and common limiting normal give
\[
 W'=W+b a,\qquad M'v=a .
\]
Thus \(U'_j=U_j+b a_j\) and \(T'_k=T_k\). These relations still make sense at zero layer factors by reading moments polynomially. Put
\[
          Z_k=S/d+T_k,\qquad Z'_k=S'/d+T_k .
\]
At a general original point all \(T\)'s are distinct and nonzero. This follows by permutation symmetry and the nonconstant chain level. Both \(Z,Z'\) are scalar multiples of the interval tuple because the selected chain factors from each incident term, even when its character vanishes. Thus every entry is nonzero. In particular any difference of \(\eta\)-evaluations in (1) satisfies
\[
          \eta_k(v)-\eta_l(v)
             =\frac B d \left(\frac1{Z_k}-\frac1{Z_l}\right)
             =\frac B d \left(\frac1{Z'_k}-\frac1{Z'_l}\right).
                                                                    \tag{2}
\]

Here is a verification at possible singular competitors. If the competing chain sum is nonzero, \(S'=0\) would force every \(T'\) to vanish. Otherwise conditional moments with respect to just the chain give (2) from \(M'v=a\), regardless of invertibility in the rest. More explicitly, group \(M'v\) by its chain interval \(k\), among the incident terms only. The summed contributions to its \(\beta\)-coordinates total \(B\) over all intervals. Their totals per interval must be equal, since the chain projection of \(a\) in the centered basis is zero. Each total is \(Z'_k(\eta_k(v)+c_*)\) for a scalar \(c_*\) independent of \(k\), by the interval factorization. This description also covers zero chain sum, proving (2) directly without dividing by \(S'\).

For \(d\ge3\), ratios in (2) recover \(S\) using three indices. For \(d=2\) they recover \(S^2\). Thus either \(b=0\), or \(d=2\) and
\[
                      b=-2S/B,\qquad p'_k=1-p_k .
                                                                  \tag{3}
\]
In both cases all \(U'_j\ne0\) generically, since in (3) their tuple is an invertible linear reflection of the free \(U\). Thus all competing factors are now units and none of their logarithmic derivatives creates an omitted case.

Take an integer \(m\) divisible enough to clear all centered exponents, a multiple of \(2q\), with every \(m a_j\) integral and \(m B\) even. Use
\[
                 Q(t)=\prod_j P_j(t)^{m a_j},\qquad
                 L_U(t)=\sum U_j m_j(t).
\]
The lift equations, after raising to this power, and equality of remaining components give
\[
       \frac{Q(t')}{Q(t)}=\prod_j(U'_j/U_j)^{m a_j},\qquad
                       L_{U'}(t')=L_U(t).                        \tag{4}
\]
Indeed the chain contribution \(P_C^{m B}\) agrees in both cases, since (3) inverts the single chain letter and the even power absorbs any centering choice. Taking a multiple of \(2q\) also works when comparing opposite vertices.

If \(b=0\), the weighted separation lemma in the adjacent-active note applies to (4). The required independence of \(U,t\) was proved in Section 2. Thus \(t'=t\), all the chain letters agree by \(Z'=Z\), and the original active letters are recovered from the masses. This resolves the comparison except for (3).

## 5. Excluding the negative displacement with at least two active nodes

First let \(N\ne J\). In (3), write \(U'=D U\) with the constant involution
\(D U=U-2a S/B\) on active tuples. We use (4) over generic **independent** \(U,t\). Specialize \(U\) along a generic line to the active tuple \(a\), so \(U'\to-a\). As in the weighted separation lemma, \(t'\) cannot escape. Indeed the residue pairing using \(L_U(t)=L_{U'}(t')\) gives zero, since \(\sum a_j\operatorname{ord}P_j(t')=0\) by the product ratio, a unit at this specialization. The limiting \(L_a(t)\) is generic by the covariance test. This forces order vector zero, and the product makes every remaining factor a unit. At specialization write \(t'\) also for the resulting generic algebraic point. We have
\[
        p=L_a(t)=-L_a(t'),\qquad Q(t')/Q(t)=\text{constant}.
\]
Both derivatives \(C_a(t)\), \(C_a(t')\) are invertible since both points give generic derivative coordinates.

Differentiate (4) **before** specialization with respect to a mass \(U_k\), \(k\notin N\), keeping \(t\) fixed. Since \(\partial_k U'=e_k\), the derivative of \(\log t'\) has finite specialization \(w\) given by
\[
             C_a(t')w=m_k(t')-m_k(t).
\]
This follows by inverting the limiting derivative matrix, so no regularity of an unchosen branch is needed. But logarithmic differentiation of the product identity gives
\[
                        L_a(t')^t w=-2 .                        \tag{5}
\]
In zero remaining dimension this is already impossible.

In positive dimension use the radial derivative argument on the specialized correspondence. Here it is the coordinatewise **product** \(t t'\) that is constant on each lifted generic ray. Indeed \(p\cdot d\log(tt')=0\) from the two specialized identities. As in the separation lemma, symmetry after exterior differentiation shows each product entry algebraic over the projective direction field. Choose the general ray with \(t'\) approaching the identity as \(p\to0\). This is legitimate since \(t'\) itself is a generic torus point. Embed its field by the formal inverse at one and extend to the finite correspondence field. Along this ray \(t\) consequently has a nonzero finite limit in each letter, the quotient of a nonzero algebraic angular constant by a unit approaching one. Its \(Q\) remains nonzero by the constant ratio. Thus all terms on the right of the derivative equation for \(w\) stay bounded, while \(C_a(t')\) tends to an invertible matrix. This contradicts (5) as \(L_a(t')\to0\).

Now suppose \(N=J\). As in Section 2 each remaining component is private to one active node, and equality of the remaining contributions in \(W'=W+b a\) gives
\[
                      U'_j m_j(t')=U_j m_j(t)
\]
individually. Let \(h_v\) denote the mean centered chain evaluation \(\sum p_k\eta_k(v)\). By (1) and criticality,
\[
 h_v=-Bh/S=H_0/B,\qquad
 \beta_j(v)=a_j(1+g_j)/U_j-h_v .
\]
Under (3) the chain mean changes sign. Compare the two active equations of \(Mv=M'v=a\), using the individual remaining equalities. They require
\[
           (U'_j-U_j)\frac{a_j(1+g_j)}{U_j}
                         =2U'_j H_0/B\qquad\text{for every }j .
\]
If any remaining component is present, vary its nonconstant \(g_k\) in the equation for \(j\ne k\). Only the right side varies, an impossibility. Otherwise there are at least three active nodes by rank. Choose masses with \(U'_j=0\), every \(U_i\ne0\) and \(S\ne0\). This is possible since the row \(U_j-2a_j S/B\) involves at least two other variables and is not proportional to \(S\). Testing the necessary rational identity there gives a contradiction.

## 6. One active node and a use of the second character layer

It remains to exclude (3) when there is just one active node. In this case it simply gives \(U'=-U\). The selected chain has one node. The weight varies on a fixed ray, so \(a=A a^0\) for a fixed tuple \(a^0\) of active height one. Crucially, **there are only finitely many candidate leading correspondences independently of \(A\)**. The first-layer support is fixed since its equation is homogeneous in \(a\). For each general point of it the chain letter inverts and the remaining condition of (4) is
\[
                          m_j(t')=-m_j(t)
\]
for the sole \(j\). This is generically finite by the covariance test and free variation of \(t\). The remaining active letter follows from \(U'=-U\). Thus we can work on finitely many fixed algebraic covers of the leading support, discarding any extra lift conditions for this finiteness claim.

Any genuinely competing generic correspondence has a simple fold on its second side too. The remaining \(t'\) is generic, its covariance invertible and the other mass and chain entries are units with \(S'\ne0\). Thus \(M'\) is invertible. From \(M'v=a\), the competitor lies on \(H=0\), hence on the same irreducible support. It varies dominantly there because \(\bar W\) agrees and is generically étale on that support. The general fold check therefore applies.

For all sufficiently large labels the first two coefficients of the normalized character are fixed Laurent polynomials
\[
                   1+\epsilon U+\epsilon^2 f_2(z)+\cdots .
\]
Indeed every Weyl numerator term using the active reflection has deficit at least the shifted active label. Up to degree two only the inactive denominator remains in the numerator. Write \(W_2=D f_2\) in all root coordinates. Choose the target radial coordinate by active height divided by \(A\). The first-order correction to the leading scaled map at a fixed source is
\[
                 (R(1-1/A)U,\ -R\bar W_2).
\]
This follows immediately by differentiating the character in Laurent letters before scaling. The first term uses the active height one of the first layer. The second uses that the vertex multiple disappears modulo \(\lambda\).

If another critical restriction gives the **same actual branch**, these two corrections must agree after pairing with \(n=((A-1)/R,v/R)\). To justify the comparison, use target coordinates on the tangent hyperplane and lift the two critical restrictions there. They are locally invertible at both simple folds and hence continue analytically with \(\epsilon\). Any source motion at first order lies in the kernel of the normal pairing on the differential. So equality forces equality of the paired first derivatives. The same reasoning works on an opposite vertex by inversion and multiplying its whole scaled output by minus one, so its oriented leading radial scalar is again \(R\).

Divide the resulting identity by \(A\), recalling \(v=A M^{-1}a^0\). It requires
\[
       2(1-1/A)^2 U=(M^{-1}a^0)^t\big(W_2(z)-W_2(z')\big).
\]
The right side is fixed on each candidate correspondence. The left side has \(U\ne0\) and its scalar is strictly increasing for \(A>1\). Therefore **at most one** such \(A\) can work generically per correspondence. Removing finitely many weights proves the exclusion. This step uses the true second layer. The leading signed comparison by itself would not justify it.

## 7. Closing the proof

The same-vertex comparison now fixes all lowering letters and \(R\), hence the effective lift. Local uniqueness follows by the ordinary fold test. In the opposite case the fixed letters require the negated lift, possible exactly for even \(q\) in the self-dual case, giving the stated mate.

For any remaining competitor apply the bounded-curve, successive truncation and unit argument of [the adjacent-active proof, Section 5](ADJACENT_ACTIVE_SINGLE_FOLD.md). Its hypotheses hold here. In particular

* the support is irreducible of bounded degree and \(\bar W\) locally isolates the chosen leading lift on it, since \(D_vH\ne0\),
* the full Newton dimension \(r-1\) and spanning normals persist for every normalized positive limit by Section 2, and general smooth points lift through parameter change by the reduced equation \(h+L=0\),
* the first omitted numerator discrepancy is again \(-D_v(B_h/D_0)\), since the scaled conormal has the same formula and the height-zero numerator is the entire inactive denominator.

For one active node make the one modification to the invisible-group argument already given at the end of the common-end proof. If bounded exponent differences span all \(r-1\) height-zero directions, then their common Weyl translate of a proper stabilizer span must be the inactive root span. The limiting stabilizer is exactly the inactive Weyl group on this fixed ray. The translating Weyl element thus preserves the line of the weight and acts on it by \(1\) or \(-1\). The corresponding deficits are either bounded or \(2\lambda\) plus bounded terms, and their monomial heights are controlled by \(R^q z^{q\lambda}=1\). In lower span dimension the ordinary Newton test applies. Consequently the same propagation argument excludes every sequence of extra critical inverses of unbounded weight, completing the proof.



## Checks and remaining diagrams

The [independent exact test](tools/check_one_chain_single_fold.py) constructs roots by reflections and tries every eligible chain for every nonempty labeled support in A6, B6, C6, D6, F4, E6, E7 and E8. It verifies the chain factorization by comparing the actual root sets with the Cartesian products, and checks the centered formulas against a direct rational solve of the uncentered moment matrix. The test passes. These arithmetic checks do not establish generic separation on their own.

Combining just this condition and the adjacent-active condition covers \(56/63\) supports in E6, \(120/127\) in E7 and \(245/255\) in E8. No covered E support needs an additional exclusion for a root-parallel ray. In Bourbaki numbering the missed supports in E6 and E7 are precisely the nonempty subsets of the three leaves. In E8 those subsets and \(\{5,8\},\{1,5,8\},\{1,2,5,8\}\) are missed. These counts refer to sufficient conditions for a finite-exception result. They do not count established symmetric groups or decide the status under other methods.

