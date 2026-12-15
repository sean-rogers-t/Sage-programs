# Stretching any multiple of any fundamental weight in B and C

Let \(R=B_r,C_r\) with standard vector numbering, \(r\ge3\), and let \(R'\) be either a uniform stretch by \(m\ge2\) or the dual stretch by \(m\) at long roots and \(2m\) at short roots. Write \(\alpha_i'=m_i\alpha_i\). Put \(\nu=d\omega_k'\), \(1\le k\le r,\ d\ge1\), and take the irreducible character \(\Phi\) for \(R\) with labels
\[
                  \lambda_i=m_i(1+d\,\mathbf1_{i=k})-1.
\]
Use the Weyl factorization
\[
 \Phi=\Theta\chi'_\nu,\qquad
 \Theta=t^{\rho'-\rho}\prod_{\beta>0} S_{m_\beta-1}(t^{-\beta}),
 \qquad S_l(x)=1+x+\cdots+x^l .
\]
There is one normalization. For **transformed** type \(R'=B_r\), \(k=r\) and \(d\) odd, double the stretch of the transformed short roots, change \(R'\) to C and replace \(d\) by \((d-1)/2\). This keeps every \(\lambda_i\) and absorbs a further product of strings into \(\Theta\). In particular this convention includes the case of a spin column. If the new \(d\) is zero use the [binomial theorem](BINOMIAL_CHARACTER_CLASSIFICATION.md).

**Determinant theorem.** With this convention the logarithmic Hessian determinant of \(\Phi\) is exactly \(\Theta^{r-2}\) times one reduced irreducible Laurent polynomial, up to units, also on every connected torus cover. The components removed in \(\Theta\) have gradient images contained in root lines.

**Monodromy.** When a separation theorem applies, there is exactly one nonconical branch divisor for the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) on the ordered Cartan. The effective group on \(M\) inverse points is \(S_M\) for trivial central character. Otherwise there is a central twisted inversion, and the group consists of all permutations of its pairs with even total flips. The Weyl group contains inversion in B,C and the simply connected centers have order two. Here we can use either [smooth proper face separation](STRETCHED_VERTEX_SEPARATION.md) or [exterior node separation](STRETCHED_COLUMN_NODES.md). In particular this gives the result for all stretched rows, and for single exterior columns of lengths \(2,3,r-1,r\) in the transformed type, with the primitive exterior convention in C. In B the top **exterior** column is \(2\omega_r'\). The residual node test also covers any additional lengths satisfying its stated hypothesis.

Indeed the log gradient gives the torus map up to scalar by the [weight formula](https://arxiv.org/abs/1701.01538). The proof of the group deduction is as for [stretched rows](STRETCHED_ROW_DETERMINANT.md), using the [nonproper locus bound](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) and [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). On connected torus lifts this also gives all permutations of deck orbits and all shifts of trivial abelianized total, up to choice of origins. We leave the remaining total and any degree count to separate arguments. For general \(d\) the determinant theorem here is unconditional. We do not infer fold separation solely from irreducibility.

These are project deductions using ordinary Weyl and highest-weight theory, the prior local determinant lemmas linked below and the indicated separation inputs. There is no claim of publication priority.

## Edge reduction

In rank three the theorem follows from [the regular determinant proof](BC3_REGULAR_DETERMINANT.md). To see the normalization directly, write the transformed vector coordinates of \(\rho'+\nu\) in the usual units for its type. Consecutive differences equal one except possibly at \(k\), the difference there being \(1+d\) if \(k<r\). When \(k=r\) the last coordinate is \(1+d\) in C or \((1+d)/2\) in B. Thus the pairings with the coroots of either transformed length have gcd one. For the pair directions use at least one unchanged difference. For the axial directions use the unchanged final label, or in the terminal case use consecutive differences in C and odd doubled coordinates with consecutive differences two in B. Scaling back multiplies the gcd by the corresponding stretch. Hence the rank-three binomial divisor is exactly the one above.

Take \(r\ge4\) and use the vertex, edge and winding arguments from the row theorem. The vertex has strictly positive labels and all stretches are at least two. Thus there is one distinguished factor of multiplicity one, common to all chambers. Once there is no further factor in the root-coordinate Laurent ring, the winding argument proves the assertion on all covers. Work at a chamber vertex in variables \(x_i=t^{-\alpha_i}\), and write \(a_i>0\) for the coefficients of \(\lambda\) in simple roots. Any further factor can be normalized to a polynomial with nonzero constant term. It must have a nonzero root on some edge, allowing all Weyl translates. Put \(x=x_i\) on the edge, \(y\) for all remaining positions and
\[
 L_j(x)=S_{-\langle\alpha_j,\alpha_i^\vee\rangle}(x),\qquad
 f=\Phi/t^\lambda,\quad P_i=\lambda_i+1 .
\]
The leading transverse coefficients are as in the row proof, with central string \(S_{P_i-1}\), first neighbor layers \(L_j\), and the corresponding heights. The same argument excludes the isolated zeros off the unit circle. The remaining possibilities are

* a common layer root \(-1\) when both neighbors have \(L=1+x\),
* on the active edge \(i=k\), a genuine transformed string zero
  \[
                \xi=x_0^{m_k}\ne1,\qquad \xi^{d+1}=1 .
  \]

We first exclude the first possibility where the normalized transformed character is a unit. We then exclude the second except for a possible shared \(-1\), and handle that by comparing the local order with the Newton polygon of a whole rank-two face.

## Common layer when the transformed character is a unit

Take \(x=-1,\ P=P_i\) and two neighbors \(y,z\) with \(L=1+x\), of heights \(a,b\) respectively. Name them so that \(y\) is across a single bond and has a further neighbor \(u\) on its side. This is always possible. A tested double bond occurs only in B, at the final \(z\).

Use the two-neighbor calculation at (6) in the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md). The regular logarithm means the log of \(f/S_{P-1}\). Its pure square coefficients at this point are
\[
 b_j=1-\delta_j-\mathbf1_{P_j=2}(1+2/P),\qquad j=y,z ,
\]
where \(\delta_j=1\) for a double bond and zero otherwise. Indeed the denominator contributes \(1-\delta_j\), as in that calculation. A numerator correction at \(j\) is possible only if \(P_j=2\). By the rank-two reflection formula the coefficient in the numerator is then \(-(1-x^{P+2})\), relative to \(1-x^P\). Here \(P\) is even whenever such a correction occurs, by the stretch conventions. The regular quotient gives the displayed term. More explicitly these are the only two terms at transverse exponent two since a reduced word lowering at \(j\) must first use its shifted label, and any further action on that side or prior lowering at the center increases the transverse cost. Equivalently one can pair the two terms \(s_j,s_i s_j\) and inspect the remaining rank-two words. At exponent one the numerator has no terms.

When \(P\) is odd set \(\tau=1+4/(P^2-1)\), otherwise set \(\tau=1\). The same quadratic test excludes the root if
\[
        (4b_y+2-\tau)a^2+(4b_z+2-\tau)b^2-2\tau ab\ne0.            \tag{1}
\]
For odd \(P\) both pure coefficients are one apart from the possible double bond where \(b_z=0\). Even in that case \(\tau\le3/2\) gives a lower bound \((3a-b)^2/2>0\). Indeed \(1<b/a<r/(r-2)\le2\) here by summing the strictly decreasing positive vector coordinates of \(\lambda\).

For even \(P\) we give a uniform test which works even when (1) vanishes. Keep the other coordinates small and generally nonzero at \(y=z=0\). At this slice the central variable separates from the two sets of other variables. The log Hessian on these other positions is invertible generically since it starts with its coordinate diagonal. The first layers in the regular logarithm are
\[
                    (1+x)(T_y y+T_z z),
\]
with \(T_y,T_z\) independent of \(x\), each a unit at the origin in the other variables. For the denominator, roots with coefficient one at the neighbor pair off with central exponents zero and one. This also follows by the central reflection, since a higher exponent would be sent to a negative one. There is no numerator correction relative to the separated slice since no simple exponent can be one in a shifted deficit.

Write \(B_y,B_z,B_{yz}\) for the coefficients of \(y^2,z^2,yz\) at \(x=-1\) in the regular logarithm. These coefficients are regular in the other variables, since the central arrangement string is removed exactly and the transformed factor is a unit. Now vary just the further neighbor \(u\) on the \(y\)-side, all other extra coordinates zero. To order one in \(u\),
\[
 T_y=1+u,\quad T_z=1,\quad B_y=b_y+\eta u,\quad
 B_z=b_z,\qquad B_{yz}=-(1+u),
\]
where \(\eta=1\) only if \(u\) is the final C long node, and is zero otherwise. This is a small root count. The intervals extending to \(u\) give the first-layer and the mixed terms. For the pure coefficient there are no roots with exponents \(2,1\) on \(y,u\) except in the stated C case where the three possible central exponents \(0,1,2\) contribute \(1-1+1\). For the mixed term with one at both neighbors and at \(u\), the central exponent is exactly one by the ordinary lists of B and C roots. Again there is no numerator correction linear in \(u\).

Eliminate the other-coordinate block as in the [type A displacement argument](STRETCHED_A_COLUMN_DETERMINANT.md). The central double pole cancels against the two remaining central string factors. In \(w=x+1,y,z\) the initial quadratic has coefficient of \(w\) proportional to \(b^2T_y y+a^2T_z z\). Its constant part in \(w\) in the same units is
\[
           4b^2 B_y y^2+4a^2 B_z z^2+(a-b)^2 B_{yz} yz .
\]
Indeed the mixed entries between the two neighbors and the other positions have order at least two, those from the central position at least one, so they give no leading correction. This is a primitive linear polynomial in \(w\) for general choices. After rescaling \(y,z\) by \(T_y,T_z\), respectively, and imposing vanishing of the linear part, only \(B_y/T_y^2\) varies to first order in \(u\). Its derivative \(\eta-2b_y\) is nonzero since \(b_y\) is one or negative.

For completeness an extra factor with this edge root would still pass through the displaced point. On \(y=z=0\) the distinguished factor vanishes identically by the independent-column expansion and nonvanishing at the vertex of all other factors. Hence every extra factor on that slice divides both linear coefficients of the residual determinant. The coefficient of \(y\) there is obtained by multiplying the missing \(z\)-height squared, the \(y\) layer, the central log Hessian, the independent other-block determinant and the character powers with the prescribed string division. After canceling the central double pole and ignoring factors independent of \(x\), this has exactly the one simple root \(x=-1\) locally, uniformly for the small other coordinates. Indeed the central character and arrangement separate on this slice and the transformed character there stays a unit. The edge root of the extra factor would be simple, so it would persist precisely there. The irreducible initial quadratic rules this out, since the distinguished factor vanishes there too.

## The transformed character root and its path coefficients

Take the active edge at a genuine transformed string zero. Put \(N=r-1\) and
\[
 w=f,\quad x=x_0\exp X(w,y),\quad X_0(y)=X(0,y),\quad
 B_*=(x\partial_x f)(x_0,0)\ne0 .
\]
The normalized arrangement is a unit. Thus \(X_0\) is found by setting just the normalized transformed character to zero.

For a position \(j\ne k\), let \(U_j\) be the product of \(y_l^{m_l}\) along its path from \(k\), omitting \(k\). Every term of \(X_0\) using \(j\) is divisible by \(U_j\). This follows first for the transformed character before implicit inversion. In any nonzero lowering word one must begin at \(k\) and reach \(j\) along that entire path. Indeed the first use of any position before a neighbor has been used would commute to the highest vector and kill it. Products and the implicit solution preserve the asserted divisibility.

For the first neighbor of this path define
\[
               h=-\langle\alpha_{\rm neighbor}',(\alpha_k')^\vee\rangle .
\]
At the edge value the coefficient of \(U_j\) in the normalized transformed character is \(-S_{h-1}(\xi)\). To check this first stop at the immediate neighbor. Its numerator coefficient in the transformed Weyl formula is \(-(1-\xi^{d+1+h})\), by the same two reflections, now with transverse shifted label one. Divide by \(1-\xi\). There is no regular denominator correction from the zero edge value. The multiplicities for extending to a further \(j\) with every path node used once are exactly the same as at the first neighbor. Indeed those further steps must occur in outward order, and commute with any remaining active lowerings. Conversely the successive applications are injective on these spaces by the simple \(\mathfrak{sl}_2\) strings, since the pairing at each new node is strictly positive before its first use. This argument applies separately at every total active deficit. No product of earlier implicit terms alone reaches \(j\), so
\[
           B_*[U_j] X_0=S_{m_k-1}(x_0) S_{h-1}(\xi).              \tag{2}
\]

### A delayed terminal position

The right side of (2) can vanish only for transformed C, \(k=r-1\), at the terminal neighbor \(z\) with \(\xi=-1\) and \(d\) odd. The corresponding transformed B short terminal situation has already been normalized away. Call the other neighbor \(y\). In this case **replace**
\[
             U_z\ \text{by}\ y^{m_y} z^{m_z},
             \qquad S_{h-1}(\xi)\ \text{by}\ 2/(d+1)
                       \quad\text{for this position in (2)}.       \tag{3}
\]
All the divisibility and nonzero coefficient conclusions then hold.

To see the divisibility, set \(y=0\). The transformed character reduces to its last two positions since the active node is there. The ratio \(\xi=-1\) solves its zero equation identically in \(z\). For the C2 numerator this follows by reflection in the active root since the two signed alternant entries \(d+2,1\) are both odd and the active exponents of paired terms therefore have the same parity. Thus \(X_0|_{y=0}=0\) by the simple root. For the coefficient restrict to C3 with alternant entries \(d+3,d+2,1\), and put \(q=d+1,\ Y=y^{m_y}, Z=z^{m_z}, v=x^{m_k}\). Modulo \(Y^2,Z^2\) the normalized numerator is
\[
 (1-v^q)-Z(1-v^{q+2})
       +Y[-(1-v^{q+1})+Z(1-v^{q+3})].
\]
Indeed fixing the first deficit zero or one selects the first or second entry in the first position. The only sign change of terminal deficit at most one uses the entry one. At \(v=-1\) the derivative in \(v\) of the \(Y\)-free part is \(q-(q+2)Z\) and the \(Y\) coefficient is \(-2(1-Z)\). Implicit inversion therefore gives the \(YZ\) coefficient of \(X_0\) equal to \(2/q\) times the \(Y\) coefficient, proving (3).

## Ordinary scale tests

We exclude all genuinely transformed roots except possibly \(-1\) with **two** vanishing first layers. Set \(y_j=\epsilon Y_j\) with independent directions \(Y_j\). For each position define
\[
 s_j=\deg U_j,\qquad d_j=L_j(x_0)Y_j,\qquad
 P_j^*=m_j^2 B_*[U_j]X_0\cdot U_j(Y).
\]
The earlier meaning of \(P_i\) as shifted label is separate. At each attained \(s\) let \(T=\{j:s_j\ge s\}\), \(A=\{j:s_j=s\}\). There are at most two positions in \(A\). Use \(w=\epsilon^{s-1}Z\). For \(|T|\ge2\), up to scalar and a parameter power the first determinant test is the restriction to the height hyperplane \(a_T^\perp\) of the diagonal form with entries
\[
         g_j=Zd_j-\mathbf1_{j\in A} P_j^*,\qquad j\in T .
\]
In particular the polynomial being tested is
\[
                        \sum_{j\in T}a_j^2\prod_{l\in T,\ l\ne j}g_l. \tag{4}
\]
Each simple nonzero root gives an actual small determinant root with that leading coefficient at order \(s-1\). These assertions follow from (1)–(3) of the [row proof](STRETCHED_ROW_DETERMINANT.md) and the simultaneous-pivot argument of the [A-column proof](STRETCHED_A_COLUMN_DETERMINANT.md). Their precise inputs here are that \(f_x\) is a unit, the linear terms in the logarithm of \(x f_x\) at \(w=0\) are \(L_j(x_0)y_j\), and every term of \(X_0\) involving a position is divisible by its indicated monomial with nonzero coefficient there. Each such monomial uses only earlier positions apart from that position itself, also in (3). Thus the new angular pivots at each earlier scale have invertible diagonal leading part. Eliminating them changes the later entries only at higher order. The mixed column with the first direction tends to a multiple of the tail heights. Restriction gives (4) by the adjugate expansion, with the squared exponent \(m_j^2\) from the two angular log derivatives. None of these estimates requires equal stretches.

By the edge leading term, after removing \(\epsilon^{N-1}\), there are exactly \(N-1\) roots near \(w=0\), counted with multiplicity, when at most one layer vanishes. As in the A-column argument, an extra factor through the edge root would select a nonempty set of them by preparation in \(w\). Every coefficient of the sum of the selected roots as a series in \(\epsilon\) would have to be polynomial in the \(Y_j\). We use this condition on the first nonzero scale selected.

Here are the possible zero layers in the ordinary tests. At a terminal active edge the single neighbor may have vanishing \(L\), but arrives first. At an interior edge with just one vanishing layer one must be at the C penultimate position, with neighbor layers \(1+x,\ 1+x+x^2\). At \(-1\) a genuine zero requires the uniform stretch with \(m\) odd, and the vanishing left layer arrives first even in (3). At a primitive cube root, the vanishing right layer arrives at least as early as the left, also in the dual stretch. Thus an isolated zero always belongs to the first arriving set.

We give the polynomial exclusions to check all ties and degeneracies.

1. **One arrival with later positions.** There is one simple nonzero root, as at (4) of the row proof. If the arriving \(d_j\ne0\), the root has a pole in the arriving variable. Otherwise it has poles at later coordinate zeros. Indeed its monomial uses no later position.
2. **Two arrivals with later positions.** Number them locally \(1,2\). Put \(W=\sum_{l\in T\setminus A}a_l^2/d_l\). It can replace one independent later direction rationally. After discarding zero roots the equation is
   \[
                Wg_1g_2+Z(a_1^2 g_2+a_2^2 g_1)=0 .               \tag{5}
   \]
   It is quadratic, primitive linear in \(W\) and hence irreducible over the direction field. Indeed at any root of one nonconstant \(g_j\), the second summand is nonzero. If both are nonconstant their roots differ by the independent monomials, each using a positive power of its own free direction after division by \(d_j\). Thus both roots must be taken together. When just one \(d_j\) vanishes, their sum has a nonzero term proportional to \(W\), and hence a later coordinate pole. When neither vanishes, their sum has a genuine pole at \(W+\sum_{j=1,2}a_j^2/d_j=0\), provided
   \[
                    \sum_{j=1,2}a_j^2 P_j^*/d_j^2 \ne0.            \tag{6}
   \]
   This pole occurs at nonzero coordinates by solving for the chosen later variable. The noncancellation is immediate from distinct monomials unless both arrivals have stretch two and identical preceding path factors.

   The two arms are disjoint except for (3). Thus the only possible coincidences are the two immediate neighbors or, under (3), a second left position and the terminal right. We handle that delayed coincidence explicitly below. For immediate neighbors the constants in (6) have the same phase unless one is across a double bond with \(k=r-1\). Simultaneous stretches two there require the uniform stretch. The only new ratio, in C, is
   \[
          (1+\xi)(1+x_0)^2/(1+x_0+x_0^2)^2,\qquad \xi=x_0^2 .
   \]
   It cannot cause cancellation. Send \(x_0\) by a cyclotomic automorphism to the principal primitive root of its order. Orders at most four are excluded by the genuine-root, nonzero-layer and non-delayed conditions. For order at least five the displayed ratio becomes positive real, as seen by taking out the half-angle phases.

   In the delayed coincidence with stretches two and common preceding path, the right layer is \(L_z=1+x_0+x_0^2\), where \(x_0=\pm i\), so \(L_z^2=-1\). Here (6) could fail if the left and right heights and coefficients balance. The following exact check treats every rank. The active position is \(r-1\) in uniform C, \(m=2\). Write \(a=a_{r-3}, b=a_r,\ H=(d+1)/2\). By (3) cancellation means
   \[
                              H a^2=b^2 .                           \tag{7}
   \]
   If there are later positions then \(r\ge5\). The vector entries are \(r+2d,r-1+2d,\ldots,2+2d,1\). Thus \(a\) is the sum of the first \(r-3\), and \(b\) half the total. For \(r\ge6\), \(a>b\), which excludes (7). For \(r=5\), \(b/a=(15+8d)/(18+8d)<1\) too. This proves (6) in the last case.
3. **Two final arrivals.** The one nonzero root is
   \[
                    (a_2^2 P_1^*+a_1^2 P_2^*)/
                    (a_2^2 d_1+a_1^2 d_2) .
   \]
   Both \(d_j\) are nonzero. The numerator does not vanish identically on the denominator hyperplane if the preceding path monomials differ. Outside (3) these paths are disjoint and at least one has an earlier position. In (3) a shared preceding path in a final tie requires \(r=4\) with uniform C, the positions being \(1,r\).

   In this final special case put \(a=a_1,\ b=a_4,\ H=(d+1)/2\). A cancellation by (3) would imply
   \[
            (-1)^m (a/b)^{2m-2} L_z^m=-1/H,
            \qquad L_z=x_0(1+2\cos\theta),\quad x_0=e^{i\theta}.
   \]
   Since \(x_0^m=-1\), its order is even. For order at least four take a principal primitive conjugate. Rationality of \((1+2\cos\theta)^m\) forces \(2\cos\theta\) rational. Indeed all conjugates must have the same absolute value after adding one. For order greater than four the principal value exceeds one, and negative values cannot have that magnitude. Order four is already rational. Thus the only possibilities are order two, four or six, since a rational cyclotomic trace is an integer in \([-2,2]\). In order six \(m\) is odd and the sign precludes cancellation. In orders two and four \(|L_z|=1\). Then \((b/a)^{2m-2}=H\) forces \(b/a\) an integer. But
   \[
          a=4(m-1)+md,\qquad b=(10(m-1)+3md)/2
   \]
   give \(1<b/a<2\). This proves the pole also in the final special case.

In total (4) supplies \(|A|\) simple nonzero roots at every nonfinal step and \(|A|-1\) at the final step, including zero new roots for a final singleton. Thus all \(N-1\) small roots are accounted for and no subset can give the proposed factor.

## A common layer at a genuine transformed zero

There remains just \(x_0=-1\) at the active interior edge with \(L_y=L_z=1+x\). Here \(m=m_k\) and \(d\) are odd, \(m\ge3\), and \(D_0=m(d+1)/2\). Use \(Y,Z'\) for the two neighbor directions, \(a,b\) for their heights. If this edge is the B penultimate one let \(z\) be the final neighbor. Set
\[
 \begin{aligned}
 E&=b^2Y+a^2 Z',\\
 Q&=4b^2Y^2+4\delta a^2(Z')^2-(a-b)^2Y Z',\\
 V&=b^2Y^3+\sigma a^2(Z')^3.
 \end{aligned}
\]
Here \(\delta=0\) at the B penultimate position, one otherwise. Take \(\sigma=0\) only in the B penultimate **dual** case and one otherwise. When \(\delta=0\), \(1<b/a<2\) as above.

With \(w/D_0=\epsilon Z\), the residual determinant divided by \(\epsilon^{2N-1}\) has limit up to a nonzero factor independent of \(Z\)
\[
                   Z^{N-2}(E Z^2+Q Z-\mathbf1_{m=3}(9/D_0)V).      \tag{8}
\]
Indeed the proof of (6) in the [type A calculation](STRETCHED_A_COLUMN_DETERMINANT.md) applies at this scale. We detail the changes. In \(\log(-x)=X\) the terms controlling the log Hessian along the two neighbors, to total order three for \(w=O(\epsilon)\), are
\[
 (w/D_0)^2(y+z)+(w/D_0)(y^2+\delta z^2-yz)
                  -\mathbf1_{m=3}(y^3+\sigma z^3)/D_0 .
\]
The quadratic log coefficient at the short terminal neighbor in B loses one through the extra denominator root with argument \(x z^2\). This accounts for \(\delta\). All shifted numerator exponents involving a neighbor are at least three. The pure terms at \(w=0\) are from (2), with the terminal one absent under (3). Also \(B_*=-D_0\) and \(S_{m-1}(-1)=1\). Mixed denominator terms between a neighbor and a further position cancel in degree two at \(x=-1\) by reflection, as in the unit test. Thus the stated expansion has the same error bounds for log derivatives as in the cited calculation.

More explicitly in that frame the first and one neighboring direction give a unit two-by-two pivot. The mixed column with the first direction has component of order at least two along \(n=(b,-a)\) in the two neighbors, by their two vanishing layers. After shear the angular block is of order two, the \(n\)-row of order at least three, and the \(n,n\) term through order three is proportional to the log Hessian just calculated on \(n\). Eliminating the pivot does not change that term by the same bounds. On the further \(N-2\) directions in the remaining hyperplane there is a diagonal leading part of order two with entries proportional to \(Z Y_j\). Cross terms with \(n\) have order at least three. This gives the stated order \(2(N-2)+3\) and (8) for general \(Z\), hence as a polynomial identity of leading coefficients.

Preparation after removing the original edge power \(\epsilon^{N-1}\) gives \(N\) small roots since there was precisely one common extra layer multiplicity. The degree \(N\) in (8) and the total order show that every root has order at least one in \(\epsilon\), and the nonzero roots in (8) give exactly the possible order-one leading terms. Equivalently scale the prepared monic polynomial by \(\epsilon\) in its argument and divide by \(\epsilon^N\). Its coefficients are then regular since the discarded unit stays a unit also on scaling.

No subset containing an order-one term has polynomial leading sum. First \(Q/E\) has a pole by setting \(E=0\), for either value of \(\delta\). This excludes the single term when \(m>3\), and the sum of the two terms when \(m=3\). For the latter case the quadratic has distinct nonzero roots, as seen at positive real directions. A single polynomial root must be linear, say \(uY+vZ'\), and divide \(V\). Here are the exclusions.

* For \(\delta=1\), both \(u,v\) solve \(t^2+4t=9/D_0\). Divisibility forces their ratio positive, hence they are equal and \(a=b\). The mixed coefficient then forces \(2u^2+9/D_0=0\), impossible.
* For \(\delta=0,\sigma=1\), the equations are \(u^2+4u=v^2=9/D_0\), and \(u/v=(b/a)^{2/3}>1\). The positive solution for \(u\) has magnitude less than \(|v|\), while the negative one has magnitude greater than four. But \(4/\sqrt{3}>2^{2/3}\) and \(|v|\le\sqrt{3}\).
* For \(\delta=\sigma=0\) we must have \(v=0\). The mixed term forces \(u=(b/a-1)^2\), while \(u^2+4u=6/(d+1)\). Writing \(b/a-1=p/h\) in lowest positive terms would give \(p^2(p^2+4h^2)\mid6\), impossible.

### Global degree obstruction from one rank-two face

Take the product \(A\) of **all** extra factors with multiplicity, normalized as a polynomial with constant term one. It is Weyl invariant up to a monomial unit since both the full residual divisor and the distinguished factor have this property. Consequently its exponent polytope, after centering at the barycenter, is the convex hull of one Weyl orbit. Indeed in character coordinates the chamber vertex is the unique maximum throughout the open dominant chamber since all deficits have nonnegative coefficients. All other open chambers are its translates, and every vertex maximizes in some open chamber. The centered dominant vertex \(\gamma\) thus has labels equal to the edge degrees, since reflection at \(i\) gives the other extremum on the corresponding edge. This also allows a zero edge degree.

If \(A\) is nonconstant, by all the preceding exclusions the only active label of \(\gamma\) is at \(k\), say of size \(l>0\), and \(A(x,0)\) has just the root \(-1\), with multiplicity \(l\). Choose the single-bond neighbor \(y\). The face retaining \(x,y\) is the convex hull of the parabolic orbit under these two reflections, by the same maximizing-chamber description applied to their common wall intersection. Its exponents in the two variables are therefore the triangle with vertices
\[
                         (0,0),\quad (l,0),\quad (l,l).
\]
In particular \(A(-1,y)\) with all other variables zero has exact degree \(l\) in \(y\), from the unique top monomial.

On the other hand at general directions all the \(l\) prepared roots selected by \(A\) in the \(w\) variable must have order **strictly greater than one**, by (8) and the polynomial sum test. This assertion allows fractional orders. Moreover at \(x=-1\), \(w=f(-1,\epsilon Y)=O(\epsilon^2)\) by the first-layer formula. Taking the product times the prepared unit gives \(A(-1,\epsilon Y)\) of order strictly greater than \(l\). The coefficients through order \(l\) vanish identically in the directions, and hence also on restricting to the two-variable face. This contradicts its exact degree there.

This last comparison avoids any assumption that the deeper local roots separate on ordinary path scales when both layers vanish. It excludes all extra factors, proving the theorem.

## Independent checks

Run `sage -python tools/audit_stretched_determinants.py` in this directory. The [checker](tools/audit_stretched_determinants.py) calculates truncated full Weyl alternants and the unreduced Hessian directly modulo 1009, then compares the dependence on six different nonzero values of the scaled \(w\) variable with the predicted polynomial up to scalar. The B,C tests through rank five include the factor \(2/(d+1)\) at a delayed terminal arrival, its simultaneous arrival with a further spectator, an isolated zero layer arriving first, a transformed short terminal edge and both cubic versions of (8) across the double bond. The tested coefficients and orders passed. These are checks of the expansions. The all-rank exclusions use the characteristic-zero arguments above.
