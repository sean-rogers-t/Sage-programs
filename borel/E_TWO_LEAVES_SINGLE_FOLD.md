# Single folds when exactly two leaves have positive labels

**Theorem.** In E6, E7 and E8, fix two leaves of the Dynkin diagram. For all but finitely many dominant integral weights supported precisely at these two leaves, the indicated nonconical vertex branch has one ordinary fold over its general point on the effective torus modulo deck. The only possible second effective point is the usual central twisted inverse for self-dual weights of even central order.

This is a project deduction. It does not impose a growth ratio on the two positive labels, and includes sequences where one stays bounded. It concerns one branch. No numerical bound on exceptional weights or assertion of transitivity of just these branch meridians follows here.

We use [formal phase transfer](FORMAL_PHASE_TRANSFER.md). Its conclusion says that a persistent second inverse, once reduced to equal leading orders, has to agree via a rational monomial correspondence, and that the first growing root terms are individually matched. We show that the actual active masses force a much stronger rigidity. The key is that their ratio on the chosen critical support is **not a rational function of the inactive letters even after a finite torus isogeny**.

## 1. The residual data

Retain the first-layer moments and normalization of [the adjacent-active proof](ADJACENT_ACTIVE_SINGLE_FOLD.md), labeling the two active nodes locally by \(1,2\). Let \(a,b>0\) be the coefficients of the highest weight \(\lambda\) at the two active **simple roots**. Thus \(A=a+b\) and \(\lambda=a\beta_1+b\beta_2\), where \(\beta_i\) is the centered vertex of the active-height-one set \(\Gamma_i\), i.e. its mean. The inactive diagram is connected. Write \(t\) for the inactive letters. Put
\[
 P_i=\sum_{\gamma\in\Gamma_i} t^{\gamma-\beta_i},\quad
 m_i=D\log P_i,\quad C_i=D^2\log P_i,\quad
 U_i=z^{\beta_i}P_i,\qquad u=U_1/U_2 .
\]
The centered expressions can use rational monomial powers. The masses and logarithmic derivatives are rational in the original coordinates. Each \(\Gamma_i\) separately has differences generating the whole inactive lattice, by following paths from that leaf. In particular each \(C_i(1)\) is positive definite. Use the Weyl invariant Euclidean normalization on the inactive space, with squared root lengths two. The covariances at one are scalar \(c_i\) times identity.

The following table lists the needed data. In the first column labels name the two original nodes in order (Bourbaki numbering). In type A use exterior powers on the indicated \(n\) letters, allowing simultaneous duality. In type D choose the first character to be half-spin and the second vector, using triality in D4. Then \(n\) is the D rank. The last column gives the closed range of \(a/b\), including limiting ratios.

| Diagram, leaves | Inactive characters | \(c_2/c_1\) | range |
|---|---|---:|---|
| E6, 1 and 2 (or 6 and 2) | A, \(n=5,\ k=1,2\) | \(3/2\) | \([1/2,4/3]\) |
| E6, 1 and 6 | D, \(n=4\) | 1 | \([1/2,2]\) |
| E7, 1 and 2 | A, \(n=6,\ k=1,2\) | \(8/5\) | \([4/7,1]\) |
| E7, 2 and 7 | A, \(n=6,\ k=3,5\) | \(5/9\) | \([1,7/3]\) |
| E7, 1 and 7 | D, \(n=5\) | \(4/5\) | \([2/3,2]\) |
| E8, 1 and 2 | A, \(n=7,\ k=1,2\) | \(5/3\) | \([5/8,4/5]\) |
| E8, 2 and 8 | A, \(n=7,\ k=3,6\) | \(1/2\) | \([3/2,8/3]\) |
| E8, 1 and 8 | D, \(n=6\) | \(2/3\) | \([1,2]\) |

Indeed the sets are the inactive orbits of the corresponding active simples, as in [first-layer transfer](FIRST_LAYER_TRANSFER.md). Their centered representatives have inactive pairings minus one at the corresponding attachment and zero elsewhere, giving the indicated minuscule lists. In type A the covariance scalar for the \(k\)-sets is \(k(n-k)/(n(n-1))\). In D the sign vectors divided by two give \(1/4\), while the vector orbit gives \(1/n\). The intervals come from the two column ratios in the corresponding two rows of the inverse Cartan matrix.

In particular at actual integral weights
\[
                     (a/b)^2=c_2/c_1                            \tag{1}
\]
is possible only in the D4 row with \(a=b\). At a limiting ratio it can also occur in the first and fifth rows. In **every** such instance the limiting normalized weight has both active labels strictly positive, since the ratio is interior to the interval. Distinguish this resonance from a vanishing active label in a limit.

Work on the open where \(P_1,P_2\ne0\) and \(u C_1+C_2\) is invertible. Put \(d=a m_1+b m_2\). The moment formulas for \(M=\sum z^\gamma\gamma\gamma^t\) give invertibility of \(M\) here and
\[
 U_2 H=\frac{a^2}{u}+b^2+d^t(u C_1+C_2)^{-1}d,\qquad
 H=\lambda^t v,\quad v=M^{-1}\lambda .
                                                               \tag{2}
\]
Moreover \(v_I=-(u C_1+C_2)^{-1}d/U_2\) and
\(\beta_i(v)=a_i/U_i-m_i(v_I)\), with \(a_1=a,a_2=b\).

## 2. An axial quadratic still irreducible on torus covers

In type A vary one of the \(n\) letters and fix the other \(n-1\) before centering. In D vary one vector letter. Denote the parameter by \(s\). This is a rational cocharacter, with nonzero values in the torus, and finite torus covers permit further roots of \(s\). Each logarithmic moment vector is on the axis. Each covariance acts by a scalar on the perpendicular because the stabilizing Weyl subgroup on it is irreducible (\(A_{n-2}\) or \(D_{n-1}\)). Both perpendicular scalars are rational functions of \(s\), nonzero since they are positive for positive letters.

Let \(M_i,N_i\) be first and second log derivatives of \(\log P_i(s)\) in the single axis parameter. The axis form of (2) after denominator clearing is
\[
     (a^2+b^2u)(u N_1+N_2)+u(a M_1+b M_2)^2=0 .
\]
The normalization of the axis vector cancels from this formula. Its discriminant is
\[
 \Delta=[a^2(N_1+M_1^2)+b^2(N_2+M_2^2)+2ab M_1M_2]^2
                                       -4a^2b^2 N_1 N_2.          \tag{3}
\]
It is nonsquare even over \(\mathbb C(s^{1/N})\) for **every** positive integer \(N\), and for every positive \(a,b\).

**A calculation.** Up to constant \(P_i=s^{-p_i}(1-p_i+p_i s)\) where \(p_i=k_i/n\), using complementary probabilities for the duals. Put \(D_i=1-p_i+p_i s,\ c_i'=p_i(1-p_i)\). Then \(M_i=c_i'(s-1)/D_i,\ N_i=c_i's/D_i^2\). Multiplying (3) by \((D_1D_2)^2\) gives the product of two quadratics with identical positive constant and leading coefficients. Explicitly these coefficients are
\[
         (a p_1+b p_2)^2(1-p_1)(1-p_2),\qquad
         (a(1-p_1)+b(1-p_2))^2p_1p_2 .
\]
Their linear coefficients are \(L\pm2ab\sqrt{c_1'c_2'}\), with
\[
 L=(a^2c_1'+b^2c_2')
                  [p_1p_2+(1-p_1)(1-p_2)]-4ab c_1'c_2' .
\]
Here \(L>0\) by the arithmetic-geometric mean since \(p_1+p_2\ne1\) in every A row. Thus the two distinct linear coefficients have different squares. The quadratics are coprime since their difference is a nonzero multiple of \(s\), and at least one has two simple roots. These are nonzero and remain simple under any power substitution.

**D calculation.** Up to constants \(P_1=s^{1/2}+s^{-1/2}\), \(P_2=s+s^{-1}+2l,\ l=n-1\). Write \(X=s+s^{-1}\). Up to a rational square the discriminant is
\[
 \frac{[(a^2/4+b^2+ab)X+l a^2/2-2ab]^2(X+2)
                                    -8a^2b^2(lX+2)}
        {X+2}.
\]
For example \(M_1=(s-1)/(2(s+1))\) and \(N_2=2(lX+2)/(X+2l)^2\), giving this expression directly. The numerator cubic is positive at \(-2\) and negative sufficiently far to the left. Hence an odd-multiplicity zero lies strictly below \(-2\). It remains odd on the \(s\)-torus and every power cover.

It follows that at general axis parameters both roots are nonzero and simple, \(u C_1+C_2\) is invertible, and (2) is smooth and locally solvable for \(u\). Indeed all potential zero denominators from the covariance eigenvalues are rational candidates for \(u\), excluded by the quadratic. The same observation excludes \(u=-a/b\) or other rational accidental equalities.

## 3. Choosing the component and checking the support hypotheses

Take the irreducible component \(H_a\) of (2) through this axial curve, allowing the free scale \(U_2\). It is unambiguously defined by irreducibility of the axial quadratic and smoothness at a general axis point. It dominates the full inactive tuple \(t\), since \(u\) is locally solvable. Moreover on this component
\[
          u\ \text{cannot be expressed by a rational function of}
              \ t\ \text{on any finite torus isogeny}.            \tag{4}
\]
To see this, such an expression would give a root in a finite abelian Galois extension of the inactive rational function field. Thus the minimal polynomial of \(u\) would split there. At a general point of the axis all these roots are integral locally. Indeed multiply (2) by \(u\det(u C_1+C_2)\). Its leading coefficient \(b^2\det C_1\) is nonzero there, by positivity on positive letters. The torus cover is normal, so every such root would be regular near the generic axis point upstairs. Restriction to the lifted axis would split the specialized minimal polynomial, which contains the two quadratic solutions on our component. More explicitly the coefficients of the monic minimal polynomial are regular there by integrality and normality downstairs too, and the identity for \(u\) holds on the entire component in that neighborhood. Lifts of the axis are parametrized by finite roots of the parameter up to constants. This contradicts Section 2.

**Nonresonance.** If (1) fails, at \(t=1,\ u=-a^2/b^2\) the residual covariance is invertible and (2) is smooth. This point lies on the chosen component, since the axial quadratic has this root at one and its denominator stays nonzero there. Thus the component is invariant under the entire inactive Weyl group by uniqueness at that point. There \(v_I=0\), \(\beta_i(v)=a_i/U_i\). For real nonzero masses the kernel derivative is
\[
                 D_vH=-\sum_i a_i^3/U_i^2\ne0 ,
\]
by the cubic moment formula. This proves ordinary folding on a dense open.

**Actual resonance.** In the D4 row at \(a=b\), divide out the common coefficient so \(a=b=1\). The vector and spin orbits are centrally symmetric. Write \(t=\exp(\tau)\) in local Euclidean log coordinates and \(u=-1+\sigma\). Then \(m_i=\tau/4+O(\tau^3),\ C_i=I/4+O(\tau^2)\). After multiplying (2) by \(u\det(u C_1+C_2)\), its first homogeneous term, up to nonzero scalar, is
\[
                     \sigma^3(\sigma^2-\tau^t\tau).
\]
This follows by taking the linear part \(\sigma I/4\) and \(d=\tau/2+O(\tau^3)\). The displayed quadratic factor is irreducible, invariant and appears once. Thus exactly one component through this point carries that tangent factor. The chosen component does. Indeed along an axis of unit length with \(\tau=x e\), the quadratic has two solutions \(\sigma=\pm x+O(x^2)\), by dividing its substituted equation by \(x^2\). Their directions are outside \(\sigma=0\). This proves Weyl invariance here also.

Take \(U_2=1\) on these paths. Then \(v_I\to\mp2e\), \(\beta_1(v)\to-1,\ \beta_2(v)\to1\). Hence \(D_vH=-\sum_\gamma z^\gamma\gamma(v)^3\) tends to \(-8\), since the centered odd moments vanish, the limiting variance is one and the two limiting masses are \(-1,1\). This proves ordinary folding in the actual resonance too.

**Span and degree.** In either case the \(v\)'s on the support span \(\ker\lambda\). The active projection is nonzero by the preceding checks. The inactive projection is nonzero on the axis for general \(s\) by (2), since \(aM_1+bM_2\) already has positive derivative at one. Use invariant averaging and irreducibility of the inactive reflection representation. The Newton dimension is \(r-1\). Indeed the Lie algebra of the diagonal torus stabilizer contains common active scaling and is invariant under the same Weyl group. Any extra purely active scaling would vary \(u\) freely at fixed \(t\), impossible. Any nonzero inactive projection would supply the whole inactive reflection space, holding \(z^{\beta_1},z^{\beta_2}\) fixed. This would force the component, modulo common active scaling, to have \(z^{\beta_1}/z^{\beta_2}\) constant on a finite monomial lift, since otherwise the dimension would exceed that of a hypersurface. This contradicts (4). Thus the stabilizer is one-dimensional and the Newton assertion follows.

Since the restricted moment determinant is \(\det M\) times \(H\) up to nonzero scalar, the kernel derivative test indeed gives ordinary folds. As before \(z\mapsto\bar W\) on the support has full rank generically, by transversality of \(v\) in the full moment chart. The scaled normal \(((A-1)/R,v/R)\) pairs to \(-1\) with the limiting target.

**Limits.** For any unbounded sequence normalize by \(A\) and take a positive coefficient limit along a subsequence. If nonresonant, the same support satisfies the required limit hypotheses, by the smooth point at one and the same argument. More precisely near a general parameter of the axial quadratic, both simple solutions persist inside the chosen components. The implicit equation gives approximability on an analytic open of the limiting component, sufficient for every rational identity there. Its Weyl translates are approximable too.

If the limit satisfies (1), use the limiting axial component constructed via Section 2 and all its Weyl translates. These are still approximable on analytic opens by the simple-root test. Taken together their normals span \(\ker\lambda^*\), where the star denotes the normalized limit. Indeed there is a nonzero inactive projection as before, and at least one nonzero active projection. For the latter, vanishing of \(\beta_2(v)\) would require \(m_2(v_I)=b/U_2\), which cannot hold on both axial solutions since their axial \(v_I\)'s differ and \(M_2\ne0\) generically.

The limiting axial component itself has Newton dimension \(r-1\), even if we do not assume invariance under all inactive reflections. We give a separate check which also handles the possible nonzero third moments in A4. Write \(m=r-2\), \(u_0=-a^2/b^2=-c_2/c_1\) for this resonance, \(u=u_0+\sigma\), \(t=\exp\tau\). To first order the block \(u C_1+C_2\) is \(c_1\sigma I+T(\tau)\) with symmetric linear \(T\). Also \(d=c\tau+\cdots,\ c=a c_1+b c_2>0\) and \(a^2/u+b^2=-k\sigma+\cdots,\ k=a^2/u_0^2>0\). The initial form of the cleared equation, up to a nonzero scalar, is therefore
\[
        \det\begin{pmatrix}
              k\sigma & c\tau^t\\ c\tau & c_1\sigma I+T(\tau)
             \end{pmatrix}.
\]
It is nonzero of degree \(m+1\), invariant under the full inactive group. Along the chosen unit axis \(\tau=x e\), write \(T(e)e=h e\), by axial symmetry. The axial quadratic yields two distinct nonzero slopes \(\sigma/x=l_+,l_-\) at zero, the roots of \(k l(c_1l+h)-c^2=0\). Indeed substitute \(\sigma=xl\), divide the axial equation by \(x^2\) and use simplicity. These slopes occur in the tangent cone of the chosen component since it contains both axial solutions.

Work modulo free active scaling. The Lie algebra of any further torus stabilizer of the component is invariant under the Weyl stabilizer of the axis, since that group fixes the generic axial points modulo scaling, and the full hypersurface is smooth there. This can be checked in rational Lie coordinates given by the ratio of the two centered active letters and the inactive tuple. At the uniform point \(\sigma\) is proportional to the differential of the log centered ratio, since \(m_i=0\). Hence this Lie algebra splits into its intersection with the axial plane \((\sigma,x)\) and a subspace of the irreducible perpendicular representation. Translation by any stabilizer velocity preserves the tangent cone. For instance translate each realizing arc by the exponential of that velocity times its small parameter.

No nonzero velocity in the plane is possible. Translating the two slope lines by such a direction would fill the plane, where our initial polynomial is nonzero. If all perpendicular directions were available, that polynomial would vanish on **both** hyperplanes \(\sigma=l_\pm\langle \tau,e\rangle\), and on all their inactive Weyl translates. In A there are \(m+1\) axes with no two parallel among the translates of \(e\). In D there are \(m\) distinct unoriented vector axes. Either way these hyperplanes outnumber the degree \(m+1\). This proves the Newton assertion. It applies to each Weyl translate as well.

In the two uses of limits below we allow a finite union of approximable components with the required Newton dimension individually and the required span collectively. This is immediate in the limiting arguments. The fixed nonzero Laurent polynomial left after factoring a group of bounded differences has Newton dimension at most \(r-2\). Indeed these differences have active height zero and lie in a translated stabilizer span, and an entire active-height kernel here cannot be spanned by roots. Hence this polynomial stays nonzero on **each** limiting component by Newton additivity. The divided identity then annihilates normals on each component and therefore on their combined span. Generic approximation in these tests can equivalently use analytic opens as above, perturbing to avoid any proper closed subset of a nearby component. This is sufficient for the rational identities and does not assert convergence of all component schemes.

## 4. No persistent competing critical inverse

Suppose extra generic critical points exist along an unbounded sequence of weights. Use the scale, vertex arc and face analysis of [the adjacent-active proof, Sections 4 and 5](ADJACENT_ACTIVE_SINGLE_FOLD.md). To see exactly what is being imported, the regular leading normal test there holds by Section 3 since a dominant root in each E diagram is the highest root, with a single positive label. The face and early-order arguments apply to any attachments. The bounded-curve proof excluding dimension loss uses dominance of \(\bar W\), ordinary folding on the chosen support, and the Newton and limiting hypotheses just checked. Here \(W=\sum_\Gamma z^\gamma\gamma\), and the bar projects modulo \(\lambda\). Exclude dimension loss on a subsequence. Thus the only remaining cases have the same orders and vertex, or reduce to this by inversion and negation of the output (possible only for self-dual weights). The scaled critical output through the chosen fold has generic image on a nonconical branch, by the normal and rank tests. Escape over its generic point is excluded by the [nonproperness result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).

Now use [formal phase transfer](FORMAL_PHASE_TRANSFER.md), keeping its convention for orienting an inverted comparison. On the selected irreducible correspondence we have \(\bar W(z)=\bar W(z')\). Up to constants, the pullback of primed monomials is an invertible rational transformation \(L\) on exponents, preserving \(\lambda\). Take a finite torus lift whenever needed and choose one component dominating the comparison. Rational-power proportionalities become equalities up to constants on that component. No nonzero rational exponent is constant there because the original support has Newton dimension greater than one. The matching conclusion of that proof also applies. Each root in question has a nonzero inactive orbit, so cannot be parallel to the normalized limiting weight. For this test too, the collective span in Section 3 suffices.

**One node attains the smallest growing shifted label.** This includes sequences with a fixed positive label at the other node after taking subsequences. If \(j\) is the indicated node, the individual matching forces \(L\Gamma_j=\Gamma_j\), by absence of monomial level constraints. The differences span the inactive space and the average is \(\beta_j\), so \(L\) preserves that space and fixes \(\beta_j\). Since it fixes \(\lambda\), it fixes both \(\beta_i\). Thus the primed inactive tuple is monomial in the unprimed inactive tuple up to constants on a cover. Each \(f_i=U'_i/U_i\) is rational in that lifted tuple alone, since the centered active powers cancel.

The projected equality gives
\[
                 u(f_1-1)/a=(f_2-1)/b .
\]
Thus \(f_1=f_2=1\) by (4). In particular \(W'=W\), by the two active coordinates. On inactive coordinates this says
\[
        u\big(m_1(t')-m_1(t)\big)+m_2(t')-m_2(t)=0 .
\]
Again (4) forces the two differences to vanish separately. The matched family has equal mass and equal moment, hence
\[
    \sum_{\gamma\in\Gamma_j} z^\gamma\gamma
        =\sum_{\gamma\in\Gamma_j}(z')^\gamma\gamma .
\]
But primed monomials on the right are proportional to a permutation of those on the left. The latter are linearly independent, as the inactive tuple varies freely and centered exponents are distinct. Thus each matching root is parallel to its partner and they coincide by active height one. All proportionality constants are one. Since differences generate the inactive lattice this gives \(t'=t\). Both original active letters now agree by their masses, so \(z'=z\).

**Both nodes tie.** Then \(\lambda=m'(\omega_i+\omega_j)\) for unbounded \(m'\) and individual matching holds across the full first layer. All first-layer monomials together are linearly independent. Indeed a relation would be \(u F_1(t)+F_2(t)=0\), with each \(F_i\) the corresponding centered combination divided by \(P_i\). Use (4) and the independence within each family.

We still need the total mass \(U=U_1+U_2\) to agree. For this fixed ray there are only finitely many possible comparison graphs, so fix one. Indeed the restricted moment determinant, the chosen support and \(\bar W\) do not vary with \(m'\) (up to nonzero determinant scalars), and the competing point satisfies that determinant and the projected equality, giving finitely many choices over the general first point. This does not require a reduced determinant.

As in [first-layer transfer, Section 4](FIRST_LAYER_TRANSFER.md), write \(f_2(z)\) now for the second coefficient of the normalized character. It is fixed for large \(m'\), because every numerator term involving an active reflection has height at least \(m'+1\). Equating first derivatives of the common critical value at fixed transverse output and pairing with \((A-1,v)\) gives
\[
        (1-1/A)^2(U-U')=(v/A)\cdot (D f_2(z)-D f_2(z')) .
\]
For clarity this still holds at a multiple second critical point. Eliminate the transverse output equations there leaving one centered variable \(h\), as justified in Section 1 of formal phase transfer, and write \(f(\epsilon,h)\) for the resulting radial function. Along the actual Puiseux critical point \(h(\epsilon)\to0\), its derivative in \(\epsilon\) is just \(f_\epsilon(\epsilon,h(\epsilon))\) since \(f_h=0\). Its constant term is consequently the fixed-center partial derivative after transverse elimination. In the normal pairing, the variation of the eliminated variables at that center contributes zero. The first direct radial correction is \((1-1/A)U\) and the transverse one pairs to \(-v\cdot D f_2\), with the same formulas on the primed side and common normal. This proves the identity after division by \(A\).

The right side is fixed on the graph since \(v/A\) is fixed. Varying \(m'\) forces \(U=U'\), and the projected equality gives \(W=W'\) by active height. By individual matching each primed monomial is proportional to one original monomial. Linear independence in the last two equalities forces all constants to be one and the matching permutation to be the identity. Thus \(z=z'\) here too.

Finally the radial lift \(R\) determines the effective point once the root letters agree. Its negation in the opposite comparison requires even central order and produces precisely the twisted inverse. Local uniqueness of the ordinary critical continuation rules out further competitors. This contradicts the persistent extra point, proving the theorem.

## Scope

The [exact check](tools/check_two_leaves_single_fold.py) verifies the root data and scalar discriminant identities independently of the geometric argument. Combining with the three earlier criteria summarized in [first-layer transfer](FIRST_LAYER_TRANSFER.md) gives \(62/63,\ 126/127,\ 251/255\) nonempty supports in E6, E7 and E8, respectively, with possible finite weight exceptions as before. This count still omits the support of all three leaves in each diagram, and in E8 also \(\{5,8\},\{1,5,8\},\{1,2,5,8\}\). No exact unrestricted monodromy classification for these walls follows from the present result.
