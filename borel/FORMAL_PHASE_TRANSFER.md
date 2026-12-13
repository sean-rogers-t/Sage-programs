# A monomial constraint on any persistent second leading fold

## Purpose and precise hypotheses

This note gives a structural reduction for comparing different leading inverses in the highest-weight problem. It addresses the hard case in which both inverses reach the same vertex with the same growth orders. It allows a multiple limiting critical point on the competing side. The method uses all the Weyl numerator terms without any bound on their exponents or on the gaps between their heights. It does not by itself classify the possible monomial correspondences.

We use characteristic zero, with complex constants. The proof is a project deduction, using the [curve unit estimate](SINGLE_FOLD_UNIT_PROPAGATION.md), the first-layer setup in [the adjacent-active proof](ADJACENT_ACTIVE_SINGLE_FOLD.md), and the idea of comparing truncated germs from [first-layer transfer](FIRST_LAYER_TRANSFER.md).

Use a fixed root system of rank \(r\ge3\), fixed active set \(J\) and inactive complement \(I\). Consider an unbounded sequence of dominant integral weights, with root-coordinate vectors \(a\), active heights \(A=\sum_{j\in J}a_j\) tending to infinity and \(a/A\to a^*\). Suppress sequence indices where possible. Let \(q\) denote central order. Write \(\Gamma\) for the roots of active height one. In the lowering chart \(x_i=\epsilon z_i\) at active nodes, \(x_i=z_i\) elsewhere, set
\[
 W(z)=\sum_{\gamma\in\Gamma}z^\gamma\gamma,\qquad
 M=D W,\qquad K=\ker a,\qquad
 D_a(z)=\det (M|_{K\times K}).
\]
Use fixed rational-in-\(a\) frames. The moment matrix \(M\) is positive definite for positive letters by spanning, so \(D_a\) is a nonzero Laurent polynomial of bounded degree up to a monomial. Bars below mean projection modulo \(a\), in the complement of active height zero.

Assume each chosen leading support \(H_a\subset\{D_a=0\}\) is an irreducible hypersurface satisfying the following.

1. \(M\) is generically invertible there. With \(v=M^{-1}a\), the point is generically an ordinary fold of the leading map
   \[
                   (R,-R\bar W),\qquad R^q=z^{-q a}
   \]
   in its source variables, and \(z\mapsto\bar W(z)\) on \(H_a\) is dominant. Thus \(v\in K\). The limiting scaled normal is \(((A-1)/R,v/R)\) by the moment computation. Assume \(A>1\).
2. The Newton dimension of the irreducible equation is \(r-1\). The hypersurfaces limit along the sequence to one with an irreducible component \(H_*\) of the same Newton dimension. Precisely, on a dense open of \(H_*\) we can approximate each point by points on the \(H_a\), still avoiding any fixed necessary denominators there. Assume \(M\) generically invertible on \(H_*\) and the \(M^{-1}a^*\) there span \(\ker a^*\).

Suppose that along the whole sequence an **actual** extra generic critical inverse persists in this same chart, with leading letters \(z'\) above a general \(z\in H_a\). We include an inverted opposite comparison, with its output negated to orient it as in the original chart. The operative meaning is equality of the two critical values as germs, over the generic leading point. Explicitly fix the transverse output divided by the leading \(R\) at \(-\bar W(z)\), solve for the ordinary critical continuation through the first point, and suppose a second critical solution has the same full output, in Puiseux series, tending to \(z'\). This is exactly the comparison used in the fixed-graph proof just cited. In particular
\[
    \bar W(z')=\bar W(z),\qquad
    (z')^{-q a}=\pm z^{-q a},\qquad D_a(z')=0 .
\]
The common limiting conormal annihilates the second differential as well. For actual extra generic ramification on the same image this follows by separability, tangency and specialization. Alternatively include this as a hypothesis.

**Result.** After passing to a subsequence, there is a **fixed invertible rational monomial correspondence** between the two sets of leading letters, up to multiplicative constants which can depend on the weight. More explicitly on each selected irreducible comparison graph,
\[
              (z'_i)^d=c_i\prod_l z_l^{B_{il}},\qquad
              B\in M_r(\mathbb Z),\quad \det B\ne0,\quad d>0,
              \qquad B^t a=d a.
\]
In addition, after fixing the bounded shifted labels on a subsequence, let \(L\) be the nodes with the least shifted label among the remaining labels tending to infinity. In simply laced type the corresponding active-height-one monomials for nodes in \(L\), subject to the nonvanishing check in Section 6, must be paired **individually** up to constants across the comparison. The proof of this additional assertion is given in Section 6.

This is a necessary-condition result. For use on a new wall one must still verify the hypotheses on \(H_a\), handle other growth vectors, and either rule out or interpret the resulting correspondences. In particular monomial constants and the finite isogeny cannot be silently discarded.

## 1. Uniform equations for a possibly multiple competitor

For fixed weight, the comparison graph \(Z\) in \((z,z')\) is irreducible of bounded degree, taking the closure of the chosen generic pair. Indeed \(D_a(z')=0\) and \(\bar W(z')=\bar W(z)\) already leave finitely many choices over the generic \(z\). This follows from dominance onto the \((r-1)\)-dimensional target and the dimension bound on the critical hypersurface. Bézout applies to these bounded-degree equations and the component \(H_a\). In particular \(Z\to H_a\) and the map to the competing critical component are dominant and generically finite. The weaker order-free comparison just used is sufficient for the degree bound, although the high power identity and the actual germ equality hold on the selected lift.

Use relative letters \(V\) near one on either side, writing the part of the normalized character after vertex monomial extraction as \(\psi\). After dividing by the common oriented radial value, take radial and transverse outputs from
\[
                    V^{-a}(a\psi-D_V\psi)
\]
by applying active height divided by \(A\), respectively projection modulo \(a\) followed by division by \(\epsilon\). Let \(D_0\) denote the inactive Weyl denominator and \(D_{\rm all}\) the full denominator. For \(w\) outside the inactive subgroup write
\[
             d_w=a+\rho-w(a+\rho),\qquad h_w=\operatorname{ht}_J d_w\ge2.
\]
In the formal comparisons replace the normalized character by
\[
 \psi=\frac{D_0(z_I V_I)+
         \epsilon\sum_w T_w\,\det(w)\, Z_w V^{d_w}}
                 {D_{\rm all}(xV)},
       \qquad Z_w=z^{d_w}.
\]
The same independent variables \(T_w\) appear on the second side, with its own \(Z'_w=(z')^{d_w}\). Actual specialization sets \(T_w=\epsilon^{h_w-1}\). For the moment treat \(Z_w,Z'_w\) also as independent **coefficients**, hence undifferentiated in \(V\). The transverse division is exact, since the height-zero quotient is one. At \(\epsilon=T=0\) each map is the usual leading map, divided by its leading radial scalar.

On the first side the implicit equations for the critical inverse with prescribed transverse output give a single formal radial value \(g(\epsilon,T)\) through the chosen point. The linear system is invertible by folding and the nonzero radial conormal entry. On the second side the transverse output restriction has rank \(r-1\) even **on the reduced leading critical component** at its generic point. Indeed the ratio of transverse to radial outputs at parameter zero is \(-\bar W(z'V)\), of full rank there on that component by separability. Hence the full leading map restricted there has rank \(r-1\). Its tangent image is annihilated by the prescribed normal with nonzero radial entry. Consequently projection to the transverse output still has full rank.

Solve the second transverse system near its point, retaining one free local variable \(u\) centered at zero. Denote the remaining radial output by \(f(\epsilon,T,u)\). The order \(k\) of
\(\partial_u f(0,0,u)\) at zero is positive and uniformly bounded. Indeed it equals the vanishing order of the full leading Jacobian on the local transverse-output fiber by the implicit determinant formula. That fiber crosses the reduced critical component transversely by the preceding rank test and no other component passes through the general point. The leading Jacobian equals \(D_a\) up to a local unit, using \(V^{-a}\) for the radial function and \(-\bar W(z'V)\) for the ratio. Thus \(k\) is precisely the multiplicity of this component of a bounded-degree Laurent polynomial.

After passing to a subsequence fix \(k\), the charts and all pivot choices. The coefficients of the formal expressions just defined belong to a **single finitely generated complex algebra** of parameters. For detail, include \(a,z,z',Z,Z'\) as variables. Each binomial expansion in \(V-1\) has coefficients polynomial in its exponents, and the implicit recursions use only inverses of initial units and the fixed invertible linear determinants. Impose the finitely many initial equations required, including vanishing of the first \(k\) coefficients of \(\partial_u f(0,0,u)\), and invert its degree-\(k\) coefficient. These conditions and the inverses use no \(Z,Z'\). All expressions specialize to the individual graph fields. They are polynomial in the \(Z,Z'\) coefficient variables at each formal order. Subsequent restrictions to bounded-label subsequences use the same algebra.

Use formal preparation in \(u\) for \(\partial_u f\) and form
\[
             E(\epsilon,T)=\operatorname{Norm}(f-g)
\]
in the finite free algebra of rank \(k\) given by that derivative. Preparation and division work over the parameter algebra here. Modulo \((\epsilon,T)\) the derivative is \(u^k\) times a unit. Divide by that unit and perform successive monic divisions by \(u^k\) at each higher parameter order, correcting the unit and the monic polynomial of degree \(k\). This also reduces \(f-g\) to a unique polynomial remainder. All coefficients stay in the same algebra. After actual specialization the norm vanishes because of the hypothesized second inverse. Conversely, a vanishing norm after a one-parameter specialization with all formal arguments of positive order gives equality with some critical value tending to the leading point, allowing Puiseux roots. Only this finite list of possible values on a **fixed** second side will be needed.

## 2. Separating all formal orders along monomial paths

Here is an elementary uniformity lemma. Let \(E(X)=\sum_{\nu\ge0} e_\nu X^\nu\) be formal in finitely many variables over a Noetherian ring. Take a sequence of coefficient specializations to fields and positive integer order vectors \(h_n\). Suppose
\[
                          E(s^{h_n})=0
\]
after each specialization. Pass to a subsequence along which all integer exponent comparisons have eventual signs. This is possible by countability and a diagonal subsequence. Let \(\Lambda\) consist of differences of eventual weight zero. For large \(n\), every \(h_n\) kills \(\Lambda\), by finite generation of that lattice. In particular each class in \(\mathbb N^d\) modulo \(\Lambda\) is finite, since even one such positive vector suffices.

**Claim.** After discarding finitely many more terms of the sequence, every coefficient sum on every such class specializes to zero, simultaneously.

Order the classes by eventual weight. This is a well-order. Indeed by Dickson's lemma every nonempty set of exponent representatives has finitely many componentwise minimal elements, and the least of their classes is a least class. One proof of the needed finiteness is that every infinite sequence in \(\mathbb N^d\) has an infinite componentwise nondecreasing subsequence, by doing one coordinate at a time.

Proceed by induction in this well-order. If all predecessor sums vanish eventually, they vanish eventually **uniformly** because their ideal is generated by finitely many of them. All strictly later monomials have larger actual weight for large \(n\), again uniformly by taking the finitely many componentwise minima of the later set. Thus at the order of the current class only its coefficient sum remains, and this vanishes. The induction is complete. Apply Noetherianity once more to all class sums to obtain the claim.

Apply this to Section 1 with variables \((\epsilon,T_w)\) and orders \((1,h_w-1)\). Thus even when gaps and relative orders change with the weights, full comparison holds class by class in this eventual sense.

## 3. Deforming the coefficients by monomial orders

For a graph \(Z\), let \(L_Z\subset\mathbb Q^{2r}\) be the span of all its prime-divisor order vectors for \((z,z')\) on a normal projective model. Its orthogonal integer lattice consists exactly of Laurent monomials that are constant on \(Z\), by properness. We use the normalization of the ordinary projective closure. This span is generated by vectors of uniformly bounded integer size. To verify it, intersect by general projective hyperplanes to a curve and use its smooth model, exactly as in the [common-end curve argument](INDEPENDENT_ZERO_SINGLE_FOLD.md). The normalization is finite, so each of the finitely many required divisors is detected transversely at general points, avoiding singularities of the normalization. The coordinate orders there are bounded by the degree of the curve, and degree and genus are bounded uniformly by the graph-degree estimate. Equivalently pull back the cuts and use generic smoothness on each of those divisors over its image. Thus on a subsequence we may take every \(L_Z\) equal to one fixed rational space \(L_0\). The first projection of \(L_0\) is surjective, since the first support has Newton dimension \(r-1>1\) and so is on no monomial level.

For \((u,u')\in L_0\) put
\[
   \delta_w=a^*-w a^*,\qquad
   Z_w\longmapsto t^{\langle u,\delta_w\rangle} Z_w,\qquad
   Z'_w\longmapsto t^{\langle u',\delta_w\rangle} Z'_w,\qquad t>0 .
\]
Here \(t\) is just a positive real auxiliary scalar, not the Puiseux variable. We claim that for all sufficiently large sequence indices the norm equation in Section 1 still holds after this substitution, **for all \(t\)**.

To prove it, take any one finite coefficient sum in Section 2 and expand it as a polynomial in \(Z,Z'\), with the remaining coefficients depending rationally on \(a,z,z'\). For this fixed sum each term has a deformation exponent given by the display. Separate the terms into groups of equal exponent.

Each group specializes to zero eventually. Indeed at an index of the sequence use the already known vanishing of the whole sum on the graph and partition it into minimal zero sums. Within each such part the monomial exponent tuples, divided by \(A\), have differences pairing to \(o(1)\) with every generator of \(L_0\). To see this, cut the graph to a general curve as above. Require also that every proper nonzero subsum remain nonzero as a function, a finite set of requirements for that index. Rational coefficient factors have bounded pole degree on the curve since we are using just one fixed formal coefficient sum. The remaining high powers are units away from the zeros and poles of the bounded list of coordinate functions. The curve unit estimate bounds pole degrees of ratios within each minimal sum. Divide out the bounded coefficient factors. The resulting pure monomial ratios thus have bounded orders at all the detected divisors. This proves the assertion after division by \(A\). A single identically zero term requires no estimate. Since \(d_w/A\to\delta_w\) and there are only finitely many term pairs in this sum, for all sufficiently large indices each minimal part has just one deformation exponent. Thus every separated group vanishes eventually.

All these group sums for all formal orders belong to the same Noetherian coefficient algebra. Their ideal is finitely generated by a subset. Hence the eventual vanishing is simultaneous. This proves the deformation claim by recombining the finite groups at every actual formal order. One may even group by the whole tuple of exponents along a fixed basis of \(L_0\), so the resulting threshold works for all \((u,u')\) at once.


## 4. Why no deformation can occur on the first side alone

Suppose \((u,0)\in L_0\) with \(u\ne0\). By the leading power equality on the graphs, \(\langle u,a\rangle=0\) on the sequence and thus \(\langle u,a^*\rangle=0\). Some Weyl difference \(\delta_w\) pairs nontrivially with \(u\) by irreducibility. This \(w\) cannot be in the inactive subgroup.

For any fixed sufficiently large sequence index, the second side in Section 1 is unchanged while the first radial critical value varies with the deformation. But by Section 3 it must always be one of the finitely many second critical values, as a formal series over the graph field. Hence the first value is unchanged too. Indeed each coefficient is a finite sum of powers of the positive scalar with coefficients in that field. Such a function taking only finitely many values is constant, as seen in the finite-dimensional complex span of its coefficients.

Take the least current height \(h\) at which a nonzero deformation exponent occurs, and any such exponent \(\sigma\ne0\) at that height. Lower terms are unchanged. At order \(h-1\), pair the change in the first output with the leading normal, exactly as in [first-layer transfer](FIRST_LAYER_TRANSFER.md). Moving the implicit critical point contributes zero under this pairing. At this order the change of numerator can enter directly only through the transverse derivative. Distinct real powers of the deformation scalar are linearly independent. Consequently
\[
     D_v\left[
       D_0^{-1}\!\!\!
       \sum_{\substack{h_w=h\\ \langle u,\delta_w\rangle=\sigma}}
                              \det(w) z^{d_w}
          \right]=0 \qquad\text{on }H_a .                            \tag{1}
\]
The derivative here holds \(v\) fixed. The identity descends to the entire first support by dominance. This is the additional constraint supplied by the full Weyl numerator.

We give the contradiction in detail. Pass to a subsequence with fixed index set in (1) and choose one minimal vanishing group of contracted terms, also with fixed indices. After multiplying by \(D_0\), the coefficient factors are
\[
                    \det(w)(d_w(v)-D_v D_0/D_0).
\]
These have bounded rational degrees as functions of \(z\). The full-rank order curve test on the first support and the unit estimate give **bounded exponent differences** within that group. Indeed the order matrix has full rank, bounded entries and nonzero integral minor, so bounded orders of the pure ratios bound every individual exponent difference. For a singleton this conclusion is immediate. Pass to fixed differences. Factor the signed numerator group as \(z^{d_*}B_0(z)\), with \(B_0\) a fixed nonzero Laurent polynomial. It is nonzero because the shifted Weyl orbit is regular.

The differences all have active height zero. They also lie in a Weyl translate of the span of the parabolic roots stabilizing \(a^*\). Indeed the Weyl elements in a bounded group agree on \(a^*\) and differ by elements of that stabilizer. If their differences span at most \(r-2\) dimensions, \(B_0\) cannot vanish identically on \(H_*\) by Newton additivity. Divide the group identity
\[
       d_*(v)B_0/D_0+D_v(B_0/D_0)=0
\]
by \(A^2\) and use \(v/A=M^{-1}(a/A)\) to take limits at general approximable points. Then \(\delta_*\), the limit of \(d_*/A\), kills every limiting normal. Thus \(\delta_*\) is parallel to \(a^*\), contradicting \(\langle u,\delta_*\rangle=\sigma\ne0\).

If instead the differences span \(r-1\) dimensions, the entire active-height kernel must equal the translated stabilizer span, hence is spanned by roots. Its only roots are inactive, forcing exactly one active node. On that fixed ray the stabilizer span is precisely the inactive span, so the translating Weyl element preserves it and therefore preserves the weight line. Once again \(\delta_*\) is parallel to \(a^*\), a contradiction. This proves injectivity of the second projection of \(L_0\).

Since its first projection was onto, \(L_0\) must be the graph of an invertible rational matrix. Write that matrix as \(B/d\) in the convention of the statement. Then each \((z'_i)^d/\prod_l z_l^{B_{il}}\) has zero order at every prime of the normal projective model, hence is constant. The power equality gives \(B^t a=d a\) as claimed.

## 5. A useful simplification when both folds are ordinary

If the competing critical point is also an ordinary fold, take \(E=f-g\) directly for the two implicit critical outputs, without the free variable and preparation. Everything else is unchanged. More generally if the two supports and the comparison graph can themselves be held fixed and all low Taylor coefficients are rational in just one growing label, equality of the low truncated germs follows immediately by ordinary rational identity. That is the simpler argument used in first-layer transfer.

## 6. Individual matching at the first unbounded height in simply laced type

After passing to a subsequence, each shifted Dynkin label is either fixed or tends to infinity. Write \(p\) for the smallest tending to infinity and \(L\) for the fixed set of nodes attaining it. Only numerator terms from the parabolic on **all fixed-label nodes** are retained in a base truncation. These terms have bounded fixed exponents. Every omitted term has active height at least \(p\), and those of height exactly \(p\) come precisely from the cosets \(W_I s_j,\ j\in L\). For the last assertion, an occurrence of a growing-label reflection already costs at least its shifted label on first use. Equality requires no other active reflections and that prior inactive operations fix that simple root, by the simply laced pairing as in first-layer transfer.

For clarity we justify why the order \(p-1\) comparison works even with a multiple competitor. Use the first and second implicit constructions of Section 1 on the **base truncation**, calling their outputs \(g_0(\epsilon)\) and \(f_0(\epsilon,u)\). In the finite free algebra of its second critical equation take the characteristic polynomial of \(f_0-g_0\). Its degree is \(k\). Its series coefficients, including every order in \(\epsilon\), specialize from a fixed Noetherian parameter algebra as in Section 1. The retained weights are fixed low terms, so their substitutions require no varying high powers of \(\epsilon\).

Every nonzero root of this characteristic polynomial has **uniformly bounded positive order**, if of positive order. Indeed for each of its \(k+1\) coefficient series the ideal of all coefficients in \(\epsilon\) is generated by a finite subset. Thus any nonzero specialization of such a series has bounded order, and all finite slopes of the Newton polygon are bounded. Identically zero roots are allowed.

Let \(u_*\) be the actual critical solution on the second side agreeing with the actual first output. Write \(n=p-1\). Since the actual and truncated maps, including their log derivatives, agree through order \(n-1\), implicit elimination of transverse variables gives
\[
            f_0(\epsilon,u_*)-g_0(\epsilon)=O(\epsilon^n),
            \qquad
            \partial_u f_0(\epsilon,u_*)=O(\epsilon^n).
\]
If the latter derivative vanishes identically, use \(u_0=u_*\). Otherwise choose the closest Puiseux root \(u_0\) of \(\partial_u f_0\), counting all the local roots of its degree-\(k\) preparation. The order \(\nu\) of \(u_*-u_0\) is at least \(n/k\). Along the formal segment between them every root factor of the derivative has at least its order at \(u_*\) by this nearest choice. Their product times the unit has order at least \(n\) throughout. Formal integration along the segment, valid in characteristic zero, gives
\[
                  f_0(\epsilon,u_*)-f_0(\epsilon,u_0)
                              =O(\epsilon^{n+\nu}).
\]
Thus \(f_0(\epsilon,u_0)-g_0(\epsilon)\) is a critical value difference of order at least \(n\), necessarily identically zero for all large indices by the preceding uniform bound. In particular the base value difference at \(u_*\) makes no contribution at order \(n\). In comparing actual to truncated maps at this same \(u_*\), the dependent variables have changed only by \(O(\epsilon^n)\). At that order their effect is killed by the common leading normal, just as on the ordinary first side.

Consequently (1) of the first-layer transfer proof holds with \(B_p\) now using the indicated union of cosets. Divide by \(A\) again. The two sides are sums, one term for each \(\gamma\in\bigcup_{j\in L}\Gamma_j\), of
\[
         (z^\gamma)^p\left[
             p\,\gamma(v/A) C_\gamma(z) +D_{v/A} C_\gamma(z)\right]
\]
and their counterparts with primed letters, keeping the common normal. The same transported denominator formula for \(C_\gamma\) applies. Every original coefficient is nonzero along sufficiently large indices provided **no such root is parallel to \(a^*\)**. Indeed divide by \(p\) and use approximability, regular denominators and the span of limiting normals. This last proviso is automatic for the applications with at least one inactive neighbor at every tested active node, since all \(a^*\) are fixed by the inactive Weyl group and the roots in the relevant orbit are not.

On the graph, the coefficient factors have bounded pole degrees on the order curves of Section 3. Apply the unit estimate to minimal vanishing parts of the difference. Within any part the ratio of the underlying monomials before taking the \(p\)-th powers must be constant, since its \(p\)-th power has uniformly bounded orders there. The detected order vectors detect constancy. There can be at most one original term per part because \(H_a\) has no monomial level constraint. Every original term therefore needs at least one term on the competing side. Counting forces a bijection, even without assuming any regularity of the competing support beyond the initial rank test. This proves individual matching under the stated nonparallelism proviso. If a root can be parallel in the limit, one may instead verify nonvanishing of its coefficient directly, or use the monomial conclusion of Section 4 without this extra test.

## Remaining issue

The monomial conclusion concerns a sequence of **actual branch coincidences**, including all corrections in the irreducible characters. A coincidence in a leading model alone supplies no such conclusion. Conversely finding a monomial correspondence of leading models does not construct an extra inverse for the actual maps. Determining whether the correspondence can preserve all these equations is a separate rigidity problem.


