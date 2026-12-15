# Two unbounded Dynkin labels away from rational lines

## Statement

In \(E_6,E_7,E_8\), fix two distinct nodes \(i,j\) and a bound for all the other ordinary Dynkin labels. As in the [fundamental ray argument](WALL_FIELD_PHASE.md), use the simply connected group and the inverse Springer packets. Then **outside a finite union of rational affine lines** in the \((\lambda_i,\lambda_j)\)-plane, ordered packet monodromy is symmetric. The [joint result](PRIMITIVITY_SUFFICES_E.md) therefore gives the full predicted joint actions after excluding at most finitely many further weights, also in mixtures with other sufficiently large E weights for which packet primitivity holds. The norm constraints on E6 central rotations are unchanged.

The exceptional lines here are possible proof exceptions. The argument does not compute their number or exhibit any loss of monodromy. The [one growing label theorem](WALL_SHIFTED_RAYS.md) already handles the unbounded parts of horizontal and vertical lines. The remaining line question is thus the case of two proportionally growing labels with a fixed offset. This note supplies a separate proof in the case of independent growth. In particular a failure set outside the lines cannot even be sporadic.

We use the [Kostant-Michor construction](https://arxiv.org/abs/math/0109066), [Rogers's formula](https://arxiv.org/abs/1701.01538), classical Weyl formulas and standard field and valuation results. The proof, finite coefficient checks and cited local monodromy results are project deductions, subject to review.

## A criterion using an exposed triangle

Write \(\lambda=m_1\omega_i+m_2\omega_j+\delta\) with fixed background \(\delta\) away from these two nodes. If a set is contained in no finite union of rational affine lines, enumerate the lines and take a sequence avoiding each eventually. Thus on this sequence in the ultraproduct notation of [the phase argument](WALL_FIELD_PHASE.md), \(1,m_1,m_2\) are linearly independent over \(\mathbb Q\). This is the only growth hypothesis. They can have algebraic relations. The finitely many possible backgrounds may be treated separately. We can restrict to non-strict weights by the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md).

Let \(I\) be the complement of \(i,j\), \(\boldsymbol\mu=(\omega_i,\omega_j)\), \(\mathcal V=W\boldsymbol\mu\) for the diagonal action, and \(\Delta=\operatorname{conv}\mathcal V\). Write \(U=(U_1,U_2)\) and \(U^v=U_1^{v_1}U_2^{v_2}\). Grouping the alternating character formula by cosets of \(W_I\) gives the universal potential
\[
       \Psi(x,U)=\sum_{v\in\mathcal V} U^v f_v(x),\qquad
       f_{\boldsymbol\mu}=h_\delta(x)
              \prod_{\beta\in R^+\setminus R_I^+}(1-x^{-\beta})^{-1},
       \qquad f_{w\boldsymbol\mu}=w f_{\boldsymbol\mu}.
\]
Here \(h_\delta\) is the full Levi character of highest weight \(\delta\), including its central character. Set
\[
 \partial=D_x+m_1D_{U_1}+m_2D_{U_2},\qquad
 F=\partial\Psi,\qquad H=\partial^2\Psi.
\]
On \(U_a=x^{m_a}\) these are the actual potential and its first two logarithmic derivatives. The scalar trace normalization has no effect on the individual field argument.

Define \(G_v,C_v,T_v\) by dividing the first, second and third derivatives of a single vertex term by \(U^v f_v\). They are respectively a vector, symmetric matrix and symmetric cubic tensor. Work over the algebraic closure of \(k(x)\), where \(k\) is the ultraproduct constant field. In particular any scalar coefficient depending on the growth labels is allowed.

We will use a triangular face with three vertices \(v\), and independent homogeneous coordinates \(z_v\) representing the three terms \(U^v f_v\) up to scalar. The following properties hold also on every Weyl image of that triangle.

1. Every \(C_v\) is invertible. The homogeneous ternary determinant
   \[
                          D(z)=\det\sum z_v C_v
   \]
   is absolutely irreducible of degree \(r\), the rank.
2. Every \(G_v\) is nonzero and the three vectors \(C_v^{-1}G_v\) do not all lie on one line.
3. At a general determinant zero, with \(n\ne0\) in the kernel, \(\sum z_v T_v[n,n,n]\ne0\).

Here and below the properties hold over independent \(x\), and concern the coefficients over the function field. They impose no condition on specialized target points. We verify them uniformly further below.

### Triangle geometry

First, every nonpoint Minkowski summand of a positive multiple of \(\Delta\) is a translate of a positive homothet. To see this, consider the ordinary polytope of \(\omega_i+\omega_j\) under the sum projection. Its vertices correspond bijectively to those of \(\Delta\). Indeed maximizing against a regular dominant vector gives the prescribed pair uniquely, with all the others by symmetry. Ordinary edges lift to edges, by exposing against equal covectors. As in the fundamental case the ordinary incident edges at \(\boldsymbol\mu\) fall into the orbits under \(W_I\) of the two simple edges. Their displacement fractions in a given summand are constant within each orbit by using the triangles from adjacent inactive reflections.

To tie the two orbits, expose the orbit under the parabolic on the simple path from \(i\) to \(j\) by taking both covectors equal and dominant, zero exactly there. This face, up to a translation and choosing coordinates on the two copies of the path space, is the type A configuration
\[
                          (e_a,e_b),\qquad a\ne b .
\]
Indeed the restrictions are the defining and dual defining fundamental weights, and we negate the second coordinate. Thus each coordinate ranges over a simplex while the equal pairs are forbidden. At any three distinct indices \(a,b,c\), the three vertices
\[
                   (a,b),\quad(c,b),\quad(b,a)
\]
form a triangular face. For example assign row scores \(1\) at \(b\), \(0\) at \(a,c\), negative elsewhere, and column scores \(1\) at \(b\), \(0\) at \(a\), negative elsewhere. Similarly \((a,b),(a,c),(b,a)\) form another triangle by transposing and relabeling. Take \(a,b\) the two ends in the defining index ordering. Choosing \(c\) adjacent to \(a\) in the first triangle gives the simple edge at \(i\), and choosing it adjacent to \(b\) in the second gives the simple edge at \(j\). Since the two triangles share the swap edge, the two displacement fractions agree. Apply the argument at every vertex. Ordinary edges connect all the vertices, which proves the homothety assertion.

The particular triangle used for the coefficient tests is the first of these triangles, with the option of interchanging \(i,j\). Thus its vertex operations are the identity, \(s_i\), and reflection in the path root from \(i\) to \(j\).

### Consequences on every phase-dependent component

The unrestricted determinant has phase polytope \(r\Delta\) by invertibility at the vertices. Every prime factor with positive phase width contributes a nonpoint homothetic copy of \(\Delta\), so reaches the selected triangle in a full triangle. Work also over any finite power cover. On exposing the triangle, the leading determinant is exactly \(D\) up to a monomial. The map to the two ratios of the \(z_v\) is a surjective torus homomorphism up to constants, by affine independence. It is smooth in characteristic zero, and every component of the inverse image of the determinant curve dominates the curve. For instance this follows by writing the map as a projection and a finite torus isogeny. Thus the exposed equation is squarefree, even when a power substitution splits it. Every contributing factor occurs simply.

As in the edge argument, scale by a rational exposing direction and use a transverse implicit lift from a general zero of a contributing leading factor. The kernel line specializes since the limiting matrix has rank \(r-1\) at a general zero, by simple vanishing. Consequently polynomial identities on a phase-dependent component can be tested at general zeros on the triangle determinant, including identities homogeneous in the kernel line. In particular every such component has generic corank one and
\[
                    \partial^3\Psi[n,n,n]\ne0                     \tag{1}
\]
there, by the third test. Here \(n\) denotes a nonzero kernel vector at the point in question.

We also have the following independence. If \(a_v\in k\) and
\[
                    n^t\sum_v a_v U^v f_v G_v=0                 \tag{2}
\]
on one such component, then every \(a_v\) vanishes. Indeed, specialize to the chosen triangle. On its determinant curve the vector \(\sum z_v a_v G_v\) is killed by \(\operatorname{adj}(\sum z_v C_v)\). The resulting polynomial vector has degree \(r\). Absolute irreducibility forces it to be \(D\) times a constant vector (constant in \(z\)). Multiplying by the matrix gives
\[
                         a_v C_v^{-1}G_v=\text{the same vector}
\]
at all three vertices. The second test makes that vector zero and hence all three coefficients zero. Weyl translates of the triangle reach every vertex, proving the claim. Two consequences are
\[
 \begin{split}
 n^t F &\ne 0,\\
 n^t D_{U,q}F=0&\quad\Longrightarrow\quad q=0
                         \quad(q\in k^{2r}).
 \end{split}                                                       \tag{3}
\]
For the last implication take \(a_v=\langle q,v\rangle\). The simultaneous orbit spans both copies together. For example the differences of the first simple edge and its Weyl translates span the first copy, and similarly the other simple edge spans the second.

## Passage to actual folds and packets

Clear the fixed root denominators of \(\det H\) and remove all factors depending only on \(x\), with multiplicity, **before** specializing \(U_a=x^{m_a}\). This removed product has bounded degree independent of \(m_1,m_2\), since the \(x\)-exponents are bounded. Equivalently use the common Laurent gcd of the phase coefficients. The primitive residual polynomial stays primitive over the ultraproduct field. Indeed a common nonmonomial factor there could be transferred componentwise, after choosing Laurent monomial translates, since every polynomial in such a factorization has fixed finite support. Equivalently normalize the gcd to have minimum coordinate degrees zero. The primitive residual has bounded support too after this choice.

Choose any sequence of actual prime divisors contributed by the residual polynomial after specialization. Work in the open torus away from root hypertori. No prime of the actual determinant is lost there, by the [no-binomial theorem](WALL_GEOMETRY.md) for wall weights. The actual primes have no nonconstant monomial constant on them, by the same theorem. Hence in the notation of [the log tangent lemma](WALL_FIELD_PHASE.md), the single tuple
\[
                    (t,t^{m_1},t^{m_2})
\]
has the full ambient torus as smallest coset. A fixed relation would violate the independence of \(1,m_1,m_2\). The lemma applies unchanged with \(\Gamma\) now the graph tangent \((a,m_1a,m_2a)\). Its proof only uses that the logarithmic vectors of the actual derivations belong to \(\Gamma\). The \(k\)-closure of the tuple is thus divisorial as there, because its tangent meets \(\Gamma\) in dimension at least \(r-1\). Since the residual polynomial vanishes there, this is a phase-dependent component. It cannot simultaneously be a divisor depending only on \(x\).

By (1) the actual critical prime is a simple fold. Indeed the derivative of the determinant along the kernel is a nonzero scalar times this third derivative at corank one. This is an identity at the generic point of the projected divisor, so the nonvanishing conditions transfer componentwise. The actual kernel is transverse to the critical locus and the latter maps generically separably onto a branch of dimension \(r-1\), with ramification index two. The branch is nonconical by (3), since its normal \(n\) does not kill the radial target vector. In particular no competing sheet escapes at its general point by the residue argument of the fundamental proof.

Suppose a competing ramification point \(s\) lies over this same branch. Its Hessian also has kernel the common normal by separability. It may a priori be from an omitted factor. Take the joint closure and its smallest coset as before. The form
\(n^t(dF_t-dF_s)\) vanishes on its whole log tangent **to the coset**, by the joint version of the log tangent lemma. A rational Lie vector \((a,b,c,0,0,0)\) in the kernel of projection onto the second triple therefore gives
\[
                   n^t D_{U,(b-m_1 a,c-m_2 a)}F_t=0.
\]
By (3) the vector is zero. The first triple projects onto a full torus at the coset level, so by dimension both projections are surjective and finite. In particular we needed the determinant tests only on the original side for this step.

### Comparing the two phase systems

The rational graph has the form \(\operatorname{diag}(B,B,B)\). Clear a common denominator as in the one-phase argument. Comparing the second point with its two powers componentwise on actual prime divisors shows that the graph preserves the power tangent. Indeed any exponent mismatch would give a forbidden monomial relation, even with varying exponents. Put
\[
                         L_0=\mathbb Q+\mathbb Q m_1+\mathbb Q m_2.
\]
For any fixed input and output coordinate, the first block row applied to the power tangent gives a coefficient \(u\in L_0\). Since the other rows give \(m_1u,m_2u\in L_0\), multiplication by \(u\) preserves \(L_0\). Hence \(u\) is algebraic over \(\mathbb Q\). But \(u\) is represented componentwise by rational numbers, so being a root of a fixed polynomial forces it to equal one fixed rational number on a set in the ultrafilter. Independence of \(1,m_1,m_2\) now gives the asserted block form. No quadratic independence assumption has entered.

On clearing denominators in \(B\), the joint closure lifts to a divisorial common component of the two unrestricted determinants on a finite cover, by finiteness of both projections. Its positive phase width precludes a vertical factor on the second side too. Homothety of phase factors, applied to each projection, gives
\[
                         (B^*,B^*)\Delta=c\Delta,\qquad c>0 .
\]
Here \(B^*\) acts on characters, and translations disappear by vertex barycenters. Put \(S=B^*/c\). Projecting to the first coordinate shows that \(S\) preserves the orbit polytope of \(\omega_i\), so it preserves the roots by taking edge differences. Hence it is an orthogonal root automorphism. Since it preserves the simultaneous orbit, after a Weyl operation it fixes \(\omega_i,\omega_j\). Such an automorphism differs from a diagram automorphism fixing the two nodes by an element of \(W_I\). Indeed carry its chamber back to the standard one by an element of the stabilizer of the face containing \(\omega_i+\omega_j\). A diagram automorphism fixing the two nodes fixes their path pointwise. Thus \(S\) sends the selected triangle to a Weyl translate.

Expose the triangle on the common divisor. On both sides the leading target vector is generically nonzero. Otherwise a nonzero linear equation in the three terms would vanish on the absolutely irreducible determinant of degree \(r\), by dominance on the ratios. Since \(\Delta\) spans and is centered, its support maximum is positive. Equality of the two orders forces \(c=1\). Thus \(B^*\) preserves the weight lattice and the joint coset is a translated graph on the original simply connected tori.

Take the difference of the target expressions along this graph. Its phase exponents are among the same vertices and its coefficients are in \(k(x)\). Exposing the chosen triangle, the difference must vanish at a general determinant zero. Again a linear equation cannot vanish there unless all three vector coefficients vanish. Weyl translates recover all coefficients. Therefore equality of the two target expressions holds **identically on the joint coset**. As in the fundamental proof, transfer these finitely many coefficient identities to the original indices. The phase translations are the actual \(m_a\)-th powers of the first translation by the paired point equalities. Hence the translated monomial operation gives a genuine deck transformation, taking the first to the second ramification point.

This excludes a sequence with a second ramified packet over any of the selected branches. All selected meridians give single packet transpositions. Indeed the deck actions are free in codimension one there and any other inverse is unramified. These conclusions hold on a set in the ultrafilter for **every** selected actual prime at that index. Otherwise one could choose a violating prime at each offending index and run exactly the argument above.

The only omitted determinant product has bounded width with multiplicities, coming from the previously removed vertical content. Passing down to the effective torus preserves ramification indices since the isogeny is etale. Pullback of an omitted prime downstairs has no selected prime upstairs, so the same width bound holds in common real coordinates. The [adjunction obstruction](WALL_ADJUNCTION.md) now gives symmetric ordered packet action along the sequence on a set in the ultrafilter. Applying this to a hypothetical failure sequence finishes the proof.

## Coefficient verification independent of the growth rates

Here are the three tests used above. They concern only fixed root data and the choice of triangle orientation. Set \(R_w=w(R^+\setminus R_I^+)\), \(N=|R_w|\), and, with \(y\) generic in the Lie algebra, write
\[
 a_w=\prod_{\beta\in R_w}\beta(y)^{-1},\quad
 g_w=-\sum_{\beta\in R_w}\frac{\beta}{\beta(y)},\quad
 H_w=g_wg_w^t+\sum_{\beta\in R_w}\frac{\beta\beta^t}{\beta(y)^2}.
\]
The roots in \(R_w\) span, for instance by taking all the simple paths from one active node and applying \(w\). Thus \(H_w\) is invertible by positivity. Its associated vector satisfies \(H_w y=-(N+1)g_w\), \(g_w^t y=-N\).

Expand at \(x=\exp(\epsilon y)\) with \(m_a\) treated as constants. Incorporating the two phase derivatives into the one-term exponential gives
\[
 \exp\!\left(\epsilon(m_1v_1+m_2v_2)(y)\right)f_v(\exp(\epsilon y))
    = \epsilon^{-N}d a_w
         (1+\epsilon (w\tau)(y)+O(\epsilon^2)).
\]
Here \(v=w\boldsymbol\mu\), \(d=\dim h_\delta\) denotes the dimension of its representation, and
\(\tau=m_1\omega_i+m_2\omega_j+\tau_0\)
with fixed rational \(\tau_0\) in their plane. Indeed the linear term remaining after removal of the reciprocal factors at the identity is invariant under \(W_I\). In particular \(\tau\ne0\). Differentiating gives
\[
 G_v=\epsilon^{-1}g_w+w\tau+O(\epsilon),\quad
 C_v=\epsilon^{-2}H_w+
        \epsilon^{-1}(g_w(w\tau)^t+(w\tau)g_w^t)+O(1),
\]
\[
 C_v^{-1}G_v=-\frac{\epsilon y}{N+1}
   +\frac{\epsilon^2}{N+1}
       \left(H_w^{-1}w\tau-\frac{(w\tau)(y)y}{N+1}\right)
   +O(\epsilon^3).
\]
In each successful orientation the following map has rank two, checked by minors at a regular modular point. On the plane of \(\omega_i,\omega_j\) send \(u\) to the pair
\[
 \left(H_w^{-1}wu-H_1^{-1}u \bmod \langle y\rangle\right)_{w\ne1}
\]
for the other two triangle vertices. The expansion now proves test 2 for every background and every allowed growth rate.

For test 1 consider the homogeneous ternary form
\[
                         D_0(z)=\det\sum_w z_w H_w .
\]
Write its affine variables as \((1,u,z)\) ordered by the identity, first simple reflection and swap. It is irreducible in \(z\) over \(\overline{\mathbb Q(y)}(u)\). To see this, at one fixed modular \(y\) and various \(u\), the checker produces three squarefree reductions of full degree. Their factor degrees give an \(r\)-cycle, an \((r-1)\)-cycle, and a permutation having just one even-length cycle, of length two. As in the [independent arithmetic replay](WALL_FIELD_PHASE.md) these belong up to conjugacy to the arithmetic group over \(\mathbb Q(y)(u)\) by finite etale specialization. Thus this group is symmetric. The first two Frobenius permutations have opposite signs **with the same \(y\)**. Hence the discriminant is not a square over \(\overline{\mathbb Q(y)}(u)\). Otherwise it would be a scalar in \(\mathbb Q(y)\) times a square. The ratio at two independent \(u\)'s would then be a square, remaining so at the good modular pair by normality of the local ring, a contradiction. The geometric group is normal and has odd sign, hence symmetric. This proves the claim.

The leading coefficient in \(z\) is nonzero constant in \(u\) and the form has full degree, giving absolute irreducibility of the ternary form. This persists for \(D(z)\). Indeed embed the \(x\)-function field by the formal substitution above, which is injective by the Vandermonde independence of distinct exponential slopes at generic \(y\). Scale the vertex matrices by \(\epsilon^2\) and reduce. A homogeneous factorization over algebraic extensions would survive reduction with the same positive degrees, by giving each factor coefficients integral for an extended valuation with one unit coefficient. The reduction \(D_0\) remains irreducible over any extension of algebraically closed constants. This proves test 1.

For test 3, \(\epsilon^3 T_v[n,n,n]\) has leading reduction \(a_w^{-1}\partial_n^3 a_w\). With \(l_\beta=\beta(n)/\beta(y)\) this is
\[
              -\left((\sum l_\beta)^3+
                   3(\sum l_\beta)(\sum l_\beta^2)+2\sum l_\beta^3\right).
\]
The checker uses the modular linear root in the second cycle test. Its full pencil has simple roots, and a nonzero adjugate column \(n\) spans the kernel there. The linear combination of the displayed cubics at this point is nonzero. If vanishing held generically for the original ternary determinant, substitute each adjugate column and divide by the determinant monic in the last variable. All remainders would vanish. This survives first scaling and reduction to \(D_0\), using adjugates of the scaled matrices, and then modular evaluation, since leading coefficients and denominators are units at the tested point. The contradiction proves test 3.

### Reproduction

Run the [triangle checker](tools/check_wall_field_two.py) from this directory with

~~~sh
python tools/check_wall_field_two.py
~~~

It treats the \(15+21+28=64\) unordered pairs, using Bourbaki numbering and prime \(1000003\). It reports the chosen first endpoint and successful trials. The script may replace each member of \(R_w\) by its positive representative, which leaves all the required log derivatives unchanged. The exact tests as functions of \(y\) imply the identical conclusions on Weyl translates. The script does not use finite samples of growing highest weights to infer a statement about all weights.


The [second triangle calculation](tools/check_wall_two_sage.py)
uses another prime, irreducibility and a smooth rational point.
See the [review](WALL_FIELD_REVIEW.md).
