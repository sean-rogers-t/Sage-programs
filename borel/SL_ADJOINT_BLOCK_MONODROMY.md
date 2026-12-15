# How the regular conjugacy classes over double and singleton blocks permute

Let \(h\in\mathfrak{sl}_N\) be semisimple with \(s\) labeled singleton eigenvalues and \(d\) labeled double eigenvalues, all distinct between blocks. The [matrix and character theorem](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) counts the regular conjugacy classes in \(\theta_{\rm Ad}^{-1}(h)\) modulo \(Z_{SL_N}(h)\), generically on this stratum. For \(s,d\ge1\) their number is \(N2^s\), \(N=s+2d\). In this note the eigenvalues move in the center of this fixed Levi. A sheet means one conjugacy class; the homogeneous orbit itself can have positive dimension.

**Theorem.** For \(s,d\ge1\) put \(m=2^s\). The geometric monodromy on the \(Nm\) regular classes is
\[
       \{(a_j)_{j=1}^m\in(\mathbb Z/N)^m:\ \textstyle\sum_j a_j=0\}\rtimes S_m.
\]
For \(d=0\) the same rule uses \(m=2^N-2\) on the ordered Cartan. For other proper block patterns the generic regular-class set is empty. Thus the count and the way the classes permute have a uniform description on every occupied proper type A stratum. [Torus monodromy and quotient bases](SL_ADJOINT_CENTRAL_MONODROMY.md)

## Function field of the class cover

Scale the target by \(2N\); write \(c_i\) for singleton eigenvalues and \(b_j\) for doubles. The trace equation is \(\sum_i c_i+2\sum_j b_j=0\). Write \(A=\operatorname{tr}g,\ B=\operatorname{tr}g^{-1},\ P=AB\), and let \(x_i\) be the singleton eigenvalues of \(Bg\). The generic cyclic double block of \(Bg\) has trace \(b_j\) and determinant \(-P\), so its class has no further coordinate. The original equations on the classes give
\[
       y_i=2x_i-c_i,\quad y_i^2=c_i^2+4P,\quad
       \sum_i y_i=2P,\qquad B^N=D=(-P)^d\prod_i x_i .
\]
The matrix reconstruction and independent character calculation prove both directions on a dense open. For \(d\ge1\) the singleton targets \(c_i\) are algebraically independent. The \(d-1\) remaining independent \(b_j\) extend the target function field purely transcendently, hence preserve its geometric Galois groups. Deleting eigenvalue coincidences and special trace loci preserves the generic group as well.

## Effective permutations

Take \(s\ge2\). At large \(c_i=Ra_i\), avoid every signed-sum hyperplane. On the sign sheet \(\epsilon\in\{\pm1\}^s\), one has \(y_i/R\to\epsilon_i a_i\) and \(P/R\to\sum\epsilon_i a_i/2\). The implicit derivative of the last rescaled sum equation in \(P/R\) is 2. All \(2^s\) labels occur; no uniform sign defines a persistent section when the \(c_i\) vary independently.

To interchange the two labels differing at position \(p\), use \(c_p=\sqrt R\,t\) while keeping \(c_i=Ra_i\) for \(i\ne p\). Choose all signed sums of the other \(s-1\) entries distinct and nonzero. For each remaining sign choice let \(a_\epsilon=\frac12\sum_{i\ne p}\epsilon_i a_i\). As \(R\to\infty\) the rescaled critical pair equations reduce to \(P/R=a_\epsilon,\ (y_p/\sqrt R)^2=t^2+4a_\epsilon\). The signed equations of the other coordinates solve uniquely for \(P/R\) given \(t,y_p/\sqrt R\); their derivative is \(2+O(R^{-1})\). Each nonzero root of \(t^2+4a_\epsilon=0\) gives a single simple fold after perturbation. All other sign choices are unramified there because their constants are distinct. The labels match those at the common large target along the intermediate region \(T\sqrt R\le |c_p|\le\delta R\): the sum equation gives \(|P|=O(R)\), hence the signs of \(y_i/c_i\) remain separated, and the signed trace derivative stays close to 2. Compact connecting paths can avoid the finitely many signed-sum and coordinate hyperplanes. This is the unrestricted-coordinate version of the [detailed folding argument](SL_ADJOINT_MONODROMY_ASYMPTOTIC.md). All edges of the \(s\)-cube occur. Their transpositions generate \(S_m\).

## Central rotations

An independent effective-group proof uses the fact that the singleton eigenvalues vary freely. On eliminating \(P\) the equations \(c_i^2=y_i^2-2\sum_j y_j\) define an irreducible source: for \(s\ge2\) the polynomials on the right are distinct irreducibles (each is of degree one with nonzero constant leading coefficient in some \(y_j,\ j\ne i\)), so their square classes are independent over \(\mathbb C(y)\). On \(P\prod y_i\ne0\) use \(F=2P-\sum_i\sqrt{c_i^2+4P}\) with local signed square roots \(y_i\). At a critical point \(F_P=0\) and the branch normal is proportional to \(\sigma_i=c_i/y_i\); its radial pairing is \(-2P\). Thus no component of the branch image is a homogeneous hyperplane such as \(c_i=0\) or \(c_i=\pm c_j\). At its general point the \(\sigma_i\) are nonzero with pairwise distinct squares. Since the \(c_i\) are independent, the two covectors with coordinates \(\sigma_i\) and \(\sigma_i-\sigma_i^3\) are independent. These are proportional to the \(c\)-gradients of \(F,F_P\), so the ramification divisor is reduced and the generic index is two. A second ramification point over the same general branch would have \(\sigma'_i=b\sigma_i\). Writing \(\lambda=P'/P\) gives \(b^2(\lambda+(1-\lambda)\sigma_i^2)=1\) for every \(i\). Two distinct squares force \(\lambda=1,\ b^2=1\), and the sum equation excludes simultaneous negation. The one-zero-\(y_i\) chart is étale by its vertical tangent equations. Two zeros with \(P\ne0\) prescribe \(P=-c_i^2/4\) on \(c_i^2=c_j^2\), permitting only finitely many scalings on a generic ray there. The transverse \(P=0\) charts are checked below. Thus all divisorial branch meridians give transpositions. Transitivity and simple connectivity of the full affine target imply \(S_m\), independently of the asymptotic loops.

The full quadratic model is finite over the target: eliminate \(P=\sum y_i/2\) to obtain quadrics with pairwise coprime leading terms \(y_i^2\). Thus \(D\) is integral and its norm can have divisorial zeros only where \(P=0\), since any \(x_i=0\) also forces \(P=0\). Take a generic point of a signed-sum hyperplane \(\sum\epsilon_i c_i=0\). All \(c_i\ne0\) and the two opposite signs give the only two solutions with \(P=0\). The derivative of \(2P-\sum y_i\) is nonzero generically by rescaling the target on the hyperplane. The vanishing of the signed sum is transverse and \(P\) is a local normal parameter on each branch. All other effective sheets are unramified at the generic point of this hyperplane. To see this, rescale \(c=t a,\ P=t^2u,\ y_i=t v_i\). For \(u\ne0\) the curve \(v_i^2=a_i^2+4u\) has smooth normalizations; generically along the scaling parameter \(t=\sum v_i/(2u)\) every nonconstant component is separable. Potential points with \(v_i=0\) or coincident radicals lie over finitely many \(u\), so their target scalings can likewise be avoided. Constant components contribute only their constant value. This includes \(s=2\), where the hyperplane forces \(a_1=\pm a_2\).

If exactly \(k\) of \(\epsilon_i\) are negative, \(x_i\) vanishes simply on those indices; the opposite branch reverses these roles. The two orders of \(D\) are \(d+k\) and \(d+s-k=N-(d+k)\). Both residue fields have degree one because the signed solution is rational on the hyperplane. It follows that the norm of \(D\) has order \(N\) along every such hyperplane and no other affine zero or pole. Unique factorization over \(\mathbb C\) makes this norm an \(N\)-th power. As in the torus case the product of the \(B\)'s, one per effective sheet, can consequently be fixed on continuation, forcing the sum of the rotations to vanish.

A meridian about the hyperplane gives just the pair of opposite shifts of size \(d+k\). For \(s\ge2\), hypersurfaces with \(k=0\) and \(k=1\) both occur and are distinct up to overall sign. Conjugate their translations by the effective \(S_m\) action. This supplies \(d(e_i-e_j)\) and \((d+1)(e_i-e_j)\) for every pair of block labels. Their difference gives the elementary difference, and these generate every sum-zero vector. This proves equality with the claimed group.

When \(s=1\) there is a simpler direct proof. With \(x=x_1\), the single trace equation gives \(P=x^2/(2x-1)\). Write \(t=2x-1\). Then \(c=(t-t^{-1})/2\), and \(B^N=(-1)^d x^N/t^d\). Here \(N=2d+1\), so adjoining \(B\) over \(\mathbb C(t)\) is equivalent to adjoining \(w\) with \(w^N=t\). The cover \(w\mapsto(w^N-w^{-N})/2\) is Galois with the \(2N\) transformations generated by \(w\mapsto\zeta_N w\) and \(w\mapsto\eta/w\), \(\eta^N=-1\). Its dihedral group is precisely the asserted group with two effective blocks.

## When the eigenspaces are unordered

On the base of target conjugacy classes the singleton eigenvalues and the double eigenvalues are each unordered. The labeled group is already the full subgroup of total rotation zero. For \(s\ge2\) the proof above identifies a rational \(N\)-th root of the norm of \(D\), up to nonzero constant, as
\[
 H_s(c)=\prod_{\epsilon_1=1}\left(\sum_{i=1}^s\epsilon_i c_i\right).
\]
It is invariant under permutations of double blocks. Swapping singleton 1 with singleton 2 changes its sign by \((-1)^{2^{s-2}}\), since the signs of exactly \(2^{s-2}\) normalized factors are reversed. The remaining singleton transpositions fixing 1 merely permute its factors. Thus for \(s\ge3\) the same group works on the unordered stratum. For \(s=1\) the explicit single-coordinate cover depends symmetrically on the remaining target parameters, with the same conclusion.

For **two singletons** one has \(H_2=c_1^2-c_2^2\). Swapping them changes its sign. The inverse trace \(B\) is intrinsic to each conjugacy class. All quotient loops have total rotation either zero or \(N/2\); a path interchanging the marked eigenvalues exists on the connected generic marking open and gives the second value. Since the entire sum-zero subgroup with every permutation is already present, the group is precisely
\[
       \{(a_j)\in(\mathbb Z/N)^4:\sum a_j\in\{0,N/2\}\}\rtimes S_4
          =G(N,N/2,4).
\]
This difference affects monodromy only; the number of regular conjugacy classes above a fixed generic target is the same with either choice of moving base.

## The finite folds on a singleton-and-double stratum

For \(d>0\) the effective branch divisor in the independent singleton coordinates has degree \(s2^s\). It is irreducible for \(s\ge2\). At \(s=1\) it consists of the two branch values of \(t\mapsto(t-t^{-1})/2\). These assertions refer to the finite effective normalization before taking determinant roots.

For irreducibility put \(v_i=1/y_i\) on the ordinary critical locus. Its base is the open \(\sum v_i=1,\ \prod v_i\ne0\), since \(F_P=0\). Over its function field the equations for the \(c_i\) adjoin square roots of
\[
            g_i=1-2v_i^2\sum_j 1/v_j,\qquad (v_i c_i)^2=g_i .
\]
These \(s\) square classes are independent. For \(g_1\), take \(v_1=t,\ v_j=(1-t)/(s-1)\) for \(j>1\). Starting at \(t=0^+\) and increasing to \(1/s\), the function \(g_1=1-2t-2(s-1)^2t^2/(1-t)\) decreases with nonzero derivative from \(1\) to \(-1\). At its unique zero in that interval, every other \(v_j>t\), so every other \(g_j\) is nonzero. This supplies a prime of simple vanishing of \(g_1\) at which the other radicals are units. Permute the indices to get one such valuation for each square class. Thus the ordinary critical cover over the \(v\)-space is irreducible; after localizing at all denominators it is finite free, so it has no vertical components. Its image is the only branch divisor, by the generic chart checks above.

For the degree take a generic affine target line \(c_i=a_i t+b_i\) and compactify its full inverse in \(\mathbf P^{s+1}\). Its homogenized equations are \(y_i^2=(a_i t+b_i w)^2+2w\sum_j y_j\). At infinity the \(2^s\) sign points \(y_i=\pm a_i t\) are distinct, smooth and unramified. In the affine part the line avoids the higher-codimension exceptions above and crosses the branch at ordinary simple folds. Thus its inverse is a smooth complete-intersection curve of \(s\) quadrics, of degree \(2^s\) and arithmetic genus \(1+(s-2)2^{s-1}\) by adjunction. Connectedness follows from the projective complete-intersection theorem, or one can sum Riemann–Hurwitz over its components. The total ramification is \(2p_a-2+2\cdot2^s=s2^s\), each contributing once at a different finite target value. When \(d=0\) the two tautological sections and the trace-zero target change both calculations. [Degree on the full torus stratum](SL_ADJOINT_BRANCH_DEGREE.md)
