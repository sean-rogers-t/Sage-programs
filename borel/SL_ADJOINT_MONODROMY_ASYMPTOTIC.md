# Monodromy of the type A adjoint Springer–Cayley map

Consider the map from the determinant-one torus of \(SL_N(\mathbb C)\) to the ordered trace-zero diagonal Lie algebra. Divide the source by its center \(\mu_N\) to obtain the effective torus. Put \(d=2^N-2\), and take geometric monodromy on the generic complex fiber, with positively oriented loops. The effective monodromy is \(S_d\). The monodromy before dividing by the center, in its natural action on \(Nd\) sheets, is
\[
 \left\{(b_1,\ldots,b_d)\in(\mathbb Z/N)^d:\sum b_j=0\right\}
 \rtimes S_d=G(N,N,d).
\]
The proof constructs enough specific loops to determine the group. It works without a classification of all finite branch divisors or a hypothesis on the monodromy of a general line section.

The spectral equations and their generic degree come from the [matrix computation](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md). In the Kuramoto formulation a closely related degree is given by Coss, Hauenstein, Hong and Molzahn. Our argument below concerns permutations and determinant phases of the labeled solutions at fixed uniform coupling. We make no claim about priority for their monodromy. [Coss et al., §§3–4](https://arxiv.org/abs/1705.06568) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## Reading the effective sheets at a large target

Let \(c_i\) be the ordered eigenvalues of the target multiplied by \(2N\), with \(\sum c_i=0\). On the source put \(A=\sum z_i,\ B=\sum z_i^{-1},\ P=AB,\ x_i=Bz_i,\ y_i=2x_i-c_i\). The equations are
\[
 y_i^2=c_i^2+4P,\qquad \sum_i y_i=2P.
\]
For generic \(c\), every solution with \(P\ne0\) is exactly one effective sheet. Indeed \(x_i=(c_i+y_i)/2,\ x_i-P/x_i=c_i\), and the two trace identities give the original torus ratios \(z_i/z_j=x_i/x_j\). There are two permanently extraneous affine solutions \(P=0,\ y_i=\pm c_i\) with uniform signs.

Choose \(a\) of sum zero with all proper nonempty subset sums \(A_S=\sum_{i\in S}a_i\) nonzero. Set \(c=Ra,\ q=P/R\), with \(R\) positive real and large. Choosing the branch \(y_i/R\) near \(a_i\) on \(S\) and near \(-a_i\) off \(S\), the rescaled trace equation at \(1/R=0\) is \(2q=2A_S\), with derivative 2 in \(q\). The implicit function theorem gives a single analytic sheet for each subset. The empty and full subsets are the two permanent sections. The other \(d\) subsets label the effective fiber. Uniformly on a compact path of such \(a\), the sheets satisfy
\[
 P=R A_S+O(1),\qquad
 x_i=
 \begin{cases}
    R a_i+O(1),&i\in S,\\
    -A_S/a_i+O(1/R),&i\notin S .
 \end{cases}                                                    \tag{1}
\]
For a negative sign use \(x_i(x_i-c_i)=P\) to get its unit leading coefficient. The labels are single-valued along every such path or loop because the sign choices are uniquely specified there. The \(2^N\) full affine solutions have now all been accounted for by the known degree, or directly by the product of the \(2^N\) signed trace equations in the variable \(P\).

## A single change of sign gives a transposition

Suppose \(N\ge3\). Fix \(p\), and choose constants \(a_i\) on the other \(N-1\) indices with \(\sum_{i\ne p}a_i=0\). All their nonempty proper subset sums can be chosen nonzero and mutually distinct. Indeed two indicator vectors differ by a multiple of the all-ones vector only if they agree or are the empty and full vectors. In particular the constants \(a_i\) themselves are nonzero. Choose \(b_i\) with \(\sum_{i\ne p}b_i=-1\). Set \(\epsilon=R^{-1/2}\), and use the following one-variable family:
\[
 c_p=t/\epsilon,\qquad c_i=(a_i+\epsilon b_i t)/\epsilon^2\ (i\ne p).
\]
Write \(q=\epsilon^2P,\ v=\epsilon y_p,\ Y_i=\epsilon^2y_i\ (i\ne p)\). For each sign subset \(J\) of the other indices, choose \(Y_i\) near \(a_i\) on \(J\), near \(-a_i\) off \(J\). Then
\[
 Y_i^2=(a_i+\epsilon b_i t)^2+4\epsilon^2 q,\qquad
 2q=\sum_{i\ne p}Y_i+\epsilon v,\qquad v^2=t^2+4q.              \tag{2}
\]
At \(\epsilon=0\) the first equations give the specified signs uniquely, and the trace equation solves uniquely for \(q=A_J\). For small \(\epsilon\) solve those equations analytically for \(q=q(t,v,\epsilon)\); their derivative in \(q\) in the signed trace equation is \(2+O(\epsilon^2)\). The final equation becomes \(F(t,v,\epsilon)=v^2-t^2-4q(t,v,\epsilon)=0\).

For a nonempty proper \(J\), select either nonzero root \(t_0\) of \(t^2+4A_J=0\). At \((t_0,0,0)\) one has \(F_t=-2t_0\ne0,\ F_v=0,\ F_{vv}=2\). The system \(F=F_v=0\) therefore has one nearby solution for small \(\epsilon\), with a simple ramification point above its \(t\)-coordinate. All other sign subsets of the \(N-1\) coordinates have nonvanishing discriminant there. This includes the empty and full subsets, for which \(v=\pm t_0\) are simple. Of the latter four local sections exactly two are permanently extraneous. The other two have respectively \(q=\epsilon t+O(\epsilon^2)\) and \(q=-\epsilon t+O(\epsilon^2)\) near this nonzero \(t_0\), as the trace equation shows. The two ramifying sheets have \(q\) close to \(A_J\ne0\), so they are genuine torus sheets. A small circle gives one transposition and fixes all other effective sheets.

Here is how to identify that transposition relative to the same labeled fiber for every \(p,J\). Take \(t=T\) real positive sufficiently large, so both local roots for each \(J\) are distinguished by \(v/t\) near \(+1\) or \(-1\). In the bounded \(t\)-plane connect this basepoint to a small disk about \(t_0\), avoiding zero and all other limiting branch points. Use its small perturbation for \(\epsilon\ne0\). Throughout the continuation the \(Y_i\) for \(i\ne p\) stay near their prescribed \(\pm a_i\), since (2) has a unique such branch for each chosen sign vector away from the indicated folds. Thus the chosen transposition exchanges the two sheets of the same \(J\).

To match \(t=T\) to the large-target labels (1), write \(c_p=Ru,\ c_i=R(a_i+b_i u)\). Travel on the positive real segment \(T/\sqrt R\le u\le\delta\) with \(\delta>0\) small. All solutions obey \(2|P|\le\sum_i|c_i|+2N\sqrt{|P|}\), hence \(|P|\le C R\) with \(C\) uniform along this segment. The ratios \(4P/c_i^2\) are \(O(1/R)\) for \(i\ne p\) and \(O(T^{-2})\) for \(i=p\); the respective signs of every \(y_i/c_i\) are separated. Each sign choice yields a unique simple solution there: the derivative of the signed trace equation is \(2-2\sum_i1/y_i\), tending uniformly to 2, and sign separation along the interval continues the distinct solutions from its end. The direction at \(u=\delta\) avoids all proper subset-sum hyperplanes if \(\delta\) is sufficiently small. Connect it to the common base direction used in (1) through the complement of these finitely many complex hyperplanes. For all finitely many paths required, choose one \(R\) large enough for the uniform estimates. The resulting loop thus exchanges precisely **\(J\) and \(J\cup\{p\}\)**.

All allowed edges of the subset cube occur. Removing the empty and full vertices leaves a connected graph when \(N\ge3\). Indeed every subset can be shrunk to a singleton, and two singletons are linked through their common two-element superset. The edge transpositions of a connected graph generate the full symmetric group on its vertices. This proves the effective monodromy assertion.

## An integral winding number detects the determinant cover

On the effective sheet labeled by \(S\), the determinant equation is \(B^N=D_S=\prod_i x_i\). Choose root coordinates using \(B\), so that one positive winding of \(D_S\) gives addition of \(1\) in \(\mathbb Z/N\); using \(z_i=x_i/B\) instead negates every phase. Formula (1) gives uniformly along a compact loop of large directions
\[
 D_S=R^{|S|}(-A_S)^{N-|S|}
       \frac{\prod_{i\in S}a_i}{\prod_{i\notin S}a_i}\,(1+O(1/R)).
                                                                    \tag{3}
\]
Choose a generic point of \(a_p=0\) in the trace-zero hyperplane and a small transverse disk centered there. The only nonempty proper subset sums vanishing at its center are \(A_{\{p\}}=a_p\) and \(A_{\{p\}^c}=-a_p\), both of order one. This follows by restricting each subset indicator to \(a_p=0,\sum_{i\ne p}a_i=0\). It holds also for \(N=3\), when the other two values can be \(a,-a\) with \(a\ne0\). The oriented boundary circle, joined to the common basepoint by a path in the hyperplane complement, is in the domain of (1) for sufficiently large \(R\). Its effective permutation is the identity. Formula (3) gives its phase vector \(w\) on the determinant lifts:
\[
 w_S=\begin{cases}
 0\pmod N,& S=\{p\}\text{ or }S=\{p\}^c,\\
 1\pmod N,&p\in S,\ S\ne\{p\},\\
 -1\pmod N,&p\notin S,\ S\ne\{p\}^c.
 \end{cases}                                                       \tag{4}
\]
The integer windings at the two special subsets are \(1+(N-1)=N\) and \(-1+1=0\). The error in (3) admits a single-valued logarithm along the whole circle for large \(R\), so it changes none of the integer windings. Moving the loop to the common basepoint has no effect on this pure translation in the corresponding subset labels.

The kernel of effective monodromy is a subgroup of \((\mathbb Z/N)^d\), invariant under permutation by \(S_d\), since conjugating a pure phase vector by a lifted permutation only permutes entries. Vector (4) contains both a zero and a unit \(1\). Subtracting its transposition at these two coordinates gives a unit multiple of \(e_i-e_j\). Their permutations generate the entire augmentation subgroup over \(\mathbb Z/N\). For \(N=3\) its entries comprise two zeros, two \(1\)'s and two \(-1\)'s. No coprimality of a subset size with \(N\) is used.

## The norm constraint and rank one

For completeness, on the effective torus let \(u_{ij}=x_i/x_j\) be the unit \(z_i/z_j\). Its field norm over the ordered target is a nonzero constant. At every generic target divisor outside the subset-sum nonproper locus, \(u_{ij}\) and its inverse are integral, including at finitely ramified source divisors. At a generic point of each subset-sum divisor there are exactly two escaping places. They are unramified, with residue degree one, and the two valuations of any \(u_{ij}\) are opposite. This follows by taking \(P\) as local normal parameter; \(x_i\) has order zero on the large set and one on its complement, with those sets interchanged on the other branch. The other places again give units. Thus the rational norm on an affine space has zero divisor there and is a nonzero constant. The symmetric group on the original \(N\) eigenvalues is transitive on ordered pairs \(i\ne j\); it fixes constants. For three distinct indices \(u_{ij}u_{jk}=u_{ik}\) forces the common constant to equal one. [Nonproper-locus and valuation proof](SL_ADJOINT_NONPROPER_VALUES.md)

In the function field \(D=x_N^N\prod_i u_{iN}\). Thus \(\operatorname{Norm}D=(\operatorname{Norm}x_N)^N\) for \(N\ge3\). The product of any chosen \(d\) determinant roots, one per sheet, is a constant \(N\)th root of unity times this single-valued rational function. Its continuation around every loop returns to itself. This places the full monodromy inside augmentation semidirect \(S_d\). Its full kernel and full effective quotient found above give equality. In fact \(\operatorname{Norm}x_i=\operatorname{Norm}x_N\) for every \(i\), so this chosen norm root is symmetric even in the original target eigenvalues.

For \(N=2\), put \(z=z_1=z_2^{-1}\). The effective coordinate \(u=z^2\) solves \(u-u^{-1}=c_1\), whose monodromy exchanges two sheets. The full splitting field is already \(\mathbb C(z)\), with the four roots \(z,-z,\mathrm i/z,-\mathrm i/z\). Its group is the Klein four group \(G(2,2,2)\), in agreement with the formula.

## Nonuniform rank-one couplings and an independent norm formula

Fix any \(k_1,\ldots,k_N\in\mathbb C^*\). On the effective torus with coordinates given by ratios of \(z_i\), take the logarithmic gradient of
\[
 \Phi(z)=\left(\sum_i k_i z_i\right)\left(\sum_i k_i/z_i\right).
\]
Its effective monodromy is again \(S_{2^N-2}\). Pulling back the source by the determinant-one torus isogeny gives monodromy \(G(N,N,2^N-2)\) over the ordered target. The assertion holds for **each fixed choice** of the nonzero \(k_i\). The nonuniform extension is a result on the torus and the rank-one-coupled Kuramoto equations. A general \(\Phi\) of this form lacks Weyl symmetry and need not be the restriction of a group character. [Rank-one equations and published counting result](https://arxiv.org/abs/1705.06568)

Set \(A=\sum_i k_i z_i,\ B=\sum_i k_i/z_i,\ P=AB,\ x_i=k_i Bz_i\). Then
\[
 c_i=x_i-k_i^2P/x_i,\qquad y_i^2=c_i^2+4k_i^2P,\qquad
 \sum_i y_i=2P,\qquad B^N=\prod_i x_i/\prod_i k_i .
\]
Conversely the signed equations on \(P\ne0\) give \(\sum x_i=P,\ \sum k_i^2/x_i=1\), reconstructing all effective ratios and all determinant lifts. Along large generic directions the same \(d\) subsets label the sheets, with \(x_i\sim -k_i^2 A_S/a_i\) off \(S\). In (2) the limiting double cover becomes \(v^2=t^2+4k_p^2 A_J\); its simple, disjoint folds still give all cube-edge transpositions. The large-parameter bounds hold with constants depending on the \(k_i\). The leading expressions in (3) gain only nonzero constant factors, so the phase vector (4) remains unchanged. For \(N=2\), \(c_1=k_1k_2(u-u^{-1})\) and the earlier direct computation applies. This proves the required permutations and translations at every fixed coupling.

The upper bound also follows directly by eliminating just one coordinate. For \(M=2^{N-1}\), \(N\ge2\), the following identity in the rational function field of the ordered frequencies computes the norm over all \(2M-2\) effective sheets:
\[
 \operatorname{Norm}(x_j)=-(k_j^2)^{M-1}
       \left(1+\sum_i\frac{k_i^2}{c_i}\right)
       \prod_{\varnothing\ne J\subseteq [N]\setminus\{j\}}\sum_{i\in J}c_i .
                                                               \tag{5}
\]
The product includes \(J=[N]\setminus\{j\}\). To derive (5), put \(x=x_j,\ P=x(x-c_j)/k_j^2\). Take the product
\[
 R_j(x)=\prod_{\epsilon\in\{\pm1\}^{N-1}}\!
  \left(2P-2x+c_j-\sum_{i\ne j}\epsilon_i\sqrt{c_i^2+4k_i^2P}\right).
\]
The signed norm is a polynomial of degree \(2M\) with leading coefficient \((2/k_j^2)^M\). Its roots, counted with their multiplicities, are the \(x_j\) coordinates of all signed solutions. Equivalently this follows by taking the determinant in the finite free square-root algebra with base variable \(x\). The permanently extraneous sections have \(x=0,c_j\). For generic target they are simple, and dividing \(R_j\) by its leading coefficient and by \(x(x-c_j)\) gives the product of \((x-x_j)\) over the effective sheets.

At \(x=0\), take each square root initially equal to \(c_i\). Exactly the all-minus factor vanishes at a generic target. Its derivative is
\[
 -\frac{2c_j}{k_j^2}\left(1+\sum_i k_i^2/c_i\right).
\]
Each other factor is \(-2\sum_{i\in J}c_i\) for a nonempty subset \(J\) of the remaining indices. Hence the constant coefficient after removing the two sections is \(R'_j(0)/[-c_j(2/k_j^2)^M]\). As \(M\) is even and \(2M-2\) is even, this is precisely (5).

When \(N\ge3\), the subset product in (5) is independent of \(j\). It chooses one member of each complementary pair of nonempty proper subsets. Moving the excluded index from \(j\) to \(l\) changes representatives in \(2^{N-2}\) pairs, each changing sign. In the symmetric coupling used here \(x_i/(k_i B)=z_i\), so (5) gives \(\operatorname{Norm}(z_i/z_j)=1\) for all \(i,j\). In particular the norm of \(B^N=\prod (x_i/k_i)\) over the effective sheets is \(\operatorname{Norm}(x_j/k_j)^N\). This recovers the total phase constraint directly from the signed algebra. The [rational arithmetic check](tools/check_sl_adjoint_sheet_norm.py) uses multiplication matrices from the original quadrics to check (5) independently of this elimination.
In Sage over \(\mathbb Q\), all 24 coordinate norms agreed at the supplied targets for \(N=3,4,5\), with both the uniform coupling and \(k_i=i\).
