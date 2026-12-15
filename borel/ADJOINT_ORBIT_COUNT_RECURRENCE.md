# Counting regular classes from the embedded root datum

Let \(G\) be simple, simply connected and complex. For a proper Levi \(K\) write \(J\) for its retained simple roots and \(W_J\) for their Weyl group. For a generic \(h\in\mathfrak z(\mathfrak k)\) with \(Z_G(h)=K\), let \(N(G,K)\) count the regular \(K\)-classes in \(\theta_{\rm Ad}^{-1}(h)\) whenever this number is finite. The [classification](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) identifies exactly which pairs are empty, finite or positive dimensional. Here are two finite arithmetic rules for the finite case. The first counts quotient points directly. The second writes their contributions as a sum indexed by root subsystems and detects the classes with nontrivial unipotent part. Polynomial-ideal arithmetic in either rule can be expensive.

## A recurrence on the actual character lattice

Use the full weight lattice \(P=X^*(T)\) of the simply connected group and its fundamental weights \(\omega_i\). For \(j\notin J\), put \(u_j=e^{\omega_j}\). For \(i\in J\), let \(x_i\) be the irreducible Levi character with highest weight \(\omega_i\). Then
\[
 \mathbb Q[P]^{W_J}=\mathbb Q[u_j^{\pm1},x_i:j\notin J,\ i\in J].
\]
Indeed a \(J\)-dominant weight has arbitrary integer coefficients on the omitted fundamental weights and nonnegative coefficients on the retained ones. The corresponding word in the displayed generators has that unique highest weight with coefficient one. Triangular subtraction terminates since only finitely many dominant weights below a given one have its fixed central character. Distinct highest weights give independence. In particular these coordinates already incorporate the finite isogenies present when the derived group and a central torus are represented separately.

Expand \(\Phi=\operatorname{rk}G+\sum_{\alpha\in R(G)}e^\alpha\) in these coordinates by highest-weight subtraction. Take independent target indeterminates \(c_j\) dual to \(d\log u_j\), and work over \(k=\mathbb Q(c_j:j\notin J)\). The Killing form identifies these coordinates with a generic central target. Form
\[
 A=k[x_i,u_j,v_j]\big/(\partial_{x_i}\Phi,\ (u_j\partial_{u_j})\Phi-c_j,\ u_jv_j-1).
\]
Differentiate the Laurent expressions first, then replace inverses by \(v_j\). Compute the initial monomial ideal \(M\) of these equations with any fixed term order by Buchberger's algorithm. Return zero for the unit ideal. Otherwise let \(a_i\) be the least positive exponent with \(y_i^{a_i}\in M\), now indexing *all* polynomial variables by \(y_i\). These exponents exist in the finite case. Let \(B\) be the exponent vectors of the remaining nonpure minimal generators of \(M\). An explicit finite count is
\[
 N(G,K)=\sum_{D\subseteq B}(-1)^{|D|}\prod_i
 \max\{0,a_i-\max_{\beta\in D}\beta_i\},\qquad \max\varnothing=0.
\]
For a recurrence evaluate the sum by deleting one vector at a time, carrying the componentwise maximum of the vectors already included. This formula counts the standard monomials in the box \(0\le b_i<a_i\), using inclusion–exclusion on the excluded multiples.

For the geometric proof, the form \(d\Phi-\sum c_jd\log u_j\) pulls back on \(K\) to the Killing pairing of \(\theta_{\rm Ad}-h\) with the Maurer–Cartan form. On the regular locus the quotient \(K\to K//K\) is smooth, with one regular class over each geometric point. Its pulled-back coefficient ideal defines the actual regular fiber. Generic smoothness and zero excess established in the project imply that \(A\) is finite and geometrically reduced over \(k\). After restricting the target to a dense open, the quotient fibers are finite étale of rank \(\dim_k A\). This also follows directly by spreading out the finite basis, its multiplication relations and its invertible trace discriminant. All geometric classes occur, including the regular class over a semisimple quotient point on a reflection wall. The standard-monomial theorem now proves the formula. All computations take place in affine space with the central characters forced to be units. [Scheme reduction](GENERAL_CAYLEY_FIBER_CRITICAL.md) · [Steinberg, §§6–8](https://www.numdam.org/item/PMIHES_1965__25__49_0/) · [Standard-monomial theorem](https://math.berkeley.edu/~bernd/gsm211.pdf)

## A bounded rank formula for the number of distinct points

There is also a direct numerical formula using ranks of matrices specified entirely by the embedded root datum. It gives an independent way to pass from quotient equations to a count that does not require reducedness. It is useful as a finiteness statement; the standard-monomial recurrence is usually much smaller.

Let \(f_1,\ldots,f_b\) denote the affine generators above in \(v\) variables over \(k\), dropping zero polynomials. Put \(D=\max(3,\deg f_1,\ldots,\deg f_b)\) and \(B=D^v\). Affine Bézout bounds the number of geometric points of a finite zero set by \(B\) (take \(v\) generic linear combinations of the equations of degree at most \(D\)). Introduce one transcendental \(z\) and \(\ell_z(x)=\sum_{i=1}^{v}z^{i-1}x_i\). This form separates every two distinct points over \(\overline{k}\), since their coordinate differences give a nonzero polynomial in \(z\).

For an integer \(1\le q\le B\), take \(q\) copies of the equation list, in separately named variables \(x_1,\ldots,x_q\) (each a \(v\)-tuple). Add the single equation
\[
 u\prod_{a<b}\big(\ell_z(x_a)-\ell_z(x_b)\big)-1=0 .
\]
This system has a geometric solution over \(k(z)\) precisely when the original finite scheme has at least \(q\) distinct geometric points. Indeed each copy ranges over the same base-changed finite support, and the extra coordinate inverts the product of all pairwise differences.

Set \(v_q=qv+1,\ d_q=\max(D,1+\binom q2)\), and \(L_q=d_q^{v_q+2}\). For the augmented list \(g\) form the matrix \(M_q\) with columns the coefficient vectors of all monomial multiples \(x^\beta g_i\) of total degree at most \(L_q\) in its \(v_q\) variables, including \(u\). Let \(e\) be the coefficient vector of the constant one. Over the rational function field \(k(z)\), put
\[
 T(q)=\operatorname{rank}[M_q\mid e]-\operatorname{rank} M_q .
\]
The affine effective Nullstellensatz gives a unit-ideal identity with product degrees at most \(L_q\) whenever the equations have no common zero. Thus \(T(q)\) is precisely the indicator of at least \(q\) distinct quotient points. The required number is \(\sum_{q=1}^B T(q)\), or equivalently the largest passing index, found by binary search with \(T(0)=1\) and \(T(B+1)=0\). This formula works when several points have equal central coordinates and counts each point once even if its presented algebra has nilpotents. The coefficients are symbolic rational functions and can be compared exactly. The geometric identification of quotient points with regular classes is still essential. [Effective Nullstellensatz and coefficient matrices](https://www.maia.ub.edu/~sombra/publications/sparse-nss/sparse4.pdf) · [Earlier single-point feasibility test](ADJOINT_FIBER_BRANCHING_RULE.md)

## An independent torus formula detecting the reflection walls

Partition \(T\) by its exact root set \(R' = \{\alpha\in R_J:e^\alpha(t)=1\}\), using the same lattice \(P\). Only finitely many root sets occur. The stabilizer of \(t\) in \(W_J\) is \(H=W(R')\), since its semisimple centralizer in \(K\) is connected. One can see connectedness by lifting to the cover \([K,K]\times Z(K)^\circ\). A conjugating element that fixes the image of a lift must fix the lift itself, because any discrepancy in the finite central kernel has trivial torus projection; that projection is injective. The centralizer in the simply connected derived factor is connected. Thus the stabilizer equals the Weyl group generated by these roots.

On each exact stratum, in a formal variable \(Y\in\mathfrak t\), use the homogeneous polynomials
\[
 p_m(t;Y)=\frac{1}{m!}\sum_{\alpha\in R(G)}e^\alpha(t)\alpha(Y)^m
 -\mathbf1_{m=1}\sum_{j\notin J}c_j\omega_j(Y),
 \qquad 1\le m\le |H|.
\]
Project each \(p_m\) to the degree-\(m\) part of the indecomposables
\[
       I_H/I_H^2,\qquad
       I_H=\mathbb Q[\mathfrak t]^H_{>0}.
\]
These projections are finite linear algebra over \(\mathbb Q\), using Reynolds averages of monomials in each degree and products of lower-degree averages. Let \(n_{R'}\) be the number of distinct geometric torus points on the stratum where all the projected polynomials vanish. Then
\[
 N(G,K)=\frac1{|W_J|}\sum_{R'} |W(R')|\, n_{R'}.
\]
The sum is over all actual subsets of the Levi roots, so no further normalizer factor occurs. To compute \(n_{R'}\), impose \(e^\alpha=1\) for \(\alpha\in R'\) and invert \(\prod_{\alpha\in R_J\setminus R'}(e^\alpha-1)\). Impose only the projected polynomial equations. In the resulting finite algebra over \(k\), count distinct points by the rank of the trace pairing \((a,b)\mapsto\mathrm{Tr}(M_{ab})\) in a standard monomial basis. In characteristic zero each local factor over an algebraic closure contributes rank one, even if the stratum equations introduce a nilpotent thickening. Empty or impossible strata contribute zero.

To verify the formula, complete the quotient at \([t]\). Completion of the finite quotient is obtained by taking invariants in the product of completions over the finite orbit; evaluation at \(t\) leaves precisely the invariants of \(H\) in that factor. In characteristic zero \(Y\mapsto t\exp Y\) identifies the resulting completed local ring with the completion of \(\overline k[\mathfrak t]^H\) at the origin. Hence the differential of the quotient potential vanishes exactly when its formal change belongs to the square of the invariant maximal ideal. Its degree-\(m\) term is \(p_m\). Components of degrees greater than \(|H|\) are automatically decomposable. Indeed Reynolds averages of powers of linear forms span the homogeneous invariants by polarization. For a linear form \(L\) its sum of \(m\)th powers over \(H\) is a power sum in the \(|H|\) elements \(L(wY)\). Newton's identities express any such sum of degree greater than \(|H|\) in products of lower positive-degree invariant power sums. This proves the finite jet bound. Each quotient point lifts to precisely \(|W_J|/|H|\) distinct torus points. The displayed weight counts it once. This derivation uses the original root Laurent sum and requires no conversion to Levi characters.

The cutoff \(|H|\) has a sharper replacement depending only on \(R'\). Add the degree \(1\) for fixed tangent directions and use the fundamental invariant degrees of each irreducible factor of \(W(R')\). Chevalley's invariant theorem gives a homogeneous polynomial system of basic invariants. Their residue classes form a homogeneous basis of \(I_H/I_H^2\); each irreducible Weyl factor has largest invariant degree its Coxeter number. Thus only the listed invariant degrees can contribute, with maximal order \(\max(1,\max_C h(C))\), where \(C\) runs over the irreducible components of \(R'\). This maximum is attained as a degree of the invariant cotangent space for nontrivial \(H\). A particular adjoint potential may have zero projection in that degree.

## Two independent counts for the maximal Levis of \(G_2\)

Take \(\alpha\) short, \(\beta\) long, \(a=e^\alpha\), \(b=e^\beta\). Here the root lattice already equals the simply connected weight lattice. The answers for a generic target are **seven** regular classes for the short-root Levi and **six** for the long-root Levi. Together with the known torus degree 18 this evaluates every proper \(G_2\) case.

**Quotient computation.** On the double cover \(SL_2\times\mathbb G_m\) use the derived trace \(x\), central coordinate \(z\) and \(S=z+z^{-1}\). For the long Levi the stationary equation gives \(x=-(S^3-2S)/2\). Its remaining moment is the logarithmic derivative of \(S^2-2-(S^3-2S)^2/4\). The outer powers \(z^{6}\) and \(z^{-6}\) have nonzero coefficients, so this rational function has degree 12 on \(\mathbb P^1\). Neither pole belongs to a finite fiber. For the short Levi the stationary equation forces \(S=-2x/(3x^2-2)\); a zero denominator cannot satisfy the original equation \(S(3x^2-2)+2x=0\). The central moment is \(c=(z-z^{-1})(x^3-2x+2S)\), so
\[
 c^2=-\frac{4x^6(3x^2-8)^2(9x^2-4)(x^2-1)}{(3x^2-2)^4}.
\]
The numerator and denominator are coprime, and the resulting function has degree 14. For generic \(c\) each \(x\) uniquely recovers \(z\) from the specified sum \(z+z^{-1}\) and difference \(z-z^{-1}\). The degree-two central kernel acts freely on \(z\). The true quotient counts are \(14/2\) and \(12/2\). [Full quotient characters](G2_ADJOINT_FIBERS.md)

**Exact wall and torus computation.** Independently sum \(2+\sum_{\gamma\in R}e^\gamma\) in \(a,b\) using the six positive roots. For the short Levi set \(v=a,t=b\), take normal operator \(D=2D_a-3D_b\) and central operator \(D_b\); for the long Levi use \(v=b,t=a\), normal operator \(D=-D_a+2D_b\) and central operator \(D_a\). Here \(D_a=a\partial_a,\ D_b=b\partial_b\). The exact wall is \(v=1\). Off it, use the numerators \(F\) of \(D\Phi/(v-1)\) and \(C\) of the central derivative minus \(c\). At the wall the second normal jet must vanish. Since \(D\Phi\) vanishes identically along the wall and \(D(v-1)=2\) there, this condition is exactly \(F(1,t)=0\). The short and long wall polynomials are respectively
\[
      2(5t^2+2t+5),\qquad (t+1)^2(t^4-2t^3+4t^2-2t+1).
\]
They have only finitely many torus zeros and the corresponding target values are fixed. Thus *no* wall point contributes over the generic target.

Eliminating \(v\) from \(F,C\) gives, up to a nonzero scalar, \(t^9P_{14}(t,c)\) for the short Levi and \(t^{15}P_{12}(t,c)\) for the long Levi, with the subscript the degree in \(t\). The separated power of \(t\) lies outside the torus. In each case \(F\) has nonzero constant and leading \(v\)-coefficients on the \(t\)-torus, so \(v=0,\infty\) cannot give false torus roots. The script computes the symbolic resultant and its linear subresultant. At the single specialization \(c=11\), the latter's leading coefficient and the derivative of \(P\) are both coprime to \(P\), whose leading and constant coefficients are nonzero. These exact nonvanishings certify the same properties over \(\mathbb Q(c)\). Each root therefore gives a unique \(v\). The 14 and 12 actual torus points have trivial Levi Weyl stabilizer, so the orbit-stratum sum independently gives 7 and 6. [Reproducible characteristic-zero check](tools/audit_adjoint_orbit_count_g2.py)

## Lattice and boundary controls

For the classical torus controls the general rule with \(J=\varnothing\) differentiates the original Laurent character in the actual weight lattice. In type \(B_n\), writing \(x_i=t_i+t_i^{-1}\) on the orthogonal matrix torus gives \(\Phi=n+\sum_i x_i+\sum_{i<j}x_ix_j\). The earlier pure-adjoint degree there is \(2^n(2^n-n)\). The weight-lattice torus of \(\operatorname{Spin}_{2n+1}\) covers this torus with degree two, giving \(2^{n+1}(2^n-n)\). For \(Sp_{2n}\), \(\Phi=\sum_i x_i^2+\sum_{i<j}x_ix_j-n\) is already on the simply connected torus, giving \(4^n\). In type A the two independent all-rank counts below specialize to \(N(2^N-2)\) on the \(SL_N\) torus. [Published inputs and type A calculation](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) · [Arbitrary-rank \(B,C\) degree proofs](BC_MIXTURE_DEGREES.md)

* In \(SL_3\) with one double and one singleton block, write \(u\) for the determinant and \(x\) for the trace of the double block. The singleton is \(u^{-1}\). Then \(\Phi=x^2/u+(u+u^{-2})x\). The derived equation uniquely fixes \(x=-(u^2+u^{-1})/2\). Substitution gives \(-(u^3+2+u^{-3})/4\). Its central derivative takes a generic value at six simple points. On a wall with equal double-block eigenvalues \(a\), the ordinary root-normal torus derivative vanishes identically by symmetry. The quotient derivative, equivalently the indecomposable degree-two term once the tangent derivative vanishes, imposes \(a^6+4a^3+1=0\). This follows by substituting \(x=2a,u=a^2\) into \(\partial_x\Phi\). Only finitely many central values can then occur. Counting points of the raw torus gradient modulo the Weyl group without the higher jet would introduce spurious solutions.
* In \(E_8\) with derived Levi \(A_5\), the established branching under \(SL_6\times SL_3\times SL_2\) fixes all three active interior characters. On the product cover there are \(3!\cdot2=12\) ordered central points, each with a unique quotient solution. The full-rank root lattice has index \(\sqrt{6\cdot3\cdot2}=6\) in the unimodular \(E_8\) coroot lattice. Its finite central kernel acts freely on the complementary torus since the derived \(SL_6\) embeds. Hence there are **two regular classes for every exact target**. For a proper ambient Levi of type \(A_5+A_1\), the extra \(A_1\) must lie in the complementary \(A_2\). Selecting the isolated perpendicular \(A_1\) gives a span also containing the forty roots of \((\bigwedge^3\mathbb C^6,\mathbf1,\mathbb C^2)\), hence the \(E_6\) root subsystem. That choice cannot be the root system of a Levi. The three standard retained sets, in Bourbaki numbering, are \(13456+8,24567+1,45678+1\). Take the actual rank-one Levi \(L\) in the complement. All complementary points are regular semisimple there, leaving \(12/|W(A_1)|=6\) complementary quotient points on \(SL_6\times L\). The same kernel injects into \(L/[L,L]\) and acts freely. Indeed, the derived group of the ambient Levi is simply connected, so \(SL_6\times[L,L]\) embeds. There is **one regular class for every exact target**. [Full branching, multipliers and all embeddings](ADJOINT_LEVI_FACTOR_TRANSFERS.md)
* For \(K=T\), the torus formula has only \(H=1\). Its degree-one term is exactly the ordinary torus logarithmic gradient minus its target. No division by the ambient Weyl group occurs. The known simply connected adjoint degrees therefore give \(18\) in \(G_2\), \(384\) in \(F_4\), \(2754\) in \(E_6\), and \(33664\) in \(E_7\). These identifications use the existing degree proofs. The large exceptional Gröbner computations have not been rerun here. [General degree reduction](GENERAL_CAYLEY_DEGREE.md) · [\(G_2\) degree](SPRINGER_GEOMETRY.md) · [\(F_4\) degree](F4_MIXTURE_DEGREES.md) · [\(E_6,E_7\) degrees and lattice factors](EXCEPTIONAL_DEGREES.md)

The recurrence establishes computability in all types using standard elimination, generic smoothness and the earlier regular-quotient theorem. The torus sum identifies the contribution of each semisimple stabilizer and explains exactly which derivatives at its walls matter. Closed formulas in simple block or Dynkin parameters are stronger results; neither construction by itself evaluates those counts efficiently.
