# Orthogonal adjoint Springer–Cayley monodromy

Let \(G\) be a complex simple group of type \(B_n\) with \(n\ge2\), or \(D_n\) with \(n\ge4\), and take the generalized Cayley map of its adjoint representation. Write \(T_{\rm ad}\) for the effective torus of the adjoint group, and \(C=\ker(T_G\to T_{\rm ad})\) for the center of the chosen form. For a finite abelian group \(C\) define
\[
 A_m(C)=\{(\gamma_1,\ldots,\gamma_m)\in C^m:\sum_i\gamma_i=0\}.
\]
**Theorem.** The geometric monodromy over the ordered Cartan is \(S_m\) on the effective inverse points and \(A_m(C)\rtimes S_m\) on their \(|C|m\) central lifts. The groups are the same on the invariant target and on the full Lie algebra for the corresponding group map. Here
\[
 \begin{split}
 m(B_n)&=2^n(2^n-n),\\
 m(D_n)&=2^{n-1}(2^n-n)-n b_n,\qquad
 b_n=\begin{cases}\binom{n-1}{(n-1)/2},& n\text{ odd},\\0,&n\text{ even}.\end{cases}
 \end{split}
\]
For simply connected \(B_n\), \(C=\mathbb Z/2\); for simply connected \(D_n\), it is \(\mathbb Z/4\) in odd rank and \((\mathbb Z/2)^2\) in even rank. The assertion for \(D_4\) includes its four-element center. The degree and finite-locus formulas are earlier project inputs. The branch comparison below adapts the [symplectic adjoint proof](CLASSICAL_ADJOINT_MONODROMY.md). [Type B degree](BC_MIXTURE_DEGREES.md) · [Type D degree and places at infinity](D_ADJOINT_TORUS_DEGENERATION.md) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

In the rank-one convention \(B_1=A_1\), the effective degree is two and its group is \(S_2\). The ordered Spin group is the Klein four group, while the invariant and full Spin groups are dihedral of order eight. This is precisely the [rank-one spin-square calculation](B_SPIN_SQUARE_MONODROMY.md), since the square of the defining character differs from the adjoint character only by a constant.

## Ordinary divisorial ramification in ranks at least four

Work first on the matrix torus. Set \(u_i=z_i+z_i^{-1},\ w_i=z_i-z_i^{-1},\ a=1\) in type B, \(a=0\) in type D, and \(\tau=a+\sum u_i\). Up to a nonzero scalar the ordered target is \(c_i=w_i(\tau-u_i)\). Thus
\[
 X_\tau(u_i)=c_i^2,\qquad X_\tau(U)=(U^2-4)(\tau-U)^2,\qquad
 X'_\tau(U)=2(\tau-U)h_\tau(U),\quad h_\tau(U)=\tau U-2U^2+4 .
\]
In type B the matrix torus is effective. In type D take its quotient by simultaneous \(z_i\mapsto-z_i\); this is an étale central isogeny. Outside the coordinate target hyperplanes the maps are finite. There are no nonproper values in type B or in even type D.

In logarithmic directions the derivative matrix of the target is \(\operatorname{diag} h_\tau(u_i)+ww^t\). With all \(h_i=h_\tau(u_i)\ne0\), its determinant vanishes simply as a function of the rank-one-update expression \(1+\sum_i R_\tau(u_i)\), up to a unit, where \(R_\tau(U)=(U^2-4)/h_\tau(U)\). At each zero on this open the rank is \(n-1\) and a target normal is \(s_i=w_i/h_i\).

We check actual divisorial multiplicity. The rational function \(R_\tau\) is nonaffine for every finite \(\tau\): equal numerator and denominator degrees would force a constant, contradicted by their leading and constant coefficients. On a hyperplane in at least three variables with prescribed sum, \(\sum_jR_\tau(u_j)\) is never constant. Differentiating would make \(R_\tau'\) equal at two independently varying coordinates, hence constant. Consequently no entire hyperplane \(\tau=\tau_0\) is a ramification divisor, and for a generic point on any ramification divisor no \(u_i\) is algebraic over \(\mathbb C(\tau)\). Indeed the sublocus with \(\tau,u_i\) fixed has dimension at most \(n-3\): the remaining \(n-1\) coordinates have prescribed sum and must also satisfy the nonconstant equation. A finite family over the \(\tau\)-line therefore has dimension at most \(n-2\). The same reasoning excludes \(u_i=\pm2\) as a ramification divisor. At a generic zero of just one \(h_i\), the original determinant has value \(w_i^2\prod_{j\ne i}h_j\ne0\). Coincidences \(h_i=h_j=0\) have codimension at least two, since \(h_i=0\) fixes \(\tau\) rationally from the nonzero \(u_i\) and \(h_j=0\) leaves at most two values of \(u_j\); the other variables must have the prescribed sum. Likewise \(h_i=w_i=0\) fixes \(\tau,u_i\) together.

On the remaining open in the \(u_i\), a multiple determinant component would give \(R'_\tau(u_i)=R'_\tau(u_j)\) for all \(i,j\) by differentiating along fixed-\(\tau\) hyperplanes. All \(u_i\) would be algebraic over \((\tau,R'_\tau(u_1))\), defining a locus of dimension at most two. This cannot contain a divisor for \(n\ge4\). The map from \(z_i\) to \(u_i\) is étale where \(w_i\ne0\), so the ramification divisor is reduced there. Where the map is finite, the tame characteristic-zero Jacobian order at the generic point of a ramification divisor is the ramification index minus one. Hence the generic index is two.

## One effective critical preimage of a general branch point

Take two critical preimages over a generic smooth point of the same branch divisor. Use \(u_i,\tau\) and \(v_i,\sigma\) for their respective coordinates and sums. We can suppose \(c_i\ne0\): the pullback of each coordinate hyperplane is \(w_i(a+\sum_{j\ne i}u_j)=0\), a reduced divisor. Its two factors have no common component; the singular locus of the second factor in the other \(n-1\) torus variables occurs only where all their \(w_j=0\). Thus a generic point of a coordinate hyperplane has no finite ramification, by separability of the restricted morphism and the smoothness of the pulled-back divisor at its generic points.

The two normal lines on the target agree since the ramification divisors map separably onto it, so \(s'_i=b s_i\) for some \(b\ne0\). As \(c_i s_i=2X_\tau(u_i)/X'_\tau(u_i)\), every coordinate pair solves
\[
 X_\sigma(v)=X_\tau(u),\qquad X'_\sigma(v)=b^{-1}X'_\tau(u).       \tag{1}
\]
Suppose these equations have no common curve at the generic parameter values of a putative component of paired critical inverses. Every pair \((u_i,v_i)\) is then algebraic over \(\mathbb C(\tau,\sigma,b)\). The locus has dimension at most three. In fact it has dimension at most two after requiring both sums. To see this, a component of dimension three would dominate the full \((\tau,\sigma,b)\)-space. Hold \(\tau,\sigma\) algebraically independent, and extend the valuation \(b\to\infty\) to its finite function field extension. All the coordinates \(u_i,v_i\) have finite residues: a pole of either would, by the monic quartic equality, force both to have the same order and their ratio to tend to a fourth root of unity. The ratio of cubic derivatives would then have order zero, contrary to (1). Each residual \(v_i\) is consequently a critical point of \(X_\sigma\), namely \(\sigma\) or \((\sigma\pm\sqrt{\sigma^2+32})/4\). Since \(\sum v_i=\sigma-a\), the last two occur with equal multiplicities \(k\), and the multiplicity \(l\) of \(\sigma\) satisfies
\[
 (l+k/2-1)\sigma=-a.
\]
Here the independence of \(\sigma\) rules out a nontrivial linear relation with \(\sqrt{\sigma^2+32}\). This is impossible for \(a=1\). For \(a=0\) the only possible ranks are \(n=1\) and \(n=4\).

In the remaining \(D_4\) option, take the further residue \(\tau\to\infty\), keeping \(\sigma\) generic. The values \(K_i=X_\sigma(\overline v_i)\) from the first residue are independent of \(\tau\). Each first-residual coordinate \(\overline u_i\) satisfies \((\overline u_i^2-4)(\tau-\overline u_i)^2=K_i\). A bounded coordinate equals \(\pm2+O(\tau^{-2})\), while an unbounded one equals \(\tau+O(\tau^{-1})\). The sum \(\sum\overline u_i=\tau\) permits exactly one unbounded coordinate. The remaining three contribute a constant equal to a sum of three signs times 2, which cannot vanish. This disproves the dimension-three option also in \(D_4\). In every rank under consideration the paired locus in the absence of a common curve therefore has dimension at most two, smaller than a branch divisor.

On a common irreducible curve of (1), both coordinate projections are nonconstant. Differentiating gives \(dv=b\,du\), so its equation is \(v=bu+\beta\) in characteristic zero. At generic \(\tau,\sigma\) the two simple roots of the quartics are \(2,-2\), and the double roots are \(\tau,\sigma\). Comparing the roots of \(X_\sigma(bu+\beta)=X_\tau(u)\) yields \(\beta=0,\ b=\pm1,\ \sigma=b\tau\). These comparisons apply over every candidate dominating branch divisor: each of \(\tau,\sigma\) varies there by the fixed-sum argument. There is just one common line for a fixed \((\tau,\sigma,b)\). Any coordinate pair off the line lies in a finite residual intersection and would make its \(u_i\) algebraic over \(\tau\), already excluded on a ramification divisor. Thus all pairs lie on the line. For \(b=1\) the sources coincide, since \(w_i=c_i/(\tau-u_i)\) is determined. For \(b=-1\) the sum of the \(v_i\) forces \(a=0\); then \(v_i=-u_i,\ w'_i=-w_i,\ z_i'=-z_i\), the same effective point in type D. Every generic finite branch inertia on the effective cover is a single swap.

## The two low-rank branch fibers

The argument using two independent quartic parameters requires a divisor of dimension at least three. For \(B_2\) and \(B_3\), one can instead prove the degree of the restriction to the entire critical divisor by computing a single finite fiber of that restriction. Use source Weyl invariants \(s=\sum u_i,\ p=\sum_{i<j}u_i u_j\), and \(q=u_1u_2u_3\) in rank three. Define \(f(U)=U^2-sU+p\) or \(f(U)=U^3-sU^2+pU-q\), respectively, and \(h=(s+1)U-2U^2+4\). The symmetric Jacobian determinant on the matrix torus is
\[
 J=D(0)+D'(0),\qquad D(V)=\operatorname{Res}_U(f,h+V(U^2-4)).
\]
Let \(B_j\) be the non-leading coefficients, in descending order, of \(\operatorname{Res}_U(f,T-(U^2-4)(s+1-U)^2)\). These are the signed elementary invariants of the target \(c_i^2\).

For \(B_2\), \(J=(s-7)p+4s^2-16\), irreducible by primitivity as a linear polynomial in \(p\). For \(B_3\),
\[
 J=4q^2+(s^2+22s-11)q-16p^2+4ps^2+4ps-96p+32s^2-16s-128 .
\]
Its discriminant in \(q\) is
\[
 256p^2+(-64s^2-64s+1536)p+s^4+44s^3-50s^2-228s+2169.
\]
This is not a square even in \(\mathbb C(s,p)\). Its leading terms would force the square of \(16p-2s^2-2s+48\); their constant terms at \(s=0\) are different. Thus \(J\) cuts out a reduced irreducible hypersurface on the quotient in both ranks.

The exact reduced Gröbner bases over \(\mathbb Q\), in graded reverse lexicographic order, are
\[
\begin{array}{c|c|c}
 & (B_1,\ldots,B_n)\text{ prescribed} & \text{basis of }(J,B_1-b_1,\ldots,B_n-b_n)\\ \hline
 B_2&(-51,3645)&s-3,\ p-5\\
 B_3&(19,22,7)&s+3,\ p+2,\ q-9 .
\end{array}
\]
Both target characteristic polynomials in \(c_i^2\) have distinct nonzero roots. At each source point \(f\) has distinct roots and \(f(\pm2)\ne0\), so the source and target have free Weyl action. The [rational certificate](tools/check_b_low_rank_critical_fibers.py) constructs both resultants, checks the free-action assertions and reproduces both bases.

The full map between quotient spaces is finite, since the type B adjoint torus map is finite. Consequently its restriction from the irreducible hypersurface \(J=0\) to its image is finite as well. The displayed fiber has length one; upper semicontinuity of the fiber dimension of its finite direct-image module gives generic degree one onto the image. Generic source and target on this restricted map still have free Weyl action. Over a generic ordered target on any lift of the quotient branch image, each critical Weyl orbit then has exactly one member mapping to that target. Since the pullback of \(J\) is generically reduced under the étale Weyl quotient, the generic ramification index at this critical point is two. There is no other ramification divisor: \(J\) was computed from the actual matrix-torus derivative before passing to invariants, and every component of its preimage maps onto the one quotient hypersurface under a finite quotient. Thus the transposition and central-lift argument below applies in both smaller ranks as well.

## Effective and central monodromy

The affine target is simply connected and smooth. Its cover on the complement of its branch and nonproper divisors is generated in monodromy by their meridians and conjugates, as follows by moving bounding disks off codimension-two subsets and taking transversal intersections with the smooth parts of the divisors. In odd type D, the [local boundary charts](D_ADJOINT_TORUS_DEGENERATION.md) show that at a generic coordinate hyperplane all escaping matrix places have index one. Quotienting by simultaneous negation pairs distinct charts; there is no effective ramification at infinity. Thus the effective monodromy is generated by ordinary swaps. It acts transitively because the source torus is irreducible. A transitive permutation group generated by swaps is \(S_m\).

For the central lifts, each finite swap has two opposite shifts in \(C\) on its moved slots and fixes all other slots, since the isogeny is étale. Choose enough such lifted swaps to span a tree on the effective sheets and translate slot origins to make these swaps plain. They supply a full plain \(S_m\). After removing their permutation parts, all remaining finite swap generators give differences \(\gamma(e_i-e_j)\).

Only odd type D contributes additional meridians. On a generic \(c_i=0\), the \(2b_n\) matrix charts, indexed by the diverging or vanishing \(z_i\) and balanced signs of the other coordinates, pair under simultaneous negation to \(b_n\) effective places. Each lifts to two distinct matrix places. On each, the matrix unit \(\prod_j z_j\) has odd valuation (\(\pm1\)); hence the further Spin cover adjoining its square root has order-two inertia. In the full Spin center this is the unique involution \(\eta\) in the kernel of \(\operatorname{Spin}_{2n}\to SO_{2n}\). A chosen intermediate central form receives its image in \(C\), possibly zero. The meridian is therefore a pure translation equal to \(\eta\) on \(b_n\) slots and zero elsewhere. The positive integer \(b_n=\binom{2k}{k}\), \(k=(n-1)/2\), is even by complement pairing, and \(b_n<m\) since there are finite interior points over a generic such wall by the prior boundary count. Thus the meridian belongs to the augmentation module on \(\langle\eta\rangle\). Subtracting its transposition across the support gives one elementary \(\eta\)-difference, hence all such differences after permutation. This describes all contributions above these exceptional hyperplanes.

Consequently the translations generated form exactly \(A_m(C')\), for the subgroup \(C'\le C\) generated by the finite-swap differences and the wall element if present. Indeed the wall vectors already lie in this augmentation subgroup, and the conjugates of the elementary differences generate it. The group on the chosen torus's generic fiber is transitive by irreducibility; if \(C'\ne C\), the coset in \(C/C'\) of a lifted slot label would be invariant. Therefore \(C'=C\).

For the invariant target, changing the Weyl marking can rotate the total product of a chosen tuple of lifts only by the Weyl displacement of a lift of the effective fiber product. This is the [self-dual sheet-product theorem](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md). In type B the effective torus map is finite, hence its product is the identity in rank at least two. In type D the effective character lattice is the simply laced root lattice; the Weyl coinvariants vanish since each simple root occurs as a reflection difference of its neighbor. The product is therefore also the identity. Choosing its identity lift gives no displacement on any central form. The ordered group already attains the resulting upper bound, hence the invariant group equals it. The full Lie-algebra map is the generic pullback from the invariant base, as each regular semisimple target determines its centralizing torus up to Weyl marking. Its generic adjoint orbit is geometrically integral; this regular base extension preserves the same geometric splitting group.
