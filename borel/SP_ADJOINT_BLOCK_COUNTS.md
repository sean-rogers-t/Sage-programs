# The entire generic adjoint Springer–Cayley fiber for symplectic groups

Let \(G=Sp_{2n}(\mathbb C)\) and fix a proper Levi \(K=\prod_{i=1}^l GL_{b_i}\times Sp_{2m}\), with \(\sum b_i+m=n\). The target \(h\) is generic on the stratum of semisimple elements with this centralizer, in the fixed Levi center. In particular its distinct nonzero eigenvalues come in labeled opposite pairs; take one eigenvalue from each pair. The largest orbit in a regular fiber has dimension \(\dim K-n\). We give the count for every orbit, including nonregular elements and the actual generic scheme near persistent collisions.

## Formulas

1. With \(m\in\{0,1\}\) the number of **regular** \(K\)-classes is \(\prod_i {4\choose b_i}\), interpreting a binomial as zero if \(b_i>4\). For \(m>1\) there are no regular classes.
2. Put \(V={m+2\choose 2}\prod_i{b_i+3\choose3}\). A correction occurs only when every \(4\mid b_i\) and \(k=(m-1-2M)/2\) is a nonnegative integer, with \(M=\sum_i b_i/4\). Outside this condition the whole fiber consists of \(V\) semisimple classes and is smooth. Under this condition the number of **semisimple** classes is \(V-2k\). The number of **all** classes is
\[
 V+2\sum_{j=1}^{\lfloor k/3\rfloor}(k-3j+1).
\]
In particular the totals can still agree with \(V\) when the fiber contains nonsemisimple orbits.
3. Away from the two collision spectra just specified, the fiber is a disjoint union locally of smooth semisimple orbits. At each collision, the zero-target spectrum of the sign \(\eta\in\{\pm1\}\) has a \(2k\)-space carrying precisely the symplectic Jordan partitions of \(2k\) with largest part at most three. Its opposite-sign space is semisimple. When \(k\ge1\) the scheme is nonreduced: a trace parameter on it has nilpotency index exactly \(k+1\) at the semisimple class. When \(k=0\) these collision points add no nonreduced structure. Arbitrarily large exponents occur, for instance with a single \(GL_4\) block and \(m=2k+3\).

## Spectral cover and its trace equation

In the defining representation write \(T=\operatorname{tr}g,\ \tau=-T\). The [adjoint matrix formula](CLASSICAL_ADJOINT_FIBERS.md) fixes the normalization: \(2(2n+2)\theta(g)=T(g-g^{-1})+g^2-g^{-2}\). Thus on a nonzero target block with scaled eigenvalue \(L_i=-2(2n+2)h_i\) a defining block matrix is killed by
\[
 p_{\tau,L_i}(u)=u^4-\tau u^3+L_i u^2+\tau u-1.
\]
On the opposite block it is the inverse transpose. On the residual space it is killed by \((u^2-1)(u^2-\tau u+1)\). The dependence on \(\tau\) couples all blocks through one trace. Distinct target eigenspaces are scheme-theoretically preserved since the matrix formula commutes identically with its argument.

For the moment allow the residual groups to have eigenvalues \(+1,-1,\alpha,\alpha^{-1}\) with \(\alpha+\alpha^{-1}=\tau\). Write \(p,q,r\) for their ranks, so the two signed eigenspaces have dimensions \(2p,2q\) and the inverse eigenspaces dimension \(r\) each. Then \(p+q+r=m\). In each block order the four roots \(u_{ij}\) and choose nonnegative multiplicities \(h_{ij}\) summing to \(b_i\). Write \(x_{ij}=u_{ij}+u_{ij}^{-1}\). The required scalar equation is
\[
 F=(1+r)\tau+2(p-q)+\sum_{ij}h_{ij}x_{ij}=0.                  \tag{1}
\]
It imposes precisely \(\tau=-\operatorname{tr}g\). The fixed-target generic quartics over the \(\tau\)-line have units as roots since their products are \(-1\). For a given unordered multiplicity profile, include all *distinct assignments* of the multiplicities to ordered roots, counting permutations of equal multiplicities once.

For fixed independent \(L_i\), take the product of \(F\) over all such assignments. Symmetry within each block and the monic quartics with unit constant term make this a polynomial in \(\tau\). Its degree equals the number of assignments. Indeed at \(\tau=\infty\), two roots of a quartic have \(x/\tau\to1\) and the other two have \(x/\tau\to0\). This follows by balancing \(u\sim\tau,\ u\sim\tau^{-1},\ u\sim1,-1\) in the quartic. Every factor divided by \(\tau\) limits to \(1+r+\sum h_{\rm large}\), a positive integer. Thus no assignments escape to infinity. Different solutions can have the same \(\tau\); the assignment, not merely the zero of the norm, distinguishes them. For regularity all selected GL roots must be distinct, so the number of assignments per block is \({4\choose b_i}\). For all spectra the total is \({b_i+3\choose3}\). For a prescribed unordered profile it is \(4!/\prod_d(\#\{j:h_{ij}=d\})!\).

## The nonzero-target quartic discriminants miss the generic fiber

Include Jordan possibilities until their exclusion. Any matrix killed by its quartic has a spectrum giving (1), even when a double root is used, since the trace does not see Jordan blocks. Suppose a discriminant locus dominated the space of \(L_i\). At a repeated root \(u\) of block \(i\), differentiation of \(L=-u^2+\tau u-\tau/u+1/u^2\) gives
\[
 \tau=\frac{2(u^4+1)}{u(u^2+1)}.
\]
Hold the other targets fixed and algebraically independent and vary \(L_i\); \(u\) is nonconstant. Pass to a place above \(u=\infty\) on the normalization. Here \(\tau\sim2u,\ L_i\sim u^2\). The repeated root contributes \(x/\tau\to1/2\). The other two roots are asymptotic to \(a/\tau\), \(a=-2\pm2\sqrt2\), from their leading quadratic. Their \(x/\tau\) limits are \((1\pm\sqrt2)/2\). Contributions from every other block are integers 0 or 1 per slot. Equation (1) forces the irrational parts to cancel, which requires equal multiplicities at the two small roots. The resulting rational contribution is nonnegative. This contradicts the positive term \(1+r\). The argument includes higher coincidences through specialization and excludes the whole discriminant image on a common generic target open.

## Reducedness of the roots counted by the norm

This step is needed for arbitrary multiplicities. Work on the finite étale ordered root cover off those discriminants. On each component the single equation (1) cuts out a Cartier divisor, since its expansion at \(\tau=\infty\) is nonzero. A generically multiple component would have \(dF=0\) there. A reduced dominating divisor has generically simple fibers as a generically finite morphism to the \(L_i\) in characteristic zero.

For fixed nonzero \(\tau\), a four-slot weighted sum \(\sum_j h_jx_j\) can be constant in \(L\) only if all four multiplicities are equal. At \(L=\infty\) the four limits \(x/\sqrt L\) are \(i,-i,1,-1\); constancy forces an equal pair of weights for each sign pair. The sum of all four \(x\)'s is \(2\tau\). The sum of any two is nonconstant: for their product \(v\), it equals \(\tau(v+1)^2/(v^2+1)\); constant \(v\) would make their ordinary sum, then both roots, constant, contrary to varying \(L\). Here \(v^2=-1\) is impossible for \(\tau\ne0\), by the elementary-symmetric comparison in the [spectral lemma](CLASSICAL_ADJOINT_FIBERS.md). Thus the two pairs must have the same weight as each other. This works over an algebraic closure of \(\mathbb C(\tau)\) as well. Call a block with all four weights equal balanced in the remainder of this proof.

If \(\tau\) is nonconstant on a putative multiple component, every unbalanced block must satisfy \(\partial_{L_i}\sum_j h_{ij}x_{ij}=0\). The preceding nonconstancy and characteristic zero make this a nontrivial relation between \(L_i\) and \(\tau\). Two unbalanced blocks would therefore make two independent targets algebraic over a field of transcendence degree one. All-balanced blocks simply give \(F=(1+r+2M)\tau+2(p-q)\), of multiplicity one. A fixed nonzero \(\tau\) on a dominating component likewise forces every block balanced, by independence. For a component with fixed \(\tau=0\), specialize the independent \(L_i\) to zero on its ordered root cover. The four roots \(\pm1,\pm i\) there are all simple and all choices extend. Holding \(L_i=0\), the \(\tau\)-derivatives of \(x\) are \(0,0,1,1\), respectively. Hence \(\partial_\tau F\) specializes to a positive integer on every ordering and cannot vanish identically. This argument retains precisely the troublesome trace-zero branches.

It remains to prove reducedness for one unbalanced block and any balanced spectators. Let its four multiplicities in some order be \(n_1,n_2,n_3,n_4\); put \(C=1+r+2\sum_{\rm spectators}b_i/4>0,\ D=p-q\). The block equation is \(C\tau+2D+\sum n_jx_j=0\) on the ordered quartic surface given by \(\prod u_j=-1,\ \sum(u_j-u_j^{-1})=0\). These identities recover the monic quartic and its two coefficients, so this is an actual ordered-root model. On any putative curve with nonconstant target at least one pair product \(v=u_1u_2\) is nonconstant, since constant products for every pair would force all roots constant. Relabel and pass to a place above \(v=1\). With \(q^2=v,\ q\to1,\ y=(v-1)/(v+1)\), parameterize the roots as \(q e^a,q e^{-a},q^{-1}e^b,-q^{-1}e^{-b}\); the symbols \(e^a,e^b\) are invertible algebraic coordinates. The quartic condition is \(\sinh b=-y\cosh a\). Dividing the trace equation by \(q+q^{-1}\) gives
\[
 (A_0+A_2y^2)\cosh a+\delta y\sinh a+
 \gamma\cosh b+D\sqrt{1-y^2}=0,                              \tag{2}
\]
where \(A_0=C+n_1+n_2,\ A_2=C+n_3+n_4,\ \delta=n_1-n_2,\ \gamma=n_3-n_4\); the square root tends to one.

At this place \(\cosh a\) cannot have a pole: dividing by it would leave \(A_0=0\), since \(\sinh a/\cosh a\) is bounded and \((\cosh b/\cosh a)^2=1/\cosh^2a+y^2\) tends to zero. Thus both multiplicative coordinates are units. At \(y=0\), \(e^b=\xi=\pm1\), and the equation for \(\sinh b\) gives a smooth surface chart in \(y,e^a\). If \(\sinh a\ne0\), the \(a\)-derivative of (2) is nonzero. Otherwise \(\cosh a=\eta=\pm1\). In the local logarithm \(e^a=\eta e^z\), the first nonzero term is the quadratic
\[
 \eta A_0 z^2/2+\eta\delta yz+
 [\,\eta(A_2+A_0/2)+\gamma\xi\,]y^2 .
\]
Here the constant equation gives \(D=-\eta A_0-\gamma\xi\). Its discriminant is \(\delta^2-A_0[A_0+2(A_2+\eta\gamma\xi)]<0\), since \(A_0>|\delta|\) and \(A_2+\eta\gamma\xi\ge C>0\). Two distinct tangent lines exclude a repeated curve. Every candidate has a place as above on the complete normalization; consequently the generic intersection is reduced. This establishes the degree count for each profile before the residual collisions are identified.

## The residual collision, the orbit list and their dimensions

The only collision left is \(\tau=2\eta\) for \(\eta=\pm1\). It can dominate only when all GL blocks select all four roots with equal multiplicity. On the residual space the \(\eta\)-eigenspace then has dimension \(2k\) and the opposite eigenspace has dimension \(2(m-k)\); substituting into (1) gives \(m-2k=1+2M\). Conversely these data solve the original equations. There are two such spectra, one for each \(\eta\). In the formal enumeration there were \(k+1\) choices for how many of its \(\eta\)-pairs were tagged as moving inverse pairs. They now yield one semisimple point and must be identified. The collision polynomial has a triple root at \(\eta\) and a simple opposite sign. All symplectic Jordan partitions \(\lambda\) with largest part at most three occur on the \(2k\)-space, and each gives one class. The classical symplectic partition condition requires even multiplicity of odd parts. With \(2j\) three-blocks there are \(k-3j+1\) choices of the numbers of two-blocks and one-blocks. This gives exactly the stated correction. The proper-Levi condition implies \(M\ge1\) here, so no such collision contributes a regular class. Off the collision, regularity requires every used GL root to have multiplicity one, \(p=q=0\) and \(r=m\le1\); an inverse pair may occur at most once. This proves the regular formula independently of the earlier regular-fiber smoothness theorem.

For each surviving class its dimension is \(\dim K-\dim Z_K(g)\). A GL block contributes \(\sum_j h_{ij}^2\) to the centralizer dimension. At a noncollision the residual contribution is \(p(2p+1)+q(2q+1)+r^2\). At a collision it is \((m-k)(2(m-k)+1)+\tfrac12(\sum_j(\lambda'_j)^2+\#\{\text{odd parts of }\lambda\})\), the classical symplectic centralizer formula. These rules give the counts by profile and dimension without listing the roots for a particular numerical \(h\).

## Actual scheme and exact nilpotency index

Where all spectral roots are distinct, a matrix satisfying its polynomial is determined over any base algebra by its mutually orthogonal spectral idempotents. With the ranks fixed these are smooth decomposition varieties, symplectically paired as appropriate on the zero space. Root-ordering changes are finite étale. The discrete reduced trace solutions just proved therefore lift to smooth homogeneous orbits of the actual fiber; no radical has been taken.

Near a residual collision, separate the two residual generalized eigenspaces using the coprime opposite-sign factor; vary their symplectic decompositions in a smooth homogeneous space. On the \(2k\)-space put \(X=(g-\eta I)(g+\eta I)^{-1}\in\mathfrak{sp}_{2k}\) and \(z=(\eta\tau-2)/(\eta\tau+2)\). The original residual equation and trace give, on this neighborhood,
\[
 X^3=zX,\qquad \operatorname{tr}X^2=-2Cz,\qquad C=1+2M>0.    \tag{3}
\]
Indeed the opposite-sign part is \(-\eta I\); the GL blocks contribute \(2M\tau\). The trace of the remaining group block is \(\eta(2k+2\operatorname{tr}X^2/(1-z))\), because odd powers of a symplectic Lie algebra element have trace zero. Substitution uses \(m-2k=C\). The denominators are units at the collision. All other factors are smooth decomposition variables and the étale choices of the distinct GL roots. This identifies the actual scheme locally up to smooth factors.

The even power traces satisfy \(\operatorname{tr}X^{2j}=-2Cz^j\). The characteristic polynomial is even and has \(k\) squared eigenvalue invariants; Newton's identities give the series in the squared eigenvalues \(\prod(1-\xi_i^2 t)=(1-zt)^{-C}\) through degree \(k+1\). The coefficient on the left at degree \(k+1\) is zero. Thus \({C+k\choose k+1}z^{k+1}=0\). For sharpness restrict (3) to a diagonal Cartan, with coordinates \(\pm x_i\). Invariants under independent sign changes give exactly
\[
 \mathbb C[z,y_1,\ldots,y_k]/(y_i^2-zy_i,\ Cz+\sum_i y_i),\qquad y_i=x_i^2 .
\]
Indeed the odd generator \(x_i^3-zx_i\) must be multiplied by \(x_i\) times a sign-invariant polynomial to enter its invariant ideal; averaging the multipliers proves this description. Before imposing the trace relation the squarefree \(y_I\) form a free \(\mathbb C[z]\)-basis. On its homogeneous piece of degree \(k\), assign \(z^{k-j}y_I\) the functional value \(l_j\) where \(j=|I|,\ l_0=1,\ l_{j+1}=-(C+j)l_j/(k-j)\). The functional kills the last relation times every monomial of degree \(k-1\). Hence \(z^k\) survives when \(k\ge1\). The diagonal ring is supported at the origin, proving sharpness locally at the semisimple point of the original fiber. For \(k=0\) the trace gives \(z=0\) directly.

The classical matrix trace formula, classification of symplectic Jordan forms, and the original definition of the map are inputs. The profile enumeration, trace-divisor reducedness argument and nilpotency index are deductions here. The independent quotient calculation reproduces the weighted count \(V\) before the two residual collisions are identified. The specialization \(b_i=1,m=0\) recovers the existing \(4^n\) torus degree in the actual simply connected symplectic lattice. [Torus degree](BC_MIXTURE_DEGREES.md) · [Matrix inputs and generic regularity](CLASSICAL_ADJOINT_FIBERS.md) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)


For type C this yields a rank-parity consequence. Collisions require \(n=6M+2k+1\), so every even-rank group has smooth generically semisimple whole fibers for all its proper Levi strata. The first nonreduced example is \(n=9\), on \(GL_4\times Sp_{10}\subset Sp_{18}\). In odd rank \(n\ge9\) the largest possible nilpotency index across such generic fibers is \((n-5)/2\), attained with \(M=1\). On each collision Jordan orbit \(3^a2^b1^c\) the index is exactly \(1+\lfloor b/2\rfloor+\lfloor c/2\rfloor\). The complete-square count first underestimates the number of classes at \(n=13\). [Pointwise nilpotency](CLASSICAL_EXACT_JORDAN_NILPOTENCY.md) · [Original torus and nilpotency checks](tools/audit_sp_adjoint_block_counts.py)
