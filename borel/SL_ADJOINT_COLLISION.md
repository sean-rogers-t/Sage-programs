# Specialization when target eigenvalues coalesce in type A

Let \(G=SL_N(\mathbb C)\) with its adjoint generalized Cayley map. Fix a decomposition into labeled fine blocks of dimensions \(m_{jb}\). In the limit the targets on the fine blocks indexed by a common \(j\) become equal, giving coarse blocks \(M_j=\sum_b m_{jb}\). Assume there are at least two coarse blocks. Both centralizers are then proper Levis; the zero target is outside this theorem. Work along a generic transverse arc through a generic point of the coarse center in the fine center. Thus the scaled target values \(c_{jb}\) satisfy \(\sum m_{jb}c_{jb}=0\) throughout and specialize to distinct \(C_j\). Fix the fine eigenspaces throughout. Define
\[
 b_j(P)=[x^P]\prod_b(1+x+\cdots+x^{m_{jb}}),\qquad
 g=\gcd_{j,b}m_{jb},\qquad G_0=\gcd_jM_j .
\]

**Specialization theorem.** For an actual coarse class, in block \(j\) choose one of its two available distinct quadratic spectral roots, and let its multiplicity be \(P_j\), which may be zero. Precisely \(\prod_j b_j(P_j)\) fine classes have a representative specializing to that coarse class. The count is independent of the root choices, by \(b_j(P)=b_j(M_j-P)\). Every coarse class is attained. Each of these finite branches is unramified over an ordered transverse disk. The full list of escaping fine classes has size
\[
 N\left(\sum_{a=0}^{G_0}\prod_j b_j(aM_j/G_0)-(g+1)\right). \tag{1}
\]
Thus a class can disappear to infinity even though the auxiliary equations used to count it are finite and flat. The criterion for this phenomenon is exact. In the auxiliary limit the fractions of plus signs must coincide across all coarse blocks, and must fail to coincide across the fine blocks. This conclusion includes nonregular classes. The last section explains the change in orbit dimension. [Generic matrix count](SL_ADJOINT_ALL_ORBITS.md) · [Character and profile audit](SL_ADJOINT_COUNT_CHARACTERS.md)

## The finite model across the collision

On slots \(i=1,\ldots,N\), including repeated target coordinates, let
\[
 y_i^2=c_i^2+4D,\qquad \sum_i y_i=2D .
\]
The affine algebra before removing \(D=0\) is free of rank \(2^N\) over the ring of all ordered trace-zero targets. Eliminate \(D\). The leading monomials of \(y_i^2-2\sum y_k-c_i^2\) are the pairwise coprime \(y_i^2\), and the squarefree monomials give a basis over the coefficient ring. In particular every residual slot packet extends across the arc. The fine Weyl permutations within the blocks act on this model throughout the arc.

At a generic coarse point every residual packet is simple and all quadratic discriminants are units. For \(D\ne0\), this is the labeled radical calculation of the generic-fiber theorem. To recall the argument, set \(C_j=t a_j,D=t^2u,y_i=t v_i\). The square roots \(v_i^2=a_j^2+4u\) give a finite étale curve outside the discriminants. On it \(t=\sum_i v_i/(2u)\) has reduced or empty generic fibers by separability; the finitely many nonzero discriminant values give only finitely many \(t\). Equal radicands may disconnect the cover. For \(D=0\) each \(y_i\) is either \(C_j\) or \(-C_j\); all \(C_j\) are nonzero. The derivative of the residual sum equation in \(D\) is \(2-2\sum 1/y_i\), nonzero for generic common scaling. Hence the *entire* finite model is étale near this special fiber. Over a strictly henselian transverse DVR its components are sections. No assumption about distinct values of \(D\) at distinct sections is needed.

On \(D\ne0\), the scaled source eigenvalues are \(x_i=(c_i+y_i)/2\), and
\[
 B^N=\prod_i x_i,\qquad g_i=x_i/B,\qquad B=\operatorname{tr}g^{-1}.
\]
This étale \(N\)-fold covering is the determinant-one lift. It commutes with permutations of slots: a permutation leaves \(B\) fixed. If both \(D\) and every discriminant are units at the limit, each coarse solution therefore extends uniquely for every allocation of its eigenvalues to the labeled fine slots. Quotient by fine permutations. Exactly \(b_j(P_j)\) allocations in block \(j\) remain. Choices in distinct coarse blocks are independent. Coarse and fine stabilizers may be different; taking allocations handles their orders even in a balanced block. Diagonal representatives extend over the arc. Other choices of conjugators may diverge, which does not change the assertion for conjugacy classes.

## Identify the escaping sections and their inertia

At \(D=0\) mark the plus signs \(y_i=C_j\). Their count in the fine block \((j,b)\) is \(p_{jb}\), and set \(P_j=\sum_b p_{jb}\). The signed trace relation is \(2\sum_j P_j C_j=0\), since \(\sum M_jC_j=0\). For generic \(C\) this is equivalent to \(P_j/M_j=a/G_0\) with a common integer \(0\le a\le G_0\). The corresponding fine sign allocations therefore number \(\prod_j b_j(P_j)\). A section lies on \(D=0\) for *generic fine targets* exactly when all \(p_{jb}/m_{jb}\) agree. There are \(g+1\) such sections after taking fine permutation orbits. They were already absent and account for the subtraction in (1).

Each of the other special \(D=0\) sections has \(D\ne0\) generically. Its derivative with respect to the transverse parameter is nonzero for a generic tangent: the linear sign form \(\sum p_{jb}c_{jb}\) is zero on the coarse target subspace but nonzero on the fine trace hyperplane, and the derivative with respect to \(D\) is a unit. There are finitely many such sign forms, so the same tangent condition works for all. Let \(k=N-\sum p_{jb}\) be the number of small scaled eigenvalues on the section. Then \(0<k<N\): the two extreme sign choices occur on \(D=0\) throughout. At a minus slot the quadratic equation has \(x_i=-D/c_i+O(D^2)\); at a plus slot \(x_i\) is a unit. With the transverse parameter of valuation one this gives
\[
 v(D)=1,\qquad v(B)=k/N,\qquad
 v(g_i)=
 \begin{cases}-k/N&\text{plus slot},\\1-k/N&\text{minus slot}.\end{cases}
\]
At least one eigenvalue has negative valuation. A matrix over any extension valuation ring has integral eigenvalues, so no conjugate of this solution extends to the group over that ring. This also rules out specialization to a hidden nonsemisimple class. The \(N\) lifts of each such section have local monodromy consisting of \(\gcd(N,k)\) cycles of length \(N/\gcd(N,k)\), by taking an \(N\)th root of a unit times the \(k\)th power of the parameter. The geometric number of escaping lifts is \(N\) per section, yielding (1).

## Orbit dimensions and independent checks

A branch with finite limit has fine multiplicities \(p_{jb},m_{jb}-p_{jb}\), where totals of the first multiplicities are \(P_j\). The coarse orbit dimension exceeds the fine one by
\[
 2\sum_j\sum_{b\ne b'}p_{jb}(m_{jb'}-p_{jb'}).
\]
This follows by subtracting the dimensions of the semisimple centralizers, or by counting the off-diagonal maps between distinct eigenvalues in different fine blocks. The limit is regular precisely when every nonzero coarse source multiplicity is one. This can turn a regular branch into a nonregular class. Iterated allocations obey the coefficient convolution for the polynomials defining \(b_j\). Thus nested coalescences can be handled by first allocating among intermediate blocks and then within each block.

There is a separate check using the class counts by coarse spectral multiplicities. Prescribe the smaller multiplicity \(a_j\le M_j/2\). The weight of each surviving coarse point is \(\prod b_j(a_j)\), while an unbalanced block has two sign orientations and a balanced block has one. Summing the nominal oriented terms over the coarse profiles gives \(\prod_{jb}(m_{jb}+1)\), by \(b_j(P)=b_j(M_j-P)\) and summing all coefficients. Removing the coarse boundary subtracts \(\sum_{a=0}^{G_0}\prod b_j(aM_j/G_0)\), with the self-complementary middle term counted once. Each residual solution lifts \(N\) times. Adding (1) gives \(N(\prod_{jb}(m_{jb}+1)-g-1)\), exactly the independently proved total on the fine stratum.

For \(SL_3\), from three singleton blocks to \((2,1)\), none of the eighteen classes escapes. Six coarse classes receive one fine branch, and six receive two. For \(SL_4\), from four singleton blocks to \((2,2)\), the four sign allocations with one plus per coarse block acquire a zero for the first time. They account for sixteen of the fifty-six fine classes; each sign packet has two inertia cycles of length two. Forty branches converge to the twenty-four coarse classes with the allocation multiplicities above. The counts concern ordered target eigenvalues. Extra monodromy can arise if one also passes to an unordered target quotient.

A direct sign-allocation checker verified 1,771 refinements through \(N=10\). At the ordered transverse \(SL_4\) arc with targets \((3+t,3-t,-3+2t,-3-2t)\), direct differentiation gives the four simple escape slopes \(D'(0)=-3,-1,1,3\). [Exact checker](tools/check_sl_adjoint_collision.py)

The generalized Cayley construction is due to Kostant and Michor. The finite-lattice counts and the collision and inertia statements here are deductions for this map; literature priority is unverified. [Kostant–Michor](https://arxiv.org/abs/math/0109066)
