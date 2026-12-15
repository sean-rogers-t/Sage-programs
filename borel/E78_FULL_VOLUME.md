# Full polytope degree in E7 and E8

## Classification

Use a nonzero dominant integral highest weight \(\nu\) of simply connected \(G\) over \(\mathbb C\), Bourbaki numbering. The [Springer–Cayley map](https://arxiv.org/abs/math/0109066) of the corresponding irreducible has torus coordinates given, up to an invertible linear transformation, by \(D\chi_\nu=\sum_\mu m_\mu\mu t^\mu\), the logarithmic derivatives in [Rogers's formula](https://arxiv.org/abs/1701.01538). The generic group degree equals the torus degree, since an inverse of a regular semisimple value centralizes that value. Write \(P\) for the weight lattice, \(Q\) for the root lattice and \(M=Q+\mathbb Z\nu\) for the effective lattice.

**Theorem.** The generic inverse degree equals the normalized volume of the weight polytope \(\operatorname{conv}(W\nu)\) precisely in the following cases. Normalize in \(M\) for effective inverse points and \(P\) for actual points, giving volume one to a unimodular simplex.

| Type | \(\nu\) | Effective degree | Actual degree |
|---|---|---:|---:|
| \(E_7\) | \(3\omega_1\) | 46,609,344 | 93,218,688 |
| \(E_7\) | \(2\omega_7\) | 626,688 | 1,253,376 |
| \(E_8\) | \(\omega_8\) | 328,320 | 328,320 |
| \(E_8\) | \(3\omega_8\) | 2,154,107,520 | 2,154,107,520 |
| \(E_8\) | \(5\omega_8\) | 128,250,000,000 | 128,250,000,000 |

In these cases the torus map is finite. In every other case there is a strict degree loss. We make no converse assertion from finiteness alone. Together with the [E6 classification](E6_FULL_VOLUME.md) this decides full degree for **all** exceptional simply laced irreducibles. In particular no strictly dominant weight attains full volume. This addresses one mechanism relevant to stretch monodromy, namely smoothness on all proper faces of the *input* character. The table by itself does not specify the permutation group or count every degree loss.

This classification is a project deduction. It uses the project's [degree criterion](FACE_NONDEGENERACY_CLASSIFICATION.md), E6 result and [character Gram test](STRETCHED_EXCEPTIONAL_SEPARATION.md), and standard highest-weight theory including the Weyl character formula, Freudenthal recursion and the harmonic decomposition of symmetric powers of the orthogonal vector representation. The small polynomial ideal tests below have exact reproducible checks. We make no literature priority claim.

## What has to be tested

Full degree is equivalent to smoothness of the zero schemes of **all proper face characters** on their tori, allowing the empty scheme. Up to Weyl conjugacy these are the Levi characters on every proper subset of nodes, keeping the labels there. Monomial factors and finite étale isogenies do not affect the test. Two nonadjacent positive labels give a product with a singular crossing on that two-node face. Hence only a singleton support or two adjacent labels can survive. Such a support activates at most one component of any face.

On an \(A\) chain with the only label at an endpoint, all positive labels work. The character is the complete symmetric function \(h_j\) or its dual. Its torus zeros are smooth by the derivative recurrence recalled in the E6 proof.

Passing from \(E_s\) to \(E_{s+1}\) gives a useful induction. The restriction to \(E_s\) must be zero or pass its own full-degree test, and its **whole** character must also have smooth zeros on the \(E_s\) torus. Here and below “zero” for a highest weight means the trivial character \(1\).

## Exceptional whole-character tests

Let \(X_i\) denote fundamental characters in node order. They freely generate the invariant character ring by highest-weight triangularity. Thus any complex tuple in the table below lifts to the torus, since the finite quotient is surjective. Put \(G_{ij}=(D X_i,D X_j)\) using the invariant real root metric extended bilinearly. For a character \(f(X)\), the equations for a singular torus zero in quotient coordinates are
\[
                 f=0,\qquad G\nabla f=0.
\]
Indeed at each point the fundamental differentials span the stabilizer-fixed cotangent space. Every prescribed invariant first derivative can be interpolated along the finite orbit and averaged. The real invariant metric is nondegenerate on this fixed space, so the displayed pairings detect the vanishing of the full torus derivative.

Here are the exact tests. In each row with a tuple both equations vanish there. The unit row means that these equations generate the unit ideal over \(\mathbb Q\) and hence also over \(\mathbb C\).

| Type | Weight | Result |
|---|---|---|
| \(E_6\) | \(\omega_1\) | \((0,-3,0,9,0,0)\) |
| \(E_6\) | \(2\omega_2\) | \((0,0,0,0,0,0)\) |
| \(E_6\) | \(3\omega_1\) | unit ideal |
| \(E_7\) | \(3\omega_1\) | \((0,0,0,0,0,-1,0)\) |
| \(E_7\) | \(2\omega_7\) | \((0,2,2,3,-3,0,1)\) |

The E6 duals follow by symmetry. For example the E6 unit row uses
\[
 f=X_1^3-2X_1X_3-X_1X_6+X_2+X_4.
\]
For reproducibility the [checker](tools/check_e78_full_volume.py) computes all five tests **twice**. The first calculation uses the tensor-product Casimir formula of the Gram test. The second uses Freudenthal weight multiplicities and direct Laurent multiplication. Concretely, for each dominant \(\gamma\) below \(\nu+\omega_i\), the coefficient of \((D\chi_\nu,D X_i)\) is
\[
 \sum_{\alpha+\beta=\gamma}
      m_\nu(\alpha)m_{\omega_i}(\beta)(\alpha,\beta).
\]
Re-expand by triangular subtraction of monomials in the \(X_j\), computing their weight coefficients by ordinary convolution. A fixed nonzero rescaling of all pairings clears denominators. Each calculation then plugs in the displayed points or verifies a rational Gröbner basis \([1]\).

## Two orthogonal tests

### A whole family that fails on D6

Retain E7 nodes \(2,\ldots,7\), a \(D_6\). Give node 6 label 3 and its vector end 7 any label \(a\ge0\), all others zero. This **always** gives a singular zero.

Use orthogonal vector letters \(t_i\), traces \(x_i=t_i+t_i^{-1}\) and \(T_j(x_i)=t_i^j+t_i^{-j}\). The vector coordinates of the highest weight are \((a+3,3,0,0,0,0)\). In the Weyl cosine determinant the six exponents are therefore
\[
                  N=a+8,\ 7,\ 3,\ 2,\ 1,\ 0.
\]
By the [Chebyshev rank test](E6_FULL_VOLUME.md), it suffices that modulo some monic sextic \(B(X)\) all six \(T_j\)'s lie in the span of \(1,X,X^2,X^3\). Indeed the determinant of the remainder coefficients equals the character up to scalar at the roots of \(B\), even for repeated roots by polynomial continuation. Rank at most four annihilates the determinant and its differential. All roots lift to vector letters.

Take \(B(X)=C(X^2)\) with
\[
              C(Z)=Z^3-7Z^2+uZ+v.
\]
This already works for \(T_7=X^7-7X^5+\cdots\). Write \(T_N=X^{N\bmod2}F(X^2)\). We only have to kill the \(Z^2\) coefficient of \(F\bmod C\). Put \(j=\lfloor N/2\rfloor\ge4\). The coefficient from \(Z^j\) is
\[
        H_{j-2}=[t^{j-2}]\,(1-7t+ut^2+vt^3)^{-1}
\]
by the cubic recurrence. Since \(j-2\ge2\), choose \(p,q\ge0\) with \(2p+3q=j-2\). The nonconstant monomial \(u^pv^q\) has nonzero coefficient there and cannot occur from lower terms of the monic \(F\). Thus the coefficient to kill is nonconstant in \(u,v\), and has a complex zero. This proves the claim for unbounded \(a\).

### All vector multiples needed in D6 and D7

In \(D_n\) the vector multiple \(k e_1\) has character
\[
  f_k=[t^k]\frac{1-t^2}{\prod_{i=1}^n(1-x_it+t^2)}
\]
by removing traces. **For \(n=6\) only \(k=2\) works, and for \(n=7\) precisely \(k=1,3,5\) work**, among positive \(k\).

First, \(k\ge n-1\) gives a singular zero. In the cosine determinant the highest exponent is \(N=k+n-1\). There are at least \(n\) distinct traces from \(N\)-th roots of unity. Use any \(n\) of them. Then \(T_N=2\) with vanishing log derivatives, so subtracting the constant row kills the determinant and its log derivatives at a nonzero Vandermonde.

For \(x_i=\pm2\) the log derivative in that coordinate vanishes automatically. Call such letters pinned. With six letters all odd \(k\) fail at three pins of each sign by simultaneous negation. With seven letters \(k=1\) works since a critical point requires all pins and their sum cannot be zero. Here are the remaining singular witnesses. Direct substitution gives \(f_k=0\) and zero partials in every free letter.

| \(n\) | \(k\) | Traces |
|---|---:|---|
| 6 | 4 | \(a,a,-a,-a,0,0\), \(a^2=3\) |
| 7 | 2 | \(2,2,-2,-2,0,0,0\) |
| 7 | 4 | \(-2,b,b,b,1-b,1-b,1-b\), \(b^2-b-1=0\) |

It remains to verify smoothness in \((n,k)=(6,2),(7,3),(7,5)\). We give a bounded polynomial proof including the exact sizes of the checks. In these three cases respectively put
\[
    A(t)=1-7t^2,\qquad 1-9t^2,\qquad 1-11t^2+44t^4
\]
and let \(g_j=[t^j] A(t)/\prod_i(1-x_it)\). Expanding the harmonic generating series gives \(f_k=g_k\). More generally the coefficient at \(t^{2i}\) needed in \(A\) is
\[
   (-1)^i\left[\binom{n+k-i-1}{i}+\binom{n+k-i-2}{i-1}\right].
\]
At a critical point every free value is a root of the same monic polynomial
\[
          P(Z)=\sum_{j=0}^{k-1}g_j Z^{k-1-j}
\]
because \(\partial f_k/\partial x_i=P(x_i)\). Hence there are \(r\le k-1\) distinct free values \(u_1,\ldots,u_r\).

For each \(r\) choose the number of free letters, a partition of it of length \(r\) for their multiplicities, and both pin counts up to simultaneous negation. Define \(\tilde g_j\) by appending one **extra** copy of each distinct \(u_i\) to the multiset of letters in \(g_j\), keeping \(A\) fixed. Then necessarily
\[
                  \tilde g_{k-r}=\cdots=\tilde g_k=0.
\]
Indeed \(P\) is divisible by \(\prod_i(Z-u_i)\). Reversing and comparing terms of degrees \(k-r,\ldots,k-1\) gives the first \(r\) vanishings. The last follows from \(g_k=f_k=0\) by multiplying back. This includes \(r=0\).

The checker computes over \(\mathbb Q\) that in each profile these \(r+1\) polynomials generate the unit ideal. The three tests run over respectively **16, 40 and 65** profiles. This rules out every singular point. As an independent check, directly substitute each profile into the original harmonic character, differentiate in the \(u_i\), adjoin an inverse to \(\prod_{i<j}(u_i-u_j)\) and check the unit ideal again. Collapsing equal letters multiplies their common partial by a positive integer. The direct check also passes.

## Exhaustion and degree counts

In E7 the E6 restriction must survive both the earlier E6 classification and the whole-character tests. It is therefore zero, \(3\omega_1\) or \(3\omega_6\). In the last case the first orthogonal test kills every extension. For \(3\omega_1\) no further label is possible. Every proper connected diagram containing 1 lies inside E6 or the \(A_6\) chain obtained by deleting 2. All tests pass in both, including on the whole E6. For a zero restriction only multiples at 7 remain. Every proper connected diagram containing 7 lies inside \(D_6\) or \(A_6\), and all proper connected subdiagrams of that \(D_6\) containing 7 are chains with 7 at one end. The vector test leaves \(2\omega_7\) exactly.

In E8 neither E7 survivor has smooth zeros on the whole E7 torus. Only multiples at 8 remain. The analogous maximal connected diagrams through 8 are \(D_7\) and \(A_7\) with 8 at the vector or chain end. The vector test leaves the three asserted values.

For E7 use the [earlier volume computation](EXCEPTIONAL_DEGREES.md) giving 21,312 for \(\omega_1\) on \(Q\) and 9,792 for \(\omega_7\) on \(P\). Both table weights lie in \(Q\), with \([P:Q]=2\). Scale by the seventh power and restore this index.

In E8 the two lattices agree. For \(\omega_8\) the facet types correspond to deleting 1 or 2. Indeed deleting any other node leaves an inactive component or no support, giving lower dimension. The facet orbits have stabilizers \(W(D_7),W(A_7)\) of their primitive fundamental normals. The indices are 2,160 and 17,280, and the lattice heights from the origin are 2 and 3 from the inverse Cartan matrix. After translation the facet lattices are the corresponding root lattices since the retained simple roots span a saturated subgroup. The \(D_7\) vector polytope is a crosspolytope of normalized volume \(2^7/2=64\) in its root lattice, and the \(A_7\) end polytope is a unimodular simplex. Summing pyramids gives
\[
      2160\cdot2\cdot64+17280\cdot3=328320.
\]
Scale by the eighth power. This proves the table.

## Reproduction

~~~sh
sage -python tools/check_e78_full_volume.py
sage -python tools/check_e78_full_volume.py --slow
~~~

The second command includes the direct repeated-letter saturation checks. The unbounded-label exclusions are the determinant and recurrence arguments in the text. The E6 input has [its own proofs and checks](E6_FULL_VOLUME.md).
