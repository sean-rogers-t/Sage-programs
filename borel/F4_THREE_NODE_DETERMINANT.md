# A three-node condition for the regular \(F_4\) determinant

Use Bourbaki numbering from the long end. Let \(P_i=\lambda_i+1\ge2\) be shifted labels and put
\[
   g_L=\gcd(P_1,P_2,P_3,P_4),\qquad
   g_S=\gcd(2P_1,2P_2,P_3,P_4).
\]
The [double-bond determinant theorem](BC_EDGE_GCD_DETERMINANT.md) applies under a gcd hypothesis on the central pair. We prove the same conclusion under the weaker conditions
\[
          \gcd(P_1,P_2,P_3)=g_L,\qquad
          \gcd(2P_2,P_3,P_4)=g_S.                       \tag{1}
\]
For example \(P=(2,3,3,2)\) satisfies these conditions while both central gcd tests fail. The determinant after dividing the global string power is reduced irreducible, and the removed components map into root lines. Consequently **the inverse group is symmetric** by the [alternating theorem](REGULAR_ALTERNATING_THEOREM.md) and [unconditional odd meridian](F4_WEYL_PARITY.md).

The new step is local and is a deduction here. It excludes an edge root with a compatible node across the double bond whenever the same-length neighbor is incompatible. Rather than forcing every small variable to tend to zero at once, retain a moving point on the single-bond face. Both candidate factors there have a transverse correction with a pole. One must also exclude their product.

## Reduction to the new local test

Use the preliminary edge, unit, winding and face arguments of the cited determinant proof and the [regular simply laced proof](ADE_REGULAR_DETERMINANT.md). In particular the aggregate extra factor \(A\), if nonconstant, has an edge root. Nongenuine shared roots are excluded without gcd hypotheses. A genuine root \(\zeta\) at \(i\) satisfies \(\zeta^{P_i}=1\) but \(\zeta^{g_{\mathrm{length}(i)}}\ne1\).

First consider nonreal roots. An endpoint with incompatible neighbor is already excluded by the single-arrival test since the first path coefficient is then nonzero on every path. A root at an endpoint with compatible neighbor propagates along their single bond to the center by the two-node face test. Here compatibility means that the neighbor's shifted label is divisible by the order of \(\zeta\). At the short center for a primitive cube root, omit the extra across-double neighbor when applying face divisibility. Thus it suffices to test \(i=2,3\).

Use \(x\) for the center, \(y\) for its same-length endpoint, \(z\) for the across-double neighbor and \(u\) for the further endpoint beyond \(z\). Write \(P,p,q,h\) for the corresponding shifted labels, and \(b_x,b_y,b_z,b_u>0\) for the coefficients of \(\lambda\) in simple roots. Put \(m=-\langle\alpha_z,\alpha_x^\vee\rangle\), equal to one at the long center and two at the short center. The existing \(F_4\) nonreal proof uses its central gcd hypotheses only to guarantee \(\zeta^{mq}\ne1\) at the center being tested. In particular its late-layer argument covers the short center at a primitive cube root in that case. So we need treat only
\[
                 \zeta^{mq}=1,\qquad \zeta^p\ne1,          \tag{2}
\]
where the second assertion follows from (1) and genuineness. This is the case settled below.

## The two possible roots on a moving face

Use the normalized character \(f=t^{-\lambda}\chi_\lambda\), in the usual inward simple-root variables. Let
\[
       g(x,y)=f(x,y,0,0),\qquad K=g^3\det D^2\log g,
\]
where \(D\) denotes logarithmic derivatives in \(x,y\). The canceled expression for \(K\) is analytic, as it is the bordered determinant of the two-variable Hessian of \(g\), with last column \((Dg,g)\) and symmetric border. At \(y=0\), write \(S=1+\cdots+x^{P-1}\), with every power starting at zero present. Here \(g=S(1+(1+x)y)+O(y^2)\). Hence
\[
                  (K/y)|_{y=0}=(1+x)S\big(SD_x^2 S-(D_x S)^2\big)
\]
has a simple zero at \(\zeta\). The face layers of the omitted variables are \(L\) and one respectively, with
\[
 L=
 \begin{cases}
  1+x+xy,&i=2,\\
  1+x+xy+x^2+x^2y+x^2y^2,&i=3.
 \end{cases}                                                  \tag{3}
\]
These follow by listing denominator roots with coefficient one at \(z\) and zero at \(u\). No numerator term has this exponent. Apply the cited face divisibility test omitting \(z\). Up to a unit the expression is \(gK\) since the global string is a unit at this genuine root. One may remove the \(y\) since the extra polynomial is nonzero on the edge. Thus any root selected by \(A\) here must persist in its face restriction as one or both of the following simple moving roots, each at most once.

* \(x_0(y)\) is the zero of \(g\) starting at \(\zeta\).
* \(x_1(y)\) is the zero of \(K/y\) starting there.

Use \(\xi=\log(x/\zeta)\), and let \(\xi_j\) denote these two logarithms. We need their separation and the angular kernel at \(x_1\). They are
\[
 \begin{split}
    \xi_0 &= c y^p+O(y^{p+1}),\qquad c=(\zeta^p-1)/P,\\
    \xi_1-\xi_0&=\frac{p^2 c}{1+\zeta}\,y^{p-1}+O(y^p),\\
    k&=D_y+O(y^p) D_x,\qquad (D\log g)(k)=O(y)
                            \quad\text{at }x_1.              \tag{4}
 \end{split}
\]
In the last line \(k\) spans the kernel of \(D^2\log g\). For the first formula the normalized Weyl numerator starts with \(1-x^P-y^p(1-x^{P+p})\). For the other two, write \(\log g=\log(\xi-\xi_0)+\ell\) with \(\ell\) the log of a unit and \(D_y^2\ell=(1+x)y+O(y^2)\). Eliminate the \(x\)-pivot of the log Hessian. At \(\xi-\xi_0=R y^{p-1}\), \(R\) a nonzero unit, that pivot has leading term \(-1/(\xi-\xi_0)^2\). The tangent correction to \(D_y\) is \(D_y\xi_0+O(y(\xi-\xi_0)^2)\) in the \(D_x\) direction. This follows by dividing the mixed entry by the pivot, since \(D_x D_y\ell=O(y)\). The singular square cancels and the Schur complement divided by \(y\) starts at \(1+\zeta-p^2 c/R\). This has a simple nonzero root, hence supplies the already unique \(x_1\). The corrected tangent kills the singular first log derivative up to \(O(y)\). This proves (4).

## The transverse test

From now on \(y\) is a nonzero parameter. Work over the field of meromorphic germs in \(y\). Put \(z=\delta Z,\ u=\delta U\). Use the actual log Hessian divided by the vertex monomial, in the frame
\[
                 D_x,\quad D_y,\quad D_u,\quad
                 n=b_u D_z-b_z D_u.
\]
In particular the last direction kills the vertex monomial. At \(\delta=0\) the last row and column vanish. The upper three-by-three block has determinant a nonzero constant times \(K\), by elementary row and column operations removing the vertex powers in \(x,y\) using the \(D_u\) direction. The first \(nn\) entry is
\[
                  \delta g R,\qquad
                  R=b_u^2 L Z+b_z^2 U.
\]
Consequently after dividing by \(\delta\) the leading determinant is a nonzero constant times \(gK R\).

Both face roots are therefore simple for generic directions. Any selected subset of their continuations must have elementary symmetric functions analytic in the original variables \(z,u\). Indeed the extra factor at a nonzero generic \(y\) has simple roots on this face, so one may even treat their continuations separately by local implicit inversion there. In either formulation a coefficient in the \(\delta\)-series cannot have a pole in the direction variables. More explicitly choose a fixed sufficiently small general complex \(y\). Near a selected face root \(A\) is regular in \(x,z,u\) and its \(x\)-derivative is nonzero at \(z=u=0\). Its implicit Taylor coefficients are homogeneous polynomials in \(Z,U\). Along general directions this continuation must be the unique nearby root of the determinant divided by \(\delta\). Thus exhibiting a pole **at each root separately** excludes even their product. Fixing \(y\) here is important because at the starting edge itself the two roots coincide.

### The moving character zero

Near \(x_0\) the Weyl formula has the form
\[
         f=V(x,y,z,u)\left(g+z^q D(x,y)+O((z,u)^{q+1})\right),
         \qquad V(x,y,0,0)=1.
\]
Here \(V\) is a unit. Indeed all numerator terms at zero \(z\)-degree split into the single-bond numerator times the separated \(u\) string numerator. Every positive \(z\)-degree is at least \(q\), by increasing deficits in a reduced word. Absorb the \(u\) string and the denominator ratios into \(V\). The crucial value \(D(x_0,y)\ne0\) follows directly. In the Weyl numerator, through degrees \(p,q\) in \(y,z\) and at \(u=0\), the expression is
\[
  1-x^P-y^p(1-x^{P+p})-z^q(1-x^{P+mq})
             +y^p z^q(1-x^{P+p+mq}).
\]
To attain these first deficits, the commuting endpoint reflections at \(y,z\) must precede any central reflection. Substitute (4). The \(z^q\) coefficient begins at \(m q c\,y^p\ne0\). Division by the face denominator is by a unit.

For the comparison function \(Vg\), the Hessian determinant is **exactly zero** on \(x=x_0\) at all small \(z,u\). There the lower rows \(D_u,n\) both have only their first two entries possibly nonzero, proportional to \(Dg\) with the vertex and unit derivatives as scalars. At \(\delta=0\) the upper three-by-three pivot is invertible since \(K(x_0,y)\ne0\). The off-pivot column is \(O(\delta)\). Thus when we restore \(z^q D\) the first change in the last Schur complement is precisely
\(\delta^q q^2 b_u^2 Z^q D(x_0,y)\).
Changes to the bordered terms cost an extra power of \(\delta\). The derivative in \(x\) of the leading complement divided by \(\delta\) is a nonzero scalar over the coefficient field times \(R(x_0,y)\). Hence the first root correction at order \(\delta^{q-1}\) is a nonzero multiple of
\[
                      Z^q/R(x_0,y).
\]
This always has a pole, even if the \(Z\)-coefficient of \(R\) vanishes.

### The moving log-curvature zero

At \(x=x_1\) divide further by \(g\) on the face, equivalently use the full Hessian divided by the full character nearby. It is the log Hessian plus the square of the log gradient. The constant matrix now has rank two. Its two null directions are \(n\) and
\[
         k'=k-(d/b_u)D_u,\qquad
         d=(b_{xy}-D\log g)(k)=b_y+O(y),
\]
where \(b_{xy}=(b_x,b_y)\). The square term vanishes on both directions at order zero, so at first order their mixed entry comes just from the log Hessian. The first log layers \(Lz+u\) give
\[
           b_u Z\, kL+(b_z d/b_u) U .
\]
The first \(nn\) entry is \(R\). On the line \(R=0\) the mixed entry becomes
\[
                    b_u Z \left(kL-(d/b_z)L\right).           \tag{5}
\]
It does not vanish identically. When \(L(\zeta,0)\ne0\), use (4) and \(b_y>0\). The only exception to this unit test is a primitive cube root at \(i=3\). Then \(kL=-y+O(y^2)\). For \(p>2\), \(L=-y+O(y^2)\). For \(p=2\), (3) and (4) give \(L=(-1+12/P)y+O(y^2)\) since \((\zeta+2\zeta^2)(\zeta-1)=3\). In both cases (5) is nonzero because \(0<b_y/b_z<1\). The latter follows by comparing the positive-label height rows \((2,4,3,2)\) and \((3,6,4,2)\) at positions four and two.

On \(R=0\) the order-two coefficient of the determinant is therefore nonzero. Indeed it is an invertible complementary minor times minus the square of the mixed entry, computed in an adapted basis. But the \(x\)-derivative at \(x_1\) of the coefficient at order one is a nonzero multiple of \(R\), by simplicity of the curvature zero. The correction to this root at order \(\delta\) has a genuine pole too. This finishes the new nonreal exclusion.

## Checking the sign root

Now only genuine \(-1\) can give positive edge degrees. At any endpoint with this root there is a single zero layer. At the short center too there is just one zero layer, on its single-bond side. The first displacement of the implicit character zero starts in degree at least three at these positions, since every possible pure degree-two coefficient has phase one and mixed path costs are larger. Thus **all selected linear slopes vanish** there by exactly the single-zero-layer argument of the final C section of the double-bond proof. In detail the linear-scale diagonal on the height hyperplane has only one zero entry before restriction, so its restriction is invertible for nonzero displacement. This accounts for the full edge multiplicity two by preparation.

Hence the two short positions both have degree zero. Otherwise positive next to zero violates the neighboring triangle test in the regular simply laced proof (nonzero slopes of product one are necessary). If both were positive, \(P_3,P_4\) would be even, so \(g_S\) even and neither sign genuine.

On the long chain a positive endpoint next to zero is again impossible. If just the center has positive degree, its linear slopes along the endpoint axis must come from
\[
     Z^2+4b Z-d_0,\qquad
     b=1-\mathbf 1_{p=2}(1+2/P),\qquad
     d_0=\mathbf 1_{p=3}\,18/P .
\]
This is precisely the shared-layer calculation of the double-bond proof for the long center, where the pure single-bond coefficient is unchanged. The product-one test leaves only \(P=8,p=2\) and the putative triangle \(1+x+xy\). Its exclusion at \(x=-1/3,y=2\) from the simply laced proof applies verbatim. Omit \(z\) in face divisibility so the other omitted layer is one. Thus positivity would require both long labels even. The first equality in (1) then forces \(P_3\) odd since the sign must be genuine. The final \(F_4\) sign check of the double-bond proof now has exactly its original inputs, namely zero short degrees, positive long center degree and odd across-double label. It excludes this last possibility.

This proves the theorem. The condition still leaves open configurations in which the entire same-length pair and the first across-double neighbor are compatible at a genuine edge root, with the incompatibility appearing only at the opposite endpoint. The present moving-face argument would then have \(D(x_0,y)=0\), so its pole proof does not apply.

## Independent local checks

Run the [rational gcd check](tools/audit_f4_three_node.py) with SageMath. It generates the entire numerator by simple reflections and evaluates the two potential obstructions **without** the expansions (4). On the two-variable retained face it takes the gcd of \(g\) with the \(z^q\)-numerator layer. Separately it computes a kernel via the actual two log-Hessian entries, clears denominators in (5), and takes its gcd with \(K\). After removing any powers of \(y\), none of these common factors reaches the chosen edge root. The checks pass for both centers of \((2,3,3,2)\), for the short center of \((3,2,4,3)\), for the long center of \((3,4,4,3)\), and for the short center with the delicate cube-root cancellation \(P=12,p=2\) in \((2,3,12,2)\). These are checks of the moving-face lemma, which uses (2) locally whether or not (1) holds at both lengths.
