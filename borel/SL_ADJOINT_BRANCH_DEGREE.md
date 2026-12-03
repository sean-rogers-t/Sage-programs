# The branch degree of the effective adjoint Springer–Cayley map in type A

Fix \(n\ge3\) and \(C=\{c\in\mathbb C^n:\sum c_i=0\}\). On the diagonal torus modulo scalars, consider the rescaled adjoint Springer–Cayley map
\[
 c_i=\sum_{j=1}^n(z_i/z_j-z_j/z_i).
\]
Let \(\Delta\subset C\) be the **reduced branch hypersurface of the normalization of \(C\) in the effective torus function field**. This definition includes values where inverse points leave the torus. Its projective degree and its multiplicity at \(0\) are
\[
 \boxed{\deg\Delta=n(2^n-4)},\qquad
 \boxed{\operatorname{mult}_0\Delta
  =(n-1)(2^{n-1}-4)+E_n},
 \quad E_n=\begin{cases}\binom n{n/2}&n\text{ even},\\0&n\text{ odd}.\end{cases}
\]
Here multiplicity zero means \(0\notin\Delta\). In particular a general radial line \(c=t a\) meets \(\Delta\) in exactly \((n+1)2^{n-1}-4-E_n\) distinct nonzero values; every such value is a simple fold. The reduced divisor and its degree refer to the labeled Cartan. On a determinant-one cover the additional central isogeny has its own ramification. For \(n=2\), the effective map \(z\mapsto z-z^{-1}\) on the ratio coordinate has two simple branch values away from zero.

The key input from the [effective monodromy proof](SL_ADJOINT_EFFECTIVE_MONODROMY.md) is geometric: every irreducible component of \(\Delta\) has a unique simple fold at its general point, and the radial vector is transverse there. The degree computation also uses Riemann–Hurwitz for smooth curves in characteristic zero and the Hilbert series of a complete intersection. Coss–Hauenstein–Hong–Molzahn, Corollary 4.4, compute the generic root count in the related rank-one coupling problem. The branch degree and origin multiplicity below follow from separate line-section calculations for the fixed uniform coefficients. [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) · [Coss–Hauenstein–Hong–Molzahn](https://arxiv.org/pdf/1705.06568)

## A line through the origin

Choose a general direction \(a\in C\). The normalization above this line is the smooth projective curve
\[
 v_i^2=a_i^2+4u,\qquad t=\frac{\sum_i v_i}{2u}.
\]
This follows from the finite equations \(y_i^2=c_i^2+4P,\ \sum y_i=2P\) by putting \(P=t^2u,\ y_i=t v_i\) away from \(t=0\). The square classes over \(\mathbb C(u)\) are independent, since the \(a_i^2\) are pairwise distinct. Thus the cover of the \(u\)-line is connected of degree \(2^n\), with inertia of order two at the \(n\) points \(-a_i^2/4\) and at infinity. Its genus is \(1+2^{n-2}(n-3)\). The degree \(d=2^n-2\) map to the \(t\)-line has simple poles at the mixed-sign points above \(u=0\). The two uniform-sign points there map to \(\pm\sum1/a_i\), generically finite and nonzero. The total ramification of the \(t\)-map is therefore \((n+1)2^{n-1}-4\).

At \(u=\infty\) put \(u=q^{-2}\). Signs \(\epsilon\) modulo simultaneous negation label the \(2^{n-1}\) points there. Expanding gives
\[
 t=q\sum_i\epsilon_i+\frac{q^3}{8}\sum_i\epsilon_i a_i^2+O(q^5).
\]
The unbalanced signs are unramified. Balanced signs, possible for even \(n\), have index three on a general direction. The quadratic coefficient is not identically zero on \(C\): specialize two entries with the same positive sign to \(1,-1\) and the others to zero. Exactly \(\tfrac12\binom n{n/2}\) points have index three, contributing \(E_n\). It remains to exclude ramification above \(t=0\) at finite nonzero \(u\).

At a point where one \(v_j=0\), the other \(v_i\) are nonzero because the squares \(a_i^2\) are distinct. The local coordinate \(v_j\) gives \(d(\sum v_i)/dv_j=1\), so \(t=0\) is unramified. Otherwise, a ramification at \(t=0\) would require both \(\sum v_i=0\) and \(\sum 1/v_i=0\), from the derivative with respect to \(u\). Write \(w^2=4u\) and \(z_i=(v_i+a_i)/w\). Each \(z_i\) is nonzero and \(z_i^2\ne-1\), and
\[
 a_i=\tfrac w2(z_i-z_i^{-1}),\qquad v_i=\tfrac w2(z_i+z_i^{-1}).
\]
The three necessary equations are now
\[
 \sum_i z_i=0,\qquad \sum_i z_i^{-1}=0,\qquad
 \sum_i\frac{z_i}{z_i^2+1}=0.                                           \tag{1}
\]
They are symmetric. Write \(f(X)=\prod_i(X-z_i)\). The first two conditions remove its \(X^{n-1}\) and \(X\) coefficients, leaving an irreducible open coefficient space of dimension \(n-2\). The last condition is the vanishing of
\[
 -\frac12\left(\frac{f'(i)}{f(i)}+\frac{f'(-i)}{f(-i)}\right).
\]
For odd \(n\) this function is nonzero on \(f=X^n+b\) with general \(b\): the two derivative values agree and are nonzero, while the two reciprocals have nonzero sum. For even \(n\ge6\), take \(f=X^n+X^3+b\). As \(b\) tends to infinity the sum of the log derivatives has leading term \(-6/b\). Hence (1) cuts a locus of dimension at most \(n-3\), including in ordered-root space because the coefficient map is finite. The projective direction \([a_i]=[z_i-z_i^{-1}]\) is already determined by the \(z_i\); the free scalar \(w\) supplies no projective parameter. The direction space has dimension \(n-2\), so a general direction avoids all those points. For \(n=4\) the polynomial \(f=X^4+pX^2+b\) is even, and its roots occur in opposite pairs. The corresponding \(a_i\) also occur in opposite pairs, contradicting the chosen distinct squares. This handles the exceptional dimension without an independence assumption.

Thus the only ramification at zero is the explicitly counted contribution \(E_n\). Elsewhere a general ray avoids base sets of codimension at least two. It meets each divisorial branch transversely away from the origin by the radial normal calculation. This gives the asserted number of distinct nonzero branch points.

## A translated line

On a general affine line \(c=t a+b\), let \(s\) homogenize \(t\). Eliminating \(P\) gives the following curve \(\Gamma\subset\mathbf P^{n+1}\):
\[
 y_i^2=(a_i t+b_i s)^2+2s\sum_jy_j,\qquad i=1,\ldots,n .
\]
Projection to \([t:s]\) has no basepoint, since setting \(s=t=0\) forces every \(y_i=0\). Fibers are finite by the monic equations on \(s\ne0\) and by the distinct sign choices at \(s=0\). Thus the \(n\) quadrics form a complete intersection and \(\deg\Gamma=2^n\). At infinity every \(y_i=\pm a_i\) in the chart \(t=1\); the diagonal Jacobian in the \(y_i\) is invertible. All \(2^n\) points there are unramified. The Hilbert series \((1+z)^n/(1-z)^2\) gives
\[
 p_a(\Gamma)=1+(n-2)2^{n-1}.
\]

The complete intersection contains the two lines \(y_i=\pm(a_i t+b_i s)\). They are disjoint for a general affine line when \(n\ge3\). Its remaining curve \(R\) is smooth: on \(P\ne0\) use the smooth torus chart and a transverse line at a general simple fold; at unramified points use étaleness. The omitted locus in the base has codimension at least two. At \(P=0\) the mixed-sign chart is smooth and unramified at a general point of its supporting hyperplane. The one-zero-coordinate chart is étale. On a uniform-sign chart the local equation is \(P(F/P)=0\), with \(F=2P-\sum y_i\) and \(F/P\) regular at \(P=0\). The two local factors correspond to the tautological line and \(R\). At infinity the preceding Jacobian covers all signs. The complete intersection has no embedded components and is generically reduced, so the union has its reduced scheme structure.

Each tautological line meets \(R\) at exactly \(n\) simple points: their equation is \(\sum 1/c_i=\pm1\). After clearing denominators this is
\[
 \sum_i\prod_{j\ne i}c_j=\pm\prod_j c_j .
\]
On the open with nonzero coordinates this hypersurface is smooth by its nonzero radial derivative. The locus added at zero coordinates has codimension at least two on \(C\), and the polynomial has degree \(n\) with a nonzero leading term on a general line. Consequently a general line meets it transversely in \(n\) points. This transversality makes \(P=F/P=0\) into a simple intersection of the two local branches. There are no intersections at infinity. Subtracting the two lines and their \(2n\) nodes by additivity of Euler characteristic gives
\[
 p_a(R)=p_a(\Gamma)+2-2n=(n-2)(2^{n-1}-2)-1 .
\]
Riemann–Hurwitz, or its sum over components, gives \(2p_a(R)-2+2d=n(2^n-4)\). Each branch is a distinct finite simple branch on the general translated line. This proves the degree of the reduced branch divisor. Finally a general radial line avoids its projective closure at infinity, so subtracting the nonzero intersections computed above gives its intersection multiplicity at the origin. Along a general direction this is the ordinary multiplicity of a hypersurface.

## Independent checks and limits

For \(n=3,4\), respectively, the [radial certificate](tools/check_sl_effective_monodromy.py) gives \(12,30\) simple nonzero values. A separate [translated-line calculation](tools/check_sl_affine_branch_degree.py) builds the signed norm in \(P\), removes the two tautological factors, and counts roots of multiplicity one in its exact discriminant over \(\mathbb Q\). It gives \(12,48\) simple values in those ranks. Thus the first two origin multiplicities are \(0,18\), respectively. In rank \(n=4\) the normalized radial curve has ramification contribution \(6\) at zero; the branch hypersurface has multiplicity \(18\) there. These quantities measure different intersections.

The [critical-root coefficient argument](SL_ADJOINT_BRANCH_IRREDUCIBILITY.md) separately proves that this reduced hypersurface is irreducible for every \(n\ge3\). Its tangent cone at the origin and its singularity types away from generic branch points remain open here.
