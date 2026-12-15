# Critical determinants in strictly dominant \(B_3,C_3\)

## Statement and normalization

Let \(G\) be simply connected of type \(B_3\) or \(C_3\), with the ordinary vector-coordinate simple roots
\[
      e_1-e_2,\quad e_2-e_3,\quad m e_3,\qquad
      m=\begin{cases}1&B,\\2&C.\end{cases}
\]
Take the irreducible character \(\Phi\) of highest weight \(\lambda\) with **all** Dynkin labels \(p-1,q-1,r-1\) positive. Write \(D\) for logarithmic derivatives and \(J=\det D^2\Phi\), the critical determinant of the [trace Springer–Cayley map](https://arxiv.org/abs/math/0109066) on the torus, up to fixed nonzero normalization by the [weight formula](https://arxiv.org/abs/1701.01538). These are complex geometric statements.

Write \(S_j(t)=1+\cdots+t^j\). For positive roots \(\beta\) put
\[
 g_\beta=
 \begin{cases}
 \gcd(p,q,m r)&\beta=e_i\pm e_j,\\
 \gcd(2p/m,2q/m,r)&\beta=m e_i.
 \end{cases}
\quad\text{and}\quad
 \Delta=\prod_{\beta>0} S_{g_\beta-1}(t^{-\beta}).
\]
**Theorem (project deduction).** The polynomial \(J\) factors as \(\Delta\) times a reduced irreducible residual factor, up to Laurent units. This holds even on the simply connected torus and on arbitrary connected finite torus covers. Every component removed in \(\Delta\) maps into a root line. The remaining divisor gives the unique nonconical divisorial branch, by [fold separation](BC3_REGULAR_SEPARATION.md). Thus the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) supplies the full matching permutations with all sum-zero shifts on the corresponding deck orbits. This statement alone does not compute possible additional totals on lifts and returns.

We prove the determinant assertion using the [middle-edge calculation](BC3_MIDDLE_EDGE.md) and the endpoint proof here. In particular the repeated-root analysis is for the actual character, without a generic perturbation. The input from representation theory is the usual Weyl alternant. No claim of publication priority is intended.

## Global binomial factors

Use the adjoint coordinates \(t^{-\alpha_i}\). Put
\[
       k=(k_1,k_2,k_3)
           =(p+q+m r/2,\ q+m r/2,\ m r/2),\qquad
       f=\Phi/t^\lambda = N/D_{\rm W}.
\]
Here \(D_{\rm W}=\prod_{\beta>0}(1-t^{-\beta})\), and \(N\) is the alternating sum over signed permutations \(v\) of \(k=\lambda+\rho\), normalized by the leading monomial. The exponents in order down the diagram are
\[
           k_1-v_1,\quad k_1+k_2-v_1-v_2,\quad
                      (\textstyle\sum k_i-\sum v_i)/m.            \tag{1}
\]
Each is a nonnegative integer. The sign is the permutation sign times the product of signs on entries.

On a root direction \(\beta\), the binomial \(t^{-\beta}=\zeta\ne1\) divides \(N\) in the adjoint ring precisely when
\[
                     \zeta^{\langle v,\beta^\vee\rangle}=1
                           \quad\text{for every }v .
\]
Indeed project the signed weights perpendicular to \(\beta\). They have equal norm, so a fiber consists of just a reflection pair, distinct because the weight is regular. Their opposite signs give the criterion by Laurent coefficient comparison modulo the binomial. The gcd of these pairings is exactly \(g_\beta\) above. On \(e_i\pm e_j\) take all sums and differences of two entries, and on \(m e_i\) take the three entries times \(2/m\). None of these nontrivial binomials divides the denominator since each root is primitive in the root lattice. Thus \(\Delta\) divides \(f\), with the listed factors reduced. In fact each occurs just once, by the same reflection-pair calculation or the simple edge string. On every such component \(D\Phi\) lies in the corresponding root line. The Hessian has rank at most two there, so \(\Delta\) divides \(j=J/t^{3\lambda}\) in the adjoint polynomial ring as well.

## Reduction to edges and local test

Use the first part of the [strictly dominant A3 proof](A3_REGULAR_DETERMINANT.md). The hypotheses there for the vertex argument are just the full three simple lowerings, the independent-column determinant expansion and Weyl invariance up to monomial of \(j/\Delta\). They all hold here. In particular \(\Delta\) has constant term one, and under any Weyl element changes only by a unit. Write \(\lambda=\sum_i a_i\alpha_i\), so
\[
 a_1=\lambda_1,\quad a_2=\lambda_1+\lambda_2,\quad
 a_3=(\lambda_1+\lambda_2+\lambda_3)/m
\]
in terms of vector entries \(\lambda_i\). The vertex argument singles out **one** irreducible factor, shared by all chambers, with leading term \(\sum_i a_i^2\prod_{j\ne i}x_j\) in the coordinates \(x_j=t^{-\alpha_j}\). Every possible extra factor must have a nonzero edge root. Once these are excluded, the winding tests with orders \((1,1,1)\) and permutations of \((2,2,1)\) prove irreducibility also on all covers.

Use \(x\) for the edge coordinate and \(y,z\) for the others. For remaining index \(l\), put \(L_l=\sum_{h=0}^{-\langle\alpha_l,\alpha_i^\vee\rangle}x^h\). The normalized character starts with \(S(x)(1+yL_y+zL_z)\) modulo \((y,z)^2\), where \(S=S_{d_i}\) and \(d_i\) is the unshifted edge label. Indeed (1) has no positive exponent one in \(y,z\) since the shifted labels are at least two. Alternatively each deficit is a nonnegative sum of shifted simple lowerings by telescoping along a reduced reflection word. The log linear coefficients of the denominator inverse account for \(L_y,L_z\) by root strings. Therefore the first edge term of \(j\) is
\[
             W S(a_z^2 L_y y+a_y^2 L_z z),\qquad
             W=S^2 D_x^2\log S.                                  \tag{2}
\]
The nonzero roots of \(W\) are simple and off the unit circle. None supplies another factor, by the local irreducibility calculation at (5) of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md). The same sign comparison uses \(2a_i-\sum_{l\ne i}(-\langle\alpha_l,\alpha_i^\vee\rangle)a_l=d_i\). Divide (2) by \(S_{g_{\alpha_i}-1}(x)\) to test edge roots of the residual determinant.

The [middle edge](BC3_MIDDLE_EDGE.md) is treated separately. For either end take \(y\) adjacent and \(z\) the opposite end. Then \(L_z=1\), so only simple roots \(x_0\ne1\) of \(S\) not removed by \(\Delta\) need consideration. For use here we recall the exact local tests from the A3 proof. Put \(w=f/S'(x_0)\), write \(x=x_0\exp X(w,y,z)\), and \(X_0=X(0,y,z)\). Set
\[
 \mathcal D=x\partial_x f,\quad
 c=(a_y,a_z)^t+a_i\nabla X-\nabla\log\mathcal D ,
\]
where \(\nabla\) and double primes are log derivatives and log Hessians in \(y,z\) holding \(w\) fixed. Use \(c^\perp=(c_z,-c_y)^t\). Then
\[
 \begin{split}
 j&=B_0+wL+w^2R,\qquad R\in(y,z),\\
 B_0&=\mathcal D^3(c^\perp)^t X_0'' c^\perp
                           + h_* \mathcal D^2\det X_0'',\\
 L&\equiv -S'(x_0)\mathcal D^2(c^\perp)^t
                        (\log\mathcal D)'' c^\perp
                              \pmod{\mathfrak a}.
 \end{split}                                                       \tag{3}
\]
Here \(h_*\) is regular, \(\mathfrak a\) is the monomial ideal generated by the support of \(X_0\), and right-hand expressions for \(B_0,L\) are evaluated at \(w=0\). The formulas come from using log directions tangent to levels of \(f\) in the Hessian, independent of the root system. By (2), \(L\) has linear part proportional to \(a_z^2 L_y(x_0)y+a_y^2 z\).

Any extra edge factor must be locally a graph \(w=\psi(y,z)\), \(\psi(0)=0\), since the edge multiplicity is at most one. Hence
\[
                         \psi(L+\psi R)=-B_0 .                      \tag{4}
\]
In particular the linear part of \(L\) divides the first part of \(B_0\). If \(X_0\) starts with a pure power of \(y\) times a nonzero scalar, (3) gives the same pure leading monomial in \(B_0\). This excludes such a graph since the coefficient at \(z\) is nonzero.

A stronger divisibility observation will be useful. If \(B_0\) is divisible by \(Y=y^A z^B\) and \(L(y,0)\) has order \(s<A\), then \(Y\) divides \(\psi\). Indeed \(y\) does not divide \(L+\psi R\), so \(y^A\) divides \(\psi\). Now \(z\) cannot divide \(L+\psi R\) since on \(z=0\) its leading term remains that of \(L\). Thus \(B_0/Y\) must vanish on the entire smooth germ \(L+\psi R=0\), whose first term as a graph \(z=z(y)\) is given by that of \(L(y,0)\) and the nonzero linear \(z\)-coefficient.

## First edge

Take \(x=x_1,y=x_2,z=x_3\), so \(L_y=1+x\) and \(x_0^p=1\). In (1) at \(x_0\), terms with \(v_1-v_2\) divisible by the order cancel in pairs under swapping the first two positions. If \(x_0^q\ne1\), the assignment \((k_1,k_3,k_2)\) and its swap give a nonzero term of order \(y^q\). Every survivor has \(y\)-exponent at least \(q\). Thus \(X_0\) starts with a nonzero multiple of \(y^q\), since solving \(N=0\) at its simple edge root preserves this first term up to scalar. This case has already been excluded.

Suppose \(x_0^q=1\), so \(x_0^{mr}\ne1\) by removal of the global factors. A surviving first pair must have opposite signs. Its sum is at most \(k_1-k_3\), and at least one entry is negated. Hence the minimal monomial is
\[
                  Y=y^{q+m r}z^r
\]
in the divisibility order, with nonzero coefficient from \((k_1,-k_3,k_2)\) and its swap. Thus \(X_0=Y\) times a unit. By (3) the same holds for \(B_0\), because
\[
             a_z(q+m r)-a_y r=a_3 q+\lambda_3 r>0 .
\]
The linear divisibility test excludes (4) unless \(x_0=-1\).

In that last case \(q\) is even, and \(mr\) odd forces B. Along \(w=z=0\) the expansion of \(\log\mathcal D\) starts up to constant with \(B_y y^2\), where \(B_y=1\) for \(q>2\) and \(B_y=-2/p\) for \(q=2\). Indeed the subsystem at \(z=0\) is \(A_2\), and at \(x_0=-1\) the denominator factors involving \(y\) give \(1-y^2\) together. The derivative of the numerator contributes the relative \(y^2\) coefficient \(-(p+2)/p\) when \(q=2\), from the first adjacent exchange and its swap. Since \(X_0\) is divisible by \(z\), there is no displacement on this slice. By (3) \(L(y,0)\) has order two. This is less than \(q+m r\), contradicting the stronger graph test since \(B_0/Y\) is a unit.

## Vector-axis edge

Now take \(x=x_3,\ y=x_2,\ z=x_1\), and put \(h=2/m\). Thus
\[
                  x_0^r=1,\qquad L_y=1+x+\cdots+x^h .
\]
At \(x_0\) pair terms of (1) by changing the sign of the last entry \(v_3\). They cancel precisely when \(x_0^{h|v_3|}=1\). If \(x_0^{h q}\ne1\), the assignment \((k_1,k_3,k_2)\) and its sign change give a nonzero leading \(y^q\). Indeed using \(|v_3|=k_2\) or \(k_1\) costs at least \(q\) in \(y\), and only the indicated pair attains this with \(z\)-exponent zero. Again \(X_0\) starts with a pure power and the graph is excluded.

Otherwise \(x_0^{h q}=1\) and \(x_0^{h p}\ne1\) by the removal of global factors. Only \(|v_3|=k_1\) contributes. Then \(v_1\le k_2,\ v_1+v_2\le k_2+k_3\), so the first monomial in divisibility order is
\[
                         Y=y^{p+q}z^p .
\]
Both bounds are attained by the pair with \(v_1=k_2,v_2=k_3\), giving a nonzero coefficient. Thus \(X_0/Y\) is a unit. The initial coefficient of \(B_0/Y\) in (3) is nonzero unless
\[
                   T=a_z(p+q)-a_y p=0 .                            \tag{5}
\]
We give some details for this possible equality before applying the graph test.

### If the tangent coefficient vanishes

Using \(a_z=\lambda_1,\ a_y=\lambda_1+\lambda_2\), write (5) as
\[
            (p-q)(\lambda_3-1)=q(q-1),\qquad
                         \lambda_3=m(r-1)/2 .                     \tag{6}
\]
This forces \(\lambda_3>1\) and \(p>q\). For the only possible \(\lambda_3<1\), namely \(1/2\), the left side is too small even for \(p<q\).

Suppose first that \(L_y(x_0)\ne0\). If \(T\ne0\) the linear test already suffices. Under (6), \(q=2\) is impossible in this situation. In B, \(x_0^{2q}=1\) but \(x_0^{2p}\ne1\) would force order four and hence \(4\mid r\). Equation (6) becomes \((p-2)(r-3)=4\), whose only possibility with \(4\mid r\) and \(2p\) not divisible by four would need odd \(p\). The positive divisors of four give none. In C, \(x_0^q=1\) would give \(x_0=-1\), contrary to \(L_y(x_0)\ne0\).

Hence \(q\ge3\), and \(\lambda_3>1\) gives \(mr\ge4\). We claim
\[
                         X_0=\mathrm{const}\cdot Y(1+O_3)
\]
in total degree, with \(O_j\) denoting terms of degree at least \(j\). In the numerator at \(x_0\) after removing \(Y\), swapping the two remaining entries costs \(q\) in \(z\) and a sign change costs at least \(m r\) in \(y\). In \(\partial_x N\) the edge coefficient has no correction below order three, since a permutation moving \(k_1\) costs at least \(p\) in \(z\), and changing the second entry from \(k_2\) with the first fixed costs at least \(q\) in \(y\). Implicit inversion gives the assertion. The relative linear terms of \(\mathcal D\) are \(L_y(x_0)y+z\), by the denominator. Now (3) and (5) show that \(B_0/Y\) has initial term proportional to
\[
                         (p L_y(x_0)y-(p+q)z)^2.
\]
Indeed contracting the Hessian of \(Y\) gives \(Y((p+q)c_z-p c_y)^2\), and the determinant term has the extra factor \(Y\) after division. This initial square shares no linear factor with \(a_z^2 L_y(x_0)y+a_y^2 z\). The linear test excludes (4).

### When the adjacent first layer vanishes

Suppose \(L_y(x_0)=0\). Then \(x_0\) is a primitive cube root in B or \(-1\) in C. The shared-root condition \(x_0^{h q}=1\) gives \(3\mid q\) or \(2\mid q\), respectively. Define
\[
       s_0=\begin{cases}3& B,\\4&C,\end{cases}\qquad
       s=\min(q,s_0),\qquad
       E=\mathbf1_{s=s_0}-\big(1+h q/r\big)\mathbf1_{s=q}\ne0 .
\]
Then at \(w=z=0\),
\[
                    \log\mathcal D=\mathrm{const}+E y^s+O(y^{s+1}).
                                                                    \tag{7}
\]
Indeed \(X_0=0\) along this slice because it is divisible by \(z^p\). In B the positive roots involving \(y\) here contribute the denominator
\((1-y)(1-x_0 y)(1-x_0^2 y)=1-y^3\).
In C they contribute
\((1-y)(1-x_0 y)(1-x_0 y^2)=1-y^4\).
The first possible numerator-derivative correction is of relative order \(q\), with coefficient \(-(q+r/h)/(r/h)\) from the pair having \(v_2=k_3,\ v_3=\pm k_2\). This proves (7).

By (3), \(L(y,0)\) has order \(s<p+q\), and the graph required by (4) for the vanishing of \(B_0/Y\) has initial term
\[
                 z=-s^2 E(a_z/a_y)^2 y^s+O(y^{s+1}).              \tag{8}
\]
If \(T\ne0\), then \(B_0/Y\) is a unit, already impossible. Hence assume (6). In particular \(p>q\).

Give \(y,z\) weights \(1,s\). Put
\[
        M=\min(q,mr),\qquad
        U=(1+h q/r)\mathbf1_{M=q}-\mathbf1_{M=mr}\ne0 .
\]
The weighted expansion is
\[
                X_0=\mathrm{const}\cdot Y(1+U y^M+\text{terms of weight }>M).
                                                                   \tag{9}
\]
To see this, at \(x_0\) the first contributing signed pair has \(v_1=k_2,v_2=k_3\). After removing \(Y\), changing the sign of \(v_2\) contributes exactly \(-y^{m r}\) since \(x_0^r=1\). Changing \(v_1\) costs at least \(q\) more in \(z\). In \(\partial_x N\), any term with \(v_1\ne k_1\) has positive \(z\)-order at least \(p>q\). The remaining derivative series has first correction \(-(1+h q/r)y^q\) as in (7). The leading monomial of the implicit displacement has weight greater than \(M\), so the quadratic and higher corrections from inversion cannot affect (9).

On (8), \(\log\mathcal D\) before restriction has first nonconstant weighted part \(z+E y^s\). The \(z\)-coefficient is one since the opposite end is nonadjacent. Thus using \(a_z/a_y=p/(p+q)\), the first term of \((p+q)c_z-p c_y\) is
\[
                s E\left(p+\frac{s p^2}{p+q}\right)y^s .
\]
Apply (3) to (9). Up to a common unit the only candidates for the first term of \(B_0/Y\) on (8) are
\[
       s^2 E^2\left(p+\frac{s p^2}{p+q}\right)^2 y^{2s},
          \qquad U a_z^2 M^2 y^M .                                \tag{10}
\]
The first comes from the square for the \(Y\) monomial, and the second from the \(y^M\) correction since its transverse exponent pairing changes by \(a_z M\). Higher weighted terms stay higher under log derivatives. The determinant term after division is divisible by \(Y\), whose weight is \(p+q+sp>2s\).

The smaller order in (10) wins unless \(M=2s\). Even then the two coefficients have the same sign except if \(mr=2s<q\), when \(U=-1\), \(E=1\). In B this requires \(r=6,\ q\ge9\), since \(3\mid q\). In C this requires \(r=4,\ q\ge10\), since \(q\) is even and \(q>2s\) forces \(s=4\). In these respective cases \(a_z=p+q+1/2\) and \(p+q+1\). Equation (6) gives \(p/(p+q)>4/5\) in both cases. Thus with \(v=p/(p+q)\),
\[
              v+s v^2> 2a_z/(p+q) .
\]
This rules out equal absolute values in (10). In every case \(B_0/Y\) is nonzero on (8), contradicting the necessary graph identity.

This finishes both endpoint tests. Together with the middle test and the vertex and winding arguments, it proves the determinant assertion. The use of the moving vector \(c\) in (3) and (10) is important. Freezing its constant value would lose the decisive term when (5) holds.

## Independent checks at the tangent cancellation

Run the [vector-axis audit](tools/audit_bc3_endpoints.py) from this directory.

~~~sh
sage -python tools/audit_bc3_endpoints.py
~~~

It tests ten actual signed alternants over cyclotomic fields, all satisfying the cancellation (5). It substitutes the indicated leading graph term, solves the numerator equation for \(x\) to the required order, and verifies the residual is zero through that precision. The logarithmic Hessian is computed before implicit differentiation, directly from all signed terms and the positive roots supplied by the root system. On \(N=0\) its normalized expression up to a unit is
\[
     D^2 N-b(DN)^t-(DN)b^t,\qquad b=\mathbf a+D\log D_{\rm W}.
\]
The checks cover both systems, a nonvanishing adjacent layer, and all comparisons in (10), including both signs when orders tie. In the two possible negative-coefficient tie patterns tested, at \((p,q,r)=(100,12,6)\) in B and \((55,10,4)\) in C, the determinant orders are exactly 418 and 293 on the test arcs. All tests passed. These sample arcs corroborate the leading calculations. The graph obstruction for arbitrary higher-order terms uses the weighted proof above.
