# A lowest-scale obstruction for type D spin lifts

We use the notation of the [lift proof](D_STABLE_SPINOR_TRANSFER.md). This note gives further project deductions about its unresolved kernel total. They concern actual weight characters. The character formula, normalization and the reason escape matters are proved in the [stable spinor theorem](D_STABLE_SPINOR_MONODROMY.md) and its lift proof.

## Which escape would matter?

An odd contribution at a wall would give an oriented effective Puiseux cycle with nontrivial lift translation, fixed as a set by real conjugation. On its unique lifted inertia cycle all vector coordinates go to zero or infinity. Invert those going to zero and change chirality if necessary. Now the \(x_i=t_i+t_i^{-1}\) all diverge, with real nonzero limiting ratios among positions having the same pole order. The common scale for such positions may be taken to be one of those \(x_i\), even if its own leading coefficient is nonreal.

Write the stable B tensor character as \(L+K\), grouping ordinary degrees congruent to \(k=|\lambda|\) and \(k-1\) respectively modulo two. Then the D spinor potential, up to a constant, is
\[
 P G=P(A L-B K),\qquad P=P_+,\quad p=\pm P_-/P,\quad A=1+p,\ B=1-p.
\]
The sign accounts for chirality after the inversions. We have
\(p=\pm\exp(-\sum_i\operatorname{arctanh}(2/x_i))\), using the small arguments at infinity. Bounded gradient implies regular potential by the logarithmic residue argument. It gives
\[
 G=O(1/P),\qquad
 (x_i^2-4)(A L_i-B K_i)-B L+A K=O(x_i/P),              \tag{1}
\]
where subscripts are ordinary \(x\)-partials. We also have
\(x_i\partial_i G=O(1/P)\), by differentiating \(P G\), since the logarithmic derivatives of \(P\) in these coordinates are bounded and \(x_i/y_i\) stays bounded.

## A common dilation test

When \(p\to-1\), put \(\alpha=A/B\) and \(\mathcal E=\sum x_i\partial_i\). Introduce degree corrections \(L_*=(\mathcal E-k)L\), \(K_*=(\mathcal E-k+1)K\). Apply \(\mathcal E-k+1\) to \(G/B\). We get
\[
 (\alpha+\mathcal E\alpha)L+\alpha L_*-K_*=O(1/P).      \tag{2}
\]
This test retains the first lower weights that would be lost in a leading-face argument. If every pole magnitude is at least on scale \(S\), write \(z_i=S/x_i\), \(\sigma_h=\lim\sum_i z_i^h\). Then
\[
 \lim S\alpha=\sigma_1,\qquad
 \lim S^3(\alpha+\mathcal E\alpha)=
          \frac23(\sigma_1^3-4\sigma_3).                  \tag{3}
\]
Indeed \(\alpha=\tanh(\tfrac12\sum_i\operatorname{arctanh}(2/x_i))\), whose linear reciprocal part drops out and whose cubic part gets multiplier \(-2\). Formula (3) does not require any rate of convergence of the ratios.

## Excluding any trailing column with nonvanishing prefix

Let \(S\) be the pole scale of the \(\ell(\lambda)\)-th largest position. Let \(h\) positions be strictly faster and put \(m=n-h,\ j=\ell(\lambda)-h\). Assume

* the last \(j\) nonzero rows of \(\lambda\) have length one,
* the product \(H\) of the ordinary Schur characters on the faster blocks is nonzero at their limiting alphabets. Each block uses the consecutive parts in the corresponding positions, and its own common scale.

An empty prefix is allowed. For \(m\ge4j+9\) there is **no such real-ratio escape with bounded gradient**. In particular this applies throughout the stable rank range whenever the two hypotheses hold. The conclusion also treats unequal faster scales and arbitrary prefix diagrams.

### Character layers

Write \(D\) for the product of powers of the faster scales, using the sum of the parts in each faster block as exponent. On the \(S\)-scale alphabet \(Y\) of nonzero limiting ratios write \(e_i=e_i(Y)\) for elementary functions, with negative indices zero. There are at least \(j\) letters. Among the last \(m\) positions some may initially have smaller order, hence limiting ratio zero. We have
\[
 \begin{array}{ll}
 L/(D S^j)\to H e_j,& K/(D S^{j-1})\to H e_{j-1},\\
 L_* /(D S^{j-2})\to-2H(m-j+2)e_{j-2},
 &
 K_* /(D S^{j-3})\to-2H(m-j+3)e_{j-3}.                 \tag{4}
 \end{array}
\]
Derivatives in any of the last \(m\) positions have the differentiated limits on dropping one power of \(S\) (include zero letters before differentiating).

Here is a justification using only the highest-weight face rule. Assign positive grades to faster positions, constant on blocks and strictly decreasing, and grade zero to all remaining positions. Maximal-grade weights are obtained using just lowering roots of grade zero in the highest-weight module. Thus the maximal face character is a product of ordinary GL characters on faster blocks and the B character of the trailing column in rank \(m\). This follows directly from PBW and highest-weight theory for the grade-zero Levi. In the polynomial in the \(x_i\), the highest graded part replaces faster \(t_i\) by \(x_i\) in this product. Indeed a monomial in the faster \(x_i\) has unique highest term in the corresponding \(t_i\), and the other variables retain their full character. The remaining B factor is the exterior character
\[
         [w^j]\,(1+w)\prod_{i>h}(1+x_i w+w^2).
\]
To verify the estimates even for terms below this face, scale every position by \(S\) and each faster one further by its block scale divided by \(S\). For every strict block cutoff the degree in positions up to that cutoff is bounded by the corresponding prefix sum of parts. This follows by taking grade one up to the cutoff and zero afterwards. In each fixed total degree, terms with a deficit at any cutoff therefore disappear in the scaled limit, by writing the faster rescalings as successive diverging ratios. Terms with all prefix equalities are precisely the indicated maximal part. Its leading and next elementary terms give (4). This proves the bounds for the degree corrections even if the lowest displayed coefficient vanishes.

### First restrictions on the last block

If \(|AS|\to\infty\), (1) at the \(S\)-positions would force all derivatives of \(e_j\) to vanish there. This is impossible, as explained in the [face argument](FACE_NONDEGENERACY_CLASSIFICATION.md). Otherwise \(p\to-1\) and \(a=\lim S\alpha\) exists. The value equation gives \(a e_j=e_{j-1}\), hence \(e_j\ne0\) by real-rooted interlacing. In detail, consecutive coefficients of a real-rooted polynomial with nonzero constant cannot vanish in the range in question. A repeated zero at zero of a derivative would have to come from an original zero. Now no position can be slower. At such a position (1) would leave \(-B L\) uncanceled at order \(D S^j\), using the differentiated bounds of (4).

Thus \(Y\) has all \(m\) letters. At each position of this scale (1) becomes
\[
       Y_i^2(a e_{j-1}^{(i)}-e_{j-2}^{(i)})=e_j,
       \qquad (1+aY_i)e_j^{(i)}=0,                         \tag{5}
\]
by \(a e_j=e_{j-1}\). Omission of a letter is denoted by a superscript. Also \(a=\sigma_1\). To apply (2), note that \(1/P=o(|D S^{j-3}|)\) since all \(m\) positions have scale \(S\) and \(m\ge4j+9\). Equations (2)–(4) now give
\[
     (a^3-4\sigma_3)e_j
      -3a(m-j+2)e_{j-2}+3(m-j+3)e_{j-3}=0.                \tag{6}
\]

### An integer contradiction

Use the reciprocal alphabet \(V_i=1/Y_i\), write \(E_i=e_i(V)\), and \(M=m-j\). Then \(E_M\ne0\), \(E_{M+1}=a E_M\), and (5) gives
\((a+V_i)E_{M-1}^{(i)}=0\). Since
\(\sum_i V_i E_{M-1}^{(i)}=M E_M\ne0\), we have \(a\ne0\).
For each integer \(b\ge1\),
\[
     \sum_i V_i^b E_{M-1}^{(i)}
                       =(-a)^{b-1} M E_M .
\]
Expanding omitted coefficients using this identity gives
\[
 \begin{split}
 (M+2) E_{M+2}&=((M+1)a^2-\sigma_2)E_M,\\
 (M+3) E_{M+3}&=a E_{M+2}
      +(-a\sigma_2+\sigma_3+M a^3)E_M.
 \end{split}
\]
For instance expand \(\sum_i V_i E_{M+1}^{(i)}\) and then
\(\sum_i V_i E_{M+2}^{(i)}\). Replacing \(e_{j-l}/e_j\) by \(E_{M+l}/E_M\) in (6) yields
\[
                  (M-1)a^3-3a\sigma_2-(M+2)\sigma_3=0.   \tag{7}
\]

All \(V_i\ne-a\) have a common value. Indeed two distinct such letters would make both omissions \(E_{M-1}^{(i)}\) vanish. Subtracting first, and then using either omission, would force two consecutive coefficients to vanish in the doubly omitted real-rooted product, impossible since \(2\le M\le m-1\). Normalize \(-a=1\). If it occurs \(b\) times, the remaining \(c=m-b>0\) letters are all \(-r\), with \(r=(b+1)/c>0\) since their combined sum with the ones is \(-1\). Equation (7) simplifies to
\[
       (b+1)\big((M+2)r^2+3r-(M-1)\big)=0 .
\]
Hence \(r=(M-1)/(M+2)\). It follows that the integer \(c-b-1\) equals \(3(m+1)/(2M+1)\). But
\[
              1<\frac{3(m+1)}{2m-2j+1}<2
\]
for the stated \(m\). This proves the exclusion.

## Necessary vanishing for every diagram on its fastest block

Here no prefix or suffix hypothesis is used. Take the largest scale \(R\), with alphabet \(X\) of nonzero real limiting ratios. Regard this as the full alphabet padded with zeroes. Put \(s=s_\lambda\) in the ordinary symmetric-function variables \(c_j=p_j/j\), and let a prime denote \(\partial_{c_1}\) before specialization.

**Necessary condition for an odd wall.** At the real leading alphabet of any qualifying conjugation-fixed cycle on such a wall,
\[
                     s(X)=s'(X)=0.                         \tag{8}
\]
Moreover, either all fastest-position partials of \(s\) vanish there, or \(s''=0\) and \(\nabla_X s'=a\nabla_X s\) for some scalar \(a\), using just the nonzero letters for the gradients. These tests are useful when the fastest block is large enough to see the diagram. If the diagram is much taller they can be automatic.

Use the top degrees \(s,s'\) of \(L,K\) in the \(x_i\), respectively. These follow from the extra eigenvalue one in B and the even degree corrections of orthogonal restriction, as in the [tensor proof](SIGNED_STABLE_SCHUR_MONODROMY.md). A derivative in a zero letter of a symmetric function evaluates its \(c_1\) derivative. We have \(L_*=O(|R|^{k-2})\), \(K_*=O(|R|^{k-3})\). The wall must have slower positions, and cannot have just two scales both with even multiplicity, by the [residue norm obstruction](D_STABLE_SPINOR_TRANSFER.md).

First suppose \(|AR|\) stays bounded, so \(p\to-1\). Write \(a=\lim R\alpha\). Then \(a s=s'\) and \(\nabla_X s'=a\nabla_X s\) by (1) and the value equation. At any slower position the same equation, at order \(R^k\), gives \(s=0\). Hence \(s'=0\). If \(s''\ne0\), the quantity
\[
          (\alpha L_i-K_i)/R^{k-2}\longrightarrow -s''
\]
is nonzero at every slower position. Equation (1) now forces all slower positions to have the same pole magnitude with limiting ratios \(1,-1\). Indeed their squares times this common leading value must match the common \((L-\alpha K)/R^{k-2}\). The errors are negligible after division by the square of a slower position, since \(P R^{k-2}\) diverges when \(s''\ne0\). There are then equally many of each sign. This follows by multiplying \(\alpha=O(1/R)\) by the slower scale and expanding the hyperbolic tangent as in (3). Thus both multiplicities of pole magnitudes are even, an excluded wall.

Suppose instead \(|AR|\to\infty\). We first get \(s=0,\nabla_X s=0\). If \(s'\ne0\), then \(K/R^{k-1}\to s'\). At any slower position \(i\),
\((A L_i-B K_i)/(A K)\to1\). Eliminate \(L\) using \(A L=B K+O(1/P)\) in (1). The resulting relation is
\[
                   (A x_i)^2(1+o(1))= B^2-A^2+o(1)
\]
where the error \(O(A x_i/(P K))\) can be absorbed on the left if \(|A x_i|\) is unbounded. Thus \(A\to0,\ B\to2\) and \(\alpha x_i\to\pm1\) at every slower position. Now take \(S=1/\alpha\) as the slower scale in (3). We have \(|R/S|\to\infty\), \(\sigma_1=1\) and \(\sigma_3=\sigma_1\), since all limiting reciprocal letters are \(0,1,-1\). In (2), \(L\sim S K\). Dividing by \(K/S^2\) the first term tends to \(-2\). The two degree corrections vanish since \(|S/R|\to0\), and the error vanishes as well by the rank bound and \(k\ge2\) (for \(k=1\) a singular leading alphabet was already impossible). This contradiction gives \(s'=0\).

The proof of triple vanishing uses bounded \(|AR|\). A claim that \(s''=0\) without that hypothesis would require an additional argument.

## Result for every hook with odd first row

For \(\lambda=(2u+1,1^b)\), \(u,b\ge0\), the last kernel total in the [type D theorem](D_STABLE_SPINOR_MONODROMY.md) is **zero** throughout its stable range. Thus in even rank the full group consists of every permutation of the four-point blocks and exactly the translations with sum zero in \(D_0\). This holds on the ordered base, simultaneous Weyl quotient and Lie algebra by the transfer in the [lift note](D_STABLE_SPINOR_TRANSFER.md).

Suppose a wall contributes oddly. If the fastest block has fewer than \(b+1\) letters, apply the trailing-column exclusion. Its prefix factors are nonzero. On the fastest block the factor is the product of the letters times the ordinary complete homogeneous polynomial \(h_{2u}\), and on other faster blocks just the product. The complete polynomial is positive on a real nonzero alphabet, for instance by its even moment interpretation in the lift proof.

If instead the fastest block has at least \(b+1\) letters, the ordinary hook identities give
\[
 s'=h_{2u}e_b,\qquad \partial_{X_i}s=h_{2u}(X+X_i)e_b(X-X_i),
\]
where addition means duplicating that letter and subtraction omits it. These follow by taking the coefficient of \(z^{2u}w^b\) in the differentiated GL hook series \((H(z)E(w)-1)/(z+w)\), with the usual complete and elementary generating functions. Equation (8) forces \(b>0,\ e_b(X)=0\). But then \(e_{b-1}(X)\ne0\) by interlacing. Thus \(s''=h_{2u}e_{b-1}\ne0\) there. Also \(e_b(X-X_i)\) cannot vanish for any \(i\), since then \(e_{b-1}(X-X_i)\) would vanish too. Both alternatives following (8) are impossible.

The argument for odd first row does not cover every hook. An odd-degree complete polynomial may have a real zero, so that the faster prefix can vanish or both factors of \(s'\) can vanish simultaneously. Single rows of either parity are already covered in the [earlier proof](D_STABLE_SPINOR_TRANSFER.md).

The [independent checker](tools/audit_d_escape_scales.py) runs with Sage's Python. It reconstructs the first four homogeneous layers by interpolating the full B Weyl alternant after ordinary dilation for four signed alphabets, including a nonhook with two faster blocks. It also checks the cubic correction directly from the product and the integer obstruction by symbolic simplification. These are exact controls, independent of the Levi decomposition used to prove (4).
