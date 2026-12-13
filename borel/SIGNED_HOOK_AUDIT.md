# Independent checks of the stable hook argument

The [stable hook proof](SIGNED_HOOK_MONODROMY.md) uses Littlewood restriction and a moment calculation. Here are a different character proof, a second way of checking its most delicate geometric implication, and direct calculations. This is an internal mathematical audit. For the further spin and Weyl totals see the separate degree and lift work.

## Alternant proof for every hook

The Weyl character formula in the variables \(x_i=t_i+t_i^{-1}\) uses monic polynomials \(P_j(X)\) of degree \(j\), with denominator columns \(P_0,\ldots,P_{n-1}\). They satisfy the second-order recurrence \(P_{j+1}=XP_j-P_{j-1}\), starting with \(1,X+1\) in B, \(1,X\) in C and \(1,X\) in D with the single correction \(P_2=X^2-2\). Indeed strip the common half-angle or angle sine from the B or C Weyl determinants, respectively. In D use the cosine determinant since the last coordinate is zero in the range under study.

For a hook \((a,1^b)\) replace column \(n-1-b\) by \(P_{n-1+a}\), with sign \((-1)^b\) for reordering. Let \(f(X)=\prod_i(X-x_i)\), and divide \(P_{n-1+a}=fD_a+R_a\) with remainder of degree below \(n\). The character is \((-1)^b[P_{n-1-b}]R_a\), taking a coefficient in the monic basis. Hold \(X\) fixed and differentiate this interpolation polynomial in the node \(x_i\). Its derivative vanishes at all other nodes and takes value \(f'(x_i)D_a(x_i)\) at \(x_i\), by differentiating the moving evaluation. Therefore
\[
 \partial_{x_i}\chi_{(a,1^b)}
 =D_a(x_i)\,(-1)^b[P_{n-1-b}]\prod_{j\ne i}(X-x_j).
\]
The first factor is the derivative for the single row (take \(b=0\)). The second is the derivative for the single column (take \(a=1\), so \(D_1=1\)). This recovers exactly the product formula from the usual symmetric and exterior tensor characters. Distinct nodes suffice by polynomial identity. This computation also shows why a general diagram will involve a sum of products. More than one column changes, so differentiation gives cofactors of a minor of interpolation coefficients.

## Independent check on possible lost divisors

Write \(S\) for the moment Hessian, \(Q\) for the character gradient polynomial and \(T=XQ+(X^2-4)Q'\) as in the proof. The claim that the lower coefficient map has finite fibers uses only monic factorization up to fixed signs. Multiple roots can coalesce but no continuous choice of factors appears. The leading and constant coefficients of each series denominator are fixed, so the leading coefficients of the factors are never lost. Thus all divisorial moment specializations in the proof must still have image dimension at least \(l-1\).

An alternative check of the vertical obstruction works directly on a putative critical divisor dominating a branch, which is all the monodromy argument needs. Over fixed general moments there, \(T(x_i)\ne0\) for all \(i\), by freedom of the complementary coefficients of \(f\). The full logarithmic Hessian \(H\) is singular on that entire slice. At a general point choose a local kernel section \(v\). For every variation with fixed moments,
\(v^t(\delta H)v=0\). Put \(c=S V^t v\) and \(A(X)=-u(X)^t c\). From \(Hv=0\) we get \(v=-D^{-1}Vc\). The vector \(c\ne0\) since \(D\) is invertible. Substituting in the preceding differential gives
\[
 0=-c^t\,\delta(V^t D^{-1}V)\,c.
\]
This proves stationarity without reducing to an inverse Hessian, even on the rank-drop locus of \(S\). Test the free first-order polynomial variations against the principal part of \((X^2-4)A^2/T\) at a single alleged pole. Interpolation makes the variations at the other roots zero to all required orders. At the chosen pole prescribe \(\delta f/f\) to start with the power equal to the pole order. Then \(\delta(f'/f)=(\delta f/f)'\) detects its top nonzero coefficient by residue. Contradiction. The number of distinct nonendpoint root positions is consequently at most \(l-1\). Trace zero removes a further dimension whenever any such position remains, exactly as required. This argument gives no codimension count for an arbitrary coefficient map with positive-dimensional exceptional fibers.

The general-moment dimension count includes exceptional vector coordinates separately, with their contributions charged only once. Jet independence is over the complex numbers. The squarefree corank-one incidence yields simple ramification **only after** restricting to a divisor mapping onto a target divisor. Conormal comparison is applied only there. It requires transcendence of each individual sample over its own curve parameters. The original variation by \(T^2\) preserves leading terms only when \(n-l>2k\). The independent review caught the equality case. There the corrected proof uses degree \(2k-1\) Hermite variations preserving the logarithmic derivative ratios. They cannot all vanish at a sample because a common zero would constrain the ratios to a curve while their permitted affine space has dimension at least two. This repairs the bound without increasing it. These checks leave the ordered conclusions intact.

## Exact checks

Run `sage -python tools/audit_signed_hooks.py`. The [script](tools/audit_signed_hooks.py) uses determinant logarithmic derivatives in the Weyl alternant for the left side and truncated series arithmetic on the right. It checks every gradient entry and an independent second variation along a multiplicative torus line. In each of B, C and D the fifteen genuine hooks of sizes through seven at rank eleven and the six through five at rank seventeen passed over the rationals. The derivative identity holds also below the monodromy stable range. These 63 checks are controls on the character input. The group assertion depends on the all-rank geometry.
