# Degrees at the last two signed columns

This supplements the [signed exterior monodromy theorem](SIGNED_ALL_EXTERIOR_POWERS.md). Write \(N\) for the degree on the vector torus. On Spin multiply by two. In C keep \(N\). Work over \(\mathbb C\).

* For the last column \(k=n\) in B or C the vector map is finite and \(N=2^n n!\).
* For \(k=n-1\) in B, C or D the formula below computes \(N\) by binomial coefficients and ranks of explicit integer matrices. In the loss from normalized volume each singular residual zero costs exactly one sheet per signed escaping support. All such zeros are ordinary nodes. In particular the formula tests finiteness.
* For any deficit \(\ell=n-k>0\) the same calculation bounds the dimension of every residual singular locus by \(\ell-1\). It controls degeneracies and gaps in the next coefficients together. The degree loss formula given here requires deficit one or zero.

These are project deductions. The weight formula and standard exterior characters are as in the linked note. For the published Bernstein input and the proper-face test see the [general degree note](GENERAL_CAYLEY_DEGREE.md). The elementary moment argument and its hypotheses are given below. We make no priority claim.

## Formula

The polytope in vector exponents is
\[
                 |u_i|\le1,\qquad \sum |u_i|\le k .
\]
Indeed its vertices are signed indicators of \(k\)-subsets, occurring with coefficient one. Truncating a simplex in each orthant gives normalized volume
\[
              V_{n,k}=2^n\sum_{j=0}^k(-1)^j\binom nj(k-j)^n .
\]
For \(k=n-1\) put \(Z_m\) equal to the number of singular zeros of the column of length \(m-1\) on the vector torus in rank \(m\), using precisely the same generating series even in low ranks. Then
\[
         \boxed{N= V_{n,n-1}
              -\sum_{s=1}^{n-2}2^s\binom ns Z_{n-s}.}                \tag{1}
\]

Here is an explicit formula for \(Z_m\). Use \(x_i=t_i+t_i^{-1}\). Work with a real integration variable \(X\) on \([-2,2]\), and let
\[
     W_D=\frac{1}{\pi\sqrt{4-X^2}},\qquad
     W_B=(2+X)W_D,\qquad W_C=(4-X^2)W_D .
\]
Use the weight of the indicated type. The moments of \(W_D\) are zero at odd degrees and \(\binom{2j}{j}\) at degree \(2j\), so every matrix below is integral. Put \(\lambda=1\) in B and \(0\) in C,D.

Choose \(a\) pins \(-x_i=2\), \(b\) pins \(-x_i=-2\), and a partition \(d_1,\ldots,d_h\) of \(m-a-b\) into parts at least two. Include the empty partition. Write \(m_e\) for the multiplicity of a part \(e\), and set
\[
 W=(2-X)^a(2+X)^b W_{\rm type},\quad
 D_i=d_i-1,\qquad M_i=(h+1)D_i-1.
\]
For \(0\le j\le h\) form the multihomogeneous polynomials
\[
        s_j=\int W(X)(X-\lambda)X^j
                    \prod_{i=1}^h(A_i X-B_i)^{D_i}\,dX .
\]
Let \(R(v)\) denote polynomials in the \(h\) variable pairs homogeneous of degrees \(v_i\) in the respective pairs. Set \(c(a,b,d)\) equal to the dimension of the cokernel of
\[
          R(M-D)^{h+1}\longrightarrow R(M),\qquad
              (u_0,\ldots,u_h)\longmapsto \sum_j u_j s_j .           \tag{2}
\]
At \(h=0\) this is one for a zero moment and zero otherwise. Then
\[
 Z_m=
 \sum_{a,b,d}
     \frac{m!\,2^{m-a-b}}{a!\,b!\prod_i d_i!\prod_e m_e!}
       \ c(a,b,d).                                                 \tag{3}
\]
The matrix can grow quickly. The same \(c\) is also the length of the affine zero scheme of the displayed moments at \(A_i=1\). This alternative avoids building a large matrix. The equations involve no generic target.

## A Jacobi moment identity from the character

Write
\[
 \Phi=[z^k]P(z)\prod_i(1+x_i z+z^2),\qquad
 P=1+z,\ 1-z^2,\ 1
\]
in B,C,D. Extract the constant term on \(z=e^{i\theta}\), writing \(X=2\cos\theta\). The product contributes \(z^n\prod(X+x_i)\). The real part of \(z^\ell P(z)\) supplies a factor \(p_\ell(X)\) times \(W_{\rm type}/W_D\), up to nonzero scale. In particular
\[
   \Phi=\text{nonzero constant}\ \cdot
            \int W_{\rm type}(X)p_\ell(X)\prod_i(X+x_i)\,dX.
\]
In D use \(\cos(\ell\theta)\), in C divide \(\cos(\ell\theta)-\cos((\ell+2)\theta)\) by \(4-X^2\), and in B divide \(\cos(\ell\theta)+\cos((\ell+1)\theta)\) by \(2+X\). Each \(p_\ell\) is a polynomial of degree \(\ell\), with simple roots all interior by these trigonometric formulas. In particular we may take \(p_0=1,\ p_1=X-\lambda\).

At a vector point absorb pins into \(W\) as above, ignoring an overall sign. Let \(r_i\) be the distinct remaining values of \(-x_j\), of multiplicities \(d_i\), initially allowing singletons. Put
\[
 P_*=\prod_i(X-r_i)^{d_i-1},\quad Q=\prod_i(X-r_i),\quad
 Q_i=Q/(X-r_i),\qquad \rho(f)=\int W P_* f .
\]
The vector coordinate \(t\mapsto x\) ramifies exactly at pins, simply there. Thus a singular zero of \(\Phi\) is equivalent to
\[
 \rho(p_\ell Q)=\rho(p_\ell Q_i)=0\quad\text{for all }i
 \quad\Longleftrightarrow\quad
 \rho(p_\ell q)=0\quad(\deg q\le h),                               \tag{4}
\]
by interpolation. This includes \(h=0\), requiring \(\rho(p_\ell)=0\).

Set \(\sigma=4-X^2\), \(E=\sigma Q\), and
\[
 H=(\sigma'+\sigma W'/W)Q+\sigma\sum_i d_i Q_i.
\]
Integration of the derivative of \(W P_* E f\) gives
\[
                       \rho(E f'+H f)=0 .                          \tag{5}
\]
This works for polynomials and below also for simple poles where the primitive is regular inside and vanishes at the endpoints. If \(W\) has endpoint exponents \(\alpha,\beta>-1\), the polynomial inside (5) for \(f=X^j\) has degree \(h+1+j\) and leading coefficient
\(-2-\alpha-\beta-\sum_i d_i-j\ne0\). Thus the first \(h+1\) moments in degrees \(0,\ldots,h\) cannot all vanish. Otherwise every moment vanishes, contradicted by taking the polynomial with complex conjugate coefficients to \(P_*\). This uses only positivity of \(W\) on the open interval and permits complex \(r_i\).

Consequently the top columns in B,C have no singular torus zero. The same proof works at any rank and after modifying either endpoint exponent to any real number greater than \(-1\).

## The next column has only ordinary nodes

Suppose (4) holds with \(p_1=X-\lambda\). Then
\(\rho(q)=c q(\lambda)\) in degrees at most \(h+1\), with \(c\ne0\) by (5). Taking \(f=1\) gives \(H(\lambda)=0\), which rules out \(\lambda=r_i\) since \(H(r_i)=\sigma(r_i)d_i Q_i(r_i)\ne0\). Thus \(E(\lambda)\ne0\). Taking \(f=X-\lambda\) proves the evaluation cannot hold in degree \(h+2\). In particular
\[
                       \rho((X-\lambda)X Q)\ne0.                   \tag{6}
\]

Take \(r\) among the \(r_i\) or a pinned endpoint and put \(f=(X-\lambda)/(X-r)\) in (5). The pole cancels against \(E\). At a pinned endpoint \(W\) already vanishes there since its exponent increased by at least one. Polynomial division and (4) give
\[
 0=\frac{c E(\lambda)}{\lambda-r}
          + (H-E/(X-r))(r)\ \rho\!\left(\frac{X-\lambda}{X-r}\right).
                                                                    \tag{7}
\]
Indeed \(E/(X-r)\) has degree \(h+1\), and the polynomial quotient of \(H-E/(X-r)\) by \(X-r\) has degree at most \(h\). If \(r=r_i,\ d_i=1\), the multiplier of the last integral is zero and the integrand of (5) has no pole. In this case omit the entire last term in (7), including its potentially undefined integral. This gives a contradiction. Thus every free block has size at least two.

For a free block, (7) now shows the mixed \(x\)-partial in two distinct positions of that block is nonzero, since up to nonzero scale it is
\[
 \rho\!\left(\frac{(X-\lambda)Q_i}{X-r_i}\right)
             =Q_i(r_i)\rho\!\left(\frac{X-\lambda}{X-r_i}\right).
\]
Between distinct blocks it vanishes by (4). A first \(x\)-partial at any pin is likewise nonzero, using \(Q(r)\) instead of \(Q_i(r_i)\). In torus coordinates this proves Hessian invertibility. Each pin gives a nonzero diagonal term and no mixed terms. On free blocks we may use the étale \(x\)-coordinates, giving a zero diagonal and one nonzero constant off the diagonal of each block. Thus all singular zeros are isolated ordinary nodes. Equation (6) will exclude higher loss at a node.

### The matrix count

Consider (2) on the product of projective lines. In any solution all \(A_i\ne0\) and the \(B_i/A_i\) are distinct and avoid both endpoints. Indeed discard any nonzero constant factors, merge repeated finite roots by adding exponents, and absorb factors at endpoints into \(W\). For each remaining exponent \(e\) use a block of size \(e+1\). If any of these reductions were needed, the new number \(h'\) of free blocks would be smaller than \(h\). The moments then give (4) through degree \(h'+1\), impossible by (6). This argument allowed arbitrary increased endpoint exponents.

In the remaining chart (4) identifies the solutions precisely with the ordered free values of singular zeros for the given pattern. They are reduced. Indeed (4) changes generators by an invertible matrix locally, yielding the value and one partial per block. The partials have nonsingular derivative in the block variables by the off-diagonal Hessian computation, since \(d_i-1\ne0\). This proves the claimed affine length assertion.

For the matrix version use the Koszul complex on the \(h+1\) sections and twist by \(M\), placing the cokernel in degree zero. Every term is acyclic for higher cohomology by the product formula, since its coordinates are at least \(-1\). Every homology sheaf is supported on the finite common zero set by local contraction off that set, so these sheaves likewise have no higher cohomology. Computing hypercohomology either way identifies the cokernel on global sections with the global sections of the twisted quotient on that finite scheme, of dimension its length. This proves (2). Counting assignments of coordinates to pins and blocks and taking the two distinct torus lifts at every free position gives (3). Only equal-size blocks require a factorial correction.

## From boundary nodes to actual degree

Consider a nonzero valuation direction. Flip signs individually so escaping coordinates go to infinity. If at least \(k\) escape, the leading face is a monomial in the largest coordinates times an ordinary elementary polynomial in the tied coordinates at the cutoff. This follows also directly by selecting the largest \(k\) absolute exponents against the direction, as the other weights have smaller pairing. A positive-degree elementary polynomial has no common logarithmic derivative zero on its torus. The sum of the ordinary derivatives gives a nonzero multiple of the preceding elementary polynomial. Vanishing of that polynomial and all the original derivatives then forces the preceding derivatives to vanish by separating off each variable. Induct to degree one. A face consisting of a single nonconstant monomial is immediate as well.

If \(1\le s<k\) positions escape, the face is their product times the actual residual column of length \(k-s\) in \(n-s\) coordinates. Its full logarithmic derivatives vanish exactly at singular zeros of that column with the escaped positions arbitrary. The deficit \(\ell\) has remained fixed. A point escaping over bounded outputs must give such a zero by taking leading terms, also for a perturbation tending to the original coefficients if it preserves the exponent polytope. For \(\ell=0\) this proves finiteness and degree \(V_{n,n}=2^n n!\) by the proper-face test. More explicitly the valuative criterion excludes escape, a proper affine morphism is finite, and the face test gives the normalized-volume degree by Bernstein.

Now take \(\ell=1\). Perturb by \(\epsilon g\) with a general Laurent polynomial supported in the polytope. Over the parameter field the degree is \(V_{n,n-1}\). Indeed generic proper face polynomials have no critical zero on their tori, by smoothness and a weighted Euler identity with nonzero face weight. Work in Puiseux series over an algebraic closure of the generic target field. The zero-valuation points recover exactly the original degree by simple lifting at each inverse, using characteristic zero and dominance (the trace normalization has invertible derivative at the identity).

At a boundary choice with \(s<k\) put \(u_i=t_i^{-\tau_i}\to0\) for signs \(\tau_i=\pm1\) on the escaped positions, \(U=\prod u_i\), and \(R=U(\Phi+\epsilon g)\). This is regular in the \(u_i\) near zero. The original gradient equations, with unscaled targets \(\eta_i\), become on clearing the common unit off the boundary
\[
 R-u_i R_{u_i}=\tau_i\eta_i U,\qquad
 D_j R=\eta_j U\quad\text{on the remaining positions},
\]
where \(D_j\) is logarithmic differentiation. At \(\epsilon=u_i=0\) the limiting point in the remaining coordinates must be a residual node. Each \(R_{u_i}\) there has the same nonzero value \(M_*\) by (6). Indeed multiplying \(X+x_i\) by \(u_i\) in the integral gives \(1+Xu_i+u_i^2\).

The first \(s\) equations have zero derivative in the remaining coordinates. In the \(u_i\) their Jacobian has zero diagonal and constant off-diagonal \(M_*\) for \(s>1\), and is \(-\tau_i\eta_i\) for \(s=1\). The complementary diagonal block is the invertible residual Hessian. This proves unique lifting. Moreover \((Ug)|_{u=0}\ne0\) at all the finitely many nodes by generality, so every \(u_i\) has nonzero linear coefficient in \(\epsilon\) by the first equations. Each lift really is a perturbed inverse on the torus. This accounts for all losses, proving (1).

**Finiteness.** The original map at deficit one is finite exactly when \(Z_{n-1}=0\). Indeed for \(s=1\) hold the residual coordinates at any node and let \(u_1\to0\), giving bounded gradients. For \(s>1\) the same invertible Jacobian works for *every* limiting target. At zero perturbation the constant boundary point already solves the cleared equations for every moving target, precluding any other lift. This excludes every possible escape over finite values for \(s>1\). In particular a degree loss and nonfiniteness need separate tests. In C and D at \(n=4,k=3\) one has \(Z_2=2,Z_3=0\). The vector degree is \(368-48=320\) and the map is finite.

### Generic coordinate-wall behavior

For deficit one and \(Z_{n-1}>0\) the entire nonproper locus is the union of coordinate walls. Above a general point of any such wall there are exactly \(2Z_{n-1}\) escaping vector sheets, each unramified. Indeed for \(s=1\), fixing any nonzero limiting \(\eta_i\) excludes escape by the same invertible Jacobian argument. Near \(\eta_i=0\) write \(u=u_i\) and use the exact expansion at zero perturbation
\[
                 R=(1+u^2)f+u g_* ,
\]
where \(f\) is the residual character and \(g_*\) its next coefficient. The residual equations solve for those torus coordinates as functions of \(u,\eta'\), with \(\eta'\) the remaining target. Their logarithmic displacement from a node \(P\) is
\(u v+O(u^2)\), where \(v=H_f(P)^{-1}(\eta'-Dg_*(P))\). Then
\[
        \tau_i\eta_i=(u^{-1}-u) f
                      =\tfrac12 u\, v^t H_f(P)v+O(u^2).
\]
This coefficient is nonzero for general \(\eta'\), proving the count and density on the wall. The nonproper locus is closed, as seen from the boundary of the graph closure in a projective compactification of the source. On Spin each of the escaping vector sheets exchanges its two lifts since \(\prod t_i\) has order \(1\) or \(-1\). All interior vector sheets are étale there by the [irreducible nonconical branch theorem](SIGNED_ALL_EXTERIOR_POWERS.md). The logarithmic Hessian determinant \(J\) on an escaping sheet has order \(-(n-2)\) in \(\eta_i\). Indeed the residual derivative at fixed \(u\) contributes order \(-(n-1)\) to its determinant and the remaining log derivative at fixed \(\eta'\) contributes \(1\).

## Affine branch degrees

Let \(\Delta\) be a reduced irreducible polynomial defining the nonconical branch hypersurface of the [exterior theorem](SIGNED_ALL_EXTERIOR_POWERS.md), and \(b=1\) in B or \(2\) in C,D. This is the number of critical points above its general point on the vector torus. Then
\[
\begin{aligned}
 k=n\colon\qquad b\deg\Delta &= nN,\\
 k=n-1\colon\qquad b\deg\Delta &= nN+2n(n-2)Z_{n-1}
               +\sum_{s=2}^{n-2}\binom ns 2^s (n-s)Z_{n-s}.
\end{aligned}                                                     \tag{8}
\]
Here degree means ordinary total degree in ordered linear target coordinates. We compute the rational function \(\mathrm{Norm}(J)\) for the vector function field over the target field. On affine space every codimension-one order is determined by finite inverses or escapes. At a fold with \(b\) critical points above the geometric generic branch point its order is \(b\), since a reduced simple critical divisor has order one and the norm uses residue degrees. The preceding wall analysis therefore gives, up to a constant,
\[
 \mathrm{Norm}(J)=
 \frac{\Delta^b}{\prod_{i=1}^n\eta_i^{2(n-2) Z_{n-1}}},
\]
with exponent set to zero for the top columns.

### A general nondegenerate case

Suppose any \(n\)-variable Laurent polynomial has zero interior to its Newton polytope and on each proper exposed face the face polynomial has no simultaneous logarithmic derivative zero. Its logarithmic gradient is finite of degree the normalized volume \(V\). Then the norm of its logarithmic Hessian determinant is a polynomial of degree \(nV\). In particular if its only divisorial critical image is a branch hypersurface with \(b\) ordinary folds generically and no other critical points there, that branch has degree \(nV/b\). This also applies to the [signed symmetric powers](SIGNED_ALL_SYMMETRIC_POWERS.md) in their stated range.

Indeed take a generic ray \(\eta=L v\) and Puiseux series at \(L=\infty\). Every inverse has a nonzero growth vector \(a\), meaning \(t_i=L^{a_i}(\xi_i+o(1))\) with \(\xi\) on the torus. The maximum exponent pairing \(h\) with \(a\) is positive. By the face hypothesis the leading logarithmic gradient does not vanish, so \(h=1\), and \(\xi\) maps to \(v\) by the face gradient. Since \(v\) is generic and there are only finitely many faces, this face map is dominant with nonsingular derivative at all such inverses. Thus \(J\) has growth exactly \(L^n\) on every sheet. Taking their product proves the assertion, since finiteness makes the norm polynomial.

This proves the first line of (8). It also accounts for every sheet of the next column where the leading logarithmic gradient is nonzero.

### The extra sheets at infinity in deficit one

For a vanishing leading face gradient the escaping set has size \(s<k\), and the residual limit must be a node. In the earlier notation \(A=L U\to0\), since here \(h>1\) and \(U\) has growth \(L^{-h}\). Regard \(A\) first as an independent variable and solve
\[
             R-u_i R_{u_i}=A \tau_i v_i,\qquad D_j R=A v_j
\]
at zero perturbation. If \(s=1\), solve the residual equations first. The remaining coordinates have logarithmic displacements \(O(|u|+|A|)\). The first left side is \(O((|u|+|A|)^2)\) at the node, impossible since \(u=A/L\).

For \(s\ge2\) the Jacobian of the left sides in the escaped reciprocals and the remaining log coordinates is invertible as before. The unique solution satisfies
\[
 u_i=A M_*^{-1}
       \left(\frac{\sum_{\ell\ \mathrm{escaped}}\tau_\ell v_\ell}{s-1}
                          -\tau_i v_i\right)+O(A^2),
\]
with nonzero linear coefficients by genericity. Thus \(L^{-1}=U/A\) has order \(s-1\) in \(A\), giving exactly \(s-1\) sheets for each support, orientation and residual node.

To compute \(J\), call the signed left vector \(G\) (multiply each escaped equation back by \(\tau_i\)). Its derivative \(G'\) in these mixed coordinates is invertible at the limit. The actual map is \(G/U\). By the rank-one determinant formula and the change back to source log coordinates,
\[
 J=\pm U^{1-n}\det(G')
          \left(1-d\log U\cdot (G')^{-1}G\right).
\]
Along \(G=A v\) the subtracted term is \(A\,d\log U/dA\to s\). Consequently each sheet contributes growth exponent \(s(n-1)/(s-1)\) in \(L\), larger than \(n\) by \((n-s)/(s-1)\). Summing these excesses and the finite wall poles yields the second line of (8).

## What persists at arbitrary deficit

There is a uniform bound on the singular locus and on failure of the two node tests. Fix \(\ell\ge1\) and a singular zero as in (4). Let \(g\) be the largest integer such that (4) holds through degree \(h+g\), so \(g\ge0\). Count the following bad positions by **distinct values**.

* A singleton free block, or a free block with vanishing within-block mixed partial.
* A pinned value with vanishing first \(x\)-partial.

If there are \(a_*\) bad values then
\[
                           a_*+g\le \ell-1.                       \tag{9}
\]
In particular every residual singular locus has dimension at most \(\ell-1\). On each stratum of fixed pins and multiplicities use the \(h\) free block positions as coordinates. Every good block gives a nonzero diagonal derivative in its own partial equation, with zero derivatives in all other block coordinates by (4). The stratum dimension is therefore at most the number of bad free values. The finite lifts back to the vector torus preserve dimensions. This does not by itself imply a Hessian corank bound of \(\ell-1\), as many positions may share a bad value.

To prove (9), divide by \(p=p_\ell\) and interpolate the remainder at its \(\ell\) distinct interior roots \(\lambda\). By (4), through degree \(h+\ell+g\),
\[
              \rho(q)=\sum_{\lambda} c_\lambda q(\lambda)
\]
for certain coefficients \(c_\lambda\), not all zero by (5). The polynomial
\[
             T(X)=\sum_\lambda c_\lambda E(\lambda)p'(\lambda)
                                   \frac{p(X)}{X-\lambda}
\]
is nonzero. Otherwise each summand vanishes and \(c\) is supported at free values where \(E=0\) but \(H\ne0\). Apply (5) to all polynomials through degree \(\ell-1\) to obtain a contradiction. Further, (5) applied to \(f=p X^j\), \(0\le j<g\), gives
\(\sum c_\lambda E(\lambda)p'(\lambda)\lambda^j=0\). Expanding \(T/p\) at infinity gives \(\deg T\le\ell-1-g\). This also shows the gap \(g\) must be finite.

Every bad value \(r\) is a root of \(T\). This is immediate if \(p(r)=0\), since \(E(r)=0\). Otherwise take \(f=p/(X-r)\) in (5). As in (7), this gives
\[
 0=\sum_\lambda \frac{c_\lambda E(\lambda)p'(\lambda)}{\lambda-r}
      +(H-E/(X-r))(r)\,\rho\!\left(\frac{p}{X-r}\right).
\]
For a singleton omit the second term, whose multiplier vanishes. For any other bad value the integral in it is zero by the indicated vanishing partial and division of \(Q_i\) or \(Q\) as in the node argument. Thus \(T(r)=0\), proving (9). All these estimates use the actual lower coefficients through the Jacobi integral. An argument using only the leading elementary polynomial loses them.

## Independent checks and continuation

Run the [column checker](tools/check_signed_column_degrees.py) with assertions enabled.

~~~sh
sage -python tools/check_signed_column_degrees.py --full
~~~

It compares (2), affine moment lengths and direct singular-zero ideals in ranks two through five for the residual columns. The latter also test Hessian invertibility and (6) by ideal membership. The node counts in increasing residual rank are \(0,12,4,0\) in B and \(2,0,102,0\) in C and D.

I checked rank-four degree \(272\) in B and \(320\) in C,D at \(k=3\) by direct rational inverse lengths. In rank three I also used the full critical-line algebras over \(\mathbb Q\) and their characteristic polynomials on the line
\((1+2s,2-3s,3+11s)\). The distinct critical parameter counts were \(120\) in B and \(48\) in C,D for \(k=2\), and \(144\) in B and \(72\) in C for \(k=3\), agreeing with (8). Their inverse lengths at \(s=7\) agree with (1) and the top formula. The squared equations in the script recover actual inverses when target coordinates are nonzero, including at every counted critical parameter by a gcd check. Without the full option it certifies distinctness by one good reduction of the monic rational basis and the established deck upper bound. The full option, which I ran, computes the characteristic polynomials over the rationals too.

An initial test line with \(5\) in place of \(11\) met only \(114\) distinct parameters in B and \(42\) in C,D for \(k=2\). Its direction has a signed dependence. A single specialized line need not witness the full affine degree. None of the formulas relies on line counts.

The signed exterior proof also passes the following separate geometric check. On an attempted escaping competitor in the axial argument choose a tightest cluster in the **relative** separations after orienting every divergent coordinate to a pole. The normalized conormal equations on that cluster retain the finite-axis term with identical coefficient and have no uncontrolled outside terms, even when the separations are much smaller than the squared approach parameter. The limiting equal-sum obstruction applies also in that last case. For finite competitors, a free coordinate would force vanishing of a first and corresponding mixed partial, contradicting the nonzero axial output by the divided-difference identity. The remaining scalar-action argument uses the residual differential, including the faithful vector differential for \(D_2\). I found no missing competitor in this step.

For higher deficit the [full column recursion](SIGNED_COLUMN_RECURSION.md) addresses degree by allowing singular loci of positive dimension. The subsequent [escape and inertia theorem](SIGNED_COLUMN_INERTIA.md) recovers (8) and gives the general branch degree.
