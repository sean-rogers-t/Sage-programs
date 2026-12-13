# Full central rotation occurs in E6

## Result on the actual generic inverse points

Let \(G\) be simple and simply connected of type \(E_6\) over \(\mathbb C\), with Bourbaki indices, roots of squared length two, Weyl vector \(\rho\), and fundamental weights \(\omega_i\) identified with coweights. Set
\[
  \nu=4\omega_1+\omega_3,\qquad
  \lambda_m=(m-1)\rho+m\nu,\quad m\ge2.
\]
Every one of these strictly dominant weights belongs to the root lattice \(Q\). The irreducible representation thus kills the center \(C\simeq\mathbb Z/3\). Let \(d\) be the generic degree on the effective torus, so the actual inverse points come in \(d\) central triples.

**For every \(m\equiv2\bmod 3\), the geometric monodromy on actual inverse points is the full wreath product**
\[
                       C^d\rtimes S_d .
\]
This holds on ordered Cartan, simultaneous Weyl quotient, and Lie algebra bases. In particular it holds at labels \((9,1,3,1,1,1)\). In contrast every strictly dominant self-dual E6 weight has only rotations of total zero by the [self-dual theorem](E6_SELF_DUAL_SYMMETRIC.md). Thus **both answers occur in the strict chamber**. Dualizing the displayed examples preserves their abstract and permutation group, by inversion of the source and negation of the target.

The point requiring proof is a nonzero **total**. The [E6 theorem](E6_SIGNED_SESSION.md) supplies the symmetric permutation of triples and all rotations of total zero. Below we compute the rotation on a meridian of the hyperplane annihilated by \(\omega_3\), in the torus gradient target. For the other two residues of \(m\) this particular meridian has zero total. Other walls could contribute there.

We use the [Kostant–Michor trace projection](https://arxiv.org/abs/math/0109066) in [Rogers's torus coordinates](https://arxiv.org/abs/1701.01538). Write \(\Phi=\chi_{\lambda_m}\), \(F=D\Phi\) for the log gradient, suppressing its fixed invertible target identification by the trace form. The Weyl and Schur character identities, Bézout's theorem and standard field norms are classical. The total computation and local counting argument are project deductions. We make no priority claim.

## Which number measures the total?

The effective torus has lattice \(Q\). Indeed \(\rho\in Q\) and the simple-root coordinates of \(\nu\) are \((7,6,10,12,8,4)\). The representation is nontrivial, hence faithful on the Lie algebra, so every root occurs as a weight difference. Under \(X_*(T_{\rm eff})=P\) the rotation group is \(C=P/Q\). Pair target covectors with cocharacters. For a hyperplane \(H\) let \(E\) run over divisorial places over it in the effective inverse field. By the [norm argument](GENERAL_ROTATION_FORMULA.md) a positive meridian contributes
\[
        b_H=\sum_E [\mathbb C(E):\mathbb C(H)]v_E \pmod Q,
      \qquad \langle a,v_E\rangle=\operatorname{ord}_E(t_{\rm tor}^a).
\]
Indeed lifting the product of the effective points measures exactly the sum of the rotations. The product evaluated by a character is its norm. The order of that norm uses the displayed residue degrees. There is **no further ramification multiplier**. A nonzero order vector is perpendicular to \(H\) by taking the logarithmic residue of \(d\Phi=\langle F,d\log t_{\rm tor}\rangle\), as in the [hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).

Take \(H=\omega_3^\perp\). This coweight is primitive on \(Q\) and nonzero modulo \(Q\), by the inverse Cartan row \((5,6,10,12,8,4)/3\). For \(i=3,5\) let \(E_i\) denote the positive scalar sum counting valuation vectors **on the negative ray** of \(\omega_i\), with residue degrees. Weyl opposition sends \(\omega_5\) to \(-\omega_3\). Equivariance therefore gives
\[
                         b_H=(E_5-E_3)\omega_3 \pmod Q.
\]
We will obtain the integer equality
\[
        E_5-E_3=m(m-1)(10536m^3-14730m^2+6270m-785).
        \tag{1}
\]
Modulo three this is \(m(m-1)\). The two **orientations** matter. The values count radial orders, which can differ from the number of escaping sheets.

## A local rule using normals to the angular strata

Here is a reusable way to calculate those radial orders. At one of the two facets, use \(t=t_{\rm tor}^{-\alpha_i}\) as radial parameter and simple-root coordinates of the retained nodes as angular torus. Take \(t\to0\) and **all angular coordinates to nonzero finite limits**. This includes every place for that orientation since the valuation vector is a multiple of \(-\omega_i\). Write
\(\Phi=t^{-h}p(t,\theta)\), where \(h=(\lambda_m,\omega_i)>0\), \(\theta\) denotes local angular logs, and \(p\) is analytic here. We need not resolve other cones.

Suppose the zeros of \(p(0,-)\) consist of translated torus walls and possibly one smooth hypersurface transverse to their intersections. The walls persist as factors independent of \(t\), each simple. Where present, the smooth factor may deform analytically with \(t\). Stratify by the exact active walls and presence of the smooth zero. On each stratum \(S\), count the angular points at which a fixed **general** tangential target covector \(\beta\) annihilates the tangent to \(S\) in logarithmic coordinates. This is a conormal problem. In particular a positive-dimensional stratum can contribute. Counting just zero-dimensional intersections can miss whole terms.

Let \(b\) be the number of active factors there, including the smooth factor if zero. The tangent wall equations are linear forms in angular log displacement. Add a new independent variable as one linear factor when the smooth equation is active. These forms span a normal cotangent space. Let \(P_0\) be their homogeneous product on the corresponding normal space. Write \(\mu\) for the degree of its log derivative \(dP_0/P_0\) against a general covector. All products used below are essential real arrangements, with \(\mu>0\) computed explicitly later.

**Rule.** For each such angular point with \(b\ge2\), add
\[
                              (b-1)\mu                       \tag{2}
\]
to the oriented radial count. Points with fewer factors contribute nothing.

### Proof of the rule

Work over the generic point of the tangential target, with geometric points over its algebraic closure. Fixing \(\beta\) leaves a curve with radial output as a nonconstant function. More precisely use the generic inverse field as a function field in one variable over \(\mathbb C(\beta)\). After extending constants, take every component. Generic fibers are smooth in characteristic zero, and the radial output is nonconstant on each component by dominance and generic finiteness (equivalently localize the irreducible source at the generic tangential point before extending constants). The smooth complete curve records exactly the places. A geometric point with radial output zero, positive \(t\)-order \(e\) and angular units contributes **\(e\)** Puiseux solutions with independent variable \(t\). This is just the local \(e\)-th power parameter after taking a root of a unit in characteristic zero. Passing from a closed point to geometric points includes the residue degree. Conversely every such angular solution tending to radial output zero gives one of these branches. This explains why we use \(t\), even for a place at which the target meridian is unramified.

At an angular limit choose analytic coordinates \((v,z)\) depending regularly on \(t\). Take independent wall logs and, if needed, the **deformed** smooth equation for \(v\). Complete by coordinates \(z\) along the stratum. Transversality gives an invertible coordinate change \(\theta=\theta(t,v,z)\). Locally
\[
             \Phi=t^{-h}U(t,v,z)P_0(v),\qquad U\text{ a unit}.
\]
The equality uses that each translated wall factor is its linear form times a unit. Formal coordinates work over the geometric generic constants. Along any contributing branch \(\Phi\) is generically nonzero, since a divisor on the source misses the generic inverse points. With no active factors the radial output would have a pole. With active factors the angular equations are
\[
 \begin{aligned}
   \beta\theta_v&=\Phi\left(U_v/U+\sum_j \ell_j/\ell_j(v)\right),\\
   \beta\theta_z&=\Phi\,U_z/U,
 \end{aligned}
\]
where the \(\ell_j\) are the active normal forms. Among denominators of greatest vanishing order, the sum of the leading covectors cannot cancel. Pair it with the coefficient of \(v\) at that order to get the number of those denominators. Thus \(\Phi\to0\) and \(\beta\) annihilates the tangent to \(S\). This excludes limits outside the stated counting problem.

For precision about genericity, the conormal incidence over each smooth stratum is a vector bundle of total dimension equal to the angular dimension. A nondominant component contributes nothing. A dominant one is generically finite separable over the target. Over a general \(\beta\) all these points are simple and the normal covector at each avoids any prescribed proper algebraic exceptional locus in its normal fibers. Indeed such a bad incidence has smaller total dimension. In particular \(\beta\theta_v\) at the limit avoids every proper span of subsets of the \(\ell_j\), and is a regular general value for the normal equations below.

Therefore the denominators of greatest order span the normal space. Every denominator has that order, say \(e_0>0\), taking \(t\) of order one. Also \(v\) has order \(e_0\). The first equation forces the order of \(\Phi\) to be exactly \(e_0\), hence
\[
                          (b-1)e_0=h.
\]
This excludes \(b=1\). Put \(v=t^{e_0}V\). At \(t=0\) the scaled tangential and normal equations reduce to
\[
       \beta\theta_z(0,0,z)=0,\qquad
       U(0,0,z)\,dP_0(V)=\beta\theta_v(0,0,z).
\]
The first equations are simple in \(z\) by the incidence argument. The second have \((b-1)\mu\) simple solutions off the arrangement. Indeed the log derivative has degree \(-1\) under scalar dilation and the derivative has degree \(b-1\). Their projective maps agree off the arrangement. Every projective solution there gives one scaling for the log derivative and \(b-1\) for the derivative. The general log derivative solutions are simple by separability. Equivalently use scaling and the inverse function theorem on each line and its projectivization.

The scaled system is regular in a root of \(t\). Each simple solution lifts uniquely. At fixed \((v,z)\), \(t\partial_t\Phi=O(\Phi)\). Changing to fixed angular coordinates changes that derivative by \(-\beta\, t\partial_t\theta\), tending to zero. Thus the radial output really tends to zero. This proves (2) in both directions, including moving smooth factors.

## The two angular problems

The Weyl formula gives
\[
 \chi_{\lambda_m}(t_{\rm tor})=
  t_{\rm tor}^{(m-1)\rho}\prod_{\gamma>0}
         (1+t_{\rm tor}^{-\gamma}+\cdots+t_{\rm tor}^{-(m-1)\gamma})
                       \,\chi_\nu(t_{\rm tor}^m).
\]
At either orientation the retained root lattice is exactly \(A_1+A_4\) on the simple-root basis. Use the simple-root letter \(x\) for \(A_1\) and five letters \(y_j\) modulo **common scaling** for \(A_4\), with root letters their ratios. The arrangement walls are
\[
   x^m=1,\ x\ne1,\qquad
   y_j^m=y_k^m,\ y_j\ne y_k.
\]
Indeed all omitted-root factors are units after removing monomials. At \(t=0\), the residual normalized character is the Levi character from the top face, up to a unit. Lowerings at retained simple roots produce exactly the top Levi module. All later terms are allowed in the local rule.

* Omitting 3 leaves \(A_1\) at node 1 and the chain \(6,5,4,2\). The residual factor is, up to monomial, \(1+x^m+x^{2m}+x^{3m}+x^{4m}\). Its \(4m\) roots are simple and separate from the old \(x\) walls.
* Omitting 5 leaves \(A_1\) at node 6 and the chain \(1,3,4,2\). The residual is the Schur polynomial
  \[
               f(y_1^m,\ldots,y_5^m),\qquad
               f=s_{(5,1)}=h_1h_5-h_6 ,
  \]
  with \(h_j\) complete symmetric polynomials. Common scaling multiplies by a unit.

We need smoothness and a precise normal count in the second case.

## A projective normal count

For \(f\) in \(N\) letters with \(2\le N\le5\), there is no torus point with vanishing gradient. For five distinct letters this follows directly. The derivative in letter \(z_i\) is a polynomial in \(z_i\) with coefficients symmetric in all letters, since
\(\partial_i h_j=\sum_{a=0}^{j-1}z_i^a h_{j-1-a}\).
In \(\partial_i f\) the leading coefficient is \(-1\) in degree five, the quartic coefficient vanishes and the constant is \(h_1h_4\). Five distinct roots force their sum \(h_1=0\), then their product zero, impossible.

**Exact finite input.** For two, three and four letters, and for \(f(z_1,z_2,z_3,z_4,z_4)\), the homogeneous Jacobian ideal contains every monomial in degree \(4n+1\) over \(\mathbb Q\), with \(n\) the number of independent letters. The [verifier](tools/check_e6_total_session.py) forms the monomial multiples of the partial derivatives in this degree. The coefficient matrices have full span modulo 1009, proving full rank in characteristic zero by integer minors.

| Letters | Degree | Rank |
|---|---:|---:|
| Two | 9 | 10 |
| Three | 13 | 105 |
| Four | 17 | 1140 |
| Five with a repetition | 17 | 1140 |

Symmetry handles every repetition in five letters. This proves the needed gradient statement. It also holds after identifying any groups of variables on the torus. The derivative with respect to a group is the common individual derivative times the group size. Homogeneity transfers smoothness at zeros to the projective torus. In particular the residual is smooth and transverse along every arrangement flat, where the \(m\)-th powers are identified within blocks.

Group the five letters into \(r\ge2\) blocks with sizes \(n_1,\ldots,n_r\), and put \(s=\#\{i:n_i=1\}\). Denote by \(g\) the resulting degree-six polynomial in block variables \(z_i\). On its zero set in the projective torus the log Gauss map sends a point to \([z_i\partial_i g]_i\) in the projective hyperplane of sum zero. Its general fiber has size
\[
                              D=6^{r-1}-s.                 \tag{3}
\]
To verify this, intersect \(g=0\) with \(r-2\) general linear combinations of these logarithmic derivatives in \(\mathbb P^{r-1}\). On any coordinate face where at least two original letters survive the log gradient is nonzero by the preceding result. This includes the case of several identical surviving letters, where the polynomial is a nonzero monomial if just one variable survives. A proper face maps into a coordinate hyperplane and cannot meet the general prescribed direction. The sole base points are therefore the \(s\) coordinate vertices supported on a singleton. Near each in its chart,
\(g=\sum_{j\ne i}n_j z_j+O(z^2)\)
by the coefficient of \(z_i^5 z_j\). The \(r-1\) equations meet simply there. For \(r=2\) this statement just concerns \(g\).

The torus part of a general fiber is finite, possibly empty a priori by the dimension bound, and simple by separability. Bézout gives (3), so dominance follows too. No two block values can coincide in this general fiber, since their log gradient entries divided by block sizes would agree, a proper condition on direction. For \(r=2\) coincident block values already give a nonzero \(g\). When \(r=1\), all values coincide and again \(g\ne0\).

## Counting the walls

We spell out the combinatorics to make explicit which central lift convention is used.

On the \(A_4\) letters put an edge between positions exactly for the active arrangement walls. Each connected block has common \(m\)-th power. Up to scaling within that block, color positions by their relative values in \(\mu_m\). A singleton has one pattern. A larger block must have at least two colors. The graph inside the block is complete multipartite, joining the different colors. Conversely each such pattern defines a flat. At coincident powers across distinct components extra equations could occur. In the relevant counts below either there is just one block or (3) avoids coincidences. Use **labeled** set partitions of the five positions.

Let \(b_A\) be the total number of edges. Write \(\mu_A\) for the product over blocks of the numbers of acyclic orientations with a specified unique source (one for a singleton). This gives the \(\mu\) of the normal log derivative in (2). The walls within each block are the graphical arrangement in vertex coordinates modulo common translation. Every additional independent coordinate factor, such as the \(x\) wall or a transverse residual, contributes degree one to the log derivative. For a connected graph the claimed degree follows either by the [central arrangement count](RHO_ESCAPE_AND_DEGREE.md) or by the following direct argument.

Use a general real right side \(\beta\) summing to zero, positive except at the designated vertex. Every complex solution of the logarithmic equations is real. Pair the imaginary part with the imaginary displacement to obtain minus the sum of the squared imaginary wall values divided by the squared absolute values. Connectedness kills that displacement modulo translation. Real solutions belong to the slice \(\beta(v)=b\) for \(b\) edges. They are exactly the stationary points there of the log absolute product, by homogeneity. The Hessian is strictly negative definite in the essential space. Each bounded region gives one simple maximum by divergence to minus infinity at its walls. An unbounded region has a nonzero recession direction. Every signed positive wall value weakly increases in that direction and at least one strictly increases, so there is no stationary point.

Chambers are indexed by acyclic orientations, from smaller to larger coordinate. If the designated vertex is the unique source then every vertex is reachable from it. Hence \(\beta\) is strictly positive on the nonzero closed cone and the slice region is nonempty bounded. Otherwise another source gives a vector of the cone on which \(\beta\) is negative, by lowering just its coordinate. If the slice region exists it is unbounded. Indeed combine that vector and any point of the region to get a nonzero recession direction with \(\beta=0\). This proves the stated degree on a Zariski dense set of right sides. Products of the arrangements separate in these equations.

### Common part and the two extra contributions

With no active residual, a general tangential covector forces a full vertex of the wall arrangement, since each flat has constant tangent. This means one \(x\) wall and one connected graph on the five positions. Neither residual vanishes there. Write
\[
                   A(m)=\sum_{\text{one block patterns}} b_A\mu_A .
\]
By (2) both orientations receive \((m-1)A(m)\).

At node 3, each of the \(4m\) residual \(x\) values can replace the old wall. Thus
\[
                    E_3=(m-1)A(m)+4m A(m).
\]

At node 5, a general covector still forces an \(x\) wall. For each partition and coloring with \(r\ge2\), the residual contributes the conormal centers of (3). Indeed a normal covector restricts on the flat to the sum of its entries within each block. These sums give a general covector of sum zero. Its direction must be the log Gauss direction of \(g\), since the residual supplies exactly one more independent equation. In terms of the ratios of the unsquared block representatives, more generally before taking \(m\)-th powers, the \(m\)-power map on the projective block torus has degree \(m^{r-1}\) and only scales the log differential. Thus each of the \(D\) points gives \(m^{r-1}\) centers for each pattern. The pattern has already fixed relative letters **within** each block. There is no quotient by permutations, and the common scaling has already been removed. The number of active factors is \(b_A+2\), including the \(x\) wall and the residual. This gives
\[
       E_5=(m-1)A(m)+(m-1)\!
          \sum_{\substack{\text{partitions and patterns}\\r\ge2}}
                    m^{r-1}(6^{r-1}-s)(1+b_A)\mu_A.
\]

These are integer polynomials of degree at most five. To see this and compute them, within a block partition into \(k\) nonempty color classes, choosing a set partition first. The number of assignments of distinct colors modulo common rotation is \(\prod_{j=1}^{k-1}(m-j)\), by fixing the color of the first position. Omit \(k=1\) in nonsingletons. The degree over all blocks is at most \(5-r\). The [checker](tools/check_e6_total_session.py) enumerates the finite patterns and verifies the resulting identities at more than five distinct inputs. In particular
\[
 \begin{aligned}
 (m-1)A(m)&=20(m-1)^3(12m^2-15m+4),\\
 E_5-(m-1)A(m)&=m(m-1)(11496m^3-16890m^2+7790m-1105).
 \end{aligned}
\]
Subtract to get (1).

At \(m=2\) the shared term is 440. The extra contribution at node 3 is 3520. Here are the extra terms at node 5.

| Block sizes | \(D\) | Contribution |
|---|---:|---:|
| \(4,1\) | 5 | 3050 |
| \(3,2\) | 6 | 1440 |
| \(3,1,1\) | 34 | 12240 |
| \(2,2,1\) | 35 | 6300 |
| \(2,1,1,1\) | 213 | 34080 |
| \(1,1,1,1,1\) | 1291 | 20656 |

The last four rows all come from residual centers on positive-dimensional strata. An initial count restricted to isolated wall intersections omitted them. The total difference is \(77766-3520=74246\), nonzero modulo three.

## Reproduction and scope

~~~sh
python tools/check_e6_total_session.py
~~~

The verifier uses ordinary Python with integer arithmetic. Besides Macaulay rank it checks the root coordinates, computes normal degrees by acyclic orientations and independently by signed connected edge sets, and verifies polynomial identities including the orientation difference. A separate calculation with Singular over \(\mathbb Q\), building \(h_1h_5-h_6\) by the elementary-symmetric recurrence, returned the unit ideal for the four projective torus singularity tests above after fixing one nonzero independent letter to 1 and inverting the others. The rank check independently suffices. No arithmetic Frobenius inference is used.

The proof measures one affine meridian on actual inverse triples. Determining an escape valuation at that meridian is enough to force the full central total when it is nonzero. Zero at this meridian alone gives no such conclusion about other affine hyperplanes. For arbitrary weights one still has the [general norm test](GENERAL_ROTATION_FORMULA.md). Formula (2) supplies an alternative where the angular boundary consists locally of an arrangement and a transverse smooth factor. Singular residuals, tangencies and more general valuations require their own proofs.
