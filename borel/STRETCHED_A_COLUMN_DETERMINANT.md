# Stretching any fundamental weight of \(SL_{r+1}\)

Let \(r\ge3,\ 1\le k\le r,\ m\ge2\), and consider the irreducible character \(\Phi\) with highest weight
\[
                          \lambda=(m-1)\rho+m d\omega_k
\]
for an integer \(d\ge1\). Here \(\rho\) is the Weyl vector. The input \(d\omega_k\) is a rectangle, and \(d=1\) is a single column. We use the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) in the [torus coordinates](https://arxiv.org/abs/1701.01538) of the log gradient \(D\Phi\). Write
\[
 \Theta=\chi_{(m-1)\rho}
     =t^{(m-1)\rho}\prod_{\beta>0}(1+t^{-\beta}+\cdots+t^{-(m-1)\beta}),
      \qquad \Phi=\Theta\,\chi_{d\omega_k}(t^m).
\]

**Determinant theorem (project deduction).** For every such rectangle, \(\det D^2\Phi\) is \(\Theta^{r-2}\) times a reduced irreducible Laurent polynomial on the simply connected torus. Up to units the residual component stays reduced irreducible over any connected torus isogeny of the effective torus. Every divisor removed by the indicated power maps into a root line.

**Monodromy consequence for columns.** For \(d=1\), let \(M\) be the generic effective degree and use the ordered target. The geometric effective group is \(S_M\), except when \(\lambda\) is self-dual with central character of order two. Then the effective inverse points are paired by central twisted inversion. The group is all permutations of the pairs with even total flips. Indeed the [stretched separation theorem](STRETCHED_VERTEX_SEPARATION.md) applies since all proper face characters of a column are monomials times elementary symmetric functions with smooth torus zero sets. The vertex branch is nonconical and has one ordinary fold per effective deck element at its general point. There is no further nonconical branch by the determinant theorem and the [logarithmic residue bound](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Apply the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) as for [stretched rows](STRETCHED_ROW_DETERMINANT.md). On every connected torus lift the group likewise contains all block permutations and all shifts with trivial total in the abelianized deck group. Its remaining total requires a separate computation.

For reference self-duality here is \(2k=r+1\). The central class is
\[
      (m-1)\frac{r(r+1)}2+md k\pmod{r+1}.
\]
In particular **every stretched middle single column is paired**, regardless of \(m\). For \(d>1\), the same monodromy conclusions follow whenever the separation hypothesis is verified. The determinant proof below needs no such hypothesis. Interior rectangles can have singular proper faces, so we make no inference about their separation solely from this result. We claim no publication priority.

## Setup

Rank three follows from the [full rank-three determinant proof](A3_REGULAR_DETERMINANT.md) since the shifted label gcd is \(m\). Either end node follows from the [stretched row proof](STRETCHED_ROW_DETERMINANT.md). We suppose \(r\ge4\) and \(k\) interior, and use that same proof through reduction to edge roots. Its vertex and winding arguments apply unchanged. They single out one distinguished residual factor occurring once and show that excluding further factors proves the theorem, also on all torus covers.

Use coordinates \(x_i=t^{-\alpha_i}\) and \(\lambda=\sum a_i\alpha_i\). On an edge vary its coordinate \(x=x_i\) freely and write the others as \(y_j\) with their original indices. The remaining possible roots of an extra factor restricted to this edge are

* on an inactive interior edge \(i\ne k\), the common layer root \(-1\),
* on the active edge \(i=k\), the roots \(x_0\) with \(\xi=x_0^m\ne1,\ \xi^{d+1}=1\), and the common layer root \(-1\).

At every occurrence of \(-1\) where the **normalized rectangle** (after removing its highest monomial) is a unit we first use the ordinary shared-layer test. In particular this includes all inactive edges.

## The common layer when the rectangle is a unit

The calculation at (6) of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md) applies, unless the logarithm of the normalized rectangle changes the edge expansion in a relevant term. We specify these possibilities.

On the active edge a unit rectangle at \(-1\) leaves a simple common layer root after removing the stated string factors, but it may change the coefficients of the quadratic test. We treat it directly.

* Suppose the full active string is a unit at \(-1\), so \(m(d+1)\) is odd and \(m\ge3\). The transverse terms of the regular logarithm through degree two come solely from the Weyl denominator since all shifted labels are at least three. In the two-neighbor calculation use \(c_j=6\) for both and \(\tau=1+4/((m(d+1))^2-1)\le3/2\) from the active central pivot. The primitivity test is strictly positive.
* Otherwise the active string vanishes but the rectangle is a unit. Then \(m\) is even, and the corresponding string factor is already removed. For \(m>2\), use \(c_j=6\) for both, \(\tau=1\). For \(m=2\) the regular logarithm at \(x=-1\) can receive a quadratic correction from the rectangle. Before substituting \(t^2\) the edge ratio is now one. Its value is \(d+1\), and at either adjacent node the linear coefficient is \(d\). Indeed the terms lowering just one step at this adjacent node in addition to active lowerings have active exponents \(1,\ldots,d\), each once, by the two-node root string or the rank-two row formula. Hence the added pure-square coefficient in the logarithm is \(d/(d+1)\). In the notation of the linked quadratic test the regular coefficient is \(-1+d/(d+1)=-1/(d+1)\) on each side, giving \(c_j=2-4/(d+1)\) and \(\tau=1\). We treat possible cancellation below.

For two tested neighbors of heights \(a,b\), the primitivity condition with their two coefficients equal to \(c\) is
\[
                    (c-\tau)(a^2+b^2)-2\tau ab\ne0 .                \tag{1}
\]
If this holds the initial irreducible quadratic excludes an extra root, exactly as in the linked calculation. For \(m=2\) on the active edge (1) would fail only if
\[
                         (a-b)^2=\frac4{d+1}(a^2+b^2).
                                                                    \tag{2}
\]
We give a local way to deal even with a vanishing initial test, using nonzero spectators below.

On inactive edges there is no correction unless \(m=2\) and one of the neighbors is \(k\). Indeed every nonconstant term of the normalized rectangle contains the active variable to at least power \(m\). When \(m=2\), putting the central coordinate equal to \(-1\), the coefficient added at the active square is two: now the rectangle lowers first at its active node and optionally through the central node. The two terms both specialize with positive unit coefficient, for every \(d\ge1\), since only one active lowering is involved. This changes one \(c_j\) from \(-2\) to six. With \(\tau=1\), the primitivity test is nonzero except when the two heights agree.

### Keeping the other nodes free in both exceptional tests

Let \(x=-1\) be a middle edge as just discussed with \(m=2\). Call the two neighbors \(y,z\), of heights \(a,b\). Keep every other variable small, nonzero and general. For the left side beyond \(y\), put \(\mathcal U=\{1,\ u_1,\ u_1 u_2,\ldots\}\) including every initial segment proceeding outward. For the right side beyond \(z\), define \(\mathcal V\) likewise. Set
\[
       T_y=\sum_{\mathcal U} U,\quad V_y=\sum_{\mathcal U}U^2,\qquad
       T_z=\sum_{\mathcal V} V,\quad V_z=\sum_{\mathcal V}V^2 .
\]
At least one side has an actual variable since \(r\ge4\). The regular logarithm, with the vanishing central string removed, has the following terms involving \(y,z\) through total order two in \(w=x+1,y,z\):
\[
    w(T_y y+T_z z)+\gamma_y V_y y^2+\gamma_z V_z z^2-T_y T_z yz .
\]
For the active central edge, \(\gamma_y=\gamma_z=-1/(d+1)\). For the inactive edge, take \(\gamma=1\) on the side of the active neighbor and \(-1\) on the other. To check this, each interval string contributes as in the [row test](STRETCHED_ROW_DETERMINANT.md). For the rectangle term, a single lowering along a neighboring variable can extend along each outward segment with the same coefficient. More explicitly in semistandard tableaux the highest diagram has \(d\) columns \(1,\ldots,k\). Lowering once across the upper or lower adjacent cut creates exactly one missing or extra letter beyond that cut. If the active node is the center there are \(d\) choices of total active lowerings for each such outward extension, and the center-only value is \(d+1\). If instead the active node is the neighbor there is just one active lowering, with or without the central extension. The column count is detailed below. After the square substitution the extensions contribute the corresponding \(V\).

For precision the tableau counts follow by viewing weight deficits as boxes transferred across each simple cut in the ordered alphabet. At the center-only point for the active center \(k\), the only changes replace a suffix of the bottom row \(k\)'s by \(k+1\)'s. At the right neighbor one transfer can move a single bottom letter further to any prescribed \(h>k+1\), and this letter must be last. The remaining \(d-1\) bottom entries can have any suffix replaced by \(k+1\), giving \(d\) choices. No other box can change since there is no transfer at the left neighbor. The left case follows by reversing and complementing the diagram in type A. For an active neighbor take, by reversal if necessary, the tested center to be \(k+1\). Crossing cut \(k\) exactly once means precisely one column has a letter replaced by one above \(k\). With all other columns unchanged it must be the last column. The omitted letter can be any one from \(1,\ldots,k\), accounting for the outward extensions. The new letter can be \(k+1\) or \(k+2\) since the next neighbor remains zero. These are the two choices. This verifies the displayed logarithm.

Eliminate the other-coordinate log Hessian block at \(w=y=z=0\). It is generically invertible from the first-order diagonal at its own vertex. Its corrections do not enter the leading two-neighbor test. As in the row proof, mixed entries with \(y,z\) have order at least two, mixed entries with \(x\) at least one, and the central double pole is canceled by the squared string. For the active central edge the log of the unit rectangle depending only on \(x\) does not affect this double pole or alter separation of the other variables at \(y=z=0\). The resulting initial quadratic up to scalar is
\[
    w(b^2 T_y y+a^2 T_z z)
       +4b^2\gamma_y V_y y^2+4a^2\gamma_z V_z z^2
       -(a-b)^2 T_y T_z yz .
\]
It is primitive linear in \(w\) for general choices, since substituting
\(z=-b^2 T_y y/(a^2 T_z)\) would otherwise give an identity with nonzero coefficients on both \(V_y/T_y^2,V_z/T_z^2\). They use disjoint parameters and at least one varies.

Any extra factor through the original edge root must still vanish there when these other variables vary. Here is the check of this detail. At \(y=z=0\) the distinguished factor alone vanishes identically, by its order at the chamber vertex and the independent-column condition. Thus both coefficients linear in \(y,z\) must be divisible by the restriction of any extra factor. On this slice the full central string and the other-coordinate strings are separated. The linear log terms at \(y,z\) are \((1+x)(T_y y+T_z z)\). As in the row proof, the coefficient of \(y\) in the residual determinant comes from the central pivot, the independent other block, this \(y\) term and the missing \(z\) height squared. After canceling the central double pole by the squared string, its only nearby root in \(x\) is exactly \(-1\). Indeed the central pivot is \(D_x^2\log S_{\lambda_i}(x)\), depending only on \(x\), with exact double pole there, and the other block is independent of \(x\). The remaining factors near the edge point are units for small general other coordinates. The extra factor would have a simple edge root and thus a nearby root persisting by implicit inversion. It would have to meet the displaced point, impossible by the irreducible quadratic. This completes all unit-rectangle tests.

## A genuine rectangle zero at the active edge

Fix the active \(x=x_k\), \(x_0^m=\xi\ne1\), \(\xi^{d+1}=1\). Write \(f=\Phi/t^\lambda,\ w=f,\ x=x_0\exp X(w,y)\), \(X_0(y)=X(0,y)\). The array \(y\) now denotes **all** other coordinates, and \(N=r-1\) is their number. The edge root is simple for \(f\) and the arrangement factor is a unit there. For node \(j\) at graph distance \(l\ge1\) from \(k\), put \(U_j\) equal to the product of \(y_i^m\) on the path from \(k\) to \(j\), excluding \(k\). We use three facts about \(X_0\).

1. Every term involving \(y_j\) is divisible by \(U_j\).
2. The coefficient of each \(U_j\) is nonzero and the same for all \(j\).
3. Every exponent is divisible by \(m\).

Indeed to move a letter across any outer cut in a rectangular tableau requires movement also through every intervening cut. This follows by the same column argument. Setting any intervening coordinate to zero forbids the corresponding transfer and freezes the unchanged part on its outer side. For the exact path monomial on the right, the tableau count before the stretch gives the coefficient \(x_k+\cdots+x_k^d\) as a polynomial in the active variable. A single bottom letter moves to the prescribed farther position and the other \(d-1\) bottom entries admit any suffix replacement. The same is true on the left by reversal and complementation. At the actual active value \(\xi\) this polynomial is \(-1\). Implicit inversion of the rectangle at the simple root preserves the divisibility properties and gives the same nonzero normalized coefficient at every \(U_j\). Indeed no product of earlier nonconstant terms can supply \(U_j\), since a term involving its outer node must already use the entire path.

### The determinant at successive path lengths

We recall precisely how the scale calculation from the [row proof](STRETCHED_ROW_DETERMINANT.md) applies. Set \(y_j=\epsilon Y_j\), with independent general directions \(Y_j\). Put \(L_j=1+x_0\) for the two immediate neighbors and \(L_j=1\) otherwise. Consider the order \(s=ml\) for distance \(l\), and take \(w=\epsilon^{s-1}Z\). Eliminate all angular positions at smaller distances. Let \(T\) be the remaining tail and \(A\) the one or two positions at distance \(l\). At a step with \(|T|\ge2\), the first determinant test is the restriction to the \(a\)-orthogonal hyperplane in that tail of
\[
              Z\,\operatorname{diag}(d_j:j\in T)
                 -\operatorname{diag}(P_j:j\in T),                 \tag{3}
\]
where
\[
 d_j=L_jY_j,\qquad
 P_j=\kappa U_j(Y)\ (j\in A),\quad P_j=0\ (j\notin A)
\]
with \(\kappa\ne0\) common. Every simple nonzero root of that test yields an actual determinant root with that leading coefficient at order \(s-1\).

For clarity, the frame, shear and pivot calculations (1)–(3) in the row proof apply also to two simultaneous paths. Use \(a_j\) here for the remaining heights (called \(b_j\) there). After shear the lower block is \(-B X_0''+w T_*\), with \(B=x\partial_x f\) a unit, \(T_*=O(\epsilon)\) and the limit of \(T_*/\epsilon\) on the constrained hyperplane equal to \(\operatorname{diag}(d_j)\). A prime pair denotes the angular log Hessian holding \(w\) fixed. At each earlier order the leading independent entries from \(X_0''\) on the then-remaining tail are diagonal, because the two new path monomials each reach just one new node. The pivot block is therefore invertible, whether one or two nodes arrive. Entries from such a node to later ones have at least the later path order, capped at \(s\), by the monomial test. The Schur corrections are of higher order at each step just as in that proof. The final mixed column with the first direction tends to a nonzero multiple of the tail heights. This yields the restricted test by the adjugate expansion. The argument does not require \(L_j\ne0\), but when two of them vanish we must find extra roots at smaller orders.

For general \(Y\), after removing the common \(\epsilon^{N-1}\) from the determinant, the number of small roots in \(w\), with multiplicity, is
\[
                      N-1+\mathbf1_{x_0=-1} .                      \tag{4}
\]
This follows by the edge formula and preparation in \(w\). Each remaining first-layer coefficient is nonzero except that at \(-1\) the two immediate neighbors contribute simple zeros. Their extra common multiplicity in the leading edge coefficients is exactly one. The independent-column condition ensures divisibility by the indicated common parameter power also after changing to \(w\).

Any proposed extra analytic factor with a nonzero edge restriction vanishing at the given point selects some nonempty subset of the small roots. Indeed after removing a local unit its polynomial in \(w\) is monic of positive degree by preparation. Every coefficient then has a series in \(\epsilon\) with coefficients polynomial in all \(Y_j\). This test can be applied formally over the rational direction field or its algebraic closure. We show that no such subset can be selected.

### The ordinary scales

At a step where all tail \(d_j\) are nonzero generically, use the following three cases.

1. **One arrival and other positions left.** Formula (4) in the row proof gives one simple nonzero root with a pole as a function of the arriving variable. Indeed later positions do not occur in this path monomial. 
2. **Two arrivals and other positions left.** Denote the arrivals by \(1,2\) locally. Set \(P=P_1/d_1,\ Q=P_2/d_2,\ B_i=a_i^2/d_i\), and \(W=\sum_{j\in T\setminus A}a_j^2/d_j\). The two nonzero roots obey
   \[
       W(Z-P)(Z-Q)+B_1 Z(Z-Q)+B_2 Z(Z-P)=0.                        \tag{5}
   \]
   This follows by expanding the restricted diagonal determinant, discarding powers of \(Z\) and a scalar. The polynomial is irreducible over the full direction field. Indeed \(P,Q\) are distinct and nonzero, and \(W\) can replace one free later direction variable by a rational invertible substitution. Thus (5) is primitive linear in \(W\) over the field of the other directions with polynomial variable \(Z\), by testing \(Z=P,Q\). This gives irreducibility also over the field including \(W\), by Gauss's lemma. Both roots are simple. A proposed factor whose earliest selected roots occur here must take both: the leading coefficient of the sum of a single selection would not even be rational. But their sum has a pole along \(W+B_1+B_2=0\). Its numerator there is \(-B_1P-B_2Q\ne0\) generically, since the two path monomials are distinct and their coefficients have the same constant phase after division by the squared \(L_i\)'s. More directly one has powers \(Y_i^{m-2}\) times the preceding path monomials with common nonzero scalar and positive coefficients, including when \(m=2\). The displayed pole occurs with all free directions nonzero, by solving for a later coordinate. No leading sum is a polynomial.
3. **Two arrivals and no other positions left.** In this case the order has reached at least distance two since \(r\ge4\). The restricted determinant is linear, with nonzero root
   \[
                    (a_2^2 P_1+a_1^2 P_2)/(a_2^2 d_1+a_1^2 d_2).
   \]
   It has a genuine pole since the two path monomials use disjoint earlier directions. Setting the denominator zero cannot cancel their sum identically.

If only one tail position remains there is no new root. Counting by distances gives a total of \(N-1\) roots when the immediate \(L_j\)'s do not vanish. Roots obtained at different distances have distinct positive orders. Thus (4) is exhausted, and considering the earliest selected roots rules out every proposed factor unless \(x_0=-1\).

### Two vanishing first layers at the active edge

Now \(m,d\) are both odd and \(m\ge3\). Write \(D_0=m(d+1)/2=S'_{\lambda_k}(-1)>0\). Call the two neighboring direction variables \(Y,Z'\), and their heights \(a,b\). At distance one the diagonal entries \(d_1,d_2\) of (3) both vanish. Still at least one later position remains. Expanding the restriction now gives just one simple nonzero root
\[
                   \frac{P_1P_2\, W}{a^2P_2+b^2P_1}
\]
at order \(m-1\), with \(W\) as before. Indeed each term in the restricted determinant omits one position from the product of diagonal entries and weights the result by the corresponding squared height. The root has a pole in a later variable through \(W\). The later-distance calculations work as before, since the earlier path pivots use \(X_0''\), not the vanishing \(L_j\)'s. Thus \(N-2\) roots are accounted for. To reach (4) we need two more.

Put
\[
 E=b^2Y+a^2 Z',\quad Q_2=4b^2Y^2+4a^2(Z')^2-(a-b)^2 Y Z',
 \quad V_m=b^2Y^m+a^2(Z')^m .
\]
At the earlier scales \(w/D_0=\epsilon Z\) and \(w/D_0=\epsilon^{m-2} Z\), for nonzero \(Z\), the remaining test comes from the first terms
\[
       (w/D_0)^2\epsilon E+(w/D_0)\epsilon^2 Q_2
                                 -\frac{m^2}{D_0}\epsilon^m V_m.   \tag{6}
\]
Use the terms of lowest order on each scale, taking all three at \(m=3\). We justify this refinement because discarding one of the small roots here would not exclude an additional determinant factor.

Let \(n=(b,-a)\) in the two neighbor positions, zero elsewhere. In the frame and shear used above, the first-direction mixed vector at the limit is a nonzero multiple of the height vector. Its \(n\)-component is \(O(\epsilon^2)\) for \(w=O(\epsilon)\). Indeed the two first layers of \(f\) vanish at \(-1\), giving angular components \(\nabla_n X,\nabla_n\log B=O(\epsilon^2)\), where \(\nabla_n\) denotes the corresponding log directional derivative at fixed \(w\). The part of the lower block paired with \(n,n\) is then \(-B\,n^t X'' n\) up to \(O(w\epsilon^4)\). This follows either by applying (1) of the row proof before and after shear, or directly since the shear vector in direction \(n\) is \(O(w\epsilon^2)\).

To compute this log Hessian, the needed terms of the implicit logarithm \(X\), up to parts independent of the neighbors and higher orders on the specified scales, are
\[
  (w/D_0)^2(y+z)
       +(w/D_0)(y^2+z^2-yz)-(y^m+z^m)/D_0,
       \qquad y=\epsilon Y,\quad z=\epsilon Z'.
\]
Here are the expansions behind it. At \(w=0\), to degree \(m\) in the angular variables, the only neighbor terms of the normalized rectangle at \(x=-1\) are \(-(y^m+z^m)\), by the path coefficient. The arrangement factor has central value one since \(m\) is odd, giving the last term by implicit inversion and \(X=\log(-x)\). For the coefficients involving \(w\), the normalized Weyl numerator has no transverse exponents below \(m\). Through the needed orders the ratio thus uses the central string times the regular denominator factors. The log of the latter inverse has first neighbor terms
\[
             (x+1)(y+z)+(y^2+z^2-yz).
\]
Indeed the two roots reaching each neighbor with and without the central node cancel at \(-1\) in first order and yield one in the pure-square log term. The mixed interval gives \(-yz\). Terms mixing a neighbor with a further node in degree two also cancel by the two intervals. Solving for \(x+1\) with leading part \(w/D_0\) and taking \(\log(-x)\) gives the stated \(w\)-terms. More explicitly the omitted neighbor terms are of order greater than \(m\) at \(w=0\), at least \(w\epsilon^3\) at first order in \(w\), at least \(w^2\epsilon^2\) at second order and at least \(w^3\epsilon\) thereafter. Log angular derivatives keep these bounds. Applying the two derivatives in direction \(n\) gives (6).

Finally this entry really controls the determinant on these scales. Use the first frame direction and any angular direction in the two neighbors complementary to \(n\) as a two-by-two pivot. It is invertible by its nonzero mixed entry. In the remaining directions use \(n\) and a basis for the rest of the height hyperplane projecting to the other coordinate vectors on the later variables. Before elimination, the angular block after shear is \(O(w\epsilon)\) on both scales. In the \(n\)-row of this block, contractions against the height hyperplane are \(O(w\epsilon^2)\). This follows from (2), annihilation of \(n\) by the two zero diagonal entries, and \(\epsilon^m=O(w\epsilon^2)\). Pairing against the unconstrained angular pivot direction has the same bound, since the linear terms \(vg^t+gv^t\) also kill \(n\) to first order. The mixed entries to the first frame direction are \(O(\epsilon)\) on the height hyperplane and \(O(\epsilon^2)\) at \(n\). The inverse two-by-two pivot has first diagonal entry \(O(w\epsilon)\). Thus eliminating it changes the \(n,n\) entry by \(o(w\epsilon^2)\), preserves the \(O(w\epsilon^2)\) cross estimates and leaves on the further directions the leading diagonal \(w\epsilon\operatorname{diag}(d_j)\) by (2). This last diagonal is invertible to its order for \(Z\ne0\). Eliminating it changes the tested entry by at most \(O(w\epsilon^3)\). Hence (6), up to a unit and the common scale power, is indeed the limiting scalar equation. These estimates give analytic scaled equations near simple nonzero limiting roots, since the extracted pivot factors are units there.

For \(m\ge5\) we get one root at each of orders \(1,m-2\), with leading coefficients up to scalar
\[
                       Q_2/E,\qquad V_m/Q_2,
\]
respectively. The first has a pole by evaluation at \(E=0\). The second is not polynomial either. Otherwise both roots of the quadratic in \(Y/Z'\) would have modulus \((a/b)^{2/m}\), forcing \(a=b\) by their product \(a^2/b^2\). But then \(Y^2+(Z')^2\) cannot divide \(Y^m+(Z')^m\) for odd \(m\).

For \(m=3\) the quadratic
\[
                         E Z^2+Q_2 Z-(9/D_0)V_3
\]
has two simple nonzero roots over the general directions, as seen at positive real inputs. Their sum is not polynomial. Nor can one of them be polynomial. Homogeneity would give a linear form \(uY+vZ'\). The two pure-cube coefficients require \(u,v\) both to solve \(t^2+4t-9/D_0=0\). These roots are nonzero real of opposite signs. Since the proposed linear factor must divide \(V_3\), \(u/v\) is positive. Thus \(u=v\) and \(a=b\). The mixed coefficient would then force \(2u^2+9/D_0=0\), impossible.

We have obtained all the missing roots on both parity-compatible scales. No earliest nonempty selection has polynomial leading sum, so no extra factor exists. This completes the determinant proof.

## Independent check

The [alternant checker](tools/audit_stretched_determinants.py) described in the [row proof](STRETCHED_ROW_DETERMINANT.md) also computes the full original determinants for stretched columns in types \(A_4,A_5\) modulo 1009. It tests the distinct path scales and both exceptional earlier scales in (6), including a shared cubic order at \(m=3\) and the split orders at \(m=5\). At each scale the determinant leading coefficient at six different nonzero values of the scaled target \(w\) agrees with the predicted polynomial up to common nonzero scalar. For the earlier scales this includes the factor \(Z^{r-3}\) from the further diagonal directions. These checks passed independently of the frame shear and restricted determinant calculations.
