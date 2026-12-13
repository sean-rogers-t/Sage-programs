# Every multiple of the last fundamental weight in ranks \(B_3,C_3\)

## The result

Work with the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) for highest weight \(k\omega_3,\ k\ge1\), on the simply connected complex group. Use the [weight formula](https://arxiv.org/abs/1701.01538) on the torus and omit the common nonzero trace scalar. All monodromy is geometric. Write \(N\) for the full degree and \(p=N/2\). Write \(E_p\) for all permutations of \(p\) pairs with every even-total choice of internal flips, and \(W_p=C_2\wr S_p\) when all choices are allowed.

| Weight | \(N\) | Ordered group upstairs | Unmarked and Lie group upstairs | \(\deg\Delta\) |
|---|---:|---|---|---:|
| \(B_3,\ k\) even | \(12k^3\) | \(E_p\) | \(E_p\) | \(18k^3\) |
| \(B_3,\ k\) odd | \(12k^3-6k(2k-1)\) | \(E_p\) | \(W_p\) | \(\big(3N+6[k+2(k-1)(2k-2)]\big)/2\) |
| \(C_3\), all \(k\) | \(48k^3\) | \(E_p\) | \(E_p\) | \(72k^3\) |

For even \(k\) the pairs are central translations, so the effective degree and group are \(p,S_p\). For odd \(k\) the representation is faithful and the pairs are interchanged by central minus times inversion. The column \(\deg\Delta\) gives ordinary degree of the reduced nonconical branch equation in ordered linear coordinates. There is one such branch, generically with one pair of simple folds upstairs. In odd B there is additional inertia on coordinate walls, calculated below.

These are project deductions. We use the standard Weyl character formula, the previous [rank-two face smoothness test](FACE_NONDEGENERACY_CLASSIFICATION.md), the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) and the transfer and degree arguments cited below. The [exact checker](tools/check_bc3_last_node.py) includes two small certificates used in the proof. We do not claim literature priority.

## Coordinates and face zeros

Use \(h=1\) in B and \(h=2\) in C. In vector torus coordinates write
\[
   x,y,z=t_1^{-1},t_2^{-1},t_3^{-1},\qquad
   a=hk/2,\quad p_0=h(k+1),\quad
   \Phi=u f(x,y,z),\qquad u=(xyz)^{-a}.
\]
In B remember the Spin lifts, choosing an actual square root of the product there. The Weyl formula gives
\[
 f=\frac{\det\big(1-t^{p_0+4},\ t-t^{p_0+3},\
                               t^2-t^{p_0+2}\big)_{t=x,y,z}}
          {\prod_{s<t}(t-s)\prod_t(1-t^h)\prod_{s<t}(1-st)} ,
                                                                  \tag{1}
\]
with the displayed variable ordering for pairs. The quotient is polynomial. The vector weight hull is the cube of radius \(a\). Its vertices are exposed by the eight sign choices. Each edge carries the string \(S=\sum_{j=0}^k x^{hj}\). Each facet has the residual rank-two character \(k\omega_2\) in the same type in its other two vector coordinates, up to the radial monomial. This follows either from the highest-weight face rule or by setting one coordinate to zero in (1).

By the face test the facet zero set is smooth in C and in even B. In odd B, write \(k=2d+1\). In both ranks two and three the Weyl formula factors the character into
\[
          \prod_i(t_i^{1/2}+t_i^{-1/2})
             \quad\text{times the type C last column of multiple }d.
                                                                  \tag{2}
\]
The latter factor in rank two has smooth zero set, or is one. It is nonzero when both vector positions equal \(-1\). Its intersection with either single position \(-1\) consists of \(2d\) transverse points. Indeed use the monic polynomials \(U_j(X)\) defined by
\(U_0=1,\ U_1=X,\ U_{j+1}=XU_j-U_{j-1}\).
In \(X=t+t^{-1}\) coordinates the character for labels \((r-s,s)\) of C in rank two is
\[
 \frac{U_{r+1}(X)U_s(Y)-U_s(X)U_{r+1}(Y)}{X-Y} .
\]
Here \(r=s=d\). At \(X=-2\) the ratio \(U_{d+1}/U_d\) has value \(-(d+2)/(d+1)\). This value has \(d+1\) distinct preimages since the equation is the characteristic polynomial of a real symmetric tridiagonal matrix with off-diagonals one and only the last diagonal altered. Each eigenspace has dimension one by the recurrence. The numerator and denominator have no common root. Remove \(Y=X\) by the divided difference. Also \(Y=2\) gives the opposite ratio. The other \(d\) points thus give two distinct vector lifts each.

Consequently the only singular face zeros are \(1+4d\) ordinary crossings per facet in odd B, in the two angular vector coordinates. Their scaled character has invertible angular Hessian.

## One residual determinant factor

Use Euler derivatives \(D_t=t\partial_t\). The logarithmic critical determinant divided by \(u^3\) is
\[
                  j=\det\big((D_s-a)(D_t-a) f\big).
\]
In odd B remove \(\prod(1+t)\) from this polynomial, once. It divides since (2) contains the indicated factors and on each one the Hessian has rank at most two. Such a component maps into one coordinate line. We prove that what remains is irreducible and reduced on the vector torus.

### All vertices reach the same factor

In B, \(f=1+x+y+z+\cdots\). The initial form of \(j\) is \(a^2(xy+xz+yz)\), irreducible. In C the expansion starts at \(1+Q+\cdots\) with
\[
           Q=x^2+y^2+z^2+xy+xz+yz .
\]
These statements follow from (1) or the edge expansions below and symmetry. Now the initial form is \(a^2\) times the sum of all entries of \(\operatorname{adj}(D^2 Q)\), where the Hessian uses log derivatives. Indeed divide by \(f^3\) and use the Hessian of \(\log\Phi\) plus its gradient square. This quartic is
\[
   4\sum_{s\ne t}s^3t+16\sum_{s<t}s^2t^2+xyz(x+y+z).
\]
It is smooth projectively and hence irreducible over \(\mathbb C\). An elementary certificate in the checker is that its three ordinary first derivatives generate a zero-dimensional ideal over \(\mathbb Q\) in three affine variables. Removing the indicated factors in B keeps the initial form.

There is exactly one simple factor vanishing at this vertex. As in the [Weyl-vector edge proof](RHO_MULTIPLE_MONODROMY.md), normalize all Laurent factors to coordinate minima zero at each vertex. Each displayed initial form realizes those minima. Along an edge, say \(y=z=0\), the determinant vanishes since all the edge weights span only a plane. Only the selected factor can vanish identically there as the others are units at the endpoint. The opposite endpoint sees the same factor because inverting \(x\) leaves the other coordinate minima unchanged. Hence all vertices see this one factor. Any extra nonmonomial factor must have a nonzero edge root. Indeed otherwise among its exponents the simultaneous coordinatewise minima in all eight sign frames agree along every adjacent pair and hence coincide, impossible for more than one exponent.

### Edge computation

For C at \(k=2\) the checker directly expands (1) and \(j\) and factors over \(\mathbb Q\). There is a single factor of total degree 32 with multiplicity one. This proves absolute irreducibility too, since the unique simple factor at the origin is Galois invariant. For the rest we give the uniform edge argument.

Write \(D=x\partial_x\) and
\[
 f=S+T(y+z)+U(y^2+z^2)+Vyz+\cdots,\qquad
 W=S D^2 S-(DS)^2.
\]
The determinant in (1), or just its restrictions to \(z=0\) and \(z=-y\), gives
\[
 T=
 \begin{cases}
   (1+x)\sum_{j=0}^{k-1}x^j &\text{B},\\
   x\sum_{j=0}^{k-1}x^{2j} &\text{C},
 \end{cases}
 \qquad
 R=2U-V=(x^2+h-1)S-x^{p_0-2}\frac{1-x^4}{1-x^h}.
\]
The term of degree one of \(j\) in \(y,z\) is \(a^2 W T(y+z)\). Evaluate also at \(y=-z\) using the log frame \(D,D_y+D_z,D_y-D_z\) (determinant multiplied by four). The leading two-by-two block is
\[
 A=\begin{pmatrix}(D-a)^2 S&-2a(D-a)S\\-2a(D-a)S&4a^2S\end{pmatrix}.
\]
The last column has first two entries \(y b+O(y^2)\) with
\(b=2((D-a)T,(1-2a)T)^t\), and last entry \(4R y^2+O(y^3)\). Thus the coefficient of \(y^2\) in this frame is
\[
                         4R\det A-b^t\operatorname{adj}(A)b .     \tag{3}
\]
These formulas are ordinary determinant expansions.

A nonzero root of \(W T\) must be considered, after dividing off \(1+x\) in odd B. They will all be simple except at \(-1\) in even B, a double root. At a simple root \(x_0\), nonvanishing of (3) proves local irreducibility. Indeed the quadratic initial form is a nonzero multiple of \((x-x_0)(y+z)\) plus a binary quadratic not divisible by \(y+z\). At a double root give \(x-x_0\) weight one and \(y,z\) weight two. The analogous initial form with \((x-x_0)^2\) is still irreducible, since dividing the binary quadratic by \(y+z\) gives odd pole order there. In either case an extra factor cannot pass through this point on the already identified vertex factor.

**Roots of \(T\).** All lie on the unit circle, away from the nonzero roots of \(W\) as verified below. In odd B the simple root at \(-1\) has already been removed. Formula (3) at the remaining roots equals
\(16 a^2(W R-S(DT)^2)\).
In C, \(R=0,\ S=1,\ DT\ne0\) at each such simple root. In B the roots satisfy \(x^k=1,\ x\ne1\), including the double root in even size. Substitution gives
\[
               W R-S(DT)^2=\frac{k}{(1-x)^2}
                             \big(2x^2+(2-k)x+2\big).
\]
A zero would require \(x+x^{-1}=(k-2)/2\) an integer of absolute value at most two, leaving just \(k=2,4,6\), each impossible by the root orders.

**Roots of \(W\).** Put \(x=\exp(2v/h)\), \(p=k+1\). The centered string is \(\sinh(pv)/\sinh v\). At a root of \(S\), \(W\ne0\) by simplicity. Where \(x^h=1\), it is nonzero by the positive variance of the string. Otherwise \(W=0\) is exactly
\[
             \sinh(pv)=\delta p\sinh v,\quad \delta=\pm1 .
\]
There are no such roots on the unit circle, by strict triangle inequality for the centered string, nor at \(v\) real modulo \(i\pi\), by the hyperbolic sine inequality. The roots are simple, since simultaneous vanishing of the derivative would force
\(\cosh(pv)=\delta\cosh v\), incompatible with the displayed equality.

At one of these roots \(A\) has rank one. Vanishing of (3) would require
\[
                  2a\,D\log(T/S)+D\log S-a=0 .
\]
Here \(T/S\) is \(\sinh(kv)/\sinh(pv)\) in C, with the extra factor \(2\cosh v\) in B. Write \(c=\cosh v,\ d=\delta\cosh(pv)\). Differentiating **before** substituting the root equation, put
\[
      f_1=(pc-d)(d-c),\qquad g_1=p(c^2-1)-cd+1 .
\]
The required equation becomes \(f_1+2(p-1)g_1=0\) in C, and
\(c(f_1+(p-1)g_1)+(p-1)(c^2-1)(pc-d)=0\) in B. Taking the resultant in \(d\) against \(d^2=p^2(c^2-1)+1\) gives respectively
\[
 -(c^2-1)(p-3)^2(p-1)^2,\qquad
  (c^2-1)(p-1)^2\big(c^2(p^2-9)-p^2+1\big).
\]
The C exception \(p=3\) was handled directly. In B the only remaining possibility has \(p>3,\ c^2>1\) real, already excluded.

This proves the determinant assertion. In B the vector residual divisor also stays irreducible upstairs. The initial quadric has a smooth torus zero. Its lift along \(x,y,z\) each of order one gives a loop on the smooth locus with odd product winding, connecting the two Spin lifts. Since the residual divisor is irreducible downstairs and the cover is finite étale, this suffices.

## Separating the full critical fiber

A fold with normal \(v\) means \(D^2\Phi\,v=0\) of corank one with nonzero third derivative along \(v\). Write \(v\cdot F=u f_v\) and choose \(v\) so that the highest weight takes value \(\epsilon\) on \(v\), with limiting vector \(b\) general in \(\sum b_i=0\). In this convention \(v\) acts on the reciprocal coordinates by the negatives of its entries. The exact kernel equations are
\[
                       D_i f_v=a f_v .                            \tag{4}
\]
The branches below have \(v\cdot F\ne0\), so their targets are nonconical. Varying \(v\) fills projective normal space locally, hence gives dense families on the critical component. Thus general choices yield genuine generic branch comparisons. By generic separability and symmetry every competing critical point over that branch has the same kernel line. By the [nonproper hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) general branch values have no point at infinity, but competing inverses may still escape along this degeneration. Take Puiseux arcs and account for those as follows.

### B

Use the ordinary vertex argument of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md) directly in the three reciprocal coordinates. Indeed \(f_v=\epsilon-\sum b_i x_i+\cdots\), so (4) solves uniquely near the vertex with
\[
 x_i\sim\frac{a\epsilon}{(3a-1)b_i},\qquad
 f_v\sim-\frac{\epsilon}{3a-1}.
\]
These are folds. The logarithmic Hessian of \(\log\Phi\) has invertible leading diagonal, hence the rank-one adjustment for \(D^2\Phi/\Phi\) drops rank by only one. The third derivative along \(v\) divided by \(u\) starts with a nonzero multiple of \(\epsilon\sum b_i^2\). The target has pole order \(3a\) and diagonal leading direction.

Move any competing growth vector to a sign chamber, letting \(w_i\ge0\) be the new reciprocal orders. Its highest height \(a\sum w_i\) must be at least \(3a\). At equality its \(f_v\) has order one by the target comparison, forcing \(w_i\le1\) in (4). Thus all equal one and its vertex is the original or the opposite by the diagonal direction. A strictly larger height would force vanishing of the leading face gradient. Only the facet nodes above can do this. But after dividing by the vertex monomial the limiting Hessian there has exactly the invertible angular block and zero radial row and column, as the face value and first derivatives vanish. Its radial kernel cannot contain the general limiting normal. Hence no other competitor is possible.

Within the original vertex the coordinate solution is unique. Inversion preserves the kernel and negates the target. In odd B exactly one of the two Spin lifts over each opposite solution restores the desired sign. In even B both lifts work at the original solution only. Thus the general critical fiber upstairs comprises exactly one pair.

### C

Here the vertex starts quadratically. Put \(x_i=\epsilon^{1/2}X_i\), let \(D_b\) now mean \(\sum b_i X_i\partial_{X_i}\), and set \(P=D_b Q\). Then the limiting equations from (4) are
\[
      D_i P(X)=k(P(X)-1)=\frac{2k}{3k-2},                          \tag{5}
\]
using homogeneity in the second equality. In particular \(f_v/\epsilon\to -2/(3k-2)\ne0\).

We need the following uniform facts. They concern only fixed quadrics and hold on a nonempty open set of complex \(b\) in its plane (for each \(k\)).

* Every nonempty principal submatrix of the symmetric matrix of \(P\) is invertible.
* The two projective quadrics equating the three \(D_iP\) have four simple intersections off the coordinate lines with common value nonzero. The log Jacobian of the three \(D_i P\) is invertible there.
* On any of those solutions the third directional coefficient \(D_b^3 Q\) is nonzero. The log Hessian of \(Q\) restricts nontrivially to \(\sum v_i=0\).
* After the common scaling in (5), products of the three \(X_i\)'s from different projective solutions never have equal or opposite \(k\)-th powers.

Here is a rational certificate for all four facts, also run by the checker. Take \(b=(1,2i,-1-2i)\) over \(\mathbb Q(i)\). Compute the log derivatives \(G_j=D_jP\) from the six terms of \(Q\). Set \(X_1=1\) and impose \(G_1-G_2,G_1-G_3\). The quotient has dimension four with basis \(1,X_2,X_3,X_3^2\). Adding any one of
\[
 X_1X_2X_3,\quad G_1,\quad\det(D_i G_j),\quad
 D_b^3 Q,\quad D_{(1,-1,0)}^2 Q
\]
gives the unit ideal. The principal minors are nonzero, excluding coordinate points of the projective system with common value zero. Off the coordinate torus at least one entry vanishes, which forces precisely such zero common value. The log Jacobian gives simplicity also projectively, by homogeneity and the nonzero common value. Finally take multiplication by
\((X_1 X_2 X_3)^2/G_1^3\)
on that four-dimensional algebra. Tensor its matrix with the entrywise complex conjugate matrix. Its degree-sixteen characteristic polynomial is squarefree and has nonzero constant term, by exact arithmetic in the checker. Thus in particular the four squared moduli of the original eigenvalues are distinct. This witnesses the last exclusion for **every** \(k\). For fixed \(k\) the desired exclusion is algebraically open. This argument does not require distinct absolute values on a Zariski open set.

Every scaled solution lifts uniquely. Indeed the derivative of (5)'s original three equations differs from that of the three \(G_i\) by the invertible target change \(I-(k/2){\bf1}{\bf1}^t\). The leading Hessian has rank one along the highest-weight direction and its order-\(\epsilon\) correction on the complementary plane is the nonzero restriction just checked. This gives rank two since the kernel is prescribed. The third derivative divided by \(u\) starts with \(-\epsilon D_b^3 Q\). Thus all are folds. The target has pole order \(3k/2\) and diagonal leading direction.

For a competitor its height \(k\sum w_i\) is at least \(3k/2\). Greater height is impossible by proper-face smoothness. At equality \(f_v\) has order one, so \(w_i\le1\). One escaping coordinate is impossible by the sum. With two escaping coordinates their signs must agree, and the remaining edge string must be nonzero to give a nonzero escaped component. Orient it so the limiting target is proportional to the vertex of that edge. After division by the vertex monomial the leading direction condition gives \(DS=0\). The leading kernel condition then gives \(D^2 S=0\), since the corresponding entry of the general \(b\) is nonzero and the rank-one term kills the limiting normal. This is impossible. The nonzero stationary points of \(\sum_{j=0}^k u^j\) are simple derivative roots, by differentiating the geometric-series formula, and the substitution \(u=x^2\) is étale on the torus.

At three escaping coordinates the vertex must be the original or opposite by its leading direction. Invert if needed to return to the original kernel problem. The smallest reciprocal order cannot be below \(1/2\), since (4) at twice that smaller order would give zero log derivatives of the quadratic restricted to the tied positions, contrary to the principal-minor test. Thus all three orders are exactly \(1/2\). We are comparing precisely the solutions of (5). The actual leading target compares products to the \(k\)-th power, allowing either sign under inversion. Hence only the same projective solution is possible. Its two scaled lifts differ by the global sign in all three positions, exactly also after lifting by uniqueness and parity of the weights. That operation changes \(F\) by \((-1)^k\). This proves the asserted single pair in C too.

## Degree, escape and branch degree

In C and even B proper-face smoothness gives finiteness and normalized volume by the [face theorem](FACE_NONDEGENERACY_CLASSIFICATION.md). In vector coordinates the volume is \(6(2a)^3\). For Spin multiply by two. Norm growth on a generic ray then gives the branch degree \(3N/2\), by the [nondegenerate norm formula](SIGNED_COLUMN_DEGREES.md) and the two simple folds upstairs.

In odd B the only possible losses come from the six facets at the residual nodes. We include the calculation to distinguish the degree correction from actual inertia. At any oriented facet use a primitive boundary coordinate \(w\) on Spin, for example the reciprocal square root of the product of the vector coordinates after orienting the escaping position as a pole. The two remaining vector coordinates complete this to a torus frame. Thus each residual vector node specifies one boundary point. Write \(R=w^k\Phi\), analytic near \(w=0\). The scaled character has an analytic moving node \(P(w)\) in the two finite coordinates with critical value identically zero. Indeed the two factors continue to intersect transversely by (2). At the two-pin node both factors are fixed. At a single pin the second zero moves.

At a single pin the moving position has displacement of exact order two. To verify this, the C factor in (2), after removing its escaping highest power, has as first correction in the reciprocal escaping **vector** coordinate the rank-two character with indices \(r=d,\ s=d-1\) in the divided difference above. This follows immediately by expansion of (1) for C. The determinant contributes the next shifted exponent, or equivalently one obtains the vector character times the leading rank-two column minus the character with \(r=d+1,\ s=d\). The recurrence of \(U_j\) gives precisely the stated character. Its value at the single-pin zero is nonzero. In fact \(U_{d+1}/U_d\) has the same nonzero value at the two arguments there, while \(U_{d-1}/U_d\) has different values by the recurrence. Thus the implicit zero moves at first vector order, giving second order in \(w\). Angular monomial units do not affect this assertion.

Take target coordinates \(\eta_0,\eta'\) dual to the log derivatives in \(w\) and the remaining torus variables. The original equations are
\[
        D'R=\eta'w^k,\qquad -kR+w R_w=\eta_0 w^k.                 \tag{6}
\]
First perturb \(R\) by a general section \(\epsilon G\) from Laurent support in the weight polytope on the Spin lattice. This gives full nearby degree \(12k^3\). At each boundary point solve the first two perturbed equations using the invertible Hessian. At zero perturbation the angular solution differs from \(P(w)\) by \(O(w^k)\). Thus \(R=O(w^{2k})\) there, and \(R_w=O(w^k)\) since \(R_w\) vanishes at the moving node. In the remaining equation the \(w\)-order at \(\epsilon=0\) is exactly \(k\) for general \(\eta_0\). The first perturbing coefficient at \(w=0\) is \(-kG(0,P(0))\ne0\). Thus each node loses exactly \(k\) sheets by Weierstrass preparation. All original simple inverses lift, and every other perturbed inverse must have one of the indicated limits by the face test. This gives the claimed \(N\).

At zero perturbation fix generic \(\eta'\). Let \(H\) denote the angular log Hessian at \(P(0)\), and use additive logs locally for \(P\). Taylor expansion at \(P(w)\) in (6) gives
\[
      \eta_0=-w\,\eta'\cdot P'(w)
              -\tfrac{k}{2}w^k\,{\eta'}^t H^{-1}\eta'
              +o(w^k).
\]
Indeed use moving angular coordinates, so the chain-rule contribution from their motion is the exact first term, and the remaining partial derivative in \(w\) at fixed displacement is quadratic in that displacement. Hence the wall \(\eta_0=0\), an ordinary coordinate wall in the original target, has one escaping cycle of length \(k\) at the fixed crossing and \(4d\) cycles of length two at the moving crossings, **per orientation**. This gives the whole divisorial escape since (6) forces the limiting wall condition at every node over a bounded target. All remaining sheets at a generic wall are interior and unramified. The logarithmic Jacobian has order \(e-2k\) in \(w\) at a cycle of length \(e\). The angular determinant contributes \(-2k\), and at fixed angular outputs the remaining log derivative contributes \(e\).

On a generic ray of targets of size \(L\to\infty\), every sheet contributes growth \(L^3\) to the Jacobian. To justify the usual leading-face argument one must exclude a vanishing face gradient. This would require a residual node as above with \(A=L w^k\to0\). The first equations force displacement \(O(A)\) from the moving node. Now \(R=O(A^2)\) and \(wR_w=O(w A)\), inconsistent with the radial equation at a generic target direction. Hence the leading face gradient is nonzero, and after dividing by \(L\) its Hessian must be invertible since that face gradient attains a generic target. This gives the growth assertion.

Thus the full Jacobian norm on affine target space has the branch square as numerator and only the counted wall poles in its denominator. Contracted spin factors map into lines and do not give divisorial zeros. Comparing generic ray growth and adding the finite pole orders gives
\[
                    2\deg\Delta=3N+6\big[k+4d(2k-2)\big],
\]
as claimed.

## Group implications

The single branch with one critical pair gives every pair permutation and every sum-zero flip by the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md), since other inertia is conical. The pair involutions commute with transport including Weyl return.

* For the central pairs inversion symmetry makes the ordered total zero by the [rotation formula](GENERAL_ROTATION_FORMULA.md). In C, the product of effective inverses is a Weyl-fixed constant on the adjoint torus, hence the identity by the Cartan column gcds. Its lifts are central so the unmarked total also vanishes.
* In even B the corresponding constant vector product is one as well. On a generic coordinate wall pair vector inverses under the short reflection. The map is finite and the branch nonconical, so limits are simple. Only the \(-1\) fixed positions could give an extra minus sign in this coordinate. Their count is even. Indeed the two remaining equations are the restricted inversion-symmetric log gradient, with even generic degree if dominant by the [inversion parity proof](SIGNED_STABLE_DEGREE_LIFTS.md). This proves Weyl return preserves zero total also here.
* For the inversion pairs ordered parity is even by the same conical theorem. In C this persists on forgetting the marking by the [signed transfer argument](SIGNED_TRANSFER_AND_ESCAPE.md). One can see it here just from finiteness. At a generic reflection wall no interior limit is fixed by the pairing or its composition with that reflection, since their fixed loci have dimension at most one. The half-turn with Weyl return therefore has even total. In odd B the [general spinor sign theorem](SIGNED_TRANSFER_AND_ESCAPE.md) applies in this rank without a stability bound and gives an odd unmarked total. Directly, a short reflection exchanges the two oriented escape sets. Its half-turn has square equal to the ordered inertia, so each pair of oriented cycles contributes one even-length cycle. Their number \(1+4d\) is odd. The interior sign is even by the same fixed-locus test as in C. The sign on all individual sheets is exactly the total flip parity.

The Lie base has the unmarked group by regular semisimple conjugation and geometric integrality of the general orbit.

## Reproducible checks

~~~sh
sage -python tools/check_bc3_last_node.py
~~~

Run from this directory with assertions enabled. All checks passed. Besides the exact certificates identified above, the script expands full Weyl determinants for \(1\le k\le5\), comparing edge terms and rational factorizations with the predictions. Direct inverse ideals at a rational vector give length \(384\) for the C double column and \(117\) pairs for the B triple spin weight. The latter uses (2) and squared target equations. With all target entries nonzero the two signs of the spin product recover exactly the paired vector positions by their signed differences \(t_i-t_i^{-1}\). These specialized lengths are checks. The degree proof counts all generic inverses, including losses at the boundary.
