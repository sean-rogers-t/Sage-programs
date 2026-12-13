# Both end labels in \(B_3,C_3\)

Let the ordinary Dynkin labels be \((a,0,c)\), with **arbitrary** \(a,c>0\). Use the simply connected group over \(\mathbb C\). On its effective torus let \(F=D\Phi\) be the logarithmic gradient of the character. The [generalized Cayley map](https://arxiv.org/abs/math/0109066) restricts to this up to the fixed trace normalization by the [explicit torus formula](https://arxiv.org/abs/1701.01538). Use the effective degree \(m\) in the [signed polar formula](BC3_REGULAR_DEGREES.md).

**Theorem.** There is one interior branch surface, nonconical. At a general point its effective ramified inverses form one deck orbit of ordinary folds. Write \(q=2\) for odd \(c\) in B, respectively odd \(a+c\) in C, and \(q=1\) otherwise.

* For \(q=1\) the effective monodromy is \(S_m\). The simply connected group has \(2m\) sheets and all permutations of the \(m\) central pairs with all even total exchanges within pairs.
* For \(q=2\) the two levels coincide. The \(m\) sheets are paired by the central twisted inversion. All permutations of the \(m/2\) pairs and all even total exchanges occur.

These are the ordered groups. They hold also on the simultaneous quotient and Lie algebra, except that in paired B one gets **all** exchanges there. The logarithmic Jacobian is reduced irreducible on the actual torus after stripping the contracted factors over \(t_i=-1\) for B with odd \(c\). There are no factors to strip in the other cases.

This is a project deduction. It uses the four-edge approach of the [SL4 proof](A3_TWO_END_MONODROMY.md), with two changes. In C a fifth first-order weight is essential, even though it is on no edge. At the singular facet comparison, by contrast, the two equal coordinate entries cause no new complication because the actual angular characters have only nodes.

## Vertices and first steps

Put
\[
 L=\begin{cases}1&{\rm B},\\2&{\rm C},\end{cases}
 \qquad r=Lc/2,\quad p=a+r,\quad
 \lambda=(p,r,r),\quad A=p,\quad B=p+r,\quad C=(p+2r)/L,\quad H=A+C.
\]
Here \(B,C\) in formulas are numbers. Use vector torus coordinates \(t_1,t_2,t_3\), passing to the indicated finite covers or invariant fields for actual characters. A highest vertex has four incoming edge monomials
\[
 u=t_2/t_1,\qquad v=t_3/t_1,\qquad
 w=t_2^{-L},\qquad z=t_3^{-L},\qquad u^Lw=v^Lz .
\]
Indeed the dominant normal cone is enlarged by interchanging the two smaller entries. Its inequalities say that these two entries of a normal are nonnegative and at most the first. Their duals give precisely the displayed rays. In C also put \(R=(t_2t_3)^{-1}\), so \(R^2=wz\). Write \(\delta=[L=2]\). Terms involving \(\delta R\) are absent in B.

Every deficit of a weight from \(\lambda\) is an integral nonnegative combination of the four steps and, in C, \(R\). Indeed at first-coordinate deficit \(d\ge0\), assign a total of \(d\) steps between \(u,v\) to leave both remaining coordinates nonnegative. The lower bounds for the two allocations are integral and feasible by cone membership. The remaining pair is unrestricted in B and has even sum in C, giving the assertion. All steps have common grade one under a rational positive grading. For the four extremal ones the coefficient in the character is one. In C the extra coefficient is also one. On the face fixing the first coordinate this is the first lowering by the root \(e_2+e_3\) of the \(C_2\) weight \((c,c)\). In simple coordinates this subtracts each simple root once, and exactly the lowering order starting with the long root is possible, by the simple strings. Equivalently use the edge expansion below. Thus
\[
    f=\Phi/t^\lambda=1+u+v+w+z+\delta R+\text{terms of grade at least two}.
\]

Use a local monomial parametrization
\[
   u=Us,\quad v=U/s,\qquad
   w=W/s^L,\quad z=W s^L,\quad
   t^\lambda=U^{-A}W^{-C}.
\]
Then \(R=W\) in C. On the root torus the redundancy is
\((U,W,s)\mapsto(-U,(-1)^L W,-s)\). Indeed \(u,v,z\) are root coordinates, a basis since their index in the vector lattice is \(L\). The remaining monomial choices on the effective torus multiply the target by the \(q\)-th roots of unity. In particular \(LC>A\), and \(H>1\).

## One distinguished determinant factor

Let \(J=\det D^2\Phi,\ j=J/t^{3\lambda}\) on the root torus. The first homogeneous part of \(j\) is proportional to
\[
\begin{split}
 T={}&4C^2U^2+4A^2 W^2( L^2+\delta(s^2+s^{-2}))\\
 &+UW\left[
   (LC+A)^2(s^{L+1}+s^{-L-1})
   +(LC-A)^2(s^{L-1}+s^{1-L})
   +\delta A^2(s+s^{-1})
 \right].
\end{split}
\]
To compute it, compress the order-one Hessian divided by \(t^\lambda\) to the two directions \((C,-A,0),(0,0,1)\) killing \(\lambda\) in \((U,W,s)\) log coordinates. Its entries are
\[
 \begin{pmatrix}
 C^2 U s_1+A^2 W(s_L+\delta) & CU d_1-ALW d_L\\
 CU d_1-ALW d_L & U s_1+L^2 W s_L
 \end{pmatrix},\qquad
 s_j=s^j+s^{-j},\quad d_j=s^j-s^{-j}.
\]
The order-zero matrix has rank one, and this determinant gives its first nonzero correction.

The quadratic \(T\) in \(U/W\) is irreducible over \(\mathbb C(s)\). In B its discriminant up to a square has the factor
\((C+A)^2(s+s^{-1})^2-16AC\) with simple roots since \(C>A\). In C set \(b=s+s^{-1}\). The discriminant as a polynomial in \(b\) is
\[
 b^2\left[(2C+A)^2(b^2-3)+(2C-A)^2+A^2\right]^2
               -64A^2 C^2(b^2+2).
\]
This even sextic cannot be a square, since a square root would be odd and the constant term is nonzero. Nor can it become a square after adjoining \(\sqrt{b^2-4}\), since at \(b=2\) it is \(4(8C^2-3A^2)^2\ne0\) by rationality. Primitivity now gives Laurent irreducibility, also downstairs. Thus exactly one global factor receives \(T\) and occurs once at this grading.

At **every** valuation positive on the steps the initial of \(j\) equals the corresponding initial of \(T\). By Cauchy–Binet, three independent weight columns must participate, so each contributing monomial uses at least two distinct steps. The product of any two distinct steps already occurs in \(T\), including the products with \(R\) in C. This also follows directly by taking the highest weight and those two one-step weights, whose determinant is nonzero by \(LC>A\). A higher-grade term is therefore strictly later. It follows as in A3 that every other global factor has the same sole minimizing monomial throughout that open vertex cone. Indeed restricting the minimization of each factor to its first homogeneous terms can only increase the minimum, and the sum is unchanged by the statement about \(T\). For a factor with just one such term no tie at another interior weight is possible by varying that weight slightly.

We next show this distinguished factor is shared by all vertices and exhausts \(j\) apart from the stated contracted factors.

## Testing the open edges

There are two edge orbits. In each use a root coordinate \(x\) along the edge and two transverse root coordinates \(y,z'\), with
\[
     t^\lambda=x^{-a_x}y^{-a_y}(z')^{-a_z},\qquad
     f=S(x)(1+yL_y+z'L_z)+O((y,z')^2)
\]
and \(S=S_d=1+x+\cdots+x^d\). Set \(D_x=x\partial_x,\ P=D_x\log S,\ W_0=S^2D_xP\). By the [edge determinant calculation](A3_ADJACENT_MONODROMY.md), the first edge term of \(j\) is
\[
              W_0 S(a_z^2 y L_y+a_y^2 z'L_z).
\]
Nonzero roots of \(W_0\) are simple and off the unit circle by the [string lemma](RHO_MULTIPLE_MONODROMY.md). At one of these roots, with \(S,L_y,L_z\) units, the local quadratic initial is irreducible if
\[
       \Delta=P-a_x+a_yD_x\log L_y+a_zD_x\log L_z\ne0 .
\]
Indeed after moving the \(x\) displacement by an angular linear form the quadratic is a nonzero mixed \(yz'\) term plus the displaced variable times a linear form with both coefficients nonzero. Also put \(h=P-d/2,\ t=(x+1)/(x-1)\). At such a root
\[
     h(h+t)=d(d+2)/4,\qquad
     D_x\log(S_{d-1}/S_d)=-1/2-h/(d+2).
\]
These follow from differentiating the geometric sum, or the Riccati computation in the same notes.

For clarity, in each chart the factor receiving the ratio-dependent linear edge term is the distinguished factor at **both** ends. There is only one such factor. Divide each transverse initial by its monomial powers. Their product remains linear with both terms, so all but one depend just on \(x\). To see the assertion at a given vertex, give \(x\) small positive order and the two transverse variables orders close to one, adjusted so the lowest \(x\)-powers of the two terms tie. This is possible since their exponent difference in \(y,z'\) is \((1,-1)\). Higher transverse terms remain later. The new valuation is positive on all steps, so only the distinguished factor can carry that tie. At the other vertex the edge variable is inverted and the transverse variables changed by permutation and \(x\)-units. This follows also from the explicit charts below, where the transverse orders are the two primitive normals of the adjacent facets. Thus the distinguished factor transports and is global by connectivity. Any further change of minimizing monomial across this edge requires a nonconstant Laurent coefficient up to monomial in some other factor. It must have a torus root common to both displayed edge coefficients. Such a root is impossible when the local initial is irreducible, because the ratio-dependent factor already vanishes at that edge point.

### The \(a\)-edge

Take \(x=u,\ y=v,\ z'=z\). The coefficients are
\[
       (a_x,a_y,a_z)=(-r,B,C),\qquad
       d=a,\qquad L_y=S_{a-1}/S_a,\qquad L_z=1.
\]
Indeed on \(z'=0\) the character normalized at the vertex is \(h_a(1,x,y)\), the complete symmetric polynomial, by the three-letter Levi. At \(y=0\) it is \(S_a(x)S_c(z')\) by the split facet. These adjacent strings \(S_{a-1},S_a\) have no common root. So only \(W_0\) requires testing, and there
\[
                     \Delta=h(1-B/(a+2)).
\]
This vanishes only when \(r=1\). We postpone this resonance.

### The \(c\)-edge

Take \(x=w,\ y=u/v=t_2/t_3,\ z'=v\), again a root basis. Then
\[
  (a_x,a_y,a_z)=(C,B,A),\qquad d=c,\qquad
  L_y=x(1+x)^{2/L-1}S_{c-1}/S_c,\qquad L_z=1 .
\]
To verify \(L_y\) put \(z'=0\) and use the rank-two alternant at angular weight \((r,r)\). The shifted frequencies differ by one. To order \(y\) the normalized denominator contributes its inverse factor \(1+y S_{2/L}(x)\) besides the \(x\)-string denominator. The swapped frequencies contribute \(-y S_{c+2/L}(x)\) to the quotient. Thus the coefficient is \(S_c S_{2/L}-S_{c+2/L}\), as displayed. At \(y=0\) we again have two independent strings.

At a root of \(W_0\) all factors needed in the test are units. In C
\[
                      \Delta=h(1-B/(c+2)).
\]
Vanishing would force \(a+c=2\), when \(c=1\) and there is no such root. In B
\[
                      \Delta=h(1-B/(c+2))+B/(2t).
\]
For \(B\le c+2\) the real parts give nonvanishing. Indeed \(t,1/t,h\) have real parts of the same strict sign off the unit circle, by expressing the centered log derivative as a sum over unit roots. Otherwise vanishing gives \(ht>(c+2)/2\), forcing \(h^2\) real and hence \(h,t,x\) real. Positive \(x\) is impossible by positivity of the string variance. Negative \(x\) gives \(|t|<1\) and \(h^2<c(c+2)/4\), a contradiction.

The only other common root is \(x=-1\) for B with odd \(c\). Here all three shifted frequencies in the full B alternant are integers. At \(t_2=-1\) the entire numerator row vanishes, while the Weyl denominator is generically nonzero. Thus this translated torus divides the character. There \(F\) lies in an axis, so the divisor divides \(J\) and is contracted. Its multiplicity in \(J\) is exactly one and it exhausts the common root since \(W_0 S_c\) has a simple zero there. Take all Weyl translates of this factor.

### The resonance \(r=1\)

Strip the contracted binomials when present. Every potential extra factor can change minimizing monomial only across an \(a\)-edge. Consider the split facet \(y=0\) of the \(a\)-edge chart, writing \(z=z'\). The extra factor's facet initial therefore depends **only on \(x\)** up to monomial. Indeed its Newton polytope is the convex hull of the unique minima for the vertex cones, by density of those open cones. On this facet the four minima come in equal pairs across the \(c\)-edges. Across the other pair of edges any difference lies in the \(x\)-direction, since the minima tie throughout the common normal cone. This proves the assertion. A possible common root \(\xi\) at our \(a\)-edge would then be a simple root in \(x\) along the whole split facet, since \(W_0\) has that root simply. Consequently in the extra factor's root graph the coefficient of \(y\) in \(\log(x/\xi)\) **must be Laurent polynomial in \(z\)**. This follows by implicit differentiation after removing the facet monomial.

Here is the obstruction from the actual signed character. Put \(N=1+1/x,\ M=S_{a-1}(x)/S_a(x)\). At general \(x,z\)
\[
 \frac{f}{S_a(x) S_c(z)}
    =1+y f_1+O(y^2),\qquad
 f_1=N S_{2/L}(z)-(N-M)\frac{S_{c+2/L}(z)}{S_c(z)} .
\]
Indeed expand the Weyl numerator along the two large entries, using shifted frequencies \(K>k>l\), with \(K-k=a+1,\ k-l=1,\ 2l=L(c+1)\). The sole next pair is \(K,l\). Its ratio after division by the leading pair is
\(-y(1-x^{a+2})S_{c+2/L}(z)/(x(1-x^{a+1})S_c(z))\).
The inverse off-facet Weyl denominator contributes the displayed positive term, by the roots involving one large entry and the remaining coordinate, including the two single-coordinate short roots in B.

At \(x=\xi,\ y=0\), general \(z\), the log Hessian divided by \(\Phi\) has rank two. It equals the log-character Hessian plus the log-gradient square. The first has just the nonzero \(z\)-entry, the second has nonzero \(y\)-direction. The common kernel is
\[
             D_x+b D_y,\qquad b=(P+r)/B .
\]
Compute the first change in the determinant by contracting the change of the matrix with this vector, keeping \(b\) fixed. The log-gradient square contributes zero. The \(x\)-derivative of the contracted form is \(D_x^2 P\ne0\). Hence the claimed graph coefficient equals
\[
                  -\frac{(D_x+b)^2 f_1}{D_x^2 P}
                      \bigg|_{x=\xi}.
\]
But the pole coefficient is nonzero. In detail
\[
 (D_x+b)^2(N-M)
    =\frac{a(a-2h+2)(a+2h+2)^2}
            {4(a+2)^2(a+2h)}\ne0 .
\]
For verification write \(Y=x^a/S_a=1-M\). At this point
\[
 (a+1)M=a+(1/x-1)P,\quad D_x Y=(a-P)Y,\quad
 D_x^2Y=(a-P)^2Y.
\]
Substitution together with \(t=a(a+2)/(4h)-h\) gives the fraction. A candidate zero or denominator zero would force \(t=\pm1\) by the same identity. Finally \(Lc/2=1\) means \(2/L=c\), so \(S_{c+2/L}/S_c\) has poles at the nonidentity \((c+1)\)-st roots. This contradicts Laurent polynomial dependence.

We have excluded the last possible edge change. All remaining factors have the same minimizer at every vertex and hence are Laurent units. This proves reduced irreducibility after the stated removal on the root torus.

### Persistence on torus covers

In the \(a\)-edge chart take \(\operatorname{ord}x=0,\ \operatorname{ord}y=j,\ \operatorname{ord}z=1\), for \(j=2,3\). The initial is the \(z\) term of the edge expansion. Its coefficient has a simple torus zero at every nonidentity \((a+1)\)-st root, since \(W_0\) is nonzero at a simple string zero. The implicit function theorem gives smooth punctured branches with these winding vectors. They avoid all the removed divisors, since each \(t_i\) tends to infinity. In root coordinates \(u,v,z\) the two vectors and their images under swapping the two smaller entries are
\[
                 (0,j,1),\qquad (j,0,1+Lj).
\]
They generate the full root-torus winding lattice. Thus the smooth locus of the distinguished factor lifts connectedly to every isogeny cover, proving the irreducibility assertion there by the [winding argument](RHO_MULTIPLE_MONODROMY.md).

## A fold with a distinguishable leading scale

Let \(k\) be general and choose
\[
 b_0=(C,-A,k),\qquad b_\epsilon=b_0+\epsilon b_1,\qquad
 \lambda(b_1)=1
\]
in the \(U,W,s\) log directions. This gives a general limiting normal in \(\lambda^\perp\) up to scale. Scale \(U,W\) to order one with respect to \(\epsilon\), keeping \(s\) a unit. In the following leading equations write the same letters for the nonzero leading coefficients. Define
\[
 \begin{split}
 L_1&=(C+k)s+(C-k)/s,\\
 L_2&=(-A+Lk)s^L+(-A-Lk)/s^L-\delta A,\\
 f_*&=1+U L_1+W L_2.
 \end{split}
\]
The potential \(b_\epsilon\cdot F\), after removing \(t^\lambda\) and dividing by \(\epsilon\), starts with \(f_*\). The critical equations for this potential, equivalently the Hessian-kernel equations, therefore start with
\[
 f_*=\frac1{1-H},\qquad U L_1=A f_*,\quad W L_2=C f_*,
 \qquad A D_s\log L_1+C D_s\log L_2=0 .
\]
In particular only roots with both \(L_i\) nonzero can be used.

To understand the last equation take a second, auxiliary limit \(k\to C\). Clear denominators in \(d=s^2\), writing
\[
    P_1=(C+k)d+C-k,\qquad
    P_2=(-A+Lk)d^L-\delta A d^{L/2}-A-Lk .
\]
Omit the middle term in B. The equation is
\[
  A(2dP_1'-P_1)P_2+C P_1(2dP_2'-L P_2)=0 .
\]
At \(k=C\) the root zero is simple since \(A\ne LC\). Its displacement is of order exactly one in \(k-C\), and \(P_1\) also has order one there. Indeed the first linear relation is
\[
        2C(A-LC)d+(A+LC)(k-C)=0 .
\]
The remaining roots satisfy
\[
                     (A-LC)P_2+2C dP_2'=0
                      \quad (k=C).
\]
In B this has one nonzero simple root. In C it reads
\[
         (4C^2-A^2)(d^2+1)-A^2 d=0.
\]
The roots are nonzero and simple, since \(3A^2=8C^2\) is impossible. Neither case shares a remaining root with \(P_2\), since \(P_2\) itself has only simple roots at \(k=C\). This counts all roots even after deformation, by the degree \(L+1\).

Choose the solution tending to zero in \(d\). Along this solution \(L_1,L_2\) have respective orders \(1/2,-L/2\) in \(k-C\). Hence the leading scale of the target, \(U^{-A}W^{-C}\), has order
\[
                             (A-LC)/2<0 .
\]
Every other root has finite nonzero scale. For general fixed \(k\) this distinguishes our solution even after allowing all monomial phases or target negation. The two signs of \(s\) give the root-coordinate redundancy already noted. Simplicity gives a unique analytic solution for each leading choice by the implicit function theorem on the scaled equations, taking Puiseux lifts for the vertex monomial as necessary.

This is an ordinary fold. First, the compressed Hessian has a nonzero entry to first order. In B both diagonal entries cannot vanish at the small root because \(C>A,\ s_1\ne0\). In C their coefficients in \(U,W\) have determinant
\[
               s_1\big((4C^2-A^2)s_2-A^2\big),
\]
which is nonzero near the small root. With the rank-one constant matrix and the imposed kernel, the full Hessian thus has rank two.

For transversality set
\[
 b_u=C+k,\quad b_v=C-k,\quad b_w=-A-Lk,\quad b_z=-A+Lk,
 \quad b_R=-A .
\]
The limit of the third directional derivative divided by \(\epsilon t^\lambda\) is the sum of \(b_i^3\) times the corresponding first-step coefficients. The critical equations give
\[
 b_u u+b_v v=A f_*,\qquad b_w w+b_z z-\delta A R=C f_*,\qquad
 b_u u-b_v v=L(b_w w-b_z z)=T_* f_* .
\]
Now take the auxiliary limit again. The \(w\) term dominates the second sum, and \(R=W\) in C tends to zero. Thus \(T_*\to LC\). Squaring the two values \(C\pm k\) and the two values \(-A\pm Lk\) to compute the cubic sum, and dividing also by \(f_*\), gives the limit
\[
             AC(A+C)+(A+CL^2)C^2+2(A+C)C\,LC\ne0 .
\]
This proves transversality for general \(k\). The target has leading direction \(\lambda\) and pole order \(H\), and its pairing with \(b_\epsilon\) has order \(1-H\) with nonzero coefficient. Hence the branch is nonconical. Varying \(k,\epsilon\) varies the projective normal densely. The constructed folds therefore detect the general branch behavior.

## Exclusion of other folds

Any competing critical inverse at a general point of this branch has the same kernel by generic separability and symmetry. There is no competing generic escape by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Follow such a critical competitor along the degeneration just constructed, after Puiseux extension. The maximum vertex height on its outward valuation is at least \(H\) by the target order.

If it is larger, the leading face gradient vanishes. The face value vanishes too by pairing with the normal of positive height. In fact all possible singular face zeroes here are **nodes**, finitely many on the angular tori. The edge strings have simple zeros. On the split facet the two strings meet transversely. On the three-letter facet the complete symmetric zero set is smooth by the [symmetric derivative identity](A_SYMMETRIC_POWER_MONODROMY.md). On the remaining axis facet use the [signed angular list](BC3_REGULAR_DEGREES.md). A point worse than a node there needs both angular columns zero with matching derivative signs and at most one denominator line removed. In its shifted notation the middle gap is one, so the two letters are in the common zero set of order \(\gcd(2,L(c+1))\). In C both are pinned, giving at least two removals. In B matching signs require equality, whence equality and inverse equality both hold. This also gives at least two removals. Thus any singularity has invertible angular Hessian. Its scaled full Hessian has only a two-dimensional angular block and leaves one prescribed kernel line, impossible for general \(b_0\).

It remains to consider equal maximum height \(H\).

* **Facet.** The primitive root-lattice heights at the three normals are \(A,B,C\), all less than \(H\). Thus the first positive transverse order of a deficit is greater than one. Apply the exposing log derivative to \(b_\epsilon\cdot F\) and subtract \(H\) times that function. The derivative vanishes by criticality, and the function has order \(1-H\). But subtracting the face height removes all face terms, leaving strictly greater order. This is impossible.
* **Edge.** A simple string zero has leading gradient along a root, whereas \(\lambda\) has three nonzero entries. Otherwise the leading gradient is along an affine point of the edge line, with string parameter \(P=D_x\log S_d\). The specified rational direction determines \(P\) uniquely, and rationally, since the edge line has positive exposing height. This gives finitely many \(x\). At a rational value of \(P\), its derivative cannot vanish on the torus. Indeed the displayed Riccati identity at a stationary point would imply rational \(x\), since \(h\ne0\). But \(W_0/x\) is monic integral with constant one by direct summation of squared pair differences. The only possible rational roots are \(1,-1\), both excluded. Thus the limiting Hessian has an invertible radial and edge minor, with determinant proportional to \(S_d^2 D_xP\). Its possible kernel lines again cannot contain general \(b_0\).
* **Vertex.** Only the chosen direction and its negative can occur. Invert back from the latter, negating the target since \(\Phi\) is self-dual. We show every step has order one. The positive weighted average is fixed by \(\operatorname{ord}t^\lambda=-H\), since the four extremal steps enter \(t^{-\lambda}\) with exponents \(A/2,A/2,C/2,C/2\). Suppose the minimum is less than one. Put \(g=(b_\epsilon\cdot F)/t^\lambda\), of order one. The critical equations give \(Dg=-\lambda g\). Thus at the minimum order the first steps attaining it must be dependent, since the coefficients \(b_i\) are nonzero for general \(k\). Any proper subset of the four extreme steps is independent. If the extra \(R\) in C occurs at the minimum, both \(w,z\) must occur there too. Exactly one of \(u,v\) cannot join them, by the \(U\)-derivative. Both would make all orders equal, impossible. With neither, the \(s,W\)-equations at this order require
\[
                      b_w w=b_z z,\qquad 2 b_w w=A R
\]
on leading coefficients. Since \(R^2=wz\), this gives \(4(A^2-4k^2)=A^2\), excluded. So the minimum is at least one, proving equality everywhere.

All competing vertex solutions are therefore among the leading choices already separated. At the chosen root only one monomial lift can give the target, with the opposite vertex contributing its twisted inverse exactly for \(q=2\). In that case it is a genuinely different fold at a general value. This proves the claimed matching count.

## Passing to monodromy

There are at least three deck orbits even on the effective level. In fact the eight signed diagonal facets give at least eight effective sheets near general target infinity. For each facet the projective face-gradient map on its angular torus is dominant. Normalize by the normal component, which is positive height times the character. At a positive real angular point its tangential derivative is the covariance matrix of the angular weights with positive probabilities proportional to the weighted monomials. It is invertible since the polygon has dimension two. Hence one can solve for a common general projective direction, étale and with nonzero normal component, at all eight oriented facets. In a primitive effective radial parameter the actual radial magnitude then has a pole of positive integer order, by implicit angular lifting. This supplies at least one sheet per orientation with distinct valuation rays. Since effective pairing divides the count by at most two this suffices.

All other critical factors are contracted as proved above. The [conical inertia argument](CONICAL_INERTIA_THEOREM.md) therefore gives the full kernel of total shift in each asserted group. Here the deck group on the simply connected inverse is of order two, acting by translation or twisted inversion, and the effective unpaired case has trivial deck. The total and Weyl-return calculation in the [degree note](BC3_REGULAR_DEGREES.md) gives zero ordered total and the extra inversion return precisely for paired B. Passing to the Lie base uses the regular semisimple marking comparison as in the [rank-three proof](RANK_THREE_REGULAR_MONODROMY.md).

No step invokes genericity in the integer labels. In particular dropping the middle step \(R\) in C would change both the determinant and the leading normal equation.

## Reproducibility

Run `sage -python tools/audit_bc3_singular_vertices.py`. The [script](tools/audit_bc3_singular_vertices.py) constructs full weight multiplicities independently of the displayed alternant manipulations. For ten highest weights it checks both edge expansions, the split-facet derivative and the complete leading determinant including the extra first-order C weight. For four it also factors the full rational-coefficient Jacobian on the root chart. The [symbolic SL4 test](tools/audit_a3_singular_vertices.py) independently verifies the shared nonvanishing pole coefficient. These are controls on the algebra. The uniform proof above handles irreducibility over \(\mathbb C\), all labels, and the competing arcs.
