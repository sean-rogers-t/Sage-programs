# All four fundamental representations of F4

## Statement and inputs

Use the [trace map](https://arxiv.org/abs/math/0109066) and its [logarithmic gradient on a maximal torus](https://arxiv.org/abs/1701.01538). Over the complex numbers use \(F=D\chi\), \(H=D^2\chi\), \(J=\det H\), suppressing an invertible linear normalization. In Bourbaki order the geometric monodromy for each fundamental weight is the **full symmetric group** on the indicated number of sheets, on the ordered torus, simultaneous Weyl quotient and Lie bases alike. The simply connected and effective tori coincide.

| highest weight | dimension | degree | input |
|---|---:|---:|---|
| \(\omega_1\) | 52 | 384 | [adjoint](EXCEPTIONAL_ADJOINT_MONODROMY.md) |
| \(\omega_2\) | 1274 | 4992 | below |
| \(\omega_3\) | 273 | 1128 | below |
| \(\omega_4\) | 26 | 96 | [small weights](MINUSCULE_MONODROMY_CLASSIFICATION.md) |

For the two middle weights the torus map is finite. Its reduced affine branch hypersurface is irreducible, of ordinary degree **21696** and **4872** respectively, with exactly one simple fold over a general branch point. The degree counts include boundary corrections. The two middle rows and branch calculations are project deductions, using standard highest-weight theory, toric divisor calculus, blowup formulas and meridian generation. The [exact check](tools/check_f4_fundamental.py) supplies character coefficients, irreducibility witnesses and a characteristic-zero calculation excluding other folds.

## The compactification and the list of base strata

Use orthonormal coordinates \(e_i\), lattice \(\mathbb Z^4+\mathbb Z(1,1,1,1)/2\), and simple roots \(e_2-e_3,e_3-e_4,e_4,(e_1-e_2-e_3-e_4)/2\). The two weights are \((2,1,1,0),(3,1,1,1)/2\). Let \(X\) be the normal projective toric variety of the weight hull, \(D\) its ample Cartier class, \(B\) its reduced toric boundary. Consider the linear system \([1:F]\). At a proper face its base points are precisely the singular torus zeros of the face character, with its common monomial removed. Indeed one normal derivative recovers a nonzero multiple of its value, since zero is interior. The remaining conditions are logarithmic tangential derivatives. Locally multiply all sections by the same trivializing monomial. When changing angular units or taking logs in the calculations below, keep the normal derivative of the original character as a section.

Move any exposing covector into the dominant chamber. Extremal weights form the Levi character generated from the highest weight by the simple roots orthogonal to that covector. Only the connected component containing the marked node acts. Its rank is the dimension, since the orbit differences span by irreducibility. Thus the two facet orbits have outward primitive normals conjugate to \(e_1+e_2\) (C3) and \(2e_1\) (B3), 24 of each. Write \(t_i\) for coordinates with characters \(e_i\), \(x_i=t_i+t_i^{-1}\) in the appropriate three-dimensional frame, and \(E_j\) for elementary symmetric polynomials in the three \(x_i\). In the C3 frame the vector coordinates are \((e_1-e_2)/2,(e_3+e_4)/2,(e_3-e_4)/2\) and the tangential lattice consists of integer triples of even sum. In the B3 frame use \(e_2,e_3,e_4\) with full integral tangential lattice. Half characters or other auxiliary roots can be taken étale locally. Count on the actual orbit torus. Put \(a_i=t_i^{1/2}+t_i^{-1/2}\).

| weight | C3 height, face, normalized volume | B3 height, face, normalized volume |
|---|---|---|
| 2 | \(3,\ E_3+E_1,\ 24\) | \(4,\ E_2+E_1+3,\ 40\) |
| 3 | \(2,\ E_2+2,\ 20\) | \(3,\ \prod a_i,\ 6\) |

These characters follow from the end or middle fundamental characters of C3 and the adjoint and spin characters of B3. The solids are cubes of side two or one and the cuboctahedron (side-two cube with eight unit corner simplices removed). Summing pyramids over the facets gives \(D^4=5568,1392\).

For a polynomial in the \(x_i\), each logarithmic derivative condition either pins \(x_i=\pm2\) or sets the corresponding ordinary derivative to zero. For \(E_3+E_1\), with no pins the products of the other two variables are all \(-1\), giving nonzero value. With one pin \(p\) the remaining two equal \(-1/p\) and the value is \(p-1/p\). Two pins prevent a free derivative and three give nonzero value. For \(E_2+2\), the free derivatives with no pins force zero coordinates, with one pin they force endpoints, with two they require opposite pins, and none of these or the fully pinned points have zero value. For \(E_2+E_1+3\), zero pins give \(x_i=-1/2\) at a stationary point. One pin \(p\) gives remaining coordinates \(-1-p\) and value \(p+3-(1+p)^2\), zero exactly at \(p=-2\). Two pins cannot sum to \(-1\) and the vertices have nonzero value. Thus this B3 face has twelve singular points (three placements and two choices for each unpinned phase). The other B3 face has three lines of singularities where two of the \(t_i\) are \(-1\).

Rank-two faces are A2 defining or dual, with smooth zero set, or B2 on nodes 2,3. There the vector character \(x+y+1\) has smooth zero set, whereas the spin product has a crossing. Edges are reduced root strings and vertices are units. Each B2 face lies on exactly one B3 facet and one C3 facet, as is also seen from the two normals below. This accounts for both endpoints of each line. Thus the calculations to follow exhaust the base.

## Weight 2

At the open B3 facet take \(s=t_1^{-1/2}\) up to a unit. It has primitive radial order one. Write
\[
 s^4\chi=f+s g+s^2 j+\cdots,\qquad
 f=E_2+E_1+3,\quad g=(\prod a_i)(E_1+1).
\]
The [weight check](tools/check_f4_fundamental.py) gives \(j=1\) at each of the twelve points. Take the first tail coordinate \(a\) vanishing and write \(b,c\) for the differences of the other two \(x\)'s from one. Then the quadratic part of \(f\) is \(3a^2+bc\) and the linear part of \(g\) is \(\pm3a\). Eliminate tangential derivatives by the implicit function theorem. On that critical graph the scaled critical value starts with \((1-9/12)s^2\), so the radial section (apply \(s\partial_s-4\)) has exact order two. Together with the constant section \(s^4\) this gives the ideal of three shifted coordinates and \(s^2\). This local computation may equally be made in completed regular local rings. Two-jets suffice to choose algebraic shifted parameters.

Blow up with weights \((2,2,2,1)\). The ideal becomes invertible, with multiplicity two. For a weighted point blowup in dimension four with these primitive weights \(w\), the exceptional divisor is the corresponding weighted projective space, normal class \(-\mathcal O(1)\), with \(\int c_1(\mathcal O(1))^3=1/\prod w_i\) in rational intersection theory (pull back under the coordinate powers map from ordinary projective space). The canonical discrepancy is \(\sum w_i-1\), by the monomial Jacobian. For clarity, \((2,2,2,1)\) is not well formed. Use the rational class determined by the powers map, or the degree-two Veronese which identifies the coarse exceptional space with ordinary projective space and the rational hyperplane with half its hyperplane class. These formulas also follow chartwise on finite covers. For the transformed linear system \(M\), each point costs \(2^4/8=2\) in top degree, \(E M^3=2^3/8=1\), and the coefficient of \(E\) in the relative log canonical divisor for reduced boundary is \(\sum w_i-w_s=6\). The infinity section retains order two there. Thus
\[
 M^4=5568-24\cdot12\cdot2=4992 .
\]

## Weight 3

On the open B3 facet write
\[
 s^3\chi=abc+s(E_2+2E_1+5)+O(s^2)
\]
with \(a,b,c\) the three half-coordinate sums. On \(a=b=0\) the second coefficient is \(5-2c^2\). Every zero of this expression is simple as a function of the remaining torus parameter. Away from the triple, the first two tangential derivatives give independent transverse parameters modulo \(s\). The radial section or the remaining derivative then gives \(s\) to first order, so the ideal is \((a,b,s)\) by Nakayama (use a true torus parameter if the last cosine ramifies). At the triple the radial section has nonzero linear coefficient in \(s\), and \(abc\) lies in the maximal ideal times the pair ideal. Modulo that maximal ideal times \((ab,ac,bc,s)\) the generators span it, giving equality.

At a line endpoint take the free \(t_l\) large, using reflection for the other end. The normal cone is generated by \(2e_1,e_1+e_l\), a saturated basis of their plane. Indeed it is the cone orthogonal to the marked B2 face, with the two indicated incident facets, or one can maximize on the signed permutations of the highest weight and their Weyl translates. The chart is smooth along this orbit. Up to angular units the two parameters are \(p=(t_l/t_1)^{1/2},v=1/t_l\). To use \(p\) as an actual torus monomial multiply it by the square roots of the two remaining \(t_i\), an étale angular change. Up to the common unit, the first layers are
\[
 p^3v^2\chi=ab(1+v)+p(x_a+x_b+2+O(v))+O(p^2).
\]
At \(a=b=0\) the displayed coefficient at \(v=0\) is \(-2\). The radial sections are obtained with \(p\partial_p-3,v\partial_v-2\), so together with the tangential sections these generate \((a,b,p)\). In particular the full base is contained in smooth charts.

Each line closes to a \(\mathbb P^1\) of \(D\)-degree one in the cube facet \((\mathbb P^1)^3\). Its normal degree in \(X\) is \(-1\). Two normal directions inside the facet are trivial and the facet divisor has degree \(-1\) on the line. Indeed only the two adjacent divisors at the endpoints meet it transversely besides the containing divisor, and their primitive normals sum to \(2e_1\). Intersect a principal character divisor with the line.

First blow up each triple with weights \((1,1,1,2)\) in \(a,b,c,s\). The base multiplicity is two. The residual base is the three disjoint strict lines with reduced ideals. For example in the \(a\) chart the ideal becomes \((b',c',s')\), and the chart with \(s\) leading has unit ideal. The lines avoid the quotient singularity. Per triple the top-degree cost is eight and the exceptional divisor \(E\) intersects the cube of the transformed system \(M'\) in four. Each strict line \(C\) now has \(M'C=1-2=-1\), normal degree \(-1-4=-5\) by adjunction and canonical discrepancy four. It meets \(E\) once transversely.

Finally blow up these lines ordinarily, subtracting each new exceptional divisor \(A\) once to obtain \(M\). For a codimension-three smooth center, pushforwards of \(A,A^2,A^3,A^4\) are respectively \(0,0,[C],c_1(N_{C/X'})[C]\) by the projective bundle formula. The top-degree cost is \(4M'C-\deg N=1\) per line and \(AM^3=3M'C-\deg N=2\). The strict \(E\) now has intersection \(4-3=1\) with \(M^3\). Relative log coefficients are three at the triple and two at a line (compute at its generic point). The infinity section has positive orders \(3\cdot2-2=4\) and \(3-1=2\). Thus
\[
 M^4=1392-24(8+3)=1128 .
\]

## Properness and branch degree

In both calculations the transformed system defines a morphism to projective four-space. Every original boundary component retains positive infinity order, as do all exceptional divisors. Hence the inverse image of affine space is the torus, making the affine map proper and finite since it is affine. The differential at the identity is invertible by positivity and spanning, so \(M^4\) is its generic degree \(m\).

With the single-fold assertion proved below the reduced affine branch degree equals
\[
  (K+5M-(M-B_{\rm red}))M^3
     =4m+(K+B_{\rm red})M^3 .
\]
Indeed use ramification in codimension one, removing the contributions over infinity. At divisors dominating infinity these equal infinity order minus one in characteristic zero. Contracted divisors pair to zero against \(M^3\). Equivalently take the inverse of a general projective line avoiding all contracted images and singular strata. The original \(K_X+B\) is zero by the invariant log volume form. The computed log coefficients give \(4(4992)+288(6)=21696\) and \(4(1128)+24(3+3\cdot2\cdot2)=4872\).

## The critical divisor and separation of a fold by its normal

Apply the [full-width lemma](EXCEPTIONAL_GAUSS_WORK.md) to \(J\) on the simple-root torus. The squares in the Weyl orbit of \(e_1+e_2\) span the symmetric square. Along \(e_1+e_2\) the elementary determinant bound on width is eight times the corresponding height. The check exhibits a full-width irreducible specialization modulo 1009 and a smooth rational zero in each case, hence a reduced geometrically irreducible determinant in characteristic zero. Specifically the multipliers in simple-root coordinates are

| weight | full-width section | smooth section | simple parameter |
|---|---|---|---:|
| 2 | 934,902,116,429 | 666,149,673,392 | 834 |
| 3 | 582,28,812,524 | 926,787,482,140 | 727 |

The proof of uniqueness uses the **limiting normal at a chosen fold**. In a finite gradient map any competing general fold over the same local branch must specialize over the chosen value and have Hessian killing the chosen kernel vector. Indeed at a general smooth branch point the common conormal is the Hessian kernel by symmetry and generic separability. Pass to the limit along the smooth image germ of the chosen fold, using finiteness. Locally the simple fold itself gives just one critical sheet. This argument allows other branches through the special value with different normals.

On a finite étale cover put \(s_i=t_i^{1/2}\). The kernel of this parametrization is the even sign changes. Individual Weyl inversions make the character a polynomial \(f(x,u,v,w)\) in \(s_i+s_i^{-1}\). Use the \(s_i\) logarithmic derivatives throughout, a constant target scaling. Put the last three \(s_i=1\). Write
\[
 g=f_x,\quad j=(x^2-4)g_x+xg,\quad b=(x^2-4)g^2 .
\]
Take \(x\) a root of \(j(x,2,2,2)\). This polynomial is irreducible of degree four or three respectively, with simple roots, and \(x^2-4,g,f_u\) are nonzero there. The Hessian is diagonal there with axial entry \(j\), transverse entries \(2f_u\), and the axial third derivative is nonzero. This is a simple fold. The only nonzero target coordinate is axial and its square \(b_*\) has the full field degree.

For any competitor over that value with the same kernel, normalize tail entries stuck at \(s_i=\pm1\) to \(+1\) by even sign changes, using the axial sign if necessary. If all are stuck, the pair of equations \(j=0,b=b_*\) recovers \(x\), and the actual target sign recovers \(s_1\). Otherwise \(j=0\) and for every free tail variable \(y\), both \(f_y=g_y=0\), by the tail target and the mixed Hessian entry. The axial coordinate is free since the target is nonzero. Check these necessary equations over \(\mathbb Q\) as follows.

* For one or two free entries specialize the remaining entries to two and use all free variables.
* For three distinct free entries use elementary coordinates. Their Jacobian is invertible there and \(f,g\) are symmetric. For repetitions merge equal entries and differentiate in the merged variables, retaining necessary conditions.

In all five charts the exact Gröbner checks give either the unit ideal or vanishing of the free chart coordinates and a univariate constraint in \(x\) coprime to the minimal polynomial of \(b_*\) evaluated on \(b\). This rules out all competitors. The irreducible critical divisor therefore has just one ordinary fold over a general branch value. This proves the branch assertion and completes the projective degree calculation.

A connected finite torus cover of the affine complement gives transitive monodromy. The ambient affine target is simply connected, so branch meridians normally generate. Here they are transpositions, proving the symmetric groups. Passing to the simultaneous Weyl quotient or to the Lie target retains the ordered group by the usual regular semisimple pullback, hence leaves the answer unchanged.

The transferable parts are the boundary-ideal computation and the conormal test. The test requires control of limiting competitors, supplied here by properness. Applying it to a nonproper map would also require excluding escaping competitors. No conclusion for arbitrary F4 highest weights follows just from these four rows.

See the [independent audit](F4_FUNDAMENTAL_AUDIT.md) for a second computation by residual curves and different arithmetic witnesses. Since the four irreducible branch degrees are distinct, the [joint theorem](JOINT_MONODROMY_RIGIDITY.md) gives the full direct product for simultaneous continuation in a common target.
