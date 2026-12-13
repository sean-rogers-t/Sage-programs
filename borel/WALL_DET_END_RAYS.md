# One critical divisor on every end ray of E6, E7 and E8

**Project theorem.** Let \(i\) be any end of one of the three E diagrams, \(d\ge1\), and \(\lambda=d\omega_i\). Write \(\Phi=\chi_\lambda\) and \(D\) for logarithmic differentiation. On the effective torus of character lattice \(Q+\mathbb Z\lambda\),
\[
                          J=\det D^2\Phi
\]
is reduced irreducible. There is **no size exception** in this assertion.

The [Kostant–Michor map](https://arxiv.org/abs/math/0109066) has this torus Jacobian up to a nonzero factor by the [explicit trace formula](https://arxiv.org/abs/1701.01538). Hence [the Jacobian criterion for blocks](ESCAPE_JACOBIAN_AND_BLOCKS.md) gives primitivity after identifying effective deck mates, for every such \(d\). [First-layer transfer](FIRST_LAYER_TRANSFER.md) gives one ordinary fold modulo deck on a nonconical branch outside a possible finite set. Together these results give the full symmetric packet action there. In fact the single ramification divisor then accounts for **all** nonconical branch, so the [conical inertia argument](CONICAL_INERTIA_THEOREM.md) and [lift theorem](UNIFORM_MONODROMY_TRANSFER.md) apply directly. The statement about the determinant by itself does not decide how many critical inverses map to a general branch value.

The new steps are the propagation and two edge exclusions below. We use earlier project proofs for a finite list of minuscule determinants. The other representation inputs are standard highest weight theory and the Weyl character formula. The auxiliary root and scalar identities can be checked using [the exact calculation](tools/check_wall_det_end_rays.py).

## 1. A common simple factor

Work first in the root-lattice ring after removing \(t^{r\lambda}\), where \(r\) is rank. Use lowering letters \(t^{-\alpha_l}\) and let \(x=t^{-\alpha_i}\). Let \(j\) be the unique neighbor of \(i\), and \(D_0\) the diagram after removing \(i,j\).

The initial of the normalized determinant with \(x\) small and all inactive letters free is reduced irreducible up to monomials. Here are precise dependencies. The first root layer for \(i\), after centering on the inactive diagram, is minuscule. As explained in [first-layer transfer, §§1–2 and the application table](FIRST_LAYER_TRANSFER.md), the initial is its logarithmic Hessian determinant up to units. This follows also from [(3) of the Newton lemma](WALL_DET_NEWTON.md), since the mean of the layer is parallel to \(\lambda\). For \(i=2\) the character is the third exterior power in A up to duality. For \(i=1\) or its E6 diagram mate it is half-spin in D. The two remaining ends, 7 of E7 and 8 of E8, give the minuscule 27 and 56 respectively. We use the reduced irreducibility results of the project for [A exterior powers](A_EXTERIOR_GLOBAL.md), [half-spin](SPIN_MINUSCULE_MONODROMY.md) and [the exceptional minuscule pair](EXCEPTIONAL_MINIMAL_MONODROMY.md). Reduced irreducibility on the corresponding weight-generated torus suffices since it descends under the finite étale projection to the inactive root torus.

Write \(K\) for the unique simple factor carrying this initial. All other factors have a vertex maximizing throughout the open dominant chamber, by the [Newton lemma](WALL_DET_NEWTON.md). The inactive Weyl group preserves \(K\) up to units by the initial itself.

**Propagation across the active wall.** Put the cost of \(i\) equal to zero and all other costs strictly positive. Here every shortest path begins at \(i\). Choose the two leaves other than \(i\) tied for farthest. This is possible by choosing their terminal costs last. Write \(M\) for that pair, \(\gamma_l\) for the path sum to \(l\ne i\) **omitting** \(\alpha_i\), \(z_l=t^{-\gamma_l}\), and \(a_l\) for the ordinary simple coefficient of \(\lambda\). Put
\[
 S=1+x+\cdots+x^d,\qquad T=S-1,\qquad
 \partial=x\,d/dx,\qquad W=S\partial^2 S-(\partial S)^2.
\]
The initial on the wall is, up to a nonzero constant,
\[
            WT^{r-2}\sum_{l\in M}a_l^2\prod_{k\ne i,l}z_k .       \tag{1}
\]

Indeed the two free edge positions allow at most two independent weights on the active string. In the determinant expansion use the basis consisting of \(\alpha_i\) and the \(\gamma_l\). Each deficit used in a transverse position costs at least the corresponding path cost, with equality only on that path, allowing arbitrary exponent at \(i\). To attain the minimum one must use \(\lambda\), the edge direction and \(r-2\) distinct transverse positions, omitting one farthest. Equivalently the selected weights are two on the edge and one for each of those transverse paths. For clarity, a weight contributing to the free direction or to the \(\lambda\) term must have cost zero, since the other positions already spend the minimum. Along a path the Levi is A with highest weight \(d\) times the end vector weight. Its symmetric power gives exactly the coefficients \(x+\cdots+x^d\) on the indicated deficit and \(S\) on the edge, each with multiplicity one. For edge positions \(p,q\) the squared determinant is proportional to \((p-q)^2a_l^2\), giving (1).

The last sum in (1) is Laurent irreducible since the \(z_l\) are independent torus coordinates together with \(x\). It occurs once. Perturb this cost slightly into the open chamber by raising the cost of \(i\). The tied leaves remain tied and the binomial remains, up to a unit. Only \(K\) can carry it by the Newton lemma. On the reflected side the factor \(s_iK\) must likewise carry it, since the reflection fixes this wall valuation and permutes its factors while preserving the active edge line. More explicitly the binomial is the unique non-edge factor of (1), hence invariant up to units. Thus \(s_iK=K\) up to units. This proves propagation.

## 2. What an extra factor must look like

Let \(A\) be the product, with multiplicities, of all factors other than \(K\). Its exponents have a common maximizing vertex throughout the open dominant chamber. Translate this vertex to zero, and normalize its coefficient to one. The resulting \(A\) is a polynomial in the lowering letters. It has no other monomial with \(x\) exponent zero since its first-layer initial is a monomial. By the preceding section \(A\) is Weyl invariant up to units.

For detail on centering, shift the barycenter of its exponent hull to zero. The shifted hull is Weyl stable and is the orbit hull of the maximizing weight \(\kappa\), since every chamber has its unique maximizing vertex. Inactive simple reflections preserve the original maximizing vertex, by uniqueness on the first-layer face. Thus \(\kappa\) is a nonnegative multiple of \(\omega_i\). That multiple is integral by the difference of the two adjacent vertices. After multiplying \(A\) by \(t^\kappa\), the polynomial on the weight torus is actually invariant. Any scalar is one by evaluation at the identity, since \(J(1)\ne0\). If \(A\) is nonconstant, the edge polynomial \(A_0(x)\), obtained by setting all other lowering letters to zero, has positive degree by reflection and constant term one. Every nonzero root must be a root of \(W\) or \(T\) by (1). Indeed \(A_0\) is the entire wall initial, since the hull face there is the segment between the two incident vertices.

We test this at the wall using the additional variable \(u\) measuring the coefficient at \(j\), leaving the torus of \(D_0\) free. Use a finite monomial cover to center all exponents on \(D_0\). Precisely, take \(u=t^{-\beta}\) where \(\beta\) is \(\alpha_j\) minus its orthogonal projection to the \(D_0\) span. The projection is \(-\nu\), where \(\nu\) has label one at each attachment of \(D_0\) to \(j\), zero otherwise. Let
\[
 P=\chi_\nu,\qquad Q_2=\chi_{2\nu}
\]
on the \(D_0\) torus. In every case \(P\) is minuscule, possibly on a product. Then
\[
                  A=A_0(x)+u A_1(x)P+O(u^2).                    \tag{2}
\]
In fact for a given \(x\)-degree the \(D_0\) weights of the \(u\)-coefficient are below \(\nu\) in root order. Weyl invariance under \(D_0\) and minimality of a dominant minuscule weight in its coset give (2).

Write \(a=a_i,\ b=a_j=2a-d\). Since \(\lambda\) is perpendicular to \(D_0\), we have \(t^\lambda=x^{-a}u^{-b}\). We will use
\[
 \Phi=x^{-a}u^{-b} f,\quad
 f=S+uTP+u^2V+O(u^3),\qquad
 V(\zeta)=-\zeta Q_2 \quad(\zeta^d=1,\ \zeta\ne1).              \tag{3}
\]
Here \(b\ge5d/3\), by the inverse Cartan diagonal \(a/d\ge4/3\) at an E end. The first-order term follows from the edge string and minuscule property as in (2).

## 3. Verification of the second layer

The Levi at \(u=0\) is the product of the \(i\)-line and \(D_0\). Write \(R\) for the sum of the \(D_0\) monomials of lowering roots with coefficient two at \(j\). Each such root has coefficient one at \(i\). The roots with coefficient one at \(j\) give \((1+x)P\). We use the finite identities
\[
        \operatorname{Sym}^2 P=Q_2+R,\qquad
        \bigwedge^2 P=\sum_{k\sim j,\ k\in D_0}\chi_{2\nu-\alpha_k}.  \tag{4}
\]
Here symmetric and exterior squares mean the characters of those representations. The table gives the representations up to diagram symmetry and duality. In the last row \(N=r-3\).

| Ambient end | \(D_0\) representation \(P\) | \(R\) |
|---|---|---|
| 1 or E6 diagram mate | exterior square of a vector space of dimension \(r-1\) | fourth exterior power |
| 7 of E7 | half-spin 16 of D5 | vector 10 |
| 8 of E8 | minuscule 27 of E6 | dual 27 |
| 2 | tensor of defining representations of sizes 3 and \(N\) | tensor of exterior squares |

One short verification of the table inputs is the exact root enumeration and Freudenthal calculation in [the checker](tools/check_wall_det_end_rays.py). It compares full weight multisets in (4), including multiplicities, and tests the root degrees. This finite calculation concerns just the diagrams and has no dependence on \(d\).

To obtain \(V\), group the Weyl numerator by minimal left coset representatives for this Levi. In a reduced expression every prefix root is outside the Levi, by minimality. The shifted deficit is the sum of those roots weighted by the positive shifted labels of the corresponding simple reflections. Hence at grade at most two only lengths at most two occur. Besides the identity and \(s_j\), only words \(s_j s_k\) for neighbors \(k\in D_0\) contribute. Indeed a nonneighbor commutes, and \(k=i\) gives shifted cost at least three. The Levi characters after division by the Levi denominator are therefore
\[
 S-u S_{d+1}P+u^2 S_{d+2}\bigwedge^2 P,\qquad S_l=1+x+\cdots+x^l,
\]
through grade two. Here \(s_j\) has shifted deficit \(\alpha_j\), and \(s_j s_k\) has \(2\alpha_j+\alpha_k\), giving the displayed terms by (4). The remaining inverse denominator is
\[
 1+u(1+x)P+u^2\big[(1+x+x^2)\operatorname{Sym}^2P
                         +x\bigwedge^2P+xR\big]+O(u^3).
\]
At a nontrivial \(d\)-th root the three strings are \(1,1+x,1+x+x^2\). Multiplication gives \(V=-x(\operatorname{Sym}^2 P-R)\), as asserted.


## 4. Excluding the edge curvature roots

Write
\[
 p=\partial\log S,\quad L=T/S,\quad h_0=\partial p=W/S^2 .
\]
The nonzero roots of \(W\) are simple, lie off the unit circle and are disjoint from the roots of \(S,T\). Indeed \(W\ne0\) at the simple roots of \(S\). At any other unit-circle point \(h_0\) is positive, by writing it as a sum of \(-x\xi/(x-\xi)^2\) over the roots \(\xi\) of \(S\). Simplicity follows from
\[
 h_0=-p^2+(d+1)p+(d-2p)x/(x-1).
\]
At a zero one cannot have \(2p=d\), so differentiating proves simplicity.

Fix such a nonzero root \(\xi\) of \(W\). An edge root of \(A_0\) there must be simple by (1). By (2) the root continued as \(x=\xi\exp(u h+O(u^2))\) must have \(h\) a constant multiple of \(P\).

Use log derivatives on the \(D_0\) torus to set \(G=DP,\ H=D^2P\), and put
\[
       B=\begin{pmatrix} P&G^t\\G&H\end{pmatrix},\qquad
       \Delta=p-a+b\,\partial\log L.
\]
We claim the actual determinant requires
\[
 b^2\big[(\partial h_0)h + L(\partial^2\log L)P\big]
         +\Delta^2 L (P-G^tH^{-1}G)=0,                          \tag{5}
\]
with edge coefficients evaluated at \(\xi\).

To see this, the full determinant up to units is the determinant of
\[
 C+gg^t,\qquad C=D^2\log f,\quad g=D\log\Phi,
\]
temporarily using all log coordinates. In \(C\) the last \(r-1\) rows and columns form \(u L B+O(u^2)\), and the coupling to the first column is \(u(\partial L)(P,G)^t+O(u^2)\). Subtract \(\partial\log L\) times the \(u\) row from the \(x\) row, making the same column operation. Then the coupling is of order two. The new first diagonal term has leading coefficient at order \(u\) equal to the bracket in (5). The new vector in the rank-one term tends to \((\Delta,-b,0)\). Take the coefficient of \(u^{r-1}\) by the rank-one determinant formula and divide by \(L^{r-2}\det H\). This gives (5), since \(\det B/\det H=P-G^tH^{-1}G\).

The function \(G^tH^{-1}G\) vanishes at the identity and is strictly positive elsewhere on the positive torus. This follows from the positive definite Hessian there and strict convexity. Since \(P(1)>0\), (5) contradicts proportionality of \(h\) to \(P\) as soon as \(\Delta\ne0\).

### The exact resonance and its repair

Put \(n=d+1\). There are no nonzero curvature roots to test for \(n=2\). At a nonzero curvature root let \(v=S(x)/n\). From \(\partial p=0\) and the geometric sum,
\[
 S(x)^2=n^2x^{n-1},\qquad |v|\ne1,\qquad x=(1-nv)/(v^2-nv).
\]
Indeed \(x^n=xv^2\) and \(1-x^n=nv(1-x)\), which also excludes \(v=n\). Substituting gives
\[
 p=\frac{x(1-v)}{1-x}=\frac{nv-1}{v+1},\qquad
 \partial\log L=\frac p{nv-1}=\frac1{v+1},\qquad
 \Delta=(n+1-b)\left(\frac12-\frac1{v+1}\right).
\]
Thus (5) works except at \(b=d+2\). An earlier draft incorrectly replaced \(xv\) by \(v\) in the first numerator, missing this resonance. Since \(b=2a-d\), it requires \(d(a/d-1)=1\). Among \(d\ge2\) the inverse Cartan table leaves \(d=3\) in E6 at ends 1 and 6 and \(d=2\) in E7 at end 7.

In these cases we use the exclusion of the lower string roots in §5, which is independent of this step. Retain \(x\) and the neighboring letter \(y=t^{-\alpha_j}\) and assign all other simples generic positive costs. Write \(h_l=h_l(1,x,xy)\) for the complete homogeneous function. The determinant initial in this A2 chart is, up to a monomial and scalar,
\[
       G_d (xy h_{d-1})^{r-3},\qquad
       G_d=\frac{h_d^3\det D^2\log h_d}{x^2 y}.
\]
Indeed the three free basis positions must give three affinely independent A2 weights. All other positions must attain path equality as in (1), omitting the unique farthest, since all transverse costs are positive. Omitting both retained directions from the path sums gives a unimodular transverse basis. For each path, the transverse coefficient \(xy h_{d-1}\) comes from the A-type end symmetric power with one occurrence of the last letter. Summing squared area determinants of the three face weights gives \(x^2 y G_d\) by bordering and Cauchy–Binet. At \(y=0\), \(G_d\) is \(WT/x^2\), by taking the first \(y\) layer of \(h_d\), namely \(yT\).

The two \(G_d\)'s are irreducible over the rationals. They are primitive as polynomials in \(y\), since the leading coefficient is \(x^{3(d-1)}\) and the constant term starts with one. The following full-degree reductions are irreducible over the indicated prime fields, as checked in the verifier.

| \(d\) | prime | \(x\) | polynomial in \(y\) |
|---|---:|---:|---|
| 2 | 11 | 2 | \(-3y^3+5y^2-3y-5\) |
| 3 | 7 | 3 | \(y^6+2y^5-3y^4-2y^3-y^2+3y+2\) |

The normalized extra product \(A\) has rational coefficients, since the uniquely distinguished factor and therefore its complement are stable up to units under all constant-field automorphisms. Its two-variable restriction divides the A2 initial. At a curvature root on \(y=0\), \(h_{d-1}(1,x,0)\ne0\). Thus an extra curvature root forces a common factor with \(G_d\) and hence divisibility by the entire \(G_d\) over the rationals. This would force lower string roots as well, excluded by §5. This removes both resonances.

## 5. Excluding the lower string roots

It remains to test the nonzero roots of \(T\), precisely the \(\zeta\) of (3). Let \(m=r-2\), the rank of \(D_0\), and put \(c=d/(d+2)<1\). Use \(G,H\) as above. Up to a nonzero factor and a nonzero scalar rescaling of the variable \(h\), the edge test is now
\[
           E(h)=\det\big(h H-D^2Q_2+c GG^t\big).                \tag{6}
\]
If a further factor \(A\) has an edge zero there of multiplicity \(l>0\), then \(E\) has a degree-\(l\) factor monic in \(h\), with Laurent polynomial coefficients and with root sum a constant multiple of \(P\).

Here is the precise order calculation. Work in the determinant of \(C+gg^t\) from §4 near \(\zeta\). Its order in \(u\) is \(m\), with coefficient
\[
                         b^2 h_0 L^m\det H
\]
since the \(x,u\) block has leading determinant \(b^2 h_0\) and the \(D_0\) block begins with \(u L H\). The coefficient has order exactly \(m\) at \(\zeta\). Substitute \(x=\zeta\exp(u h)\). The \(x,u\) block stays invertible, with inverse first diagonal entry tending to \(1/h_0\). Coupling of the \(D_0\) block to \(x\) begins with \(u(\partial T)G\), and coupling to \(u\) has order at least two. Thus its Schur complement begins in order two with coefficient
\[
             h(\partial T)H-\zeta D^2Q_2
                         -\frac{(\partial T)^2}{h_0}GG^t .
\]
At \(\zeta\), \(\partial T=d\zeta/(\zeta-1)\) and \(h_0=-d(d+2)\zeta/(\zeta-1)^2\). This proves (6) as the nonzero coefficient at order \(2m\), up to the stated scalar operations.

After removing \(u^m\) the local determinant thus has exact total order \(m\) in the two parameters \(x-\zeta,u\), equal to its order at \(u=0\). This equality also holds for the factor \(A\), since both orders add and total order never exceeds the order on the section. More explicitly \(A\) is a factor of the normalized determinant with \(f\) a unit here. Its \(u\)-order is zero, so dividing out the common \(u^m\) preserves it. Take the homogeneous initial of \(A\) and set \(x-\zeta\) equal to \(u\) times the rescaled \(h\). The coefficient of \(h^l\) is a nonzero constant by \(A_0\), and that of \(h^{l-1}\) is a constant times \(P\) by (2). This proves the claimed test. The divisibility holds over the Laurent ring in the residual letters since the factor is monic.

### Specializing (6)

We rule out this factor by one cocharacter in each residual diagram. Along the chosen line the stabilizing Weyl group splits the residual vector space into the line and one irreducible perpendicular summand, with one additional summand for the tensor case. All matrices in (6) are block scalar by invariance, and \(G\) lies on the line. Each possible root is then an explicit rational quotient on the line. Laurent coefficients of a monic factor prohibit selecting any root with a pole at a nonzero finite point, by integrality. This remains true if a root occurs several times, by transitivity of integrality. The leading coefficient \(\det H\) does not vanish identically there by positivity. Hence the specialization really must select \(l\) roots.

Use variable \(y\) on the line, allowing a finite power substitution for fractional powers. Write the specialized characters \(P=y^{-w}p_0(y)\), \(Q_2=y^{-2w}q_0(y)\). Write \(y^{-w}p_1,y^{-2w}q_1\) for their Hessian entries along a perpendicular simple coroot, dividing both by the same constant. With \(D_s=y\,d/dy-s\), the parallel and perpendicular roots, suppressing a common \(y^{-w}\), are
\[
   \frac{D_{2w}^2 q_0-c(D_w p_0)^2}{D_w^2 p_0},
              \qquad\frac{q_1}{p_1}.                           \tag{7}
\]

* **Exterior square in dimension \(N=5,6,7\).** Choose the first coordinate coweight, singling out the first letter, and \(w=2/N\). Set
  \(e_k=\binom{N-1}k+y\binom{N-1}{k-1}\),
  \(v_k=\binom{N-3}{k-1}+y\binom{N-3}{k-2}\).
  Then \(p_0=e_2,\ q_0=e_2^2-e_1 e_3,\ p_1=v_2,\ q_1=2e_2v_2-v_1 e_3-e_1v_3\). The parallel denominator vanishes at \(-2/(N-2)\), with cancellation requiring \(c=7/6,16/15,1\) respectively. The perpendicular denominator vanishes at \(-(N-3)\) with numerator \(14,32,60\) respectively. Hence neither root is allowed.
* **D5 half-spin and E6 minuscule.** Choose the coweight corresponding to the highest weight of \(P\), leaving A4 and D5 respectively. For D5 take \(w=3/4\) and
  \[
   p_0=5+10y+y^2,\quad q_0=15+45y+55y^2+10y^3+y^4,\quad p_1=1+3y.
  \]
  For E6 take \(w=2/3\) and
  \[
   p_0=10+16y+y^2,\quad q_0=54+144y+136y^2+16y^3+y^4,\quad p_1=1+2y.
  \]
  In these normalizations the remainders of \(q_1\) modulo \(p_1\) are \(26/9,15/4\) respectively, using a fixed simple coroot in the residual diagram. For the parallel root the remainders of the numerator in (7) modulo its denominator are respectively
  \[
   -144c/5+873/20+y(128c/5-451/20),
      \qquad -60c+248/3+y(96c-248/3).
  \]
  Neither polynomial is identically zero for any \(c\). Each denominator has nonzero constant term, so again both roots have poles.
* **Tensor of defining representations of sizes 3 and \(N=3,4,5\).** Single out the first coordinate of the size-three factor and keep the second torus at the identity. Here \(w=1/3\), \(p_0=N(y+2)\), \(q_0=\binom{N+1}{2}(y^2+2y+3)\). The parallel root has a pole at \(-1/2\) unless \(c=5(N+1)/(6N)\ge1\). The root from the second Lie factor is proportional to \((y^2+2y+3)/(y+2)\), with a pole. This leaves only the remaining one-dimensional direction of the size-three factor. Its root is proportional to \(y+4\), nonzero and not proportional to \(y+2\). Restoring \(y^{-w}\), no positive number of copies can have sum proportional to \(P\).

This excludes every lower string root. Thus \(A\) is constant.

## 6. Lifting the determinant

We have proved reduced irreducibility up to units over the root ring. The only ends needing a larger effective lattice are 1 and 6 in E6 and 2 and 7 in E7, when the corresponding central character is nontrivial. The relevant diagonal entries \(a/d\) are \(4/3,4/3,7/2,3/2\) respectively. Thus the lattice extension adds no purely inactive characters, since the denominator of this coefficient is the order of \(\omega_i\) modulo the root lattice. The inactive lattice is primitive in the effective lattice. Extending the ring therefore preserves irreducibility of the first-layer initial. By finite étale descent the factors of the full pullback are simple and permuted transitively by translations in the isogeny kernel. If any one carries a nonmonomial first-layer initial, they all do. Irreducibility of that initial forces a single factor. This proves the theorem.


## Checks and continuation

Run `python -B tools/check_wall_det_end_rays.py --ambient` with SymPy. The diagram checks are independent of \(d\). As a control the optional ambient pass also computes the true multiplicities through grade two at \(d=2,3\) directly in E6, E7 and E8, independently of the Levi Weyl-numerator expansion. It checks (3) modulo the entire lower string polynomial, covering nonprimitive roots as well.

The size qualification for **alternating containment** has been removed by [orbital residues and the residual minuscule actions](WALL_DET_END_ALTERNATING.md). This is a separate deduction from the determinant proof. It still permits multiple folds over the same value.

