# Every signed exterior degree from ordinary nodes

## Main statement

Use the signed exterior column \(k\) in vector rank \(n\), with \(1\le k\le n\) in B and C, \(1\le k<n\) in D. In C use the primitive column. In B this includes \(2\omega_n\) and in D it includes the sum of the two spin weights. The split middle exterior representation in D is outside the statement. Work over \(\mathbb C\).

Write \(N\) for the degree of the logarithmic gradient of the character on the vector torus. The full simply connected Springer–Cayley degree is \(2N\) in B,D and \(N\) in C. Together with the [exterior monodromy theorem](SIGNED_ALL_EXTERIOR_POWERS.md) this determines the degrees and groups for \(k\ge2\). The defining representation has its separate monodromy.

**Theorem.** Keep the deficit \(\ell=n-k\) fixed. Every singular zero of a residual signed exterior character arises by adjoining arbitrary positions to an ordinary node of the same deficit in weakly lower rank. The number adjoined is bounded by an explicit moment gap of that node, at most \(\ell-1\). The node and the multiplicities retained are unique at the level of unordered coordinate values. Consequently all singular components are translates of coordinate subtori. Their intersections and their local higher-order degeneracies matter to degree.

The formula in this note computes \(N\) in every rank using only these ordinary nodes in **strictly** lower ranks and a finite combinatorial sum. Its node input requires zero-dimensional rational moment ideals, with no generic targets. The applications to positive-dimensional singular loci include loci where several possible free coordinates meet and where the Hessian corank jumps. In particular it need not be valid to count a singular point once or simply to ignore nonisolated points.

This is a project deduction. It uses the [terminal-column calculation](SIGNED_COLUMN_DEGREES.md), the [Euler formula for logarithmic gradients](SIGNED_STABLE_DEGREE_LIFTS.md), and published ingredients specified below. The latter Euler formula relates the gradient degree to a general level using Huh's smooth very affine theorem. The recursion here depends on the actual signed character, including the symplectic correction. No priority claim is intended.

## Moment data

Recall the character formula
\[
 \Phi=[z^k]P(z)\prod_{i=1}^n(1+x_i z+z^2),\qquad x_i=t_i+t_i^{-1},
 \quad P=1+z,\ 1-z^2,\ 1
\]
in B,C,D. Equivalently take \(r_i=-x_i\) and use
\[
 \Phi=\mathcal L\!\left(\prod_i(X-r_i)\right),\qquad
 \mathcal L(f)=\frac1\pi\int_0^\pi
      f(2\cos\theta)\operatorname{Re}\left(e^{i\ell\theta}P(e^{i\theta})\right)d\theta .
                                                               \tag{1}
\]
This is constant-term extraction. The functional stays fixed under simultaneous reduction of \(n,k\). Its moments are rational, obtained by expanding \(X=z+z^{-1}\). It kills degrees below \(\ell\). For \(\ell=0\) there are no singular zeros by the terminal-column proof, so take \(N=2^n n!\) and skip the rest.

At any residual rank \(m>\ell\) write \(A(X)=\prod_{i=1}^m(X-r_i)\). The distinct values \(r\) are **pins** if \(r=2,-2\) and **free values** otherwise. This refers to the local coordinate change \(t\mapsto x\). Over a pin there is one torus position, over a free value there are two. Set
\[
 \beta_r=1\quad\text{at a pin},\qquad
 \beta_r=2\quad\text{at a free value}.
\]
A singular zero means \(\mathcal L(A)=0\) and
\(\mathcal L(A/(X-r))=0\) at every free value. At each distinct value let \(b_r\) be its multiplicity and set
\[
 d_r=\min\{1\le j\le b_r:
      \mathcal L(A/(X-r)^j)\ne0\},\qquad \min\varnothing=\infty .
\]
At a singular zero necessarily \(d_r\ge\beta_r\). Define the **gap** \(g\) there by
\[
 \mathcal L(X^j A)=0\ (0\le j\le g),\qquad
 \mathcal L(X^{g+1} A)\ne0.                                    \tag{2}
\]
It exists by the nonzero density in (1) and polynomial testing. The [Jacobi estimate](SIGNED_COLUMN_DEGREES.md) gives \(g\le\ell-1\). To compare notations, multiplying the distinct free factor \(Q\) there by successive powers of \(X\) supplies exactly the next monic moment tests beyond degree \(\deg Q\).

An **ordinary node** here means a singular zero with nonsingular Hessian on the torus. It is characterized by \(d_r=\beta_r\) at every value. Indeed at a pin the first \(x\)-partial times a nonzero scalar is the sole Hessian entry in its row. At free values use \(x\)-coordinates. Diagonal entries vanish, mixed entries across different values vanish by partial fractions, and within a block all off-diagonal entries are equal to the second mixed partial. Such a block is invertible precisely when it has size at least two and that partial is nonzero.

## Reduction and reconstruction

Retain each value with **finite** \(d_r\) in exactly \(b_r-d_r+\beta_r\) positions. Delete all positions at values with \(d_r=\infty\). Write \(D\) for the number of deletions and \(A_0=A/B\) for the product remaining, with \(B\) the monic product deleted.

The elementary observation is that
\[
 \mathcal L\!\left(A\, \frac{X^j}{\prod_r(X-r)^{q_r}}\right)=0
 \quad\text{if }j\le g,\quad 0\le q_r\le b_r,\quad q_r<d_r.       \tag{3}
\]
Indeed use partial fractions. More generally the same conclusion holds if the rational function's polynomial part has degree at most \(g\), with the indicated pole bounds. At least one value must have finite \(d_r\). Otherwise all mixed partials of the multiaffine polynomial, including its value, would vanish by (3), impossible.

Taking the denominator \(B\) now shows that \(A_0\) is a singular zero. Testing the first surviving threshold at a retained \(r\) requires \(1/(B(X)(X-r)^{\beta_r})\). Its pole has order \(d_r\) there and its top coefficient is nonzero. All other partial fractions vanish, so \(A_0\) is an ordinary node. Its rank exceeds \(\ell\), since a surviving nonzero positive-order partial would be impossible at rank at most \(\ell\) by (1). Finally \(X^j/B(X)\) for \(0\le j\le g+D+1\) has the same pole bounds as \(1/B\), and monic polynomial part of degree \(j-D\) when \(j\ge D\). This gives the exact new gap
\[
                              G=g+D.                             \tag{4}
\]

Conversely take **any** ordinary node of gap \(G\) and append \(D\le G\) arbitrary positions. Let \(B\) again denote their monic product. Equation (2) immediately gives the new gap \(G-D\) for \(A_0 B\). An entirely new value has infinite threshold, since every deletion there just reduces the degree of \(B\). At an old \(r\) with \(c_r\) copies appended, the first surviving test has order \(c_r+\beta_r\), by partial fractions of \(B(X)/(X-r)^j\). The first nonzero pole coefficient is multiplied by the values of the other appended factors at \(r\), all nonzero. This proves the converse and uniqueness. In particular the assignment distinguishes a variable position joining an old block from any number of coincidences strictly among the new values.

There are finitely many ordinary nodes in a fixed rank, since each is isolated. This proves the claimed set-theoretic structure of the singular locus. The scheme used for the degree calculation still has its full local equations. Replacing a singular locus by a union of reduced tori and counting these tori would discard the local multiplicities below.

### Computing the input in finitely many zero-dimensional ideals

At every rank \(m_0\) with \(\ell<m_0<n\), enumerate multiplicity patterns of pins and of free values summing to \(m_0\), with free multiplicities at least two. Use an ordered list of free values for a fixed sorted multiplicity list. In these variables use \(\mathcal L(A_0)=0\) and
\(\mathcal L(A_0/(X-r))=0\) for each free \(r\). Require distinctness, avoidance of both pins, the exact gap (2) with \(0\le G\le\ell-1\), and all node inequalities
\(\mathcal L(A_0/(X-r)^{\beta_r})\ne0\). Impose all inequalities by inverting their product. Denote the length by \(C\), including all orderings of equal-size free blocks. These lengths count the actual ordered solutions without repetition. The partial equations have nonsingular derivative in the free values by the node Hessian, since grouping a block multiplies its nonzero mixed derivative by its size minus one, up to sign.

## Formula for the degree

Use
\[
 B(j,d)=d\sum_{i=0}^{d-1}(-1)^i\binom ji (d-i)^{j-1}
      \qquad(1\le d\le j).
\]
This is \(d\) times an Eulerian number (with the value \(1\) at \(j=d=1\)). Put \(B(j,d)=0\) for \(1\le j<d\) and \(B(0,d)=1\). Define
\[
 M(b,d,a)=\sum_{j=0}^b\binom bj(-a)^j B(j,d),\qquad
 P(t,H)=\sum_{j=0}^t\binom tj H^{t-j}2^j j!.
                                                               \tag{5}
\]
The letter \(P\) in (5) is just a counting polynomial.

Start with the normalized vector polytope volume
\[
        V_{n,k}=2^n\sum_{j=0}^k(-1)^j\binom nj(k-j)^n .
\]
The following is a sum rule, so combinations across different types of boundary degeneration enter before passing to a degree.

1. Choose \(s\) with \(1\le s<k\). Put \(m=n-s\).
2. Take an ordinary-node pattern as above, of rank \(m_0\le m\), count \(C\), gap \(G\). Include it only when \(D=m-m_0\le G\). Write \(b_r^0\) for the retained multiplicities, \(m_e\) for the number of **free** retained blocks of size \(e\), and put
\[
 (a_r,L_r)=(2,1)\text{ at pins},\qquad
 (a_r,L_r)=(1,2)\text{ elsewhere},\qquad H=\sum_r L_r .
\]
3. Sum over nonnegative \(c_r,t\) with \(t+\sum_r c_r=D\). Write
\[
      b_r=b_r^0+c_r,\qquad d_r=\beta_r+c_r,\qquad
      d=\min(s,G-D+1).
\]
Subtract from the starting volume the following quantity for every such choice.
\[
\boxed{\displaystyle
 \binom ns 2^s B(s,d)\ C\
 \frac{m!}{t!\prod_r b_r!\prod_e m_e!}\ P(t,H)
 \prod_r (-L_r)^{b_r} M(b_r,d_r,a_r).
}                                                               \tag{6}
\]
The result is \(N\). Empty products and zeroth powers equal one. Individual terms are signed.

All moments in the node step come from (1), and the parameter \(\ell\) is unchanged throughout. At deficit one only \(D=G=0\) can contribute. Then ordinary Hessians give \(M(b,\beta,a)=(-1)^b\) and \(B(s,1)=1\), recovering the [one-sheet loss per residual node](SIGNED_COLUMN_DEGREES.md).

## Proof of the degree formula

We use compactly supported Euler integration, which on the complex algebraic sets here gives the usual Euler characteristic. The following published inputs specify the topological conventions.

* For a Newton-nondegenerate torus hypersurface in \(j\) variables the Euler number is the normalized Newton volume times \((-1)^{j-1}\). Volume is zero if the dimension drops. See [Khovanskii, section 3](https://www.math.utoronto.ca/askold/1978-Faa-1-english.pdf). In the dimension-drop case one can also split off a positive-dimensional torus.
* Constructible-function nearby cycles give the local nearby Euler number and commute with proper pushforward. We use both additivity on indicator functions and the proper formula, including for projective toric modifications. See [Schürmann, section 3](https://arxiv.org/pdf/1003.2343) for conventions and references. In particular an open condition can be expressed by inclusion and exclusion *before* taking nearby cycles. The local formulas below use small analytic neighborhoods in the usual Milnor sense.
* We use standard toric orbit charts and regular subdivision of a rational polyhedral fan to principalize a monomial ideal. We give the local calculation explicitly because some of the principal polynomials here have nonisolated singularities and some perturbations vanish at the point in question.

### Comparing two Euler numbers

Take a general constant \(c\) and perturb by a general Laurent polynomial \(g_*\) on the same polytope. Use the family of levels
\[
                  \Phi+\epsilon g_*=c .
\]
The [gradient degree formula](SIGNED_STABLE_DEGREE_LIFTS.md) gives \((-1)^{n-1}\) times the Euler number of the central torus level as \(N\). Its nearby counterpart is \(V_{n,k}\), since the general torus hypersurface is Newton nondegenerate. We calculate their difference in a proper compactification, the projective toric variety of the signed capped cube \(\sum|u_i|\le k,\ |u_i|\le1\). These are sections of the same toric line bundle.

On the open torus the central level is smooth, so there is no local difference. On a boundary orbit where the central face polynomial vanishes with nonzero tangential derivative, there is also no open contribution. Indeed solve locally for one torus coordinate, preserving all incident orbit closures. Equivalently, express the open indicator as a sum on closed orbit closures by inclusion and exclusion. At this point each incident closure contributes its constant local value, cancelling on the boundary. This works in a toric chart with a singular transverse toric factor too. At points off the central level the nearby contribution is zero.

By the face calculation in the [terminal note](SIGNED_COLUMN_DEGREES.md), the only remaining faces are obtained by fixing \(1\le s<k\) signed coordinates to their extreme exponents. All other faces give monomials times ordinary elementary polynomials on tied positions. Vanishing and singularity along the orbit is equivalent to vanishing of all full face log derivatives, since the face polynomial has a common monomial prefactor and its ratios use only orbit characters. For the remaining faces the normal cone is the ordinary orthant on the \(s\) signed coordinate axes (choose strictly positive weights there and zero elsewhere). Their orbits have the residual vector coordinates and local independent reciprocal boundary coordinates \(u_i=t_i^{-\tau_i}\), where \(\tau_i\) is the indicated sign. There are \(\binom ns 2^s\) such orbits. The central section on one of them is the residual character in \(m=n-s\) coordinates. Only its singular zeros require a calculation.

### The local equation

At such a zero use reduction and reconstruction. Call all finite-threshold blocks active, and the \(t\) positions with infinite threshold passive. The passive torus coordinates may vary in a full neighborhood, even when several coincide or are pins, as long as they avoid the retained values. Equation (4) and every active threshold remain exact throughout. The first nonzero moment of (2) is constant along this set since it comes from the leading monic term after multiplication by the appended factors.

In the toric chart multiply the level equation by \(\prod u_i\), divide by \(\prod(1+u_i^2)\) and use \(w_i=u_i/(1+u_i^2)\) as boundary coordinates. Its central equation becomes
\[
 F=\mathcal L\!\left(\prod_{i=1}^s(1+X w_i)
                   \prod_{j=1}^m(X+x_j)\right)-c\prod_{i=1}^s w_i .
                                                               \tag{7}
\]
Near each active value use a local coordinate \(v_j\) so \(X+x_j=X-r+v_j^{a_r}\), possible by simple ramification at a pin. In the Taylor series in the \(w_i\) and the active \(v_j\), every term is divisible by some monomial of one of the following polynomials.
\[
           e_d(w),\qquad e_{d_r}(v_{j}^{a_r}:j\text{ in block }r)
                     \quad\text{for each active }r.               \tag{8}
\]
Indeed expand (7) and apply (3). Here \(e_j\) denotes the elementary symmetric polynomial of degree \(j\). The coefficients at the monomials of each individual polynomial in (8) are equal and nonzero at the point and stay so nearby in the passive variables. For the first block this uses \(d=\min(s,G-D+1)\) and generality of \(c\) when \(d=s\). Only finitely many first nonzero moments occur at fixed ranks, by reduction and constancy above. If some boundary coordinates are set to zero, use precisely the same assertion with those monomials dropped. In particular when fewer than \(d\) boundary variables remain, they make no required pure monomial.

Write \(g\) for the perturbing section in the same local trivialization. Its restriction to the passive space for any fixed active tuple is a general Laurent polynomial supported in the full unit cube in \(t\) variables. Indeed the residual cap \(m-\ell\) exceeds \(t\), since \(m_0>\ell\) and \(t\le D\). Monomials in the passive variables alone can be selected freely on the face. Thus where \(g\) vanishes here, it has nonzero passive differential by generality. There are only finitely many choices of orbit, ordered active tuple and label assignment, so generality can be imposed simultaneously.

### Local Euler comparison with the pure blocks

On any intersection obtained by setting some boundary coordinates to zero, the nearby Euler value of \(F+\epsilon g=0\) is as follows.

* If \(g\ne0\) at the point, it equals the Milnor fiber Euler number of the sum of the surviving polynomials (8), using their nonzero coefficients and dropping the missing monomials.
* If \(g=0\) there with nonzero passive differential, it equals one.

Here an identically zero pure sum in the first case has empty Milnor fiber. The argument below deals also with blocks that become identically zero on further coordinate restrictions.

**Proof of the comparison.** Separate active and boundary coordinates according to their exact nonzero support, leaving passive coordinates unrestricted. This is an additive decomposition of the nearby open indicators. For each support first set other coordinates to zero and then require this support to be nonzero. If no pure monomial survives, \(F\) restricts identically to zero. In the unit perturbation case this contributes nothing. For the transverse vanishing perturbation the equation nearby is \(g=0\), giving one on empty support and zero on nonempty support by inclusion and exclusion and passive smoothness.

Otherwise take a regular toric refinement of the positive orthant on the selected support, adapted to the monomial ideal generated by surviving monomials of (8). Leave the passive coordinates alone. This is proper and unchanged on that support's open torus. On every chart \(F\) pulls back to a monomial times a function \(f\). At points over the active and boundary origin, the orbit restriction of \(f\) is exactly the normalized initial form of the pure sum. Indeed a positive combination of the incident rays has strictly positive weight on every selected coordinate since the orbit maps to the origin. Higher multiples then have strictly larger weight than their divisors.

Each such initial form is smooth at all its torus zeros. Before monomial normalization it is a sum over disjoint blocks. In a contributing block it is a monomial times an ordinary elementary polynomial in the variables tied at the cutoff, possibly with the variables squared. Its logarithmic derivatives cannot all vanish in that block by the ordinary elementary derivative argument, also after the étale squaring on the torus. At a zero of the sum, dividing by a monomial leaves a nonzero differential, and this normalized function on the torus descends to the orbit. This proves the assertion along each orbit. In particular \(f\) is either a unit or is usable as an extra coordinate transverse to the toric boundary coordinates.

For a unit perturbation divide by \(g\). On the chart this gives a normal-crossing monomial calculation, identical for the full series and for the pure sum with constant perturbation. More explicitly the toric multiplicities agree, and the same orbit points have the extra simple factor \(f=0\). Local units in the monomial map can be absorbed by taking a local root in one vanishing coordinate of positive multiplicity, preserving all incident boundary divisors. If only the simple factor vanishes use it as a coordinate. Thus the local nearby Euler values agree also on every intersection of boundary divisors. Inclusion and exclusion imposes the open support condition. Proper pushforward gives the first comparison.

In the transverse vanishing case the pulled-back \(g\) has a nonzero passive differential on the whole fiber over the point. If \(f=0\), use \(f,g\) simultaneously with the boundary coordinates, since \(g\) restricts to the original passive function on this fiber of the toric coordinates, whereas \(f\) has nonzero orbit derivative. If \(f\ne0\), use \(g/f\). In either case the local equation has the form
\[
                  \text{monomial}+\epsilon v=0
\]
with \(v\) an independent coordinate. At a central point the monomial vanishes there. On a small coordinate ball the nearby graph is contractible by weighted scaling, including after restriction to any incident toric boundary intersection. If the monomial restricts identically to zero the nearby graph there is just \(v=0\). All these local Euler values are one. Over the origin of any nonempty support at least one boundary divisor is present, so inclusion and exclusion gives zero. Proper pushforward applies since we keep only the open support condition upstairs, whose map is an isomorphism there. The empty support contributes one as already observed. This proves the comparison.

### Evaluating the pure blocks

For a sum \(H_*\) of elementary blocks in disjoint variables let
\(\eta(H_*)=1-\chi(\mathrm{MF}(H_*))\).
The Milnor fiber Euler number equals the Euler number of the global level \(H_*=1\). Indeed the sum is positively weighted homogeneous. Scaling a small positive fiber in a weighted ball to level one exhausts that level, with stable topology at large radius by semialgebraic triviality. One may use a weighted ball from a sum of even powers of coordinate norms with common weighted degree, smooth and transverse to a weight-invariant stratification of the zero fiber by radial scaling. Unused coordinates have Euler factor one.

The quantity \(\eta\) multiplies across blocks. To see this, fiber the level one of a sum of two blocks by the first block value. Each block has constant level Euler number over the punctured line by scaling and zero-level Euler number one by contraction. The complement of \(0,1\) in the line has Euler number \(-1\), giving the asserted product for one minus the level Euler number. Nonzero coefficients can be absorbed by scaling each block.

For a single elementary block of size \(b\), degree \(d\) in the powers \(v_i^a\), the answer is \(M(b,d,a)\). On exactly \(j\ge d\) nonzero positions, squaring or taking powers contributes \(a^j\). The level one of the ordinary \(e_d\) in these \(j\) torus variables is Newton nondegenerate. For faces at the base this is the elementary derivative argument. For faces through the origin the nonconstant terms have positive homogeneous degree, so a zero at level one is smooth by Euler's identity. Its Newton pyramid has normalized volume \(B(j,d)\). Indeed its base is \(\sum u_i=d\) in the unit cube, of normalized slice volume given by differentiating the truncated-simplex volume with respect to \(d\) and multiplying by \((j-1)!\). Its lattice height is \(d\). This gives the displayed sum for \(B\), with the lower-dimensional case \(d=j>1\) giving zero and the one-variable case immediate. The torus Euler formula and the sum over supports prove (5) for \(M\).

At a boundary point put \(M_{\rm act}=\prod_r M(b_r,d_r,a_r)\). In the unit perturbation case impose the nonzero condition on all \(s\) boundary coordinates by inclusion and exclusion. When \(j\) of them remain, the local value is \(1-M_{\rm act} M(j,d,1)\). Thus the open nearby value is
\[
  -M_{\rm act}\sum_{j=0}^s(-1)^{s-j}\binom sj M(j,d,1)
       =(-1)^{s+1} B(s,d)M_{\rm act}
\]
by binomial inversion. In the transverse vanishing case it is zero since all the local values were one.

### Integration, multiplicities and signs

For fixed labels and active torus points, the \(t\) passive positions range independently over \(\mathbb C^*\) minus the same \(H\) active torus values. They can coincide with one another and can include either unoccupied pin. Thus no diagonal exclusion among passive positions is needed. We must remove the zero set of the perturbing section there. Its restriction after fixing any subset of the passive positions to excluded values is again general on the full remaining cube, simultaneously for these finitely many restrictions. On the full \(j\)-torus the complement has Euler number \((-1)^j 2^j j!\) by the torus hypersurface formula, including the elementary \(j=0\) case. Excluding the \(H\) values coordinate by coordinate gives the integrated factor
\[
             \sum_{j=0}^t\binom tj(-H)^{t-j}(-1)^j 2^j j!
                     =(-1)^t P(t,H).
\]

There are \(m!/(t!\prod b_r!)\) assignments of the labels to the active blocks and the passive set, with a further \(L_r^{b_r}\) torus lifts for each active value. Each unordered lower-rank node is represented \(\prod_e m_e!\) times by ordering equal-size retained free blocks, as we sum over all assignments and all \(c_r\). No choice of *which* of the enlarged block's identical value slots came from the node needs to be made. This explains the factorials in (6).

Finally the sign from the degree comparison, the local open calculation and passive integration is \((-1)^{n-1+s+1+t}=(-1)^{\sum b_r}\). The central open indicator is zero at these boundary points. Proper nearby pushforward and addition over the boundary give the entire Euler difference, proving (6).

## A first nonisolated example

In D at \(n=6,k=4\) the contributing lower-rank node has one pin of each sign and a double free value zero, of gap one. At rank four the residual character is \(e_2(x)+4\), which gives this pattern immediately. With \(s=2\) it has \(B(2,2)=0\). With \(s=1\) the extra residual coordinate may vary. There is no additional rank-five ordinary node here, also checked directly by the script below.

For that extra position, the contributions *before* the factor \(2\binom61\) are
\[
           1440\quad\text{off all retained values},\qquad
           120+120\quad\text{at the pins},\qquad
           -160\quad\text{at the free value}.
\]
Thus \(N=42368-12(1440+240-160)=24128\). This exhibits the role of coincidences and of signed local terms. The simply connected degree is \(48256\).

## Independent checks

Run the [recursion checker](tools/check_signed_column_recursion.py) with assertions enabled.

~~~sh
sage -python tools/check_signed_column_recursion.py
sage -python tools/check_signed_column_recursion.py --degree D 6 4
~~~

For the second and third columns it compares the earlier independent moment-fiber calculations. For the terminal columns it checks the separate formulas and low-rank direct inverse lengths documented in the [terminal note](SIGNED_COLUMN_DEGREES.md). A more sensitive comparison, including nonisolated residual loci, uses the [fourth-column Euler calculation](tools/check_signed_quartic_euler.py). This last calculation retains the general affine level as an indeterminate \(c\) and uses no ordinary-node reduction, local Newton models or perturbing sections. It shares the logarithmic-gradient degree to Euler comparison.

Here is the independent fourth-column argument. Apply the power-sum moment formula from the [degree note](SIGNED_STABLE_DEGREE_LIFTS.md), which reduces to Euler numbers on at most three repeated free values, along with the elementary moment-fiber Chern term. In one variable take the general level degree. For an arbitrary plane equation choose a linear projection making it monic after scaling, then integrate the number of distinct roots. The largest nonzero leading trace minor gives this number even in a multiple fiber. Indeed on \(r\) distinct roots the leading \(r\)-minor is a nonzero product of multiplicities times a squared Vandermonde, and larger minors vanish. Ranks below successive thresholds are counted by squarefree degrees of gcds in the projection variable. The zero and constant equations are treated separately.

In three variables with a singleton group, write \(f+z g=0\), where \(f\) includes \(-c\). The Euler number is \(1-\chi(g=0)+\#\{f=g=0\}\) by projection. If \(g\) is identically zero take simply \(\chi(f=0)\). Otherwise replace \(g\) by its squarefree part. The intersection is empty or finite reduced by genericity on this reduced curve, so its quotient length counts actual points. The script checks this directly by the Jacobian ideal.

When all three multiplicities are at least two, homogenize to a projective quartic surface. On the plane at infinity the leading form is \(e_4\) evaluated with the repeated entries. Its only singularities are coordinate points with surviving multiplicity two. Indeed when at least two distinct coordinate *positions* among the three are nonzero, there are at least four nonzero entries counting repetitions. Vanishing of the repeated-variable derivatives would imply vanishing of every individual derivative on these nonzero entries by symmetry, impossible for the elementary polynomial. On an axis of multiplicity three a transverse derivative is nonzero, and at multiplicity at least four the value is nonzero. At a singular axis the transverse quadratic part is the binary \(e_2\) in the two other repeated blocks. Its Hessian determinant for multiplicities \(u,v\) is \(uv(1-u-v)\ne0\). Thus the plane singularity is a node.

The affine level is smooth. The projective surface can have singularities only at those same axes, where it has quadratic rank at least two. If the rank is two, eliminate the two nonsingular directions analytically. The remaining parameter can be the homogenizing coordinate since the transverse binary Hessian is invertible. Its cubic term is the original cubic on the Hessian null line. When that vanishes, the quartic term is nonzero by the independent \(-c\) coefficient, which does not affect elimination of the other coordinates. Hence each surface Milnor number is one for full rank, two for a surviving cubic, and three otherwise. From the smooth projective Euler numbers \(24\) for a quartic surface and \(-4\) for a plane quartic, subtract each surface Milnor number and a further one per plane node to obtain the affine Euler number. This is the ordinary isolated hypersurface smoothing formula applied separately to surface and boundary.

Both calculations give the following vector degrees.

| \(n\), \(k=4\) | B | C | D |
|---|---:|---:|---:|
| 4 | 384 | 384 | outside range |
| 5 | 3288 | 2628 | 2628 |
| 6 | 36368 | 38528 | 24128 |
| 7 | 477184 | 336344 | 416984 |
| 8 | 5134080 | 4874240 | 5160960 |

These agreements test the general argument in characteristic zero. They are not external peer review. The subsequent [escape and inertia theorem](SIGNED_COLUMN_INERTIA.md) gives a second all-rank proof of the degree by directly counting deformed inverses, as well as the nonproper inertia and degree of the nonconical branch. A uniform closed form for all ordinary-node counts remains a separate question.
