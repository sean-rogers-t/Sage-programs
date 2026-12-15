# The distinguished critical component on a nonsimple F4 wall

## Result

Let \(G\) be simply connected of type F4 over \(\mathbb C\). The
weight and root lattices agree. Use ordinary positive labels \(d_i\)
on the indicated support and zero elsewhere, in Bourbaki order. Put
\[
 \lambda=\sum d_i\omega_i,\qquad \Phi=\chi_\lambda,\qquad
 J=\det D^2\Phi,\qquad D=\text{logarithmic differentiation}.
\]
Thus \(J\) is the torus critical determinant, up to a nonzero
constant, of the [Kostant–Michor map](https://arxiv.org/abs/math/0109066)
in [Rogers's coordinates](https://arxiv.org/abs/1701.01538). We retain
the original simply connected torus throughout. All assertions below
are project deductions, including the verification and sharpening
of the [prior draft](WALL_F4_REMAINING_PATH.md). They concern
critical divisors. They do not, by themselves, identify the
permutation action on the inverse points.

**Theorem.** On each of \(12,34,124,134,13,24,14\), there is a
unique simple Laurent prime \(K\) of \(J\) receiving the entire
nonmonomial initial in the grading by total deficit on the active
nodes. It is preserved up to units by the Weyl group. The
complement \(A=J/K\), translated in exponent space and rescaled
to have highest coefficient one, is rational and Weyl invariant.
Its hull is the orbit hull of a dominant weight with zero inactive
labels. Its labels \(\ell_i\) at active nodes are the degrees of
the simple edge polynomials.

For each column entry below use \(d=d_i\) at **that** position,
\(S=1+x+\cdots+x^d,\ L=(S-1)/x,\ X=1+x\). Write \(\epsilon\)
for the indicator of even \(d\) and \(\eta\) for the indicator
of odd \(d\). Each edge polynomial after removing its vertex
monomial **divides** the stated polynomial. Read positions in
increasing node order.

| Support | First | Second | Third |
|---|---|---|---|
| 12 | \(S^2X^2\) | \(L X^\epsilon\) | |
| 34 | \(L X^2\) | \(S^2X^2\) | |
| 124 | \(S^2\) | \(S X^\epsilon\) | \(S\) |
| 134 | \(S\) | \(S X\) | \(S^2\) |
| 13 | \(S\) | \(L X^\eta\) | |
| 24 | \(L\) | \(S\) | |
| 14 | \(1\) | \(1\) | |

In particular \(J\) is reduced irreducible on support 14. For 13
and 24 each \(\ell_i\le d_i\). Consequently on all three supports
the width of \(K\) at either end coweight is at least three times
the width of \(\operatorname{conv}(W\lambda)\). Once a nontrivial
Weyl-stable block field forces the index of \(K\) over that field
to be two, and \(K\) maps to a target divisor, the
[adjunction inequality](WALL_ADJUNCTION.md) contradicts this bound.
Section 7 proves the fold assertion. Internal ramification in a
given intermediate field requires a separate argument.

Indeed at either end the parabolic subdiagram on the other three
nodes is connected and still contains an active position. Its
orbit differences span their three-dimensional root space, by
irreducibility, and the end height is positive. Four independent
weights on this facet give exactly four times the weight height
for \(J\) by Cauchy–Binet. The opposite bound is the same since
\(-1\in W\). For the complement use the indicated label
inequality and positivity of the inverse Cartan matrix.

## 1. Active grading and its covering coordinates

Write \(x_i=t^{-\alpha_i}\). After extracting \(t^\lambda\),
scale the active letters by \(s\), obtaining
\[
                f=1+sU+s^2V+\cdots .
\]
Each nonzero deficit has positive active cost. The first layer
is exactly the sum of the monomials for the positive roots of
active cost one. To see this, group the Weyl numerator into
alternants for the inactive Levi. In a reduced word acting on
\(\lambda+\rho\), a step by left multiplication raises just
its own simple deficit by a positive integer. Its first active
step costs at least the corresponding shifted label, hence at
least two. The identity coset, after canceling the inactive
denominator, leaves the inverse product for roots meeting the
active nodes. This proves the assertion including multiplicities.

One may center the active letters perpendicular to the inactive
root system on a finite torus cover. An explicit injective
exponent change sends the deficit \(\gamma=\sum c_i\alpha_i\)
to its active coefficients \(c_i\) and the inactive weight with
labels \(-\langle\gamma,\alpha_j^\vee\rangle\) at inactive \(j\).
Indeed the inactive Cartan matrix is invertible. In these coordinates
the highest monomial has negative active exponents equal to the
negatives of the simple coefficients of \(\lambda\), and no angular
exponent. Call these positive heights \(a,b,c\) in the order of
the active letters used below, with the last one absent for a pair.

The lowest determinant term after stripping \(t^{4\lambda}\)
is at cost three, proportional to
\[
                  \det(D^2U|_{\ker\lambda}).
\]
This follows by taking the rank-one highest term once and three
independent first terms modulo the highest column. The formulas
below show nonvanishing. More generally this is the
[Newton formula](WALL_DET_NEWTON.md), whose shortest-path argument
will also be used for other dominant costs.

A nonunit irreducible initial in Laurent polynomials in the
covering coordinates implies that just one simple factor on the
original torus has nonmonomial initial, since a monomial injection
preserves nonmonomiality and initials multiply. For support 13
we have to join three initial factors. We do so before returning
to the original torus.

The formulas below can be checked with
[the independent computation](tools/check_f4_mixed_vertex.py).
It starts from the 48 Euclidean F4 roots, forms the simple
coordinates and the centered layer, then expands squared minors
over triples. This avoids assuming the proposed determinant
expressions in obtaining the actual initials.

## 2. The primitive linear and cubic determinants

### 12 and 34

Name the active end \(p\), the other active letter \(q\). In the
inactive A2 choose the vector weight at the attachment and write
its three monomials as \(u,v,(uv)^{-1}\). Then \(U=p+qB\) with
\(B=h_k(u,v,(uv)^{-1})\) the complete polynomial of degree
\(k=2,1\) respectively. In the direction \(bD_p-aD_q\) and the
angular logs the determinant, up to a unit, is
\[
 b^2pR+a^2qL_0,\qquad H=D^2B,\quad R=\det H,\quad
 L_0=BR-(DB)^t\operatorname{adj}(H)DB .
\]
Here \(H\) uses the two angular logs. For \(k=1,2\) direct
polynomial gcd after clearing Laurent monomials gives
\(\gcd(R,L_0)=1\), with \(R\) a nonunit. The checker computes
this over \(\mathbb Q\). The conclusion extends to
\(\mathbb C\), for instance by first taking gcd in one variable
over the rational function field of the other and separately
checking the contents. Thus the linear polynomial is primitive
and irreducible.

### 124 and 134

In these cases use active orders \(1,2,4\) and \(4,1,3\) for
\(p,y,z\), respectively. Write \(T=u+u^{-1}\) on the inactive
A1. Then \(U=p+yB+zT\) with \(B=T^2-1,T\), respectively.
In the basis \(D_y-(b/a)D_p,D_z-(c/a)D_p,D_u\) put
\[
 M=\begin{pmatrix}
 yB &0&yB'\\
 0&zT&zT'\\
 yB'&zT'&yB''+zT''
 \end{pmatrix},\qquad w=(b,c,0)^t.
\]
Primes denote log derivatives. The determinant is
\(\det M+(p/a^2)w^t\operatorname{adj}(M)w\). With
\(W_B=BB''-(B')^2\) we have \(W_T=4\),
\(W_{T^2-1}=4(T^2+2)\), and
\[
               \det M=yz(yT W_B+4z B).
\]
On the zero locus of this bracket over \(\mathbb C(u)\), the
matrix \(M\) generically has rank two by its first two diagonal
entries, with null vector \((-B'/B,-T'/T,1)\). The vector pairs
nontrivially with \(w\), as seen at large \(u\) since \(b,c>0\).
Thus the bracket does not divide the coefficient of \(p\).
There is no angular content since the \(z^2\) coefficient in
the contraction with \(w\) is \(4b^2\). The determinant is again
primitive linear in a Laurent ring.

### 14

On the inactive B2 write \(u,v\) for the two independent spin
letters, \(T=u+u^{-1}, C=v+v^{-1}\). In active order 1,4 the
layer is \(U=p(1+TC)+q(T+C)\). Use \(hD_p-D_q\) with \(h=b/a>0\)
and the two angular logs. Homogeneity permits replacing \(p\)
by \(p/q\) and setting \(q=1\). The coefficients of the cubic
in ascending order are
\[
\begin{aligned}
 &4(T+C),\\
 &(h+2)^2 T^2 C^2-8(h+1)(T^2+C^2)+(h^2+8)TC+32,\\
 &(T+C)\big(4(h+1)^2(T^2+C^2)-(3h^2+8h)TC-32h-16\big),\\
 &4h^2(T^2+4TC+C^2-4).
\end{aligned}
\]
A rational root over \(\mathbb C(T,C)\) has numerator dividing
\(T+C\) and denominator dividing the last quadratic, an irreducible
smooth conic. For its degree \(d\) at generic infinity, the maximum
of \(1,4+d,3+2d,2+3d\) must be attained twice. This requires
\(d=-3\) or \(1\), of which only \(1\) is possible. Such a root
would be \(l(T+C)\), with \(l=-1/8\) by the linear term at the
origin but \(l=-(h+1)^2/h^2\) by the degree-five term at \(T=0\).
This is impossible. A cubic without a root stays irreducible
in the degree-four extension to \(\mathbb C(u,v)\), since a
root has degree three. The finite map to \(T,C\) cannot pull
the common zero set of the relatively prime extreme coefficients
back to a curve. This proves primitivity also upstairs.

## 3. The quadratic determinants and the extra crossing on 13

Name the active end \(p\), the other active node \(q\). Use
\(T=u+u^{-1}\) at the intervening inactive A1, \(C=v+v^{-1}\)
at the other. Now \(U=pT+qBC\), with \(B=T,T^2-1\) on 13,24.
In directions \(bD_p-aD_q,D_u,D_v\), set \(q=1\) by homogeneity.
The coefficients of \(p^2,p,1\) are
\[
 4b^2 BC,\qquad
 b^2T(C^2 W_B+4(B')^2)+8abT'B'B+4a^2 T B^2,\qquad
 4a^2 BC W_B .
\]
For 24 no zero of \(B\) or \(C\) makes the middle coefficient
vanish identically. At \(B=0\), both \(T\) and \(B'\) are
nonzero. At \(C=0\), the leading large-\(u\) term has positive
coefficient. These checks give primitivity. The discriminant in
\(p\) has form
\[
                 (l C^2+m)^2-k C^2 ,
 \quad l=b^2T W_B,\qquad k=64a^2 b^2 B^2 W_B .
\]
In \(\mathbb C(u)\) one has \(lmk\ne0,\ k\ne4lm\), by evaluating
\(lm\) and \(k-4lm\) at \(B=0\) and checking \(k\) generically.
On 13 first divide by \(4T\), leaving a primitive quadratic by
the same test at \(C=0\). Its corresponding coefficients are
\[
 l=b^2,\qquad m=(a+b)^2T^2-4b(b+2a),\qquad k=16a^2b^2 .
\]
The same inequalities follow. In each case the two roots in
\(C^2\) are distinct, nonzero, and at least one differs from
4. Its pullback by \(C=v+1/v\) has simple zeros over
\(\overline{\mathbb C(u)}\). This proves that the discriminant
is nonsquare, hence the primitive quadratic is irreducible.

### A direct remainder at the crossing

It remains to join both factors of \(T\) at 13 to the primitive
quadratic. At either \(u=\pm\sqrt{-1}\), still writing \(Q\)
for the quadratic **after** division by \(4T\) and specialization,
\[
  Q=b^2 C p^2+\big(b^2 C^2-4b(b+2a)\big)p+4a^2 C.
\]
At \(T=0\) and before setting \(q=1\), the second character layer is
\[
      V=-m p^2+pq C+q^2\big(1+n(C^2-1)\big),
  \qquad m=[d_1>1],\quad n=[d_3=1].
\]
To derive it, take the symmetric square of the first root layer,
then add the grade-two roots. These have simple coefficients
\((1,1,1,j)\) for \(j=0,1\) and \((0,1,2,j)\) for \(j=0,1,2\).
For each ordinary active label one, subtract its Cartan square,
\(p^2(T^2-1)\) or \(q^2(T^2-1)(C^2-1)\), by the Weyl numerator.
Here is why this includes every correction. At total cost two
there can be only one active step on the shifted weight. It
requires shifted label two and no earlier step at an adjacent
inactive node. All earlier inactive steps therefore commute
past it to the left, and the whole coset is represented by
that simple reflection. Dividing its inactive alternant by
the inactive denominator gives precisely the stated square.
For \(d_i>1\) the shifted cost is at least three.

At \(T=0,q=1\) the first restricted matrix has its only
nonzero entries coupling the \(u\) direction to the other two,
with the \(v\) entry \(T' D_v C\ne0\) for general \(v\).
It has rank two and kernel
\[
 N=bD_p-aD_q+\frac{aC-bp}{D_v C}\,D_v.
\]
Hold this vector fixed on differentiation. The unrestricted
matrix after removing the highest power has one invertible
direction at \(s=0\), taken purely in active logs. The order-one
coupling of that direction to \(N\) vanishes, since every
active and \(v\) derivative of \(U=T(p+qC)\) is zero here.
Eliminate that direction and divide the remaining matrix by
\(s\). The first correction on the kernel is exactly \(N^2V\).
In particular a nonzero value gives a nonzero derivative in \(s\)
of the determinant after removing the initial power \(s^3\).

Over \(\mathbb C(C)\) the constant term of the degree-less-than-two
remainder in \(p\) of \(N^2 V|_{q=1}\) modulo \(Q\) is
\[
                         4a^2(4+4m-3n).
\]
For an explicit check, put \(E=aC-bp,\ D=C^2-4\). The dividend is
\[
 -4mb^2p^2+p\left((b-a)^2 C+2(b-a)E+ E^2 C/D\right)
 +4a^2+n\left(4a^2(C^2-1)-8aEC+E^2(4C^2-8)/D\right).
\]
Divide using \(b^2 C\ne0\). The constant remainder is nonzero
for all four indicator pairs. For general \(C\) both roots of
\(Q\) are distinct and nonzero, since its discriminant has
nonzero degree-four coefficient and both extreme coefficients
are nonzero. Thus at least one root gives a nonzero derivative
over each of the two zeros of \(T\).

If the two incident initial factors came from different global
primes, remove each prime's least power of \(s\). The derivative
of their product would vanish at the intersection. This proves
that the same prime owns both zeros of \(T\) and the quadratic.
All initial factors are simple, so the global prime has multiplicity
one. This calculation is independent of the large-\(v\) argument
in the draft and of its [earlier control](tools/check_wall_f4_smoothing.py).

## 4. Propagation by projected widths

Let \(c_i\ge0\) be the costs of the simple letters. For any cost
positive at every active node, the maximizing face of \(J\)
is contained in the face for the active grading. Indeed subtract
a small positive multiple of the active indicator. In the
[shortest-path formula](WALL_DET_NEWTON.md) each distance drops
by this amount, since a shortest inclusive path begins at the
last active node it encounters. This gives equality of support
functions for the decomposition, hence the face inclusion.
By Minkowski addition every prime except \(K\) then has a
monomial initial. Inactive reflections preserve \(K\) since
they preserve the grading.

Now fix an active node \(i\) and \(x=x_i\). Charge cost one at
all other active nodes and at the inactive neighbors of \(i\).
All remaining nodes \(R\) have cost zero, as does \(i\).
They are inactive and do not touch \(i\). Use angular letters
on \(R\) and charged letters \(Y_j\) centered relative to \(R\)
alone. The \(x\) coordinate is unchanged. Write \(A_*\) for
the column of positive simple heights at charged nodes extended
by zeros on angular directions and \(a\) for the simple height
at \(i\). Use \(z\) for the three transverse log coordinates.
With \(Y_j\) scaled by \(\varepsilon\) the normalized character is
\[
 S(1+\varepsilon U_1+\cdots),\qquad
 U_1=\sum_j Y_j L_j(x) P_j,\qquad h=-\langle\alpha_j,\alpha_i^\vee\rangle,
\]
\[
 L_j=\begin{cases}
 S_h &j\text{ active},\\
 S_h-S_{d+h}/S=(S-1)S_{h-1}/S &j\text{ inactive},
 \end{cases}
 \qquad S_e=1+x+\cdots+x^e.
\]
Here \(P_j\) is the character at the attachment to \(R\), of
highest weight given by restricting \(-\alpha_j\). To see the
formula, group the alternating numerator over the Levi on
\(\{i\}\cup R\). The top term is \(S\). For charged deficit one
the only numerator contribution uses the simple reflection at
an inactive charged node. Equality in the first-use cost test
again lets earlier nonadjacent letters commute past it.
The resulting character on that Levi is \(S_{d+h} P_j\).
The first inverse denominator layer at \(j\) is \(S_h P_j\),
since the grade-one roots are the weight spaces of the Levi
module generated by the negative simple root vector at \(j\).
Indeed Jacobi reduces each bracket with one such vector to
successive applications of negative Levi generators. It is a
highest vector for the Levi. The Euclidean root list gives
the same product directly.

Set \(T_1=D_z^2U_1,\ W=S D_x^2 S-(D_x S)^2\).
The wall initial of the normalized determinant is, up to a scalar,
\[
                 W S^2 A_*^t\operatorname{adj}(T_1)A_* .       \tag{1}
\]
Use \(D^2\Phi/\Phi=D^2\log\Phi+(D\log\Phi)(D\log\Phi)^t\).
At order zero the log Hessian has only the free entry \(W/S^2\).
The gradient contributes the height column in the transverse
block and two further transverse entries are required. They
come from \(\varepsilon T_1\), giving (1). The adjugate
contraction is a sum over transverse pairs independent modulo
\(A_*\), with nonnegative squared minors. For generic real
positive arguments \(T_1\) is positive definite. Indeed angular
weight differences span each touched irreducible component,
all components are touched, and charged monomials project to
the full set of charged letters.

The projection of this wall face **forgetting the \(x\)-exponent**
has positive dimension. If there are three charged nodes, all
three distinct pairs occur. If there are two, at least one
touches the angular A1. Two different weights there give a pure
square after projection modulo the heights. A mixed term occurs
also since the other charged column is nonzero after projection,
and one can choose a weight of the first independent of it.
If there is one charged node we are at the active end of 12
or 34 and the projection contains the nonmonomial determinant
\(R\) of §2.

Increase the \(x\)-cost by a small \(\delta>0\) and decrease
the costs of the charged inactive letters by the same amount.
Every transverse monomial of (1) survives in the projected
initial after this perturbation. Indeed its coefficient has
the common \(W S^2\) times a nonzero constant and exactly the
two \(L_j\)'s given by its charged exponents. Their orders at
zero are one for inactive and zero for active charged letters.
The adjustment of the costs cancels these orders. In particular
no transverse monomial can disappear through cancellation
among terms with the same projection. This reasoning is valid
on the finite angular cover, hence also on the original lattice
by the linear coordinate change.

For each Laurent factor, the projection of the perturbed face
is contained in its prior projection. Their Minkowski sums
are equal by what we have just proved. Equality for each
summand follows by adding support functions. The perturbed
cost is positive at every active node, so all factors except
\(K\) have point projections even at the wall. The reflection
at \(i\) preserves this wall cost and acts trivially modulo
the line of \(\alpha_i\). It follows that \(s_iK=K\) up to
units, since only \(K\) has a positive-dimensional projection.
This version of propagation uses no factorization over the
edge function field.

Center the complement hull by subtracting the mean of its
vertices. It is Weyl invariant by uniqueness and is an orbit
hull since all open chambers have unique maximizing vertices
and every vertex maximizes on some open set. Its dominant
vertex \(\ell\) is fixed by the inactive reflections because
the active-grading face is a point. The simple edge differences
\(\ell-s_i\ell=\ell_i\alpha_i\) are integral in the root
lattice, so all \(\ell_i\) are integers and \(\ell\) belongs
to that same lattice in F4. After centering the complement is
invariant since any remaining constant multiplier is one by
evaluation at the identity, where \(J\ne0\). Normalize the
coefficient at \(\ell\) to one. This polynomial is rational
since the unique distinguished factor is Galois stable and the
original Laurent determinant is rational. Equivalently use any
automorphism of \(\mathbb C\) over \(\mathbb Q\), preserving the
supports and normalized coefficients. After dividing out the
dominant monomial the complement is an ordinary polynomial in
the lowering letters with constant one, since \(\ell\) maximizes
on the whole closed dominant chamber.

For the wall charged above, the zero-cost parabolic is the
product at \(i\) and \(R\). The latter fixes \(\ell\), hence
the wall initial of the normalized complement is just its edge
polynomial in \(x\) of degree \(\ell_i\). This also follows
from the projection proof.

## 5. The curvature roots cannot occur

Take a nonzero root \(\xi\) of \(W\). With \(n=d+1\) differentiation
gives
\[
          W=\frac{x}{(1-x)^2}\big(S^2-n^2 x^{n-1}\big).
\]
At \(x=1\) the curvature numerator is strictly positive by the
sum of squared differences. At any other point on the unit
circle \(|S|<n\), so \(\xi\) is off that circle. Put
\(v=S(\xi)/n\). Substitution in the geometric series gives
\[
 v^2=\xi^{n-1},\quad
 \xi=\frac{1-nv}{v^2-nv},\quad
 D_x\log S=\frac{nv-1}{v+1},\quad
 D_x\log\frac{S-1}{S}=\frac{1}{v+1}.
\]
Here \(|v|\ne1\), \(v\ne0\), and \(v=n\) would contradict the
geometric series equation. A multiple root would force
\(D_x\log S=(n-1)/2\) and hence \(v=1\), impossible.
All \(L_j\) are units at \(\xi\). The other factor of (1)
is nonzero there over the transverse function field, by its
independent charged monomials. Thus if the complement edge
vanishes there it has a simple root. Its lift
\(x=\xi\exp(\varepsilon H_1+\cdots)\) must have \(H_1\)
Laurent in the transverse letters, because the edge derivative
is a nonzero constant.

Let \(w\) have entries \(D_x\log L_j\) at charged nodes, zero
on angular entries. We have \(D_zD_xU_1=T_1w\), term by term.
In the full log Hessian eliminate the transverse block starting
with \(\varepsilon T_1\), and perform the same congruence on
the gradient square. The free Schur entry starts with
\(\varepsilon E\) and the adjusted free gradient with \(\Delta\),
where
\[
 E=H_1 D_x^3\log S+D_x^2 U_1-w^t T_1w,\qquad
 \Delta=D_x\log S-a+A_*^tw.
\]
The transverse gradient starts with \(-A_*\). Thus after
division by the transverse determinant, the order-zero
equation is
\[
                   E(A_*^tT_1^{-1}A_*)+\Delta^2=0 .
\]
This remains valid for \(E=0\) by the rank-one determinant
identity in adjugate form.

The reciprocal of \(A_*^tT_1^{-1}A_*\) is not Laurent. For
at least two charged nodes set all angular coordinates to one.
All angular first derivatives vanish there by Weyl symmetry,
and the matrix stays generically invertible by the spanning
argument (the \(Y_jL_j\) can be chosen positive independently).
We obtain the reciprocal of
\(\sum a_j^2/(Y_j L_j P_j(1))\), with \(a_j>0\) the charged
heights. This sum is a nonunit Laurent polynomial. With one
charged node the reciprocal is proportional to
\(Y_j L_j L_0/R\) by §2. Its denominator is a nonunit coprime
to its numerator. Since \(E\) is Laurent, necessarily \(\Delta=0\).

Let \(B\) be the sum of heights at inactive neighbors of \(i\).
There is no active double bond in our seven supports. The
Cartan row and the formulas for \(L_j\) give
\[
 \Delta=\frac{nv-1+B}{v+1}-a+(2a-d-B)\frac{\xi}{1+\xi}
 =\frac{-v(v-1)}{(v+1)(v^2-2nv+1)}
      \left((a-n)(v+1/v)+2a+n^2+1-(n+1)B\right).
\]
For \(d=1\) there is no nonzero curvature root. Otherwise
\(a\ge2d>n\) by the inverse Cartan matrix. Thus \(v+1/v\)
would be rational, forcing \(v\) real since \(|v|\ne1\).
Then \(\xi\) is real and negative by positivity of the
coefficients of \(W/x\), and \(n\) is odd. The expression for
\(\xi\) inverts under \(v\mapsto1/v\), so \(z=-\xi-1/\xi\)
is rational and in fact an integer, since \(W/x\) is monic with
constant one. Hence \(z\ge3\).

Up to inversion take \(\xi=-e^{2u}, u>0\). Then \(v>0\),
and the geometric equation requires
\(R_n=\cosh(nu)/\cosh u=n\). We have
\[
 R_1=1,\quad R_3=z-1,\quad R_5=z^2-z-1,\quad
 R_{k+2}=zR_k-R_{k-2}.
\]
In particular \(R_7\ge13\), and successive increments from
there exceed two and increase. The only possibilities are
\((n,z)=(3,4),(5,3)\), giving \(v+1/v=4,7\) respectively.
Either requires \(3a-2B=n-2\). For clarity the inverse Cartan
matrix in our conventions is
\[
 \begin{pmatrix}2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2\end{pmatrix}.
\]
If \(B=0\), this is impossible. If \(2a-d-B=0\), the left
side is \(2d-a\le0\). This handles the ends and the case of
two inactive neighbors at node 2. Otherwise at node 2 the
Cartan rows give \(3a-2B=d_1+2d\). At node 3, node 2 is
inactive and the result is \(a+a_4+d\) or \(a/2+d\) according
as 4 is active or inactive. All these quantities exceed \(n-2\).
Thus the required cancellation is impossible.

## 6. Counting the residual edge factors

In (1) the adjugate contraction takes transverse pairs whose
images modulo the height column are independent. For a fixed
pair of charged positions, including a possible repetition,
its coefficient has no cancellation in the angular polynomial,
by Cauchy–Binet. After removing curvature it suffices to take
the gcd of all occurring pair products of \(S L_j\). Each
individual factor is one of \(S,SX,xL,xLX\).
The following are the products prior to gcd, ignoring powers
of \(x\) and listing the entries \(S L_j\) once for each
charged position in increasing order.

| Support | Active edge | Entries | Pairs used |
|---|---:|---|---|
| 12 | 1 | \(SX\) | square |
| 12 | 2 | \(SX,L\) | mixed and second square |
| 34 | 3 | \(LX,SX\) | mixed and first square |
| 34 | 4 | \(SX\) | square |
| 124 | 1 | \(SX,S\) | mixed and both squares |
| 124 | 2 | \(SX,L,S\) | all distinct |
| 124 | 4 | \(S,S,L\) | all distinct |
| 134 | 1 | \(L,S,S\) | all distinct |
| 134 | 3 | \(S,LX,SX\) | all distinct |
| 134 | 4 | \(S,SX\) | mixed and both squares |
| 13 | 1 | \(L,S\) | mixed and second square |
| 13 | 3 | \(S,LX,L\) | all distinct |
| 24 | 2 | \(L,L,S\) | all distinct |
| 24 | 4 | \(S,L\) | mixed and first square |
| 14 | 1 | \(L,S\) | mixed and both squares |
| 14 | 4 | \(S,L\) | mixed and both squares |

With two charged positions the pure square occurs exactly at
an attachment to the remaining A1 by the independence argument
of §4. The mixed pair always occurs. With three charged positions
there is no remaining angular coordinate and all distinct pairs
work. The single charged positions were treated in §2. Taking
gcd uses \(\gcd(S,L)=1\) and the simple zero of \(X\) in
\(S\) for odd \(d\) or in \(L\) for even \(d\). This gives
the stated table and proves the theorem.

### Verification and scope

Run the following from the directory of this note.

~~~sh
python tools/check_f4_mixed_vertex.py
~~~

The [checker](tools/check_f4_mixed_vertex.py) reconstructs the
root lists, restricted determinants, A2 gcds, grade-two layer
and smoothing remainders, all sixteen edge projections and
the algebra in the curvature obstruction. For the projections,
a fixed charged pair is used whenever some projected determinant
has nonzero coefficients of one sign in the independent positive
charged heights. The checker also compares to the larger set
of all symbolically nonzero determinants. The sets of position
pairs coincide. The all-label Weyl argument, inference from the
Laurent initial, propagation and arithmetic exclusions are the
proofs above. This is an independent internal check of those
steps of the draft. No global symmetric-group conclusion is
assumed in the calculation.

## 7. A fold on the distinguished divisor

**Further conclusion.** The divisor \(K\) maps onto a nonconical
branch divisor, with generic ramification index two. In particular
one of the hypotheses in the application following the theorem
holds unconditionally. The question whether that ramification is
internal to an intermediate field requires more information.

Here is a general argument. Suppose in the shortest-path formula
that a strictly positive integral cost has unique shortest paths
and exactly two farthest nodes \(p,q\), at distance \(D\).
For F4 we can use the following costs in node order. The
distance column gives the inclusive distances from the active
set.

| Support | Costs | Distances |
|---|---|---|
| 12 | 3,1,1,1 | 3,1,2,3 |
| 34 | 1,1,1,3 | 3,2,1,3 |
| 124 | 3,1,1,3 | 3,1,2,3 |
| 134 | 3,1,1,3 | 3,2,1,3 |
| 13 | 3,1,1,2 | 3,2,1,3 |
| 24 | 2,1,1,3 | 3,1,2,3 |
| 14 | 1,1,1,1 | 1,2,2,1 |

Write \(\beta_j\) for the sum of the simple roots on the path
to \(j\), \(d'_j\) for its distance, \(a'_j\) for the coefficient
of \(\lambda\) in this basis. Each farthest node is a leaf in
the shortest-path forest. Hence \(a'_p,a'_q\) are the original
strictly positive simple coefficients there. Put
\(X_j=t^{-\beta_j}=s^{d'_j}Y_j\), with \(Y\) in the torus and
\(s\) tending to zero. Derivatives in this argument use the
independent log \(X\) coordinates, so they also differentiate
in log \(Y\) at fixed \(s\).

Let \(g=D\log\Phi,\ H=D^2\log\Phi\). Then
\[
  g=-a'+O(s),\qquad
  H=\operatorname{diag}(s^{d'_j})
              \left(\operatorname{diag}(Y_j)+O(s)\right).
\]
Indeed a deficit with nonzero \(j\)-coordinate in the path
basis must reach \(j\) or one of its children. Its cost is at
least \(d'_j\), and the only way of attaining that bound is
the unique shortest path to \(j\) with coefficients one. The
corresponding weight has multiplicity one. These statements
were proved in the [Newton argument](WALL_DET_NEWTON.md).
The normalized character has constant term one, so passing to
its logarithm does not change the first term of a derivative.
All expansions here are regular near a fixed tuple of nonzero
\(Y_j\), since no negative cost is used in the normalized
character.

For \(s\ne0\) small the matrix \(H\) is invertible. By the
rank-one determinant identity the critical equation is
\[
  s^D(1+g^t H^{-1}g)
       = (a'_p)^2/Y_p+(a'_q)^2/Y_q+O(s)=0 .
\]
Take \(Y_p=1\), fix the other units except \(Y_q\), and lift
the simple root \(Y_q=-(a'_q/a'_p)^2\) by the implicit function
theorem. This is on \(K\), since every complementary initial
at this cost is a monomial. The kernel of \(D^2\Phi\) is the
line of \(H^{-1}g\). Its vector \(s^D H^{-1}g\) limits to the
vector supported on \(p,q\) with entries
\(-a'_p/Y_p,-a'_q/Y_q\). At the binomial root the two entries
are distinct. The derivative of the binomial in this vector
is nonzero, since its two terms are opposite and nonzero.
Consequently the kernel is transverse to the smooth critical
divisor at the lifted point. The map is locally an ordinary
fold, by eliminating the other three coordinates and taking
the nonzero second derivative in the last. The rank of the
restriction is three and the generic index is two.

The target radial vector \(D\Phi=\Phi g\) pairs with
\(H^{-1}g\) to \(-\Phi\ne0\) on this locus. At a general point
of the resulting image the annihilator of the tangent space
is the kernel of the symmetric Hessian. The radial vector
therefore does not lie in the tangent space, proving
nonconicality. This test does not count other critical points
above the same general branch value.
