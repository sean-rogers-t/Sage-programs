# Independent D-face checks and the D5 spin vertex

Work in the setting of [the equal-height D proof](E7_ALL_LOCAL_D.md).
These deductions address a possible second critical inverse
at the chosen moving fold. They do not enter the classification
of the packet group.

**Additional result.** For every \(d>0\) and either half-spin
weight \(S\) of D5, let \(H=\chi_{dS}\). There is no point
with \(H\ne0\), logarithmic moment \(D\log H\) a vertex of
the weight polytope and full logarithmic Hessian
\(D^2\log H=0\). Here \(D\) differentiates in log torus
coordinates. In particular the case \(c=1\) is excluded
also for the spin row of the E7 D-face comparison. This
uses only the retained leading character.

## 1. Diagram and projection tests

The [checker](tools/check_e7_all_local_d_review.py) uses the
path inequalities of [the contact argument](E7_ALL_LOCAL.md),
§9, but maximizes over a polytope instead of bounding with
a subcover. For each positive-cost inactive vertex choose a
path to an active vertex with no earlier active vertex.
A positive-cost active vertex having no zero-cost neighbor
already consumes cost one by the nonzero-face test, so an
inactive path cannot terminate there. Positive active vertices
have singleton budgets. Intersect all the selected budgets,
each of sum at most one over its positive nodes, relaxing the
positive costs to nonnegative ones. The resulting dimension
is at most three for the diagrams tested.

At a vertex of this polytope compute the coefficients in the
active labels of \(\lambda(p)-H\). If all vertices have all
coefficients nonpositive and each has at least one negative
coefficient, no positive labels allow equality. This test
leaves six of the seven rows in the D proof. It also excludes
\(S=26,\ C=2345\). Indeed \(p_1\le1,\ p_6+p_7\le1\), whereas
\(a_7<a_6\) and \(a_1<a_2\), so \(H=a_2+a_6\) is too large.
This is consistent with a coarser necessary test retaining
the row. We checked the projection on all seven rows anyway.

Traverse the orbit of the sum of fundamental weights of \(S\)
by giving every nondominant point the parent obtained by
reflecting its first negative label. This increases the
pairing with \(\rho\) and is unambiguous. The stabilizer at
the initial point fixes each summand. Hence one can carry
the ordered tuple as well, and keep \(C\)-dominant rows.
For each outside coefficient matrix pair \(B,R\) of §1
of the D proof, some square minor of \(R\) of full column
size is nonzero, with determinant of absolute value at most
eight. Here the coordinates are twice simple-root coordinates.
Any rational \(0<c<1\) with \((B-cR)u=0\) for a nonzero
label vector has denominator dividing that determinant, by
the leading term of the corresponding determinant polynomial.
We try all such fractions and take perpendicular vectors
or cross products of the rows. After the one-sign row
exclusions, the checker verifies the necessary independence
for these operations. It then checks every remaining row
with the same positive null vector. This recovers exactly
the two stated proportionalities, including \(c=1/3\) for
\(S=27\) only in label ratio \(1:3\).

For the vector characters I checked both exceptional angular
features in the D proof. At a repeated nonspecial \(y_i\),
the generating series gives \(H_{ii}=2H_{ij}\), including
when \(x_j=x_i^{-1}\). Thus the common parameter is \(4/y_i\)
if the nonzero magnitude repeats at that pair. The quadratic
for any smaller magnitude has nonnegative discriminant by
this value, and its real roots have the same sign by the
displayed inequality there. At \(y_i=\pm2\) it is the diagonal
log Hessian that forces \(H_i=0\). In the radial equation the
quotient at a root wall has zero value since the numerator
is divisible by the local wall parameter and has zero normal
derivative. This is valid at a crossing as well. The difference
of the two substitutions \(y_1=\pm2\) then has the asserted
nonzero coefficient whenever the sign counts are unequal.
This verifies the vector exclusions in the stated scope.

## 2. A quadratic operator test on D5

By Weyl action and change of chirality we may take
\(S=(1,1,1,1,1)/2\) and \(\tau=D\log H=dS\).
Put \(m=d/2\), and let \(x_i\) denote the five vector letters.

Use the tensor Casimir
\(\Omega=\sum X_a\otimes X^a\) on the defining vector module
times \(V_{dS}\), with dual bases for the form giving squared
root lengths two. It satisfies
\[
                \Omega^2+4\Omega=m(m+4)I .                     \tag{2}
\]
Indeed the defining weights are minuscule, and adding one of
them to \(dS\) can give a dominant weight only by adding
\(e_1\) or subtracting \(e_5\). Equivalently multiply the
alternating Weyl numerator by the orbit sum. Each nondominant
shift is singular after adding \(\rho\) and contributes zero.
The Casimir eigenvalue on highest weight \(\xi\) is
\((\xi,\xi+2\rho)\) with \(\rho=(4,3,2,1,0)\). Subtracting
the two original eigenvalues from the tensor-product values
and halving gives \(m,-m-4\). The same operator identity
holds in the other chirality.

Take the \(e_i\) diagonal entry of (2) on the vector factor
and trace on the other factor against the torus element,
dividing by \(H\). Its Cartan square term is \(\tau_i^2\)
by flatness. The off-diagonal products in the square are
\(E_{-\alpha}E_\alpha\) for \(\alpha=e_i\pm e_j,\ j\ne i\).
The vector matrix coefficients multiply to one by the
length-one root strings in the defining module, using
\([E_\alpha,E_{-\alpha}]=H_\alpha\).
Cyclicity of trace gives the contribution
\((\alpha,\tau)/(x^\alpha-1)\). If \(x^\alpha=1\), the
moment in that direction is zero by reflection symmetry
and the trace of the product equals half the trace of
\(H_\alpha^2\), by invariance under the root \(\mathfrak{sl}_2\).
It too vanishes by flatness. This calculation uses the
unreduced diagonal entries even at equal letters.

Consequently the equations in an arbitrary orthonormal
moment frame, before using the vertex, are
\[
 \tau_i^2+4\tau_i+
  \sum_{j\ne i}\left(
   \frac{\tau_i-\tau_j}{x_i/x_j-1}
       +\frac{\tau_i+\tau_j}{x_i x_j-1}\right)=m(m+4),         \tag{3}
\]
with the just stated wall convention. At the vertex
\(x_i x_j\ne1\) for distinct indices, since
\(\tau_i+\tau_j=2m\ne0\). The equations become
\[
             \sum_{j\ne i}\frac1{x_i x_j-1}=0
                      \quad(1\le i\le5).                       \tag{4}
\]

## 3. All solutions of the vertex constraints

Multiply the \(i\)-th equation (4) by \(x_i-x_i^{-1}\)
and sum over \(i\). Each unordered pair contributes
\(x_i^{-1}+x_j^{-1}\), so \(\sum_i x_i^{-1}=0\).

Let \(P\) be the monic polynomial on the **distinct**
letters, of degree \(l\). For a distinct letter \(a\)
let \(n_a\) be its multiplicity. Put
\[
 R(X)=(X^2-1)\sum_a n_a\,P(X)/(X-a)-X P(X),\qquad
 P^*(X)=X^l P(1/X).
\]
The inverse-sum equation gives \(R(0)=0\). At \(X=1/x_i\)
for \(x_i^2\ne1\), equation (4) says
\(\sum_a n_a/(X-a)=1/(X-x_i)=X/(X^2-1)\).
If \(x_i^2=1\), the letter must be simple and \(R\) still
vanishes there. Thus \(R=\kappa X P^*\) by degree.
Evaluation at \(1,-1\) gives respectively
\(\kappa=-1,\ -(-1)^l\). If either is a root of \(P\),
differentiate at that point instead. Indeed at a root
\(a=\pm1\), \(R'(a)=aP'(a)\) and
\((P^*)'(a)=-a^lP'(a)\), giving the same constants.
Hence \(l\) is even, and comparison of leading terms
gives \(P(0)=-4\).

For \(l=4\) one letter \(a\) repeats. The inverse-sum
and constant coefficient identities force
\[
 P=(X-a)Q,\qquad Q=X^3+bX^2+(8/a^2)X+4/a .
\]
In \(R+XP^*=0\) the two independent coefficients now give
\(3ab=2a^2+4,\ 2ba^3+5a^2=24\). Thus
\((4a^2-9)(a^2+8)=0\).
At \(a=3/2\) and \(a=\sqrt{-8}\) one has \(Q(-1)=0\).
The other signs are covered by simultaneous negation.
At the simple letter \(-1\), (4) requires the full
polynomial \((X-a)^2 Q\) to have zero second derivative
there, by summing the reciprocal differences from the
other roots. Direct substitution gives a nonzero value
in both cases, checked over the two exact fields.

For \(l=2\) the distinct values \(a,b\) have product \(-4\).
Multiplicity one for either is impossible by (4) at that
letter. Thus there are three \(a\)'s and two \(b\)'s,
with \(3/a+2/b=0\). The only candidate up to overall sign
and permutation is
\[
                   a^2=6,\qquad b=-2a/3 .                       \tag{5}
\]
It satisfies (4), so the operator test alone cannot exclude
it. A check of the actual character is essential.

## 4. An exact Weyl-series test at (5)

The normalized character
\(f=H/(\prod x_i)^m\) is single valued in the vector
letters. At the putative vertex point both its gradient
and its Hessian vanish. In particular its second Taylor
coefficient along \(x_i\mapsto x_i(1+z)^i\) must be zero.

Group the Weyl formula by the stabilizer \(S_5\) of the
highest weight. For an even subset \(S'\) of the five indices
put \(\epsilon_i=1\) in \(S'\) and \(-1\) elsewhere.
The corresponding term of \(f\) is
\[
  \left(\prod_{i\in S'}x_i^{-1}\right)^d
       \prod_{i<j}(1-x_i^{\epsilon_i}x_j^{\epsilon_j})^{-1}.
\]
Indeed the roots off the stabilizing Levi are \(e_i+e_j\),
and the even sign changes index the Weyl cosets. Although
individual summands have poles at repeated letters, the
specified perturbation splits all the letters in each
equal group. Take the Laurent coefficient before summing.

Write the numerator along the perturbation as
\(b_{S'}^d(1+z)^{k_{S'}d}\). For nonempty \(S'\),
\(|b_{S'}|\le3/8\) by (5). In the denominator the order
\(q\) is at most three, since a zero factor pairs one
flipped with one unflipped entry in the same equal group.
The groups have sizes three and two, allowing at most
two and one such pairs. All zeros are simple.
Write \(z^{-q}\sum_{r\ge0} c_r z^r\) for the reciprocal
denominator. Only \(r\le5\) can be needed. Thus the
contribution of this term to the second coefficient is
\[
    b_{S'}^d \sum_{j=0}^{2+q}
                    {k_{S'}d\choose j} c_{2+q-j}.              \tag{6}
\]
All calculations are rational since the powers of \(a\)
in the monomial prefactors and the pair products are even.

The empty subset contributes \(4275044352/244140625\).
All other terms together have absolute value at most
\[
 \frac{28328657637069628275861}{488281250000}\ d^5(3/8)^d .
\]
The constant is the sum of \(6(|k_{S'}|+5)^5\max_{0\le r\le5}
|c_r|\) over the nonempty subsets, bounding (6) directly.
This is smaller than the empty contribution at \(d=42\)
and decreasing thereafter. For \(1\le d<42\) the checker
computes (6) exactly, including cancellation of all negative
powers, and obtains a nonzero second coefficient each time.
As a separate check the first three coefficients at \(d=1\)
agree with the minuscule orbit sum. This proves the vertex
assertion.

~~~sh
python -B tools/check_e7_all_local_d_review.py
~~~

## 5. A separate check of the nonvertex spin comparison

For the last case in §4 of the D proof, (4) does not follow,
but (3) still holds. This case has a useful independent
check. Its orthonormal moment is \(m(15,15,15,9,-9)\),
and the highest weight is \(m(1,1,1,1,1)\). At \(d=1\)
the diagonal second raw moments equal \(m^2\) because every
weight has this squared coordinate. Thus flatness is
impossible and we can assume \(m\ge1\).

### Finiteness by looking at every boundary place

Suppose the angular solutions contain a curve. Pass to the
complete normalization and lift through a finite coordinate
cover if needed. If only one vector letter has nonzero
order at a boundary place, invert it if necessary to make
it a pole, changing its moment sign and possibly the
chirality. Equation (3) on that row tends to
\(\tau_i^2+4\tau_i=m(m+4)\). Neither possible root has
magnitude \(9m\) or \(15m\).

If two or more vector letters have nonzero orders the leading
face is a point or a simplex. Indeed for the half-cube with
sign parity fixed, at most three letters can be free. The
free sign choices form a point, a segment, or the D3 half-spin
tetrahedron. If no letter is free and the preferred signs
are invalid, one of the least costly signs is flipped.
The possible tied flips again give a simplex. By the Levi
formula these simplex characters are complete functions
times monomials, using the actual positive label \(d\).
They have smooth zeros, since the derivative identities
\(\sum\partial_i h_d=(N+d-1)h_{d-1}\) and
\(\partial_i h_d=h_{d-1}+x_i\partial_i h_{d-1}\) would
otherwise give successive stationary zeros down to \(h_0\).
A vanishing leading value would imply a stationary zero
by \(DH=\tau H\), so every boundary face has that same
moment. As no entry has magnitude \(m\), no vector coordinate
can be fixed on the exposed face.

This leaves only the full tied simplex, where all five
letter orders have the same absolute value. Write
\(\epsilon_i=1\) for a pole and \(-1\) for a zero.
Every weight on this face pairs with \(\epsilon\) to give
\(3m\), since precisely one of the five preferred signs
was changed at each vertex. Consequently
\[
             15(\epsilon_1+\epsilon_2+\epsilon_3)
                     +9(\epsilon_4-\epsilon_5)=3 .
\]
This forces \(\epsilon_4=1,\ \epsilon_5=-1\). Thus **every**
boundary place gives a pole of \(x_4\) and none gives a
zero. A nonconstant curve has a boundary place, since some
letter varies, and a rational function on its complete
normalization has divisor of degree zero. This contradiction
establishes finiteness without a flat-moment test on the
full simplex.

### Two differentials without choosing a Weyl word

Use the quantities \(u,v,y\) of the D proof. The five
retained letters of \(u\) are constant by finiteness.
Removing the common positive label factor, the two unused
simple-root coefficients of \(\lambda\) are \(9,6\) at
\(6,7\). Hence \(\eta\cdot d\log u=0\) puts \(d\log u\)
along the vector \(r_0=6\omega_6-9\omega_7\), identifying
weights and coweights by the form. The isolated node 7
has cost one. Its degree-one lowering coefficient is
\(u^{-\alpha_7}\) times the leading face. The Hessian row
at node 7 therefore gives
\(c\,u^{-\alpha_7}\alpha_7(v)=a_7\) with the original
sign of \(c\). This uses the scalar order-one coefficient
\(-1\) from the normal test. Since \(\alpha_7(r_0)=-9\),
the contact equation \(dy\wedge d\log u=0\) would imply
dependence of \(d(y(r_0))\) and \(d(\alpha_7(v))\).

We can test independence using only norms and rationality.
Take \(\lambda_0=\omega_2+3\omega_7\) and let \(w\) be
any Weyl change of frame taking it to the projected
representative with positive \(c\) and dominant angular
labels. A simultaneous negation only changes signs in
the independence test. Put \(\gamma=w^{-1}\alpha_7\) and
\(r=w^{-1}r_0\). Then
\((\lambda_0,\gamma)=1\) and \((\lambda_0,r)=0\).
The active simple-root coefficients of the root \(\gamma\)
must be \(1,0\) since its coefficients have one sign.
Let the subscripts \(A,I\) denote the orthogonal projections
to \(\operatorname{span}(\omega_2,\omega_7)\) and the
inactive A5 space respectively. If \(b=(r,\omega_7)\),
the active Gram matrix and the resulting identities are
\[
 \begin{gathered}
 \begin{pmatrix}7/2&3/2\\3/2&3/2\end{pmatrix},
 \qquad r_A=-2b\omega_2+(8b/3)\omega_7,\\
 \|\gamma_I\|^2=3/2,\qquad \|r_I\|^2=99/2-26b^2/3,\qquad
       (\gamma_I,r_I)=-9+2b .
 \end{gathered}
\]
Proportionality of the two inactive projections would force
\(17b^2-36b+27/4=0\), whose discriminant \(837\) is not
a square. But \(b\) is rational.

At the uniform angular point of
[the leading fold](E7_ALL_BRANCH.md), §2, take centered
masses \(U_2,U_7\) in ratio \(64:-36\). On the inactive A5
the centered orbits are the three-subsets and one-subsets
up to duality. Their covariance scalars are \(3/10\) and
\(1/6\), by the variance of a sum over a uniform \(k\)-subset
in six letters of total zero. Hence both
\(C_U=(3/10)U_2+U_7/6\) and
\(C_a=(3/10)8+6/6\) are nonzero in the indicated scale.
First-order inactive variations with centered active letters
fixed preserve the radial level and the critical equation.
Indeed \(\lambda\) is purely active and the means are zero.
The first-moment derivative on these variations is \(C_U\)
times the identity up to sign. The normalized normal has
derivative \(-C_a/C_U\) times the identity there, with
active entries stationary. These formulas also follow by
differentiating the moment equation \(M_1v=\lambda\).
Thus our two differentials are nonzero multiples of
\(r_I,\gamma_I\) and are independent. The test is unchanged
by nonzero mass rescaling. As in the D proof this gives
generic independence on each relevant radial component
and hence also on a finite separable parameter extension.

This contradiction rules out the nonvertex spin case. It
uses the isolated arrival at 7. The attachment at node 6
would instead be to the other spin node, so a vector
attachment substitution there would be invalid. The
arguments address equal height only.
