# Equal-height competitors on D faces in E7

**Theorem (project deduction).** For the selected moving fold
on every mixed support in E7, a competing critical inverse
at the same exposed height cannot have an active D component
on its exposed face including the spin case in §§3–4. The proof uses the **entire** angular
log Hessian, including when angular letters coincide. It does
not treat greater exposed height. The group classification
uses none of the exclusions here.

## 1. Projecting the Weyl orbit before testing the character

Use [the contact proof](E7_ALL_LOCAL.md), §§4,8–11.
Work in the competitor's dominant frame. Let \(S\) be the
positive support of \(\lambda\), let \(C\) be the zero-cost
nodes of its cocharacter \(p\) and put
\[
       a_i=(\lambda,\omega_i),\qquad
       H=\sum_{i\in S} a_i=\lambda(p)>0 .
\]
The leading target is a Weyl conjugate \(\eta\) of \(\lambda\).
The tangent case and elementary chain cases have been excluded
there. In the nontangent case the top face has nonzero value
\(c=\eta(p)/H\), log gradient \(\eta/c\), and zero log
Hessian. We may assume \(c>0\) by negating \(\eta\) for
the projection calculation (\(-1\in W\)); this preserves
the quotient \(\eta/c\). Necessarily \(c\le1\) by dominance.
The zero-cost Levi changes only the retained root components
of the highest exponent, so
\[
          (\eta,\omega_i)=c\,a_i \quad(i\notin C).             \tag{1}
\]
The angular log moment has Dynkin entries \(\eta_j/c\)
on \(C\). Move \(\eta\) to be \(C\)-dominant.

For \(c=1\), equality in the exposing direction means
\(\eta\) is in \(W_C\lambda\), and hence the angular moment
is a vertex. We emphasize that the argument below excludes
a vertex by using the actual character. Over a complex torus
the moment alone need not lie inside its weight polytope.

The [integer check](tools/check_e7_all_local_d.py) first
uses the path capacity test of §9 of the contact proof.
The requirement of an active branching diagram leaves
exactly the following \((S,C)\), with simple nodes denoted
by concatenation:
\[
    (26,2345),(27,2345),(37,2345),(57,2345),(127,2345),
    (17,12345),(27,12345).
\]
Here every retained node belongs to one active component.
All D4 characters are multiples of one outer label, thus
vector multiples by triality. In D5 the two characters are
respectively a vector multiple and a spin multiple.

For \(0<c<1\) equation (1) leaves only two patterns, displayed
up to a positive multiple \(d\). Write \(\tau\) for the angular
moment in Dynkin coordinates on \(12345\).

| \(S\) | Nonzero labels in increasing order | \(c\) | \(\tau/d\) |
|---|---|---:|---|
| 17 | \(d,2d\) | \(1/2\) | \(0,2,0,0,4\) |
| 27 | \(d,3d\) | \(1/3\) | \(0,0,0,3,9\) |

Here is the exact reduction for arbitrary labels. Enumerate
the orbit of the **tuple** of fundamental weights on \(S\),
as Dynkin columns \(W_0\). Starting with the dominant tuple
one can reflect at positive row sum: this is orbit traversal
on the sum using increasing minimal coset length. Its
stabilizer fixes all summands individually, so that a row
sum has the sign of the corresponding pairing for every
positive choice of labels, by the root sign property.
With \(A=2\,\mathrm{Cartan}^{-1}\), put
\[
               B=(A W_0)_{C^c},\qquad R=A_{C^c,S}.
\]
For the positive label vector \(u\), solve
\((B-cR)u=0\). Require each row of \(B\) and \(R-B\)
to have a positive coefficient. The equality of each pair
of output ratios either vanishes identically or has
coefficients of both signs when cross-multiplied. These
are filters only. For every survivor there is a nonzero
maximal minor as a polynomial in \(c\). Take its rational
roots in \((0,1)\), since (1) makes \(c\) rational, and
check the simultaneous nullspace of **all** rows at each
one. Each nonempty positive solution has nullity one.
An exploratory pairwise test also suggested \(37\) with
equal labels and \(c=1/2\). The outside vectors there are
\((4,6,5)\) and \((8,12,7)\), which fail proportionality.
The full nullspace check removes it.

## 2. A vector-multiple obstruction in every D rank

For \(D_n\), \(n\ge4\), let \(H_d\) be the character of
\(d\omega_{\rm vec}\), \(d>0\). Use vector torus letters
\(x_i\), \(y_i=x_i+x_i^{-1}\), \(v_i=x_i-x_i^{-1}\).
The harmonic symmetric tensor decomposition gives
\[
     \sum_{d\ge0} H_d t^d=(1-t^2)
               \prod_i(1-y_it+t^2)^{-1}.                       \tag{2}
\]
Assume \(H_d\ne0\), write \(u_i=\partial_{y_i}H_d/H_d\)
and \(\tau_i=v_i u_i\). Derivatives below use individual
\(y_i\) even when their values coincide. From the generating
series, for \(i\ne j\),
\[
  (y_i-y_j)H_{ij}=H_i-H_j,\qquad
             H_{ii}=2H_{ij}\ \text{if }y_i=y_j .
\]
Here subscripts on \(H=H_d\) denote ordinary partial
derivatives. Zero log Hessian says
\[
 v_iv_j(H_{ij}/H-u_i u_j)=0,\qquad
                 (y_i^2-4)(H_{ii}/H-u_i^2)+y_i u_i=0.         \tag{3}
\]
In particular \(u_i=0\) when \(y_i=\pm2\). For the remaining
letters the \(u_i\) are all nonzero if the moment is nonzero:
one zero forces every other one to vanish by the mixed
equation. For those remaining letters
\[
                         y_i+1/u_i=A_0                         \tag{4}
\]
is constant.

### Vertex moments

Move the putative vertex moment to \((d,0,\ldots,0)\).
Thus \(y_j=\pm2\) for \(j>1\), while \(x_1\ne\pm1\).
Let \(b_+,b_-\) count these two signs. Use the radial
Casimir identity from the Weyl character formula,
\[
 \frac{\Delta H}{H}
  +\sum_{\alpha>0}\frac{x^\alpha+1}{x^\alpha-1}
                (\alpha,\tau)
           =\|\lambda+\rho\|^2-\|\rho\|^2 ,
\]
where \(\Delta\) is the Euclidean log Laplacian. This follows
by differentiating the product of \(H\) with the alternating
Weyl denominator and subtracting the denominator eigenvalue.
On any root wall the corresponding summand is interpreted
by regular continuation. Its numerator \((\alpha,\tau)\)
vanishes there by symmetry, and its quotient is zero at
the point under consideration by flatness of the log Hessian.
In fact the normal derivative of that numerator is zero
and the denominator has simple zero. This also works on
intersections of walls by divisibility for each summand.

The first term is \(d^2\). Only \(e_1\pm e_j\) contribute
to the sum. Since \(\rho_1=n-1\), we obtain
\[
              \frac{b_+}{x_1-1}-\frac{b_-}{x_1+1}=0 .
\]
Thus both counts are positive and they are unequal.
For \(c_0=2\) or \(-2\), use any \(j>1\) with
\(y_j=c_0\). From (2),
\[
 H(y_1,y_2,\ldots)-H(c_0,y_2,\ldots)
                      =(y_1-c_0)H_j(y_1,y_2,\ldots)=0.
\]
But the difference between the two substituted values is
\[
         4[t^{d-1}]
         \frac{(1-t)^{-2b_+}(1+t)^{-2b_-}}{1-t^2}\ne0 .
\]
Indeed replacing \(t\) by \(-t\) if necessary leaves
a positive power of \((1-t)^{-1}\) after matching the
two signs. All coefficients are then positive. This
contradiction excludes the vertex.

### A repeated large moment

More generally suppose all \(\tau_i\) are real with
\(|\tau_i|\ge1\), and the maximum magnitude \(M>1\)
occurs at least three times. By (4),
\[
                  \tau_i^2(A_0-y_i)^2=y_i^2-4 .
\]
Two of the maximal letters must have equal \(y\) by
the quadratic equation. By (3) at this pair,
\(u=-y/(y^2-4)\), so \(A_0=4/y\) and
\(M^2=y^2/(y^2-4)\). Hence \(A_0\) is real with
\(0<|A_0|<2\). The discriminant of the equation for
each \(y_i\) is \(4(4+\tau_i^2(A_0^2-4))\ge0\);
at magnitude one it is a real linear equation.
Every \(y_i\) is real of absolute value greater than two,
and \(2A_0 y_i\ge A_0^2+4\). Thus all \(x_i\) are real
of one sign. The character weights have one parity of
total exponent, so after normalization their evaluations
give strictly positive masses. Their covariance is positive
definite since the weight differences span. This contradicts
flatness. In D5 the first nonvertex row of the table has
orthonormal moment coordinates of magnitudes \(3d\) four
times and \(d\) once. This settles every vector row.

## 3. Spin handoff and scope

For \(S=27,\ C=12345\), node 7 is active and isolated from
\(C\), so its cost is one by §9 of the contact proof.
Consequently the other positive cost is \(p_6=a_2/a_6\le1\).
Equality would give a gap of one, already excluded by §§4–7
there. Thus \(0<p_6<1\). By the
[first-arrival argument](E7_ALL_RECTANGLE.md), §4, the
first layer at 6 has a stationary zero. It attaches to
the other spin node 5 of D5. Equivalently the grade-one
Levi factor is
\[
             H\,\chi_{\omega_5}
                    -\chi_{d\omega_2+\omega_5}.
\]
Here \(H=\chi_{d\omega_2}\) on the retained diagram.
This is an opposite-spin attachment. The vector attachment
test alone would not cover it. For the vertex moment see
the [spin calculation](E7_ALL_LOCAL_SPIN.md) and the
[independent review](E7_ALL_LOCAL_D_REVIEW.md). For the
remaining nonvertex moment the next argument uses the
isolated arrival at 7, without testing the shift at 6.

## 4. Testing a moving normal against an isolated arrival

### The angular limit cannot move

For the last row of the table take orthonormal D5 coordinates
with the active spin highest weight \(m(1,1,1,1,1)\),
\(m=d/2\). The log moment at the flat point would be
\[
                     \tau=m(15,15,15,9,-9) .
\]
The entry at 4 is the exterior cube node and the entry
at 5 is the other spin. We claim that the possible angular
letters are finite. For \(d=1\) every weight coordinate
has square \(m^2\), so a zero diagonal log Hessian would
already imply \(\tau_i^2=m^2\). Hence take \(m\ge1\).

If there were a curve of solutions take a nonconstant
divisorial order on its normalization with some vector letter
having a zero or pole. We can lift through the finite torus
isogeny. For a nonzero order the leading face of the
character of \(dS\) is the face of the scaled half-cube.
If at least two coordinates have nonzero order it is either a
vertex or, up to a monomial and a torus coordinate change, a
complete function \(h_d\). Indeed with one to three
zero-order coordinates the free signs have prescribed parity,
giving a point, an A1 string, or the D3 spin module, an A3
end. With none zero, either all preferred signs occur or
one flips one of the tied least costly signs. The latter
face is the simplex of an end weight on the tied positions.
These descriptions give the full face character by the
retained Levi formula, with unchanged positive label \(d\).

Every such face has smooth zeros on its torus. For complete
functions use \(\sum_i\partial_i h_d=(N+d-1)h_{d-1}\)
and \(\partial_i h_d=h_{d-1}+x_i\partial_i h_{d-1}\)
to descend a hypothetical stationary zero to \(h_0=1\).
Thus the leading character value cannot vanish: the equation
\(D H=\tau H\) would make all its derivatives zero too.
Then the leading face must have the same moment and flat log
Hessian, by taking initials also in \(D^2 H=\tau\tau^t H\).
A fixed coordinate on this face is impossible since none
of the moment entries equals \(\pm m\). The only remaining
possibility is the full five-letter simplex, excluded by
[the real complete-function test](E7_ALL_LOCAL.md), §10.

If just one coordinate has nonzero order, invert it if
necessary to give a pole in \(x_i\), changing the sign of
\(\tau_i\) with it. Use the diagonal vector-Casimir relation
of the spin calculation. The eigenvalues of the coupling
on the tensor with the vector module are \(m,-m-4\).
The diagonal equation in letter \(i\) reads
\[
 \tau_i^2+4\tau_i+
 \sum_{j\ne i}\left(
   \frac{\tau_i-\tau_j}{x_i/x_j-1}
       +\frac{\tau_i+\tau_j}{x_ix_j-1}\right)=m(m+4).
\]
Here neither denominator involving \(i\) vanishes identically
on the curve and the squared Cartan term uses flatness.
The sum tends to zero. But neither root \(m,-m-4\) has
magnitude \(9m\) or \(15m\) for \(m\ge1\).
This proves the finiteness assertion.

### A two-function obstruction on the actual leading branch

Return to the parameter variety of §4 of the contact proof,
keeping the original sign of \(c\), and write \(u\) for
the leading torus unit. The five angular letters are now
constant. The first identity \(\eta\cdot d\log u=0\)
implies that \(d\log u\) takes values on the line generated
by
\[
                        \gamma=6\omega_6^\vee-9\omega_7^\vee ,
\]
since \(a_6=9d,\ a_7=6d\). Write \(v\) for the normalized
leading normal in this frame, and \(y\) for the order-one
target modulo \(\eta\), as there. Put \(x_7=u^{-\alpha_7}\).
The coefficient comparison in the isolated row of cost
one gives
\[
                         c x_7\alpha_7(v)=a_7 .                \tag{5}
\]
Indeed in the character every lowering using 7 at this
order is exactly \(x_7\) times the leading face in unit
coordinates. Apply the lowering derivative to the scalar
\(t^{-\lambda}D_{v_\epsilon}\chi\). The result is \(a_7\)
times the scalar since the full Hessian kills \(v_\epsilon\).
Removing the common monomial and scaling by \(\epsilon^H\),
its order-one coefficient on the left is
\(-x_7\alpha_7(v)c\), since \(\eta(v)=0\); on the right
it is \(-a_7\) by equation (1) of the contact proof.
This proves (5). Now
\(dy\wedge d\log u=0\) with the pairing understood, by
exterior differentiation of equation (4) there.
Since \(\alpha_7(\gamma)\ne0\), we must have
\[
                   d(\gamma\cdot y)\wedge d(\alpha_7(v))=0.   \tag{6}
\]
This also follows if all letters are constant.

In fact the two functions in (6) are independent. Here
are exact data for testing this without constructing any
competing field. Divide \(\lambda\) by \(d\), so that its
simple-root column is \(l=(5,8,10,15,12,9,6)^t\).
In Dynkin coordinates a Weyl transformation \(w\) takes
\((0,1,0,0,0,0,3)^t\) to \((0,0,0,1,3,-5,1)^t\),
the vector from (1) and the last row. In the original
frame the two tested directions are
\[
 \begin{split}
 a=w^t e_7&=(1,1,2,2,1,0,0)^t,\\
 b=w^{-1}(6e_6-9e_7)&=(0,-3,-3,0,0,6,0)^t.
 \end{split}
\]
The first pairs with a normal in Dynkin coordinates, the
second with a target in simple-root coordinates. Other
choices differ by the original inactive Weyl group,
which preserves the first layer, or by a simultaneous sign.
The factor \(d\) only changes a normal scale and the
chosen radial levels.

In the notation of [the first-layer proof](E7_ALL_BRANCH.md),
§§1–2, use angular identity and masses \(64,-36\).
In simple-root coordinates take the 26 roots \(r\) with
\(r_2+r_7=1\), weights \(t_r=64/20\) or \(-36/6\)
according to the active node. Set
\[
 J=\sum_r t_r rr^t,\quad Z=J^{-1}l,\quad
 V=-J^{-1}\sum_r t_r(r^t Z)rr^t .
\]
Here \(Z=(0,1/8,0,0,0,0,-1/6)^t\);
\(J,V\) are the derivatives of the unprojected first
moment and normalized normal in log lowering coordinates.
The radial and critical constraints have differentials
\(l^t,l^tV\). The two functions have differentials
\(a^tV,b^tJ\) up to signs and nonzero constants. The
[rank check](tools/check_e7_all_local_two_functions.py)
gives rank four for these four rows. The test takes place
at the ordinary reciprocal fold. Common mass rescaling
takes it to each required radial value without changing
the rank. More intrinsically rank four is a nonempty open
condition on the irreducible first critical prime and is
stable under common mass rescaling. It therefore holds
generically on every radial component by the scaling
argument of the first-layer proof. Nonzero differentials
remain independent under the finite separable parameter
extension used for a competitor. This contradicts (6),
excluding the last nonvertex moment.

The same test has a wider use. Whenever the leading
angular coordinates are constant and two positive costs
remain, one of them an isolated active letter of cost one,
the same paired exterior differential must vanish with the
corresponding two-coordinate direction and isolated root.
The nonvanishing check here is for the specified E7 data.
