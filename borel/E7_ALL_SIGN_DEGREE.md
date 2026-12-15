# The smallest nonconical packet-sign divisor in E7

## 1. Statement

Over the ordered complex Cartan take any nonempty finite list
of distinct nonzero irreducible highest weights of simply
connected E7. Use the [trace maps](E7_ALL_CLASSIFICATION.md).
For each weight consider the sign of the permutation of its
**packets**, and take the product of those quadratic characters.
Let \(D\) denote its reduced branch support on the affine Cartan
after discarding all components invariant under dilation about
zero. Degree is ordinary total degree.

**Theorem (project deduction).**
\[
                         \boxed{\deg D\ge31752.}
\]
Equality occurs exactly for the single weight \(\omega_7\).
The same proof works for distinct pairs consisting of a highest
weight and a positive scalar multiplying its map, with equality
exactly for one copy of the minuscule map at any scale.

The degree at \(\omega_7\) is the [minuscule result](EXCEPTIONAL_MINIMAL_MONODROMY.md),
with a separate [audit](EXCEPTIONAL_MINIMAL_AUDIT.md). The
adjoint branch has degree [140224](E7_BRANCH_GEOMETRY_AUDIT.md).
The new point is the uniform lower bound at other weights,
including products where different branch components might
cancel modulo two.

For each weight the [sign proof](E7_ALL_SIGNS_REVIEW.md), §6,
identifies the closure \(B_\lambda\) of the image of the
distinguished full critical prime \(K\). It is irreducible,
nonconical and Weyl stable, hence invariant under negation.
Its meridian is odd on its own packets. The first member in
the triangular sign order has its \(B_\lambda\) in \(D\).
It suffices therefore to bound the individual \(B_\lambda\).
If the first member is minuscule and equality holds, its sign
has no other nonconical divisor. Removing it would give an
empty nonconical divisor for the remaining members, impossible
for any nonempty list by the same triangular test.

## 2. Directions at infinity

Normalize roots to squared length two and set
\(a_i=(\lambda,\omega_i)\). Delete two nodes \(i,j\), retaining
a diagram each of whose components is active. Require each
deleted node either to be active or to touch the retained
diagram. Write \(a=a_i,\ b=a_j,\ h=a+b\).
This gives a lower bound of
\[
                    2h\cdot\#W[\ b\omega_i-a\omega_j\ ]
 \tag{1}
\]
on the degree, counting the orbit of a **line**.
Bounds for different orbits add. Take a maximum for the same
orbit. Here is the proof with a refinement that counts separate
angular values. It adapts the
[E6 comparison](E6_ALL_SIGN_ORBITS.md), §2, and
[its graph count](E6_ALL_SIGN_ORBITS_REVIEW.md), §5.

Use centered omitted lowering letters \(x,y\), meaning the
projected roots in the perpendicular plane, and retained log
variables \(Z\), on a finite monomial cover. The character is
\[
       x^{-a} y^{-b}\big(H(Z)+x X_i(Z)+y X_j(Z)
                                      +O((x,y)^2)\big).
\]
Here \(H\) is the character of the retained highest weight.
Both first layers are nonzero by the active condition or a path
lowering. Put \(U=X_i/H,\ V=X_j/H\) at general angles. Use the
unscaled log gradient. Its Hessian after removing the top
monomial has constant rank six near the identity angles because
the retained log covariance is nonsingular. Its kernel is the
fixed normal to the two-node plane height, evaluating to \(b,-a\)
on the two projected roots. Thus the critical equation starts
with \(b^2xU+a^2yV\) up to a unit. It gives
\[
                 y=-b^2 xU/(a^2 V)+O(x^2).
\]
These solutions belong to \(K\). The complementary product
has an orbit polytope, so its initial after stripping a monomial
depends on the retained variables only and is nonzero for
general angles. This uses [the mixed proof](E7_ALL_VERTEX.md)
or the corresponding ray and simple inputs of the classification.

Write \(Y\) for the first plane output coefficient divided by
\(a\), \(w\) for the second divided by \(bY\) minus one,
and \(T=1/Y\). The remaining output ratios tend to
\(D\log H(Z)\), while
\[
       w=\frac{h U}{a^2}x+O(x^2),\qquad
       T^2 = c\,w^{2h}\big(\mathcal L(Z)^{-1}+O(w)\big),
       \quad
       \mathcal L=H^{2-2h}X_i^{2a}X_j^{2b}
 \tag{2}
\]
with \(c\ne0\) independent of the angles. This follows by
substituting the two expansions into \(T=x^ay^b/H\) times
a unit with constant term one. The exponents in \(\mathcal L\)
are integers. The angular and \(w\) coordinates can be inverted
near general points by the covariance and nonzero first slope.
The graph with opposite \(T\) occurs because \(-1\in W\).
If \(h\) is half-integral and nonintegral the two choices are
already the conjugate Puiseux roots.

For each distinct value of \(\mathcal L\) over general retained
angular output, the top homogeneous term of a reduced equation
of \(B_\lambda\) therefore contains the indicated hyperplane
to multiplicity at least \(2h\). Indeed take general angular
outputs as parameters and work at \(w=T=0\) after dividing the
equation by the highest radial power. Weierstrass preparation
in \(T\) counts the two distinct roots of order \(h\) for
each value. The equation at \(w=0\) is not identically zero in
\(T\), since otherwise the hyperplane would be a component.
Restriction to \(T=0\) gives the stated order in \(w\).
The general angular variables fill a dense open of the
hyperplane directions. Weyl transport proves (1) with the
extra multiplier equal to the number of different values in
(2). None of this presumes one critical packet per branch value.

## 3. Reducing to the three end rays

If some label outside \(1,2\) is positive, use that pair.
From the inverse Cartan matrix
\[
        1<a_2/a_1<2,\qquad
        2(a_1+a_2)=(8,11,14,20,15,10,5)\cdot d .
\]
The orbit of the line has size 2016. Indeed the highest root
has coefficients 2 on both omitted nodes, so no extra root
annihilates the normal at this ratio. The perpendicular system
is A5 and \(-1\) halves the orbit size. The multiplier 16
already suffices. For a mixed weight on \(1,2\) alone, use
\(2,7\) instead. Here \(a_2/a_7>2\), the same orbit size
applies since the highest coefficient at 2 is two, and
\(2(a_2+a_7)=6d_1+10d_2\ge16\).

Outside pure end rays the small exceptions in the first test
give the following bounds. Strings of digits denote the sum
of those fundamental weights.

| Weight | Pairs used | Bound |
|---|---|---:|
| 3 | 12, 17, 27 | 39240 |
| 5 | 12, 17, 27 | 66780 |
| 6 | 12, 17, 27 | 40544 |
| 67 | 12, 17, 27 | 72324 |
| 17 | 13 | 32256 |

The [checker](tools/check_e7_all_sign_degree.py) moves the
normals to the dominant chamber, identifies equal projective
orbits and divides by the orders of the stabilizers there.

## 4. End powers on the long chain

For \(d\omega_1\) omit \(2,7\). For \(d\omega_7\) omit \(1,2\).
The bounds before angular multiplicity are \(1728d\) and
\(10080d\), respectively. Assume \(d\ge2\). In both cases
retain A5, oriented to put the active end first. Thus
\(H=h_d\) in six letters. Let \(e_j\) and \(h_j\) denote
elementary and complete symmetric functions, using zero for
negative indices. If the attachment is at position \(l\)
the corresponding \(X\) is the Schur function of shape
\((d,1^l)\), by subtracting the highest summand from
\(H e_l\) in the first layer. Explicitly
\[
             X(l)=\sum_{j=0}^{5-l}(-1)^j e_{l+1+j}h_{d-1-j}.
\]
The attachment positions are \(3,5\) and \(5,4\), respectively.
In homogeneous letters modulo common scale, correct \(\mathcal L\)
in (2) by \(e_6^{-4d}\) in either case, by counting total
degrees. Since \(X(5)=e_6 h_{d-1}\) and its omitted height
is \(d\), this leaves the power \(e_6^{-2d}\).

At the angular output \((d,0,\ldots,0)\) use the 32 regular
inverse germs of [the complete function calculation](E6_ALL_MINIMUM.md),
§3. Set the first letter to 1. Each subset of the other
five positions gives a germ with the outside letters zero
and the inside ones equal to a nonzero stationary root as
in that proof, taking the vertex for the empty subset.
Both \(H,h_{d-1}\) are units there. Each outside letter
is its own angular output times a unit. The other hook
\(X(3)\) or \(X(4)\) does not vanish identically on any
one such coordinate hyperplane, since the shape fits in
five letters. Thus the order of \(\mathcal L\) along an
outside output zero is \(-2d\). Along an inside output
zero its order is nonnegative. This distinguishes all 32
meromorphic germs, hence their values at general output.
Both bounds now exceed 31752. The \(d=1\) cases are the
two exact inputs above.

## 5. The short end and the spin character

For \(d\omega_2\) omit \(1,7\). The initial bound \(5292d\)
suffices for \(d\ge7\). For the remaining six labels retain D5
with \(H\) of highest weight \(dS\) where \(S\) is one spin
weight. Write \(S'\) for the other and \(V_0\) for the vector
weight. Then
\[
 \begin{split}
 X_1&=H\chi_{S'}-\chi_{dS+S'},\qquad
 X_7=H\chi_{V_0}-\chi_{dS+V_0},\\
 \mathcal L&=H^{2-7d}X_1^{4d}X_7^{3d}.
 \end{split}
\]
These are the same grade-one formulas, now at the two other
ends of D5. Use vector letters all equal to \(t^2\).
Let \(D_t=t\,d/dt\) and \(H_\perp\) be the second derivative
of \(H\) varying the first two vector letters inversely in
log coordinates. We require
\[
 D_t H=0,\qquad
 (D_t^2 H)H_\perp H X_1 X_7
      (4 X_7 D_t X_1+3X_1 D_t X_7)\ne0,\qquad t^4\ne1 .
\]
The [exact test](tools/check_e7_all_sign_degree.py) constructs
all characters in doubled vector weights by the twenty
simple Demazure operations for the longest element. It checks
these conditions modulo 1009. The axial polynomial, stripped
of monomials, has degree \(8d\), is squarefree there, and
has \(8d-4\) roots over the algebraic closure avoiding the
indicated zeros. A simple good root lifts in characteristic
zero by Hensel's lemma. This supplies an algebraic point over
\(\mathbb C\) for each label. The test checks an existence
condition on the angular system, not a specialized count of
branch values.

By permutation symmetry the full angular output there is zero,
and the axial and transverse tests give a nonsingular derivative.
The differential of \(\log\mathcal L\) in angular **output**
coordinates is a nonzero multiple of the all-ones covector.
The 16 even sign changes give different covectors, so the
corresponding local functions are distinct. This multiplies
the bound by at least 16 and finishes the proof.

## 6. Second degree and the effect of scaling

For the original question with distinct weights the second
smallest degree of the reduced nonconical sign support is
**140224**, attained only by the singleton adjoint list.
Indeed the [independent comparison](E7_ALL_SIGN_DEGREE_REVIEW.md)
puts every other distinguished branch except \(\omega_2\)
strictly above this value. At \(\omega_2\) the
[half-spin proof](E7_ALL_D6.md) and its [independent count](E7_ALL_D6_REVIEW.md)
give at least 170856. For a list containing any of these larger
weights, take the earliest such entry in the triangular order.
Its distinguished branch survives in their product by §1.
Neither of the two small signs can remove it, since even
its single irreducible degree exceeds either small degree.
The two small signs have distinct irreducible nonconical
supports, so they contribute additively on their own.
The same reasoning permits distinct positive rescalings.
In that enlarged problem the second degree is **63504**,
attained exactly by two distinct positive scales of the 56.
These degree comparisons are on the ordered Cartan, with
conical components discarded.

## Reproduction

~~~sh
python -B tools/check_e7_all_sign_degree.py
~~~

The degree is for the reduced nonconical support. The result
does not give a complete degree formula for every weight, nor
a count of the local folds over a generic point of that support.
