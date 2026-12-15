# No lines through a general point of a leading E7 branch

Let \(U\) be the grade-one root sum at any mixed E7 support.
Take a radial level \(x^\nu=\mathrm{const}\ne0\) and the map
\(W=DU\) modulo \(\lambda\), as in [the branch proof](E7_ALL_BRANCH.md).
Use one component of the nonconical branch coming from its
first critical prime \(K_0\). The [contact argument](E7_ALL_LOCAL.md)
concerns its affine image hypersurface \(\mathcal Y\) in
the six-dimensional quotient by \(\lambda\).

**Theorem (project deduction).** There is no affine line in
\(\mathcal Y\) through its general point. The claim also holds
for the closure, so a line generically in the image would
suffice for a contradiction. We use the generic uniqueness of
the critical inverse on the root slice and the reciprocal
uniform-angle point of \(K_0\), as proved in §§2–3 of the
branch proof. For the 60 supports with all components defining,
see §5 of the contact argument. Here we prove the remaining
43 supports by separating the one exceptional angular component
from the defining ones. This assertion is about the leading
branch. It makes no properness assumption on the full map.

## 1. A rational lift and its factors

A proposed line lifts rationally to the critical root slice by
the uniqueness and separability just cited. Take parameter \(t\)
with a general point at zero. The **whole** \(W\) is affine linear.
Indeed \(dU=W\cdot d\log x\) only uses the projected target
since \(x^\nu\) is constant. This differential on the parameter
line has at most simple finite poles, hence none by exactness,
and at most a double pole at infinity. Thus \(U=\ell(W)\)
is affine linear.

Use centered masses \(B_i\) as in the branch proof, all linear
in \(W\). Here and below, linear in \(W\) gives affine linear
in \(t\). On an inactive component group the parents by
identical angular attachment. For one group \(I\), put
\[
       T=\sum_{i\in I} B_i,\quad A=\sum_{i\in I} a_i,\quad
       P=\sum_{w\in\Omega} z^w,\qquad R_w=T z^w/P .
\]
The sum \(P\) is minuscule. The \(R_w\) are rational functions
of \(t\), since weight differences are in the root lattice.
We have
\[
        \sum_w R_w=T,\qquad
        L=\sum_{I,w} w R_w
\]
where \(L\) is the component's angular output. On a defining
component there is one group and these equations give affine
linear \(R_w\). On the other component we must prove the
needed control. The radial condition is constancy, after
clearing rational exponents, of
\[
 \prod_i B_i^{a_i}\,
     \prod_{\text{all groups}}
         \left(T^{-A}\prod_{w\in\Omega}R_w^{A/|\Omega|}\right).
 \tag{1}
\]
Indeed the geometric mean of the \(R_w\) is \(T/P\) up to roots
of unity. Also all original root letters can be reconstructed.
Use ratios of weights in a group for the inactive letters.
An active lowering is \(B_i\) times the product of \(R_w/T\)
at each of its attachments, with the corresponding highest
weight \(w\). Thus cancellations of a private \(T=B_i\) in
(1) also hold in reconstruction.

We use three observations on generality.

* No nonempty partial sum within a group vanishes at the
  general starting point, by evaluating at uniform angular
  letters. There each term is \(T/|\Omega|\ne0\). The analogous
  statement holds for any subset of first-layer monomials
  at a single active vertex. These homogeneous tests apply
  after restriction to the slice because scaling sweeps \(K_0\).
* The image by \(W\) is in no homogeneous hyperplane. At uniform
  angles the contrasts vary freely and the masses satisfy the
  reciprocal equation. Even with only two masses the mass
  projection is dominant. Indeed, in the notation
  \(m_{hi}=D\log P_{hi},\ C_{hi}=D^2\log P_{hi}\), the critical
  equation after removing the mass diagonal is
  \[
   \sum_i a_i^2/B_i+
   \sum_h\left(\sum_i a_i m_{hi}\right)^t
        \left(\sum_i B_i C_{hi}\right)^{-1}
        \left(\sum_i a_i m_{hi}\right)=0 .                    \tag{2}
  \]
  At a general reciprocal point every angular block is invertible.
  Varying one real angular log direction in any chosen component
  gives a nonzero second derivative by invariance and positivity
  of the individual covariances. Thus on the critical component
  the projection forgetting that component's angles is dominant.
  In particular if there is another defining component, the
  masses and the exceptional angles are jointly general before
  radial scaling.
* If the finite zeros and poles of all root letters are confined
  to at most one parameter point, the line is impossible. Then
  \(x=x_0(1+ct)^u\) with integral vector \(u\). In
  \(W=\sum_\gamma\gamma x_0^\gamma(1+ct)^{u(\gamma)}\)
  no power with any terms cancels, by the first observation on
  the active rows. Hence every \(u(\gamma)\) is zero or one.
  The slice gives \(u(\nu)=0\), and \(\nu\) is a strictly
  positive combination of the first roots, by averaging the
  angular orbits at each active vertex. Thus \(u=0\).
  In particular, it suffices to confine the finite **poles**
  of all first-layer monomials to at most one point. The
  same positivity excludes their finite zeros elsewhere,
  and the first roots span the lattice over the rationals.

The [checker](tools/check_e7_all_local_lines.py) verifies the
diagram facts used below from the three arms. For clarity the
exceptional chain of \(n-1\) nodes is denoted by its degrees
\(k\), meaning \(P=e_k\) on \(n\) letters. Reversing the chain
simultaneously replaces \(k\) by \(n-k\).

## 2. The ordinary chains

This part treats the 31 supports with exceptional degrees
\(1,2\) (possibly repeated) or a single \(2\). First every
\(R_w\) there is affine linear. At a finite pole, take the
terms of the largest pole order. In each contributing group
the leading sum must vanish by boundedness of \(T\), and the
sum of their angular gradients must vanish by boundedness of
\(L\). The same test at infinity excludes growth greater
than one. Such leading terms are faces of the angular sums.
A single elementary face is a monomial times an elementary
sum on tied letters and is smooth at every torus zero. If
both groups occur, the highest tied set must have at least
three letters. There the log gradients of \(e_1,e_2\) at
common zeros are represented by the letters and their negative
squares. They are independent, ruling out cancellation.

Write the slope of a nonzero affine linear factor for its
logarithmic derivative at \(t=0\). Suppose the exceptional
angular letters vary up to ratios. Then across its groups
the \(R_w\) have precisely two slopes \(a,b\), both occurring
in every group. Indeed choose two letters with nonconstant
ratio. For \(e_2\), pairing each with the same third letter
gives a fixed nonconstant fractional-linear ratio, hence
the same ordered pair of slopes for every such choice.
For four distinct indices use the equality of products at
the two pairings, so the remaining pair coordinates have
these slopes as well. This proves the assertion for \(n\ge4\),
including the defining group if present by taking the same
ratios. For \(n=3\), the products at complementary indices
of \(e_1,e_2\) are identical, giving the assertion directly.
Each exceptional group total \(T\) has slope different from
\(a,b\) since neither partial sum is zero at the starting point.

A nonzero slope in the numerator of (1) must also occur in the
denominator. After grouping repeated \(B_i\)'s, all negative
exponents, apart from the exceptional totals, can only occur
at a shared defining total or at a parent with at least two
private defining chains. The latter can happen here only at
the exceptional parent 4 of support 47, hence with slope
different from \(a,b\). There is at most one shared defining
chain. It is therefore necessary that one of \(a,b\) be zero
and the other equal a nonzero slope \(c\) of that shared total.

Here are all shared possibilities. The rightmost pair gives
the shared parents, the exceptional one first.

| Supports | Parents |
|---|---|
| 147, 1247 | 4,1 |
| 157, 57, 1257 | 5,7 |

Every negative slope divided by \(c\) (meaning the slope of
a negative exponent) now belongs to a fixed finite list of
functions of the exceptional angles alone. Indeed the ratios for
exceptional totals are just partial weight sums divided by
the whole sum. Thus any uncanceled \(B_i\) has normalized slope
from that list or zero. In 1257 the repeated group is \(2,5\).
Its two individual masses have positive exponents, and both
their normalized slopes must agree with that of their sum.
This follows by equating derivatives of the sum and using
independence of the masses over the exceptional angles by (2).
In every row the first shared parent therefore has normalized
slope different from one, since it has the slope of its
exceptional total. The other shared parent has uncanceled
positive exponent in (1). The shared total cannot have
normalized slope one by the same independence. The test of
independence here is homogeneous, hence valid on our slice.

It remains that the exceptional angular ratios are constant.
Then their factors cancel in (1) up to constants. Among the
remaining affine linear factors at most one denominator
survives after grouping. It comes either from the one shared
chain or the lone parent with two private chains. By (1)
all finite zeros of the remaining factors must occur there.
Reconstruction and the third observation of §1 give a
contradiction.

## 3. The other chains

These are the eight supports below. The table uses an orientation
with degrees \(1,3\) on the exceptional chain. Let \(a,b\)
be the sums of the parent heights at these two degrees,
respectively. In 127 there is also degree four at parent 1.

| \(n\) | Supports | Parents at 1 and 3 | Other factor |
|---|---|---|---|
| 4 | 237, 1237 | \(23,\ 7\) | private pair at 3 or mass 1 |
| 4 | 126, 1267 | \(1,\ 6\) | degree two and private pair at 6 or mass 7 |
| 5 | 37, 137 | \(7,\ 3\) | private pair at 3 or mass 1 |
| 5 | 127 | \(7,\ 2\) | degree four |
| 6 | 27 | \(7,\ 2\) | none |

In the first row the orientation takes the two coincident
parents at the defining end. In every case (1) has at most
one negative factor after cancellation. When there is no
finite pole of the exceptional \(R_w\), all their finite
zeros and the finite zeros of other uncanceled factors are
confined to that denominator by (1). Reconstruction then
gives the contradiction of §1. This does not need a degree
bound at infinity.

Consider a finite pole and take the largest pole order \(k\)
among the exceptional \(R_w\). A single group at that order
is impossible by smoothness of elementary faces. For degrees
\(1,3\), the largest letter order must be tied on a set of
size \(m\ge4\). With fewer letters the third-degree face
is either a monomial or its gradient at a zero is supported
on a separate tie. On the tied set the gradient relation
between \(e_1,e_3\) gives
\(z_j(e_2+z_j^2)\) proportional to \(z_j\), so the leading
letters there are balanced opposite signs after scaling.
Thus \(m=4\) or 6.

At 126 and 1267 the additional degree two cannot participate
at maximal pole order. A single pair with it was excluded in
§2, allowing reversal. For all three groups to participate the
outer pair would have to be tied across all four letters,
since otherwise their derivatives use disjoint ties and the
middle derivative only one. But on the full tie all three
vanishing elementary functions would force four distinct letters
by their root polynomial. Their elementary gradients are then
independent by the Vandermonde determinant. At the balanced
outer critical signs \(e_2\ne0\), so the extra monomials
stay bounded.

At 127 the extra degree four cannot participate at maximal
pole order. At a proper angular face, the reciprocal sum
uses a separate bottom tie from \(e_1\), and its pairing
with \(e_3\) is the \(1,2\) test after reversal. In the
three-group case a nonzero derivative on one of two disjoint
ties cannot cancel if the third face only involves the other
tie. At full angular tie the common zeros require power sums
\(p_1=p_2=p_{-1}=0\). A nontrivial gradient relation involving
the reciprocal sum makes the five letters roots of a polynomial
of degree at most three with nonzero constant term. One or
two distinct values cannot have both \(p_1=p_2=0\). For
three distinct values, their monic cubic, divided by a letter
and summed with multiplicities, has zero linear coefficient.
Thus the **unweighted** reciprocal sum vanishes too. Subtract
multiples of it from the weighted one for multiplicities
\(3,1,1\) or \(2,2,1\) to obtain a contradiction. If only
two of the groups occur at full tie, the cases involving the
reciprocal sum reduce to the \(1,2\) test or the impossibility
of balanced signs on five letters.

Here is the order test at this pole. A local rescaling of the
letters absorbs the ratio of the two group prefactors by a
square root. Thus the group sums are \(R e_1(z),R e_3(z)\)
with \(\operatorname{ord}R=-k\), the top letters units and
the other letters of positive orders \(e_j\), all integral
by the root ratios. Let \(E=\sum e_j\). In \(P=e_1+e_3\)
the top critical equation gives \(1+e_2+z_j^2=0\) at each
top letter. At a bottom index the derivative of \(P\) is
therefore a unit. The incidence sums \(L_j\) of terms
containing that index, including the extra group if present,
are affine since they equal angular coordinates plus known
mass terms. The extra group, when present, has a unique
highest monomial on the four top letters and is bounded.
Hence \(e_j\ge k\).

The ordinary Hessian of \(P\) on the top letters is invertible.
It has zero diagonal and off-diagonal \(-z_j-z_l\) at the
critical signs, giving two constant off-diagonal blocks of
sizes at least two. Thus the top displacements are of order
at least \(k\) by the angular rows. Taylor expansion gives
\[
     T_1+T_3-\sum_{\rm bottom} L_j=O((t-t_*)^k).
\]
Indeed the order-one terms of \(P\) in the bottom letters
are subtracted, all remaining terms before multiplication by
\(R\) have order at least \(2k\), and the extra degree-four
terms involving a bottom letter have order at least \(k\).
The left side is a nontrivial linear form in \(W\), so
\(k=1\) by §1. This includes an empty bottom set.

The mean orders of the two groups are now
\(-1+E/n,-1+3E/n\). For \(n=4\) they are both \(-1\).
At 126 and 1267 the extra degree-two mass contributes at
most \(a_2\). The private pair at 6 adds at most \(a_6/2\)
or the additional active node contributes at most \(a_7\).
Both totals are strictly below \(a_1+a_6\) by the inverse
Cartan matrix. At 237 and 1237 the duplicated group contributes
an extra
\(a_2 b_2+a_3 b_3-a b_T\) in (1), with \(b_i,b_T\)
the zero orders of \(B_i,T_1\), in \(\{0,1\}\).
For 237 include the private pair at 3, replacing \(a_3 b_3\)
by at most \(a_3\). The extra is at most \(a<a+b\).
For 1237 add at most \(a_1\) and note that both \(b_i\)
equal to one forces \(b_T=1\). Thus the extra is at most
\(\max(a_2,a_3)+a_1<a+b\), again impossible.

For \(n=5,6\) the necessary equation is
\[
          (n-E)a+(n-3E)b=n\Delta .
\]
In 27, \(\Delta=0\), \(0<a/b<1\), so \(2<E<3\).
In 37, the private pair contributes
\(\Delta\in\{-b,0,b/2\}\) since its two affine terms sum
to \(B_3\). Here \(1/3<a/b<3/4\), and none of
\(E=1,2,3,4\) works, with larger \(E\) still worse.
In 137 and 127, \(\Delta=0\) or \(a_1\) from the extra
mass or the degree-four group with its unique top monomial.
In both cases \(0<3a-b<5a_1\) and \(2a-4b<0\) by the
inverse Cartan matrix. This leaves only \(E=1,\Delta=a_1\).
For 137 also \(4a+2b>5a_1\). For 127 all possible finite
poles are therefore at the zero of \(B_1\). Here all parents
have just one attachment, so the exceptional terms are the
first-layer monomials themselves. The third observation of
§1 finishes the proof for chains.

## 4. The D components

The four cases are 16 and 167 with D4 vector and half-spin
(using triality), 17 with D5 vector and half-spin, and 67
with D5 half-spin alone. On D4 let the vector be at 1 and
the spin at 6. On D5 at 17 the vector is at 7 and the
spin at 1. For 67 the spin is at 6 and 7 is independent.
At 16 remember the private defining pair on 7 attached to 6.

Take a finite parameter point. Use vector letters \(z_i\)
and let \(p_j\) be the mean of the orders of \(R_w\) at
parent \(j\) on this component. This is the order of its
centered multiplier \(T/P\). Write \(a,b\) for the vector
and spin parent heights when both occur. On D4 all \(p_j\)
are half-integral. Indeed the vector and spin weights are
of order two modulo the root lattice, whose letters are
rational functions.

Recall how a face of the two sets of weights can have a
stationary zero, allowing both groups to contribute at the
same worst order. A proper vector face is a simplex at the
largest absolute vector-letter orders. If there are zero
orders, the spin face restricts to half-spin on those free
indices, a simplex up to three free signs. At a zero the
derivative is supported there, disjoint from the vector
face derivative. With no zero order the spin face is a
single term, or a simplex of single flips at the least
absolute orders, to enforce parity. Cancellation with a
vector derivative can therefore occur only if all absolute
orders agree. The two exposed simplices then give opposite
coordinate ratios, hence require balanced signs, impossible
in dimension five. The only proper spin face left that can
be singular alone is D5 with just one nonzero vector order.
At full angular tie a D4 vector singular zero is a balanced
set of signs. The other spin character vanishes with all
first derivatives there, by its expression as half the sum
or difference of the two products of
\(z_i^{1/2}\pm z_i^{-1/2}\). This applies with roles
reversed by triality. The full D5 vector has no singular
zero since five signs cannot balance.

### D5

At 17, (1) gives \(a p_{\rm vec}+b p_{\rm spin}=0\)
with \(a/b>1/2\). At 67 it gives
\(a_6p_{\rm spin}+a_7\operatorname{ord} B_7=0\)
with \(1/2<a_7/a_6<3/4\). With all vector-letter orders
zero, a pole can only be in the spin terms by these
equalities and the vector test. At 17 that requires
\(B_7=0\), and at 67 it is impossible by integrality
of the spin term orders in a full tie.

For a nontrivial angular order, the only possibility from
the face test is a pole in the spin terms with one divergent
vector direction of absolute order \(e>0\). This \(e\) is
integral by the root ratios with the other four letters.
The spin sum is a multiplier of order \(-k<0\) times
\(f+q h\), with \(q\) of order \(e\) and \(f,h\) the two
D4 spin characters. At 17 all vector terms are bounded by
the unique highest term. The top stationary zero of \(f\)
has invertible Hessian and \(h\) has vanishing value and
derivatives there by triality. Thus the four free angular
rows force displacements of order at least \(k\), by the
implicit theorem with \(q\) as parameter. The spin sum
has order at least \(k\), so \(k=1\) and its mass vanishes.
Now \(p_{\rm spin}=-1+e/2\). At 17 we have
\(p_{\rm vec}\ge e\), contradicting \(a/b>1/2\).
At 67 every finite pole is therefore at the zero of \(B_6\).
In either case all first-layer monomial poles are confined
to a single point, enough by §1.

### D4

Write the radial equality as
\[
           a p_{\rm vec}+b p_{\rm spin}+\Delta=0,\qquad
           1/2<a/b<1.
\]
At 16, \(\Delta\in\{-b,0,b/2\}\) comes from the private
pair. At 167 it is zero or \(a_7\), with \(2a_7<a+b\).

At full tie, a pole in both groups is impossible by
integrality and this equality. A pole in just one requires
a stationary zero, thus also a zero of order at least two
in the other character by the product formula above.
Its centered multiplier must then have negative order since
the mass is affine, again impossible.

For a pole with nontrivial angular orders, all absolute
orders must agree at \(e>0\) and both groups have a common
worst pole order \(k>0\). Thus \(p_{\rm vec}=p_{\rm spin}=e-k\).
None of the possible nonzero \(\Delta/(a+b)\) is half-integral,
so \(e=k\). The lower terms in each group have positive
order \(k\). Write \(X_j,Y_j\) for corresponding top terms
of the two opposite simplices. After choosing the signs
of the vector letters they are proportional within each
list to \(z_j\) and \(1/z_j\) respectively. Their products
\(X_jY_j=C\) are independent of \(j\). The angular rows
and bounded totals give \(X_j-Y_j=O(1)\). Hence
\[
       X_j+Y_j=2\sigma_j\sqrt C+O((t-t_*)^k),
                        \qquad \sigma_j=\pm1.
\]
The signs balance since the totals are bounded. Therefore
\(B_1+B_6=0\) at every such point.

For 167 this suffices. At 16 we must also check a finite
point with all D4 terms bounded. A pole of a full monomial
could only come from division by \(B_6\) in combining
the private pair with the spin terms. If so, the two
private terms are units there and \(\Delta=-b\).
With nontrivial angular order both \(p_j\) are positive
half-integers by boundedness and spanning. Their smallest
pair gives \(a p_{\rm vec}+b p_{\rm spin}<b\), and any
increase gives strictly more than \(b\). With trivial angular
order the \(p_j\) are nonnegative integers, forcing
\(p_{\rm vec}=0,\ p_{\rm spin}=1\). Every spin term then
cancels the division by \(B_6\). Thus the only possible
finite pole is the zero of \(B_1+B_6\), and §1 applies.

This completes the no-line theorem for mixed supports.

## Checks and use

```sh
python -B tools/check_e7_all_local_lines.py
```

The checks recover the attachment families and extra chains,
verify the height inequalities on the entire label cones, and
test the balanced-sign Hessians and D-face shapes independently.
The valuation and reconstruction arguments above are separate
geometric steps. The theorem removes the defining-component
restriction from the line obstruction in §4 of the contact
argument. It does not turn affine containment alone into a
line or treat all fractional orders.
