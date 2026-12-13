# Independent permutation signs for all F4 irreducibles

**Subsequent result, 11 December 2026.** The
[complete proof and audits](F4_CLASSIFICATION_SESSION.md)
give full symmetric inverse groups on all 15 supports in F4,
without exceptions, and their independent joint actions.
The historical bounds below are superseded.

## Theorem

Let \(G\) be complex F4. Use any finite list of distinct nonzero
irreducible highest weights. For each take the Springer–Cayley map
to the same Lie algebra. **All their permutation signs are
independent** on the ordered Cartan. The conclusion holds also if
the character potentials are independently rescaled by positive
constants. One may even repeat a weight with distinct such scales.

Consequently on any such list of individual full symmetric groups
the simultaneous group is their direct product, also over the simultaneous quotient and Lie algebra.
In particular this applies

* without exceptions for all weights with **both middle labels positive**
  together with the four fundamental rays, by the
  [one-missing-end theorem](WALL_F4_ONE_END.md) and the individual
  inputs of the [earlier joint theorem](WALL_F4_JOINT.md),
* throughout F4 outside **one finite set of weights**, regardless
  of relative size or support.

For the latter assertion individual symmetry follows from the
[three-label theorem](WALL_F4_THREE.md). The sign statement has
**no exceptions**. It alone
does not settle the remaining individual groups.

This is a project deduction from [Kostant and Michor](https://arxiv.org/abs/math/0109066),
[Rogers's weight formula](https://arxiv.org/abs/1701.01538), ordinary
highest weight and Weyl character theory, and the earlier project
arguments linked here. The proof compares local image graphs of
the **actual** normalized character gradients. The signs need
no uniqueness assertion about the nonconical branch in mixed
representations. The edge calculation allows complex Puiseux
competitors.

## 1. Order of comparison

Use the coordinates, sign specialization and plane fold tests of
§§1–4 of [the earlier joint proof](WALL_F4_JOINT.md), referring
also to [the strict signed plane proof](F4_JOINT_BRANCH.md).
For a weight \((a,b,h,k)\) we have
\(a\ge b+h+k,\ b\ge h\ge k\ge0\).
Write \(P\) for its character with the chosen positive scale, so
the map on the torus in these common coordinates is \(DP\). We
work with the fixed plane of the independent sign changes in the
last two coordinates. Its chart variables are \(z,w\) as before.
An end weight \(d\omega_1\) or \(d\omega_4\) has a square projection.
**Every other nonzero weight** has an octagonal projection, with
\(a>b>0\). Set
\[
   A=2d\quad\text{on ends},\qquad
   A=3a+b=d_1+d_2,\quad (d_1,d_2)=(2a,a+b)
                        \quad\text{on octagons}.
\]
Use decreasing \(A\). Put ends first in a tie, with node 1 before 4.
For multiple scales of one weight put larger scales first.

For each entry except copies of \(\omega_4\) choose a plane fold as below.
Write \(\epsilon\) for the parameter of this family of ordinary
ambient folds. Its target \(T\) has pole order \(A\), with both
projective target and projective normal \(v\) leaving their limiting
lines at order exactly one. In particular the branch is nonconical.
As in §1 of the earlier joint proof, odd sign of **any** candidate
map on this branch supplies a Puiseux point of its fixed plane with
\[
                       DP=T,\qquad D^2P\,v=0 .                    \tag{1}
\]
If this is an ordinary fold, its whole graph germ agrees with the
selected one. The same test applies against the remaining sections
of the chosen map if its own sign were even. We use the comparison
only for candidates of smaller or equal \(A\). We may put their
plane valuations in a chamber by signed permutation, transporting
the target and normal too. These arguments use the full ambient
branch with independent perturbations of three outputs. Counting
only degeneracies of a map on the fixed plane would not give this
sign test.

We will compare **curvature of the graph** as follows. Fix one of
the two tail output directions \(e\). Vary this output alone to
first order, holding one independent plane output fixed and the
other tail output fixed, solving for the remaining plane output by
the branch graph. The first derivative is indeed \(e\), by plane
conormality. For the resulting curve \(T(s)\) in the graph define
\[
            {\mathcal B}=T_*\, v\cdot T''(0),
\]
where \(T_*\) is a plane component with the full pole, and normalize
the plane conormal so that it is bounded and nonzero at the limit.
Order comparisons are independent of these two choices. At either
ordinary fold with a nonsingular scalar tail Hessian \(H_{\rm tail}\)
(in orthonormal coordinates), we have, for a unit tail direction,
\[
               {\mathcal B}= T_*\, D_v H_{\rm tail}/H_{\rm tail}^2.
                                                                    \tag{2}
\]
Here \(D_v\) differentiates the scalar entry in log coordinates
holding the vector fixed. Indeed the lifted curve on the critical
divisor has derivative purely in the tail by sign symmetry and
unique lifting. The plane and tail Hessian blocks separate. Twice
differentiating the gradient and pairing with \(v\) kills the
term from its second source derivative. This proves (2). The derivative in the tail is forced even though
one could add a kernel vector in solving the first-order map equation
alone. Negating both tails fixes the fold point and acts by negation
on that first output variation, so the unique lift **on the critical
divisor** has zero plane derivative. Tail
symmetry here includes signed permutations, so a fixed orthogonal
change of tail axes or common change of length only changes the
unit convention.

## 2. The selected folds

**Ends.** Take exactly the folds of §4 of the earlier joint proof.
For node 1 the limiting target is diagonal. In (2) the tail entry
and its kernel derivative are both of order \(-A+1\). Indeed at
\(z=i\) the first tail term in the centered C3 frame is
\(2(2X_1+1)\), with both value and angular derivative nonzero.
For node 4, \(d\ge2\), the limiting target is axial. The tail entry
has order \(-A+2\) by that proof. Its kernel derivative has order
\(-A+1\), since before the first cancellation the scaled leading
tail entry is \(b_1=w^{1/2}+w^{-1/2}\), with nonzero derivative.
In both computations the kernel direction tends to the angular
direction with radial correction of order one, which does not
affect the first nonzero derivative term. Thus
\[
       \operatorname{ord}_\epsilon{\mathcal B}=
         -1\quad\text{on node 1},\qquad -3\quad\text{on node 4}.
                                                                    \tag{3}
\]
Each end map has one nonconical branch with odd sign by the
determinant and parity arguments cited in the earlier joint proof.
For equal end weights at different scales these branches differ.
Their compact peaks scale differently. At the larger peak of the
earlier entry, the compact odd specialization of §5 there excludes
a later map whose compact maximum is strictly smaller. Use that
compact branch for \(\omega_4\), which comes last
except for possible other scales of the same weight.

**Octagons.** Use the real corner at \(z=w=0\). In independent
log tail coordinates the leading expansion, omitting the scale, is
\[
   U H(1+z V_1+w V_2+O((z,w)^2)),\qquad
   U=z^{-d_1}w^{-d_2}.
\]
Here \(H\) is the B2 character of highest weight \((h,k)\), possibly
one. Use the centered lifts of the plane letters of the strict proof
so \(U\) has no tail exponent. The coefficient ratios \(V_i\)
are the spin and vector characters of B2, respectively, when the
corresponding outside ordinary label (node 4 or 1) is positive.
For each vanishing outside label subtract the Cartan summand from
\(H\) times that character before dividing by \(H\), exactly as
in §2 of the earlier joint proof. The two rules apply separately by
the one-letter Weyl expansion. These ratios are positive at all
real tail logs. If \(H=1\), both outside labels must be positive
since we are on neither end.

Let \(\beta_i\) be the two plane weights with negative letters
\(z,w\), so the vertex is \(\lambda_0=\sum d_i\beta_i=(a,b)\).
Prescribe \(v=v_0+\epsilon v_1\) with \(v_0\ne0\) and
\(\lambda_0(v_i)=i\). The same implicit calculation gives
\[
  z_i V_i(0)\,\beta_i(v_0)=d_i\epsilon/(A-1)+O(\epsilon^2),
                        \qquad (z_1,z_2)=(z,w).
\]
The plane Hessian has rank one with kernel \(v\), its third derivative
on that direction is nonzero, and the two precise departure orders
hold as in §1 of the strict proof. The limiting target line is the
interior direction \((a,b)\), and \(v\cdot T\) has pole order
\(A-1\).

For \(H\ne1\) the tail Hessian starts with a nonzero constant
times \(U\). Its kernel derivative is \(O(\epsilon U)\) since
\(\lambda_0(v)=\epsilon\). Thus we have an ordinary fold and
\(\mathcal B=O(\epsilon)\).

For \(H=1\), set \(c_1=1/4,\ c_2=2/5\), the coordinate variances
of B2 spin and vector weights. The first tail Hessian coefficient
after division by the scaled \(U\) is
\(\sum c_i z_i V_i(0)\). It cannot cancel at order one. The
ratio of the two \(z_i V_i(0)\) terms at that order is
\(-d_1^2/d_2^2\), whereas \(c_2/c_1\) is not a rational square.
The first coefficient of its kernel derivative before division,
also measured in units of the scaled \(U\), is
\(-\epsilon\sum c_i d_i/(A-1)\).
This gives an ordinary fold with
\(\operatorname{ord}_\epsilon\mathcal B=-1\).

## 3. Competitors at a corner and recovery of both tail labels

End versus end was proved in §4 of the earlier joint proof for
distinct weights, without using a scale comparison. Likewise an
end candidate cannot compete against an earlier octagon, by §3
there and the ordering. It remains to test **octagonal candidates**.

If both candidate chart orders are positive, the leading target comes
from the vertex alone. Thus the chosen map must be octagonal too.
Now apply the equal-height comparison of §2 there. For clarity,
the pole of the candidate vertex monomial is exactly the pole order
\(A\) of \(T\). The normalized normal pairing has order one, and
by (1) both log chart derivatives with the normal fixed have that
order. Each chart order is at most one by polynomiality after
normalization. The ordering forces equality in both and in the
vertex height. Matching leading lines gives the same \(a,b\).
The positive first coefficients exclude opposite orientation.
Indeed the prescribed first terms in the two letters have the same
real signs for both points, including when the candidate is inverted
and the transported normal multiplied by minus one. Implicit uniqueness
forces these terms even for complex series. The two vertex monomials
therefore have matching leading signs in the common chart, whereas
inversion would negate the target.
Thus this candidate must be its own uniquely prescribed corner
fold, an ordinary fold. This already excludes any remaining section
of the same map and forces equality of ambient graph germs for
a competing map. By (2) and §2 one trivial and one nontrivial
tail character are incompatible. If both are trivial the weights
already agree. At equal weights the uniquely prescribed point is
independent of scale, so its nonzero target determines the scale.

For two nontrivial tail characters use §6 of the strict proof.
Its critical graph coordinates require only positivity of \(V_i(0)\)
and invertibility of \(\nabla^2\log H\) at zero, both valid.
Consequently the two analytic functions
\[
     C H(t_H(\xi)) V_1(t_H(\xi))^{d_1}
                         V_2(t_H(\xi))^{d_2},
             \qquad t_H=(\nabla\log H)^{-1}                       \tag{4}
\]
agree near zero, with \(C\) the respective scales. This compares the
full graphs by continuing the analytic corner coefficient in the
normalized tail outputs \(\xi\). Each function is positive analytic
throughout the real interior of its tail polygon, by strict convexity
and coercive minimization as there. To recover that polygon it
suffices to go to its boundary along the positive axis and the
positive diagonal. The two distances determine \(h\) and \(h+k\).
On each ray \(t_H\) follows the same ray by signed symmetry and
tends to infinity on approach to the boundary.

We show (4) tends either to zero or to infinity on each of these
approaches. Thus distinct boundary distances in either direction
would contradict continuation and strict positivity there for the
larger domain. Write \(\eta=(h,k)\), \(\alpha=e_3-e_4,\ \beta=e_4\).
The B2 spin and vector highest weights attach respectively at
\(\beta,\alpha\). When the Cartan summand is subtracted, the top
remaining exponent of the product is the sum of its two highest
weights less a deficit \(\delta\), as follows.

* If \(\eta\) is active at the attachment, \(\delta\) is that simple
  root. Indeed the multiplicity at this deficit drops from two
  to one after subtraction. A remaining deficit must include this
  root, by restricting to the other simple face.
* Otherwise \(\delta=\alpha+\beta\). Both simple letters are necessary
  by the same face restriction. At this deficit the two original
  characters have coefficient one, the product three and the
  Cartan character two. This follows immediately by expanding
  the two simple denominator factors and the factor for
  \(\alpha+\beta\), subtracting the one inactive reflection if
  present.

Thus the remaining top exponent actually occurs and dominates all
others. Along the axis the exponential growth rates of \(V_1,V_2\)
are respectively in \(\{1/2,-1/2\},\{1,0\}\), by subtracting this
deficit when necessary. Hence the total rate for (4) is one of
\(h\pm a\) or \(h\pm a+(a+b)\), always nonzero. On the diagonal
both ratios have nonnegative rates and \(H\) has positive rate
\(h+k\). This proves the assertion, recovering both labels. It
finishes all corner cases.

## 4. Reduction of the remaining edge cases

Now an octagonal candidate has one chart order zero and one positive.
Use **centered** coordinates as on the end rays, with radial letter
\(r\) and angular letter \(t\), the latter tending to \(t_0\ne0\).
Write \(u=\log(t/t_0)\). On the axial side take \(r=z w^{1/2}\)
and \(t=w^{-1}\). On the diagonal side take \(r=zw\) and \(t=z^{-1}\),
using a local lift. These are real linear changes in the log frames.
With candidate vertex \((a',b')\), the radial pole exponent \(L\)
is \(2a'\) or \(a'+b'\), respectively. Crucially,
\[
                           L<3a'+b'\le A .
\]
Use the same tail frames as in §2, denoting their two logs by
\(\mathbf y=(y_2,y_3)\). Use \(D_r=-r\partial_r,\ D_u=\partial_u\).
We have \(r^L P=f(u,\mathbf y)+O(r)\), with \(f\) up to scale the
full Levi character in its centered coordinates, of type B3 axially
and C3 diagonally. When no tail argument is indicated set it to zero.

* If \(f(0)\ne0\), the slope test of §3 of the earlier joint proof
  gives \(A\le L\), impossible. It uses only that nonvanishing and
  the first departure of the chosen target.
* If \(f\) has a simple zero, the normalized plane determinant has
  nonzero limit \(-L^2 f'(0)^2\).
* At a double zero apply §6 of that proof. The
  angular argument is analytic in \(\sqrt r\), by the order-two
  plane determinant. The target pole order is strictly below \(2L\).
  Since the chosen normal departs at order one, \(A>L\) requires
  the candidate normal to depart at order one in \(\sqrt r\).
  The angular pivot is invertible after normalization, so the kernel
  has angular-to-radial ratio \(-Lu+O(u^2,r)\). Thus \(u\) also
  has order one in \(\sqrt r\). The angular output then leads and
  has pole order \(2L-1\), giving \(A=2L-1\). The leading line
  annihilates the radial direction. This excludes a chosen octagon
  (interior leading line) and also an end (even \(A\)).

We must exclude higher zeros, now allowing **complex** angular
arguments.

## 5. Higher pins from the full character

Write \(p_j\) for the shifted candidate labels. On the axial side
put \(p=p_4\) and take decreasing positive shifted frequencies
\(E_1,E_2,E_3\) with gaps \(p_1,p_2\) and \(2E_3=p_3\).
On the diagonal side put \(p=p_1\), use gaps \(p_4,p_3\) and
\(E_3=p_2\). In both cases \(L>p\), by the four weights in §1 of the earlier joint proof
and the fact that this candidate is not an end. In detail the
differences \(L-p\) in ordinary labels \(l_j\) are
\(2l_1+4l_2+3l_3+l_4-1\) and \(l_1+3l_2+2l_3+l_4-1\),
respectively.

At a zero of multiplicity at least three of \(f(u)\),
the three powers \(t_0^{E_i}\) are the same sign.
This follows by the three-frequency argument in §6 of the earlier
joint proof **before** using a unit gap. Indeed in the confluent
sine numerator the coefficients on
\(\sinh(E_i s)/E_i,\ s=\log t\), are
\(c_i=1/\prod_{j\ne i}(E_i^2-E_j^2)\).
Value and second derivative force \(\sinh(E_i s)/E_i\) constant
across the three arguments. First derivative forces \(\cosh(E_i s)\)
affine in \(E_i^2\). Squaring yields a quadratic identity at three
points and hence identically, proving the assertion. In particular
\(t_0\) is a root of unity of order \(n>1\) by positivity at one.

Use the grouped Weyl formula as in §5 of the strict proof, keeping
the whole tail. In the centered frame it gives
\[
   r^L P=V(r,u,\mathbf y)
       \big[f(u,\mathbf y)+r^p B(u,\mathbf y)+O(r^{p+1})\big],
                      \qquad V=1+O(r).
                                                                    \tag{5}
\]
Indeed the extra positive-root denominator factors form the common
unit. The centered radial coordinate accounts for the full
perpendicular exponent in each Levi coset. Thus no additional
angular monomial varies within the expression for either coefficient.
The first nonidentity coset is uniquely the omitted reflection at
deficit \(p\). Its Levi character \(B\), with sign and scale, has
all three frequencies increased by \(p/2\) axially or \(p\)
diagonally. This follows by the change in the adjacent shifted
label at the special end. All later coefficients inside the brackets
are likewise signed sums of Levi characters. Division through
angular denominator zeros is valid term by term.

If the new frequencies retain the common sign condition (allowing
the sign to reverse), **every** coset retains it. Axially the
condition before the change says \(n\mid p_1,p_2,p_3\), and
persistence means also \(n\mid p_4\). Diagonally it says
\(n\mid p_4,p_3,2p_2\), and persistence means also \(n\mid2p_1\).
Both extended conditions are Weyl invariant, the latter by pairing
with all short coroots as in [the binomial proof](WALL_F4_BINOMIAL_EXACT.md).
In every such coset the angular numerator on the plane has exact
order five, by the first nonzero moment
\(\sum c_i E_i^4=1\). The denominator
\[
   D(t)=(t+t^{-1}-2)^2
      \begin{cases}
       t^{1/2}-t^{-1/2}&\text{axial},\\
       t-t^{-1}&\text{diagonal}
      \end{cases}
\]
has order \(e=0\) or \(1\). Hence \(r^L P\) on the plane is
\(u^{5-e}\) times a unit. For a factor \(u^m\) times a unit
with \(m=5-e\), the plane determinant after stripping the radial
power is \(u^{2m-2}\) times a unit, with leading coefficient
\(-mL^2\) times the squared unit value. At \(u=0\) the plane
gradient is zero. This excludes persistence.

In the changing case we necessarily have \(D(t_0)\ne0\), since a
diagonal pin at \(-1\) always persists. Two expansions will be used.

1. The **full** Levi character \(f\) near the pin is a unit times
   \[
                 u(u^2-y_2^2)(u^2-y_3^2).
   \]
   Indeed the first row of the sine numerator at \(t_0 e^u\)
   differs from that at \(e^u\) only by a common sign. At the
   identity the numerator equals the denominator times a character
   of positive dimension. Comparing denominators via the three
   individual sine factors and the Vandermonde on \(t_j+t_j^{-1}\)
   gives precisely the displayed zeros up to units. Thus with
   \(C\ne0\) we have
   \[
      f(u)=C u^5+O(u^6),\qquad f_{y_2 y_2}(u,0)=-2C u^3+O(u^4).
   \]
2. Write \(B_0=B(0,0)\). Then \(B_0\ne0\) and
   \(B_u(0,0)/B_0=-t_0 D'(t_0)/D(t_0)\).
   Indeed for the increased frequencies the three phases are still
   equal, but no longer signs. In their sine numerator the value
   uses the nonzero sum \(\sum c_i/E_i\), now with those frequencies.
   It is the positive second divided difference of \(x^{-1/2}\).
   The derivative vanishes by \(\sum c_i=0\).
   The indicated log derivative of the denominator at this root
   of unity is purely imaginary. It vanishes only for the axial
   pin \(-1\). In fact axially it is
   \((5/2)\coth(s/2)\), diagonally \(2\coth(s/2)+\coth s\).
   The latter could vanish only with \(2\cosh s=-4/3\), impossible
   for an algebraic integer.

## 6. Exclusion by curvature

Expanding (5), the plane determinant after multiplication by
\(r^{2L}\) is
\[
 -5L^2 C^2 u^8+20 C (L-p)^2 B_0 u^3 r^p
       +O\big((u,r)(u^8,u^3 r^p),\,r^{2p}\big).
\]
The error means membership in the indicated sum of ideals.
Thus there are only two possibilities along a Puiseux zero.
Either the two displayed terms balance (their nonzero initials
cancel), or \(u^3=O(r^p)\). Indeed if the latter fails the mixed
term strictly dominates \(r^{2p}\) in size.

**Balance.** We have \(u^5\) of the order of \(r^p\). The leading
target is angular, by its entry \(5C r^{-L}u^4\), while the
radial entry is \(O(r^{-L}u^5)\). Thus the chosen fold could only
be an end. The angular pivot has nonzero leading \(20C r^{-L}u^3\)
and the tail Hessian starts with \(-2C r^{-L}u^3\). The kernel
in the plane is \(D_r+(-Lu/4+o(u))D_u\).
This is an ordinary fold. Indeed differentiating the plane
determinant in that direction gives a nonzero initial since the
two balancing terms have different logarithmic derivatives,
differing by \(-p+5L/4\ne0\). The error terms stay higher under
\(D_r\) and \(uD_u\). With the tail nonsingular this is the
ambient simple fold test. But the kernel derivative of the tail
entry is \(O(r^{-L}u^3)\), giving \(\mathcal B=O(u)\).
This contradicts (3) on the necessarily equal image germs.

**Small angular displacement.** Suppose \(u^3=O(r^p)\).
Then after division by \(r^{p-L}\) the two limiting target entries
are \((L-p)B_0,B_u(0,0)\). Every chosen limiting line is real
in these real log frames. The second expansion above therefore
forces the axial pin at \(-1\), and the selected line is axial.
Only an end on node 4 remains, with \(d\ge2\). Since the pin
changes, \(p\) is odd. After the same division the radial Hessian
entry tends to \((L-p)^2 B_0\), while the mixed entry is
\(O(u,r)\), by \(u^4/r^p=O(u)\). If \(p\ge3\), the normal departs
at order at least one in \(r\). But the target pole comparison
gives \(\operatorname{ord}_\epsilon r=A/(L-p)>1\), contradicting
the exact first normal departure. Thus \(p=1\).

We need two identities at the changing pin for the next character.
\[
          B_{uu}\ne0,\qquad
          B_{uu}+10 B_{y_2y_2}=
           (\|E'\|^2-\|\rho_{B3}\|^2)\,B_0\ne0 ,                 \tag{6}
\]
all derivatives at zero. Here \(E'\) denotes its three increased
frequencies. For the first, divide by \(B_0\). The log derivative
vanishes there, and the quotient of second derivative by value
for the numerator is
\((\sum c_i E'_i)/(\sum c_i/E'_i)<0\)
by strict concavity of the square root and strict convexity of
the reciprocal square root. The denominator's corresponding
quotient at the pin is \(5/4\).
For the second, let \(D_3\) be the full B3 Weyl denominator.
Apply the ordinary log Laplacian to \(D_3 B\) and to \(D_3\).
These alternants have eigenvalues \(\|E'\|^2,\|\rho_{B3}\|^2\).
Subtract after multiplying the second equation by \(B\).
At \(u=0\) the first nonzero homogeneous tail term of \(D_3\)
has degree four, from the perpendicular B2 roots. In
\(2\nabla D_3\cdot\nabla B\) the angular term contributes nothing
there since \(B_u(0,0)=0\) and the angular derivative of \(D_3\)
still vanishes to tail order at least four. The tail gradient of
\(B\) starts with \(B_{y_2y_2}\mathbf y\) by symmetry. Euler
differentiation therefore adds eight copies of that entry to the
two in the Laplacian. The eigenvalue difference is positive
because the next Levi weight is nontrivial. This proves (6).

The angular pivot equation after eliminating the radial entry now
gives
\[
            20 C u^3=-r B_{uu}+o(r).
\]
Indeed the mixed entry squared contributes lower size and the
leading angular second derivative follows from (5). In particular
\(u\) has exact order \(1/3\) in \(r\).
The mixed entry after division by \(r^{1-L}\) now starts with
\[
      5LC u^4/r+(L-1)B_{uu}u=(3L/4-1) B_{uu}u+o(u).
\]
Thus the kernel is \(D_u+O(u)D_r\) with nonzero linear departure.
Consequently \(u\) has order one in \(\epsilon\).
At this point the tail Hessian after division by \(r^{1-L}\)
tends to \(B_{y_2y_2}+B_{uu}/10\ne0\) by (6). The plane
determinant vanishes simply along the kernel. Indeed after the
radial pivot and multiplication by \(r^L\), the angular leading
equation \(20Cu^3+r B_{uu}\) has kernel derivative starting with
\(60Cu^2\). One may differentiate before substitution, with
weights one on \(u\) and three on \(r\). The scaled radial pivot
in units of \(r\) has nonzero constant initial at this balance,
and the remaining terms have higher weight. This proves ordinary
folding. The kernel derivative of the tail entry is
\(O(r^{-L}u^2)\), by differentiating (5) in the same frame.
Thus (2) gives
\[
                 {\mathcal B}=O(u^2/r)=O(\epsilon^{-1}).
\]
The chosen node 4 fold has order \(-3\) by (3), impossible on
equal germs. This excludes every competing edge.

## 7. Conclusion and checks

For each selected fold its own sign is odd. On octagons this
follows by discarding the unique branch section as explained in
§1, using §§3–6 to rule out any odd remainder. Every later sign
on that meridian is even. On ends use the oddness and comparisons
above. Thus the signs of the selected meridians form an invertible
triangular matrix over \(\mathbf F_2\). Goursat's lemma as in
§7 of the earlier joint proof gives the product in the stated
individual symmetric range. Even in degrees two through four every
nontrivial quotient of a symmetric group has a sign quotient, so
no degree cutoff is needed. The ordered group already suffices
for both other bases there.

Run the [independent checks](tools/check_wall_f4_joint_all.py)
and the [earlier checks](tools/check_wall_f4_joint.py) in Sage.

~~~sh
sage -python tools/check_wall_f4_joint_all.py
sage -python tools/check_wall_f4_joint.py
~~~

The additional checks use direct characters, including the
subtracted B2 products and actual F4 weights with trivial tail.
They verify both tail entries needed in that case. They also
take complete rank-three weight multisets, evaluate
moments at the pin in cyclotomic fields, and test the predicted
coefficients through total degree five. The examples include the
persistent denominator at \(-1\), both complex edge types, and
axial changes at first and third order. In particular they check
(6) by direct sums independent of the radial Laplacian argument.
A separate symbolic calculation uses pairwise convolution of
plane moments, with free leading coefficients, to recover both
critical balances and the nonzero normal-variation constants.

Finally the checker reconstructs actual arcs from the **full 1152-term
F4 alternants**, independently of the Levi expansion. It divides on
the plane by comparing the coefficient of \(y_2^3 y_3\) (tail signs
and exchange give the common alternating factor) and recovers the
tail Hessian from \(y_2^5 y_3\). Using \(u\) of weight one and \(r\)
of weight three or five, it computes through weight 15. At
\(r=s u^j,\ j=3,5\) respectively, it checks a simple nonzero
initial root in \(s\), the nonzero kernel derivative of the plane
determinant, and the order of (2) along the implicit lift. The
shifted labels \((2,2,2,1)\) at the axial pin give orders \(-1,+1\)
in \(u\). The shifted labels \((1,3,3,3)\) at a diagonal primitive
cube root give \(+1\) for \(j=5\).

These tests check computations in the proof. The all-weight
coverage comes from the preceding order, face and graph arguments.
No assertion of exactly one generic ramified inverse follows from
the parity tests.
