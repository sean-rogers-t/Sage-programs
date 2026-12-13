# The nonconical branch determines the strict signed classical weight

## Theorem

Fix a type \(B_n,C_n,D_n\), \(n\ge4\), in one common coordinate
system. Use strictly dominant integral highest weights. Allow
arbitrary **positive real scalings** of each character log gradient.
If the unique nonconical branch divisors coincide in the Cartan, the
weights coincide, up to the dual identification when the central
order is even. The scales must agree as well.

Thus in the usual Springer–Cayley normalization, for **every finite
list** the packet permutations are independent symmetric groups
after the standard identifications. The full action on actual
inverse points is the inverse image of the joint deck totals, in
the conventions of the [simultaneous theorem](REGULAR_LIFT_AND_SIGN.md).
In particular a sign of the packet permutation imposes no constraint
on these totals. Use the total rules on the chosen base. This
statement of independence does not assume independence of the
different totals or uniqueness of a critical packet.

Indeed the [D](ADE_REGULAR_DETERMINANT.md) and
[B,C](BC_SPECIAL_END.md) determinant results give the single
nonconical branch, and the [integer](INTEGER_MIXED_PLANE.md),
[signed](SIGNED_PLANE_PARITY.md), [even spin](SPIN_QUARTER_TURNS.md)
and [odd B spin](SPIN_ODD_SINGLETON.md) proofs give odd generic
critical degree and odd inertia on packets. Having separated the
branches, take the meridians away from every other exceptional
divisor. Each is odd in only the desired factor and has trivial
total on the full lifts by the local inverse neighborhoods.
Combine with the simultaneous lower bound, first on the ordered
base and then on the other two as in the cited theorem.

The separation is a project deduction. Besides the preceding proofs
we use the [E6 method of reading the retained character](E6_JOINT_BRANCH.md).
The key new issues are separately signed tails, the possibility of
a different limiting slope when comparing weights, and distinguishing
integer and half-integer vector coordinates.

## 1. Common setup

Absorb the chosen positive scalar into each potential. We call a
weight **integer** or **spin** according as its standard vector
coordinates are integers or half-odd-integers. Write \(k=n-2\),
and for the weight in question put
\[
             a=\lambda_1,\qquad b=\lambda_2,\qquad A=2a+b .
\]
Use the real vertex fold on \((x,y,1^k)\), in the chart
\(z=y/x,\ w=1/y\), with normal \(v=v_0+\epsilon v_1\)
as in [the integer proof](INTEGER_MIXED_PLANE.md), §1.
Choose the sign of the parametrization to make \(x,y\) both negative.
This permits a real spin lift. The leading coefficient on the
whole tail log space is its highest projected character, and the
two first layers relative to it are \(1,V\), where \(V\) is the
standard tail character. This is the same grade-one calculation
also for spin. Positive tail covariance gives a full ordinary fold
in all cases, including either spin class in D4 where the tail
has two simple factors. The leading target line is \((a,b)\).
It changes to precisely first order in \(\epsilon\). The target
and its normal pairing have respective pole orders \(A,A-1\).
The target has zero tail entries and is fixed by all tail Weyl
symmetries, as is the selected smooth image sheet. In spin
coordinates this uses the actual identity pin.

Suppose two divisors coincide. Use subscripts \(\lambda,\mu\)
for the selected fold and the weight being tested. Its odd
critical degree lets us apply the appropriate individual proof's
fixed-sheet specialization to \(\mu\) over this sheet of
\(\lambda\). Some odd contribution has to survive, since we are
using the whole odd cycle. The implicit graph equations in the
selected independent target coordinates are part of this
specialization. In particular

* at an interior surviving point \(F_\mu=F_\lambda\) and the
  prescribed normal kills \(D F_\mu\),
* the Hessian of the prescribed smooth graph equation pulled
  back by \(F_\mu\) has rank at most one, by the minor argument
  in §2 of the integer proof,
* an ordinary surviving fold must give exactly the same ambient
  image germ, by implicit uniqueness there.

The tail graph Hessian for a selected fold of tail rank \(k\ge3\)
in D or \(k\ge2\) in B,C is scalar of order
\(\epsilon^{1+A_\lambda}\) by the layer calculation (1) there.
The analogous plane-coordinate bound holds independently of
the tail. These estimates include the multipliers used here.

## 2. Integer compared with integer

Select the order with \(A_\mu\le A_\lambda\).
First omit D4. Apply §§2–7 of the integer proof to the candidate
over the chosen branch. We detail the changes since the older
slope inequalities for pure pins would require care.

The specialization over \(\mathbb R((\epsilon))\), with all
tail inversions (even in D), still excludes escape and reduces
to real sign pins with odd ramification in \(\epsilon\).
This uses only the variation of the selected target line.
In the competing frame let \(a',b'\) be the surviving projected
vertex exponents of the candidate, using the pivots of the
pinned evaluation minors. Then
\[
              2a'+b'\le A_\mu\le A_\lambda .
\]
At height \(A_\lambda\) the same bounded chart derivative
test forces all these inequalities to be equalities and both
chart orders to be one. Matching leading lines then gives
\(a_\mu=a_\lambda,\ b_\mu=b_\lambda\) and only original or
opposite orientation.

A higher competing height again forces a multiple angular zero
along the sole possible side, after signed permutation.
The pole order in the competitor's \(1/x\) is
\(d=b'-1>0\), and the slope and normal give
\[
         e=d\lim F_2/F_1\ne0,\qquad \beta=d/A_\lambda<1/3 .
\]
The integer proof after this point, from (8) there through the
drift contradiction, uses **no upper bound on \(|e|\)**. In
particular the order \(1/\ell\) of the angular displacement in
\(\epsilon\) still forces odd \(\ell\), both sign blocks are
tested by the common prescribed graph Hessian, and (14) there
uses only candidate frequencies. The same proof excludes all
these contributions.

For integer D4 use instead the [common-tail specialization](SIGNED_PLANE_PARITY.md)
with the two tail positions exchanged and simultaneously inverted
as commuting generators. All tails are common signs. Bring them
to one by common negation allowing the resulting scalar.
The equal-height argument is unchanged. For higher height only
(2) through (6) of that proof are needed. Its lower bound on
the multiplicity \(m\) of the angular zero is now
\(m-2\ge\delta A_\lambda/d>3\delta\) with
\(\delta=a_\mu-b_\mu+1\ge2,\ d=b_\mu-1\).
Its upper bound \(m\le3\) by Descartes is unchanged.
This avoids any assumption of scalarity on the D4 tail.

### Eliminating mixed signs by going in both directions

Having forced equal \(a,b\), we may also use the opposite order
of comparison. Write \(c_\lambda,c_\mu\) for the positive scalar
multipliers and \(H_\lambda,H_\mu\) for the tail characters
**without** those multipliers. By the implicit first-order
formula in §1 of the integer proof, the leading target magnitude
at a matching vertex with tail signs \(\sigma\) gives
\[
 c_\lambda H_\lambda(0) V(0)^{a+b}
        =c_\mu |H_\mu(\sigma)|\,|V(\sigma)|^{a+b}
        \le c_\mu H_\mu(0)V(0)^{a+b}.                          \tag{1}
\]
Here zero denotes zero log displacement, and \(\sigma\) in
the argument denotes evaluation at the signs. Indeed the two
first layer multipliers are \(1,V(\sigma)\) and a zero second
multiplier is impossible at this order. Opposite alignment
does not change the absolute value. The reverse comparison
forces equality. Thus mixed signs are impossible, as is the
common negative tail in B, by the explicit standard trace.
In C and D common negation is central, so we are comparing on
the original positive-tail chart up to a central scalar.

## 3. Spin compared with spin in B and in D outside rank four

Again take \(A_\mu\le A_\lambda\). We recall why the specialization
here leaves just ordinary real plane comparisons.

* In odd D use all even sign changes on the tail. There is no
  effective pairing. Its fixed torus has common tail signs,
  by the half-coordinate equations. Use the signed proof's
  central translations to work on the positive-tail component,
  allowing the resulting scalar.
* In even rank use the quarter-turn group with its semilinear
  real structure. The same group preserves the selected sheet.
  The fixed-pair and boundary tests there use just varying planar
  target direction, and put the surviving candidates in the
  ordinary positive-tail comparison.
* In odd B leave the singleton parameter last exactly as in
  [the singleton proof](SPIN_ODD_SINGLETON.md). Its only additional
  boundary test is on three letters. Every estimate in that test
  involving \(a,\delta,\Delta\) or the minor degrees uses the
  **candidate's** data. The limiting target and normal requirements
  (1)–(2) there hold for the selected branch. The final strict
  inequality is now
  \(1-1/A_\lambda>1-\sigma/a_\mu\), valid since
  \(\sigma\ge2\) and \(A_\lambda\ge2a_\mu+b_\mu\).
  Thus the positive-tail comparison again suffices.

These tests may be made at very general real parameters tending
to zero, using Puiseux arcs for the necessary equations as in
the signed proof. More explicitly there are only finitely many
plane candidates over a general such target. A positive-dimensional
plane fiber over the moving value would force failure of
dominance of the plane map, which has invertible Hessian at
identity. The positive-tail covering component is connected
(the half letter has square \(xy\) there before any finite
identification). Equivalently take the finitely many central
variants of that map. All the ambient graph-derivative tests
are algebraic on the chosen sheet. Hence on any arc furnishing
surviving points for infinitely many sufficiently small parameters,
they hold identically.

The equal-height comparison is as before, giving equal \(a,b\)
and original or opposite alignment. Central characters affect
only the scalar. We give a slope-independent proof excluding
greater height, since simply inserting the old bound
\(|e|<a_\mu\) would be unjustified.

### One angular drift suffices, even at a different target slope

Use the pure positive-tail sine (B) or cosine (D) alternant
as in [the spin proof](SPIN_PLANE_PARITY.md). The two growing
coordinates are in the candidate frame. The vertex and diagonal
edge are excluded as usual, so \(x\) grows and \(y\) tends
to a nonzero real \(y_0\). Denote the competing scalar by
\(P\), including any constant multiplier, \(D_1,D_2\) the
two log derivatives, and use
\[
     \tau=1/x,\quad u=\log(y/y_0),\quad
     P=\tau^{-a_\mu} V_*(\tau,y)
                 [G(y)-r(\tau)L(y)],\qquad
     G=g/B,\quad L=f/B,\quad r\sim c\tau^\delta .
\]
Here \(V_*\) is a unit constant in \(y\) at \(\tau=0\),
\(\delta=a_\mu-b_\mu+1\), and
\[
 \begin{split}
 B(y)&=(y+y^{-1}-2)^k
              \begin{cases}
               1&{\rm D},\\
               y^{1/2}-y^{-1/2}&{\rm B},
              \end{cases}\\
 g&=(D_2^2-E_1^2) f,\qquad
 E_1=a_\mu+\begin{cases}
              k+1&{\rm D},\\ k+3/2&{\rm B}.
            \end{cases}
 \end{split}
\]
This is the extra-row choice of the pure confluence. Use local
half powers as needed. By the same target and kernel argument
as (6)–(7) in the integer proof,
\[
 d=b_\mu-1>0,\quad e=\lim P_2/P\ne0,\quad
 L(y_0)\ne0,\quad D_2\log L(y_0)=e,\quad
 u^{m-2}=O(\tau^\delta),\qquad m=\operatorname{ord}_{y_0}G\ge3 .
\]
Positive \(y_0\) is excluded by face positivity and \(-1\)
by the vanishing of the columns there. Thus \(y_0=-\exp s\)
with real \(s\ne0\).

Apply the angular balance (8)–(10) of the integer proof,
**without** its odd-denominator assertion. Its inputs hold
with \(\beta=d/A_\lambda<1/3\), and analyticity after the
common half powers are removed suffices. Here
\(\ell=\operatorname{ord}_u(D_2\log L-e)\) is finite because
of inversion symmetry up to constant. Write \(q\) for the
order of \(u\) in \(\tau\). We have
\[
       \ell q=\beta,\qquad (m-1-\ell)q=\delta.
\]
In particular \(m>4\). For the frozen current normal derivative
\(D_v=D_2-\kappa D_1\), put \(K_v=D_vP\). The plane block of
the pulled-back prescribed graph equation has nonzero second
angular entry after division by \(P\), due to the nonzero
term of order \(u^{\ell-2}\) in \(D_2^2K_v/P\), while
\(D_1^2K_v/P=O(u^\ell)\).

The tail Hessian \(T I\) is scalar. Its ratio \(T/P\) is
bounded by the undifferentiated radial trace identity (12)
of that proof. Its weight is positive and the plane Hessian
ratios and regular drifts are bounded. Consequently
\(D_v T/P=O(\epsilon)\) by the rank-one graph test (11).
On differentiating the same trace identity and dividing by \(P\)
we therefore get
\[
                D_2^2 K_v/P +2eR'\longrightarrow0,\qquad
       R=D_2\log B(y_0)=k_* t,\quad t=\tanh(s/2),
                                                                    \tag{2}
\]
where \(k_*=k\) in D and \(k+1/2\) in B. Primes denote angular
log differentiation. The radial drift derivative tends to zero,
the two first derivatives of \(K_v\) vanish, and \(K_v/P\to0\).
Since \(eR'\ne0\), (2) requires \(\ell=2\).

Put \(J=(\log L)'''(y_0)\). In this one remaining balance the
coefficient is
\[
                        D_2^2 K_v/P\longrightarrow -(m-3)J .
\]
Indeed in (8) of the integer proof for the slope \(P_2/P_1\)
the \(u^2\) term has coefficient \(J/(2d)\). Its first derivative
cancels the leading derivative of the term proportional to
\(u^{m-1}/\tau^\delta\). Taking two derivatives instead leaves
\(-(m-3)J/d\). Multiplying by \(P_1/P\to d\) gives the claim.

Now \(g\) vanishes through first order, and
\((\log L)''(y_0)=0\). The relation between \(f,g\) and
its derivative give
\[
          E_1^2=(e+R)^2+R',\qquad
               J=-2(e+R)R'-R''.
\]
Since \(R''=-tR'\), substitution in (2) gives
\[
                  2(m-2)e=-(m-3)(2k_*-1)t.
\]
In particular \(|e+R|\le k_*|t|\). But then
\[
            E_1^2\le k_*^2t^2+k_*(1-t^2)/2\le k_*^2 ,
\]
impossible. This proves equal height in the spin comparison
without any comparison of the two limiting slopes.

## 4. Recover the tail in the equal-height comparisons

For either preceding comparison, transfer the common tail to
identity if needed. The only choice left at the two specified
projected coordinates is original or opposite growth. In the
original alignment the two chart variables at the candidate
are the same implicit corner solution to first order, using
the same normal and universal first layers. The sign of the
actual scalar on the local lift must match the selected one,
since the other factors in the leading targets now agree in
phase. For spin one may choose either central sign initially
and absorb the aligned common phase in both maps.

In opposite alignment invert all letters on the competitor.
A correction by a central minus is necessary, since inversion
turns its gradient into minus the dual gradient and positive-tail
dimension is positive. More explicitly in integer coordinates
the original leading monomial then has the same real sign as
in the chosen chart and would need the opposite multiplier.
For spin the central order is even in every case. Thus opposite
alignment is possible only with the allowed central minus.
Replace the competitor by the identified dual using this operation.
The possible common central phases have now been removed.

At any of the remaining vertices the full fold is ordinary
by §1, after the preceding transformations. Hence the two
smooth ambient image germs coincide. We give the details of how
the [E6 recovery method](E6_JOINT_BRANCH.md) applies, including
in D with unequal end labels.

Use additive tail coordinates \(t\) near zero, and project
the two plane outputs onto simple components so that the vertex
has exponents \(a_1=a,\ a_2=a+b\). Thus these components
\(F_1',F_2'\) are the negatives of the log derivatives in \(z,w\)
respectively. Locally the scalar is
\[
             c\, z^{-a_1}w^{-a_2}H(t)
                  [1+z+wV(t)+O((z,w)^2)] .
\]
Use a consistent branch for the common powers. Set
\[
    Y=F_1'/a_1,\qquad W=F_2'/(a_2 Y)-1,\qquad
                    \xi=F_{\rm tail}/Y .
\]
Writing \(X=z/a_1,\ T=wV(t)/a_2\), we obtain
\[
      W=X-T+O((z,w)^2),\qquad
                     \xi=\nabla\log H(t)+O(z,w).
\]
The leading term of the critical equation (Jacobian using
\(dY/Y\) and log chart derivatives) is proportional to
\((a_1 T+a_2 X)\det D^2\log H(t)\).
The latter determinant factor is nonzero at zero by strict
dominance on each component. Hence \(W,\xi\) are analytic
coordinates on the critical closure through this vertex.
There we have
\[
      X=a_1 W/A+O(W^2),\quad T=-a_2 W/A+O(W^2),\quad
      t=t_H(\xi)+O(W)
\]
with \(t_H\) the local inverse of \(\nabla\log H\).

On both corners \(W^{2A}Y^2\) is analytic up to \(W=0\),
including half powers. Agreement as germs at the selected
ordinary points implies agreement at \(W=0\) by analytic
continuation inside those charts. In particular the limiting
coefficients there, after removing a common nonzero constant
and taking the positive root on real \(\xi\), give the same
function
\[
                 c\,H(t_H(\xi)) V(t_H(\xi))^{a_2}.              \tag{3}
\]
Here \(c>0\) is again the actual scale magnitude.

The convex hull of weights of \(H\) has zero in its interior.
By strict covariance and minimization of
\(\log H(t)-\xi\cdot t\), the real map \(\nabla\log H\)
is an analytic diffeomorphism onto that interior, as detailed
in the E6 argument. The function (3) diverges at every boundary
point. Indeed \(t_H\) leaves compact sets, \(H\) grows by the
support bound, and \(V\) is bounded below by its dimension
on this real space. Thus the two weight polytopes coincide
by continuing along rays from zero. Their dominant vertices
give equal tail weights, also for the two-component D4 tail.
Together with \(a,b\) this identifies the weight, and (3)
then gives equal scale.

In particular a branch of an integer D weight in the root
lattice which is **not self-dual** cannot be invariant under
target negation. Its negative is the branch of its distinct
dual, by inversion without a central minus, and this pair has
odd (trivial) central order.

## 5. Integer and spin cannot coincide

Here we always take the selected weight to be spin. There is
no height ordering constraint. Its branch is invariant under
target negation because a central translation acts by minus
on the scalar. Hence the non-self-dual root-lattice possibility
just identified cannot be the integer competitor.

Use the real spin fold of §1 with \(\epsilon=\eta^2\), and
base field \(\mathbb R((\eta))\). The formal involution
\(\eta\mapsto-\eta\) keeps the two vector letters fixed
and **changes the spin sign**. Indeed \(x,y\) have respective
orders \(-2,-1\) in \(\epsilon\) and their product has
positive leading coefficient. On their simply connected lift
the square root of this product has odd order \(-3\) in
\(\eta\), with unit part a series in \(\eta^2\). This changes
the scalar by minus on the entire sheet under central
translation. It follows that negating all independent target
parameters along with changing the sign of \(\eta\) sends
the parametrized target to its negative. To see this directly
apply central translation to the simple implicit section using
the independent output coordinates. It is the implicit section
through the sign-changed fold with negated outputs, hence gives
the transformed remaining output as well.

Use the integer comparison's \(S\) (including the indicated
rank-four D version), now together with this last involution.
On the integer competitor the latter is accompanied by a
source action inducing target negation. In the root lattice
we may use inversion, since only self-duality remains there.
For odd coordinate sum in C or D use simultaneous negation
of vector letters. These operations commute with \(S\)
and act on deck orbits. We again have a finite 2-group
preserving the complete Laurent flag. It must preserve some
odd-degree factor of the critical inverse problem.

Using just \(S\) first, exactly the same valuation tests as
for integer inputs exclude boundary contributions. The
final point lies in the torus quotient over an odd extension
of \(\mathbb R((\eta))\), with the \(S\)-action trivial on
that residue field. In the paired case both lifts are real
and individually \(S\)-fixed as before. All tail letters
are signs. For common negation or pairing use the canonical
representative with first tail letter positive, defined over
that field. The extra involution is semilinear there over
\(\eta\mapsto-\eta\). In particular it **preserves the
\(\eta\)-order** by uniqueness of the extended valuation.

* For inversion on the root-lattice torus, the vector order
  is negated, also in the common-negation quotient. It must
  therefore vanish.
* In a paired case simultaneous negation followed by taking
  the canonical representative again acts by inversion, since
  the pair involution is simultaneous negation composed with
  inversion. Once again all vector orders vanish.
* For odd coordinate sum with no pairing, simultaneous
  negation changes every tail sign. A field automorphism
  cannot send an actual \(+1\) or \(-1\) to its opposite.

The zero orders in the first two cases are likewise impossible,
since the specified target has a pole. This rules out every
cross comparison.

## 6. Triality and scope

Finally in D4 apply the same diagram automorphism to both weights.
It acts linearly in the target, carrying branches along with
the weights. If they have the same nonzero central class,
triality puts both in integer vector coordinates, already
treated. A trivial class always has integer coordinates.
If there are two different nonzero classes, put exactly one
in integer coordinates by triality and apply §5. The same
two comparisons cover a trivial and a nontrivial class.
This completes the theorem.

The separation uses a **common** target frame. Allowing
a separate rotation of each branch would for instance bring
in diagram identifications beyond those in the theorem.
For exact checks run [the comparison tests](tools/check_signed_joint.py)
alongside the checks in the individual cases.
