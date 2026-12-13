# Joint F4 independence on the middle face, both ends and the strict chamber

**Theorem.** Take any finite list of distinct nonzero irreducible
highest weights of complex F4. Each entry can be strictly dominant,
supported on the two middle nodes (either or both), or a positive
multiple of either end fundamental weight. Allow all these cases
together in the same list. Use
the original trace-projection Springer–Cayley map for each. Then
the simultaneous geometric monodromy on actual generic inverses is
the direct product of the individual full symmetric groups. This
holds on the ordered Cartan, the simultaneous Weyl quotient and
the Lie algebra bases. There is no finite exceptional set in this
statement.

A [second proof and extension](WALL_F4_JOINT_ALL.md) now gives
independent signs on all weights, using additional ambient curvature
comparisons. The shorter argument here suffices in the stated range.

This is a project deduction for the [Kostant–Michor map](https://arxiv.org/abs/math/0109066)
with the [Rogers torus formula](https://arxiv.org/abs/1701.01538).
Individual symmetry follows from the
[strict](F4_UNRESTRICTED_DETERMINANT.md),
[end](WALL_FOLD_F4_END_SYMMETRIC.md),
[internal ray](WALL_FOLD_F4_INNER_SYMMETRIC.md)
and [middle face](WALL_F4_MIDDLE.md) results. In the strict and
end cases the determinant proofs give a unique nonconical branch.
The middle face proof does not require such uniqueness. Escape at a general point
of a nonconical hypersurface is impossible by
[log residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
We obtain independent signs by ordering the weights so that each
selected branch gives odd sign for its own entry and even sign for
all later entries. The [strict comparison](F4_JOINT_BRANCH.md) supplies
some of the argument. The new issues are the disappearance of the
tail character at the projected end vertices and the competition
between square and octagonal projections.

## 1. Why it suffices to work in a plane

Write weights in orthogonal coordinates as
\((a,b,h,k)\), with \(a\ge b+h+k,\ b\ge h\ge k\ge0\).
The four fundamental weights are
\[
       (1,1,0,0),\qquad (2,1,1,0),\qquad
       (3,1,1,1)/2,\qquad (1,0,0,0).
\]
Write \(P\) for the character times its positive trace normalization,
so the map is \(DP\) with log derivatives. The two individual tail sign
changes generate a 2-group whose whole fixed torus has character
basis
\[
       z=t^{(e_2-e_1)/2},\qquad w=t^{-e_2}
\]
in the quotient lattice. Indeed differences of half roots under the
sign changes generate all integral tail letters. Projecting the weight
polytope gives the signed permutation polygon of \((a,b)\). Decreasing
nonnegative functionals on this plane are dominant in F4. Thus strict
weights and middle entries give octagons. End rays give squares.

We use §2 of the strict comparison in the following form. Suppose a
plane point for one weight, over a Laurent series field with parameter
\(\epsilon\), is an ambient ordinary fold, with normal \(v\) in the
plane. Assume its target \(T\) has nonconstant projective direction.
The algebraic branch through this germ is nonconical. Indeed if
\(v\cdot T=0\) identically, then both \(T,T'\) are perpendicular to
\(v\) in the plane, an impossibility. If a second map has **odd sign**
on this branch, there exists a point in the fixed torus of that map over
Puiseux series satisfying
\[
                        DP=T,\qquad D^2P\,v=0.                    \tag{1}
\]
We can use complex series, or real series when the chosen fold is real.
If the second point is an ordinary fold its ambient image graph germ
must agree with the chosen one.

To recall why, odd sign means the generic count of ramified inverses,
weighted by ramification index minus one, is odd. Perturb a plane
output and both tail outputs independently on the smooth local graph
of the first fold. Its generic point sees that same odd count, since
the three free coordinates are independent. The tail signs act
semilinearly on an iterated Laurent field of the perturbations,
preserving each valuation and the graph. Some invariant field factor
has odd degree. Descend the valuation flag, retaining odd residue
degree by uniqueness of extensions of complete discrete valuations.
An escaping order would be invariant, hence planar, and annihilate
the reduced target by log residue. This would persist at \(T\),
contrary to its varying line. Thus specialization stays in the
torus. At the end the 2-group acts trivially on the odd residue
extension. It admits real Puiseux coordinates in the real case
(by odd degree and the real Puiseux theorem). We obtain (1) by
specializing conormality and using Hessian symmetry. At an ordinary
fold the implicit coordinates of its critical image lift uniquely
through the flag, giving the same graph germ. We only use real
series in the octagon-to-octagon comparison.

This argument applies also to test oddness of the chosen fold branch
for its own map. If its sign were even, discard the chosen section,
of weight one. The remaining odd count must still supply a point
satisfying (1). That point cannot be the chosen one since the latter
lifts uniquely. For the strict and end entries oddness already follows
from [compact parity](WALL_FOLD_F4_PARITY.md) and uniqueness of the
nonconical branch.

## 2. Octagon versus octagon

Here the [strict comparison](F4_JOINT_BRANCH.md) extends to the
closed middle face away from zero as follows. We give the changes
explicitly because
its first coefficients and some shifted label inequalities require
care. Put
\[
       d_1=2a,\qquad d_2=a+b,\qquad A=d_1+d_2=3a+b .
\]
At \(z,w\to0\) the leading character is
\(z^{-d_1}w^{-d_2}H\) with \(H\) the B2 tail character of highest
weight \((h,k)\). This weight is nonzero throughout the octagonal
cases considered here. Write \(V_i\) for the ratios to \(H\) of
the next two coefficients (at \(z,w\), respectively). Each ratio
is positive and analytic on all real tail logarithms. To see this,
the inverse denominator gives \(H\) times the B2 spin or vector
character respectively. On the middle face both outside labels are
zero, so the first numerator reflection also subtracts the Cartan
component of that tensor product. This follows from the attachment
at the corresponding B2 end by the face calculation in the
[bounded-width proof](WALL_F4_BINOMIAL.md). The remaining character
is nonzero. Indeed the Weyl dimension formula gives
\(\dim V_{\eta+\eta'}<\dim V_\eta\dim V_{\eta'}\) for nonzero
dominant weights of a simple group, termwise with strict inequality
on a coroot meeting both supports.

Consequently §1 of the strict comparison still constructs a real
ordinary fold with prescribed plane normal
\(v_0+\epsilon v_1\), where \((a,b)\cdot v_i=i\). In its two
linear equations at the corner only positivity of \(V_i(0)\) and
\(A>1\) are needed. The tail block is invertible by the nonzero
weight of \(H\). The target has pole order \(A\), leading line
\((a,b)\), and projective departure from that line of exact order
one. In particular the normal pairing has pole order \(A-1\).

Test against any other octagonal entry with smaller or equal \(A\),
or against the remaining sections of this same entry as in §1.
Put the candidate from (1) into a plane
chamber by signed permutation. The pole order of its vertex monomial
is at least the selected \(A\). Strictly greater order is impossible
by §§4–5 of the strict comparison. In detail, the real point would
have to approach an edge, with angular vanishing order at least
three. The comparison uses nonzero limiting pairings with axial and
diagonal directions (the selected line has \(a>b>0\)), the exact
first departure, and
\[
      \frac{\max(2a',a'+b')}{3a'+b'}<2/3
\]
for the candidate \((a',b',h',k')\). Its sine determinant test with
two pinned letters only requires strictly **positive shifted**
labels up through the deduction that a diagonal pin requires both
shifted labels 3 and 4 even and an axial pin requires 1, 2 and 3
even. Already impossible on the middle face, since labels 1
and 4 are shifted ones. For a strict candidate the rest of the
original exclusion applies unchanged.

At equal order, §3 there forces both chart orders one. Indeed the
normal pairing divided by the vertex monomial has order one, and
by (1) its derivatives holding the normal fixed are nonzero multiples
of itself at this point. Each variable thus has order at most one.
The choice of larger \(A\) forces equality in both variables and
in \(A\). Matching leading lines now gives identical \(a,b\).
The opposite signed orientation is excluded as before. In the
prescribed normal equations the first chart coefficients of each
variable have fixed sign determined by \(d_i,v_0\), because both
\(V_i(0)>0\). Thus the leading monomials have the same sign and
inversion would negate the target. The candidate is the ordinary
corner fold for its own weight by the same implicit calculation.

In the same-entry test this is exactly the chosen fold by uniqueness,
impossible. Hence its sign is odd. For two different entries the
two ambient graph germs must agree. For two strict entries apply
§6 there. Two middle entries with matching \(a,b\) already agree,
since there \(h=b,\ k=a-2b\). For one of each, §6 still gives equality
near zero of the functions of the normalized tail output \(\xi\)
\[
     C H(t_H(\xi)) V_1(t_H(\xi))^{d_1}
                       V_2(t_H(\xi))^{d_2},\qquad
               t_H=(\nabla\log H)^{-1}.
\]
Here \(C>0\) is the scale. Indeed the critical corner calculation
uses only analytic nonzero ratios near zero and invertibility of
\(D^2\log H\) there. On real logarithms the expression is analytic
throughout the interior of the tail weight polygon by strict
convexity and coercive minimization. For the strict weight it
diverges on approaching every boundary point because \(H\)
diverges and the two ratios are actual positive characters bounded
below. No such divergence assertion is needed on the middle face.
At fixed \(a,b\) the middle polygon is given by
\(|x|,|y|\le b,\ |x|+|y|\le a-b\). The strict polygon lies strictly
inside since \(h<b,\ h+k<a-b\). Continuing from zero to the smaller
boundary contradicts equality. Thus the selected octagon branch
has odd sign in its own entry and even sign in each other octagon of
smaller or equal \(A\).

## 3. End competitors have only simple edge zeros

We now use (1) with a candidate \(m\omega_1\) or \(m\omega_4\).
The following calculation works over **complex** Puiseux series.
Take a plane chamber as before. A diverging target forces growth.
The two chart variables cannot both have strictly positive order.
Indeed on the diagonal corner for node 1 use \(r=zw\) and angular
\(z\). After stripping \(r^{-2m}\) and scale the first terms are
\[
                1+r[5(z+z^{-1})+4]+\cdots.
\]
For the axial corner at node 4 use \(r=z w^{1/2}\) and angular
\(w\), giving
\[
                1+4r(w^{1/2}+w^{-1/2})+\cdots.
\]
These are the first layers of the [end proof](WALL_FOLD_F4_END.md)
on the fixed plane. If both chart orders are positive, the first
correction is respectively \(5w\) or \(4z\). Higher radial layers
have strictly larger order, being divisible by \(w^2\) or \(z^2\)
respectively in the original corner polynomial. In the normalized
plane Hessian the radial entry has invertible constant, the mixed
entry has positive order at least that of this correction and the
angular entry has that correction times a nonzero constant. Thus
the plane cannot contain a kernel as required in (1).

So one variable \(\tau\) tends to zero and the other, \(Y\), tends
to \(Y_0\ne0\). Write \(u=\log(Y/Y_0)\). We have
\[
    P=\tau^{-L}\big[f(u)+O(\tau)\big],\qquad L\le2m .
\]
Indeed the two possible exponents are \(2a'\) and \(a'+b'\),
with equality to \(2m\) on the axial side and also on the diagonal
side for node 1. Here the axial side is
\(\tau=z\) and the diagonal side \(\tau=w\). Some of these
directions expose only a vertex.

We claim \(f\) has no multiple zero. For a vertex this is immediate.
Otherwise the axial edge for node 1 has leading character B3 of
labels \((m,0,0)\), and the diagonal edge for node 4 has C3 of
labels \((m,0,0)\), up to monomials. As in §5 of the strict
comparison the two remaining letters are pinned at one, and
\(t=Y^{-1}\) is the free vector letter. Each character is a monic
Laurent polynomial in \(t\) with integral coefficients and extreme
coefficients one. Indeed the highest axis weight in the signed
orbit polytope is attained only at its vertex. Thus at any zero
\(t,t^{-1}\) and \(t+t^{-1}\) are algebraic integers.

Use the same confluent sine formula as there. At \(t=1\) the
character is positive. Away from \(t=\pm1\), in the axial B case
write \(t=e^{2s}\) and put \(a_0=2m+5,\ j=3\). In the diagonal
C case write \(t=e^s\) and put \(a_0=m+3,\ j=2\).
Set \(c=(a_0^2-1)/(j^2-1)\). Up to a nonzero factor the numerator
is
\[
     N=\sinh(a_0s)/a_0-c\sinh(js)/j+(c-1)\sinh s.
\]
At \(t=-1\) in B the value is a nonzero multiple of
\(\pm1/a_0+c/3+c-1\), and the denominator is nonzero. In C
the numerator has nonzero derivative proportional to
\((-1)^{a_0}-2c+1\) and the denominator has a simple zero.

At any remaining double zero substitute \(N=N'=0\) in
\(\cosh^2(a_0s)-\sinh^2(a_0s)=1\). With \(b=\cosh s\), cancellation
of nonzero factors gives
\[
  (a_0^2-1)b^2=a_0^2-4 \quad(B),\qquad
  (a_0^2-1)b^2+2b+2-a_0^2=0 \quad(C).
\]
In B this makes \(t+t^{-1}=4b^2-2\) rational nonintegral.
In C the quadratic is irreducible over the rationals, since
\(a_0^4-3a_0^2+3\) lies strictly between consecutive squares.
But \(t+t^{-1}=2b\) has nonintegral trace \(-4/(a_0^2-1)\).
This proves the claim even for complex \(Y_0\).

**Consequence.** Suppose the chosen \(T\) has pole order \(A\)
and its projective direction leaves its limiting line at exact
order one in \(\epsilon\). Then (1) requires \(A\le L\).
In particular a competing end satisfies \(A\le2m\).

To see this write \(D_r=-\tau\partial_\tau,\ D_u=\partial_u\).
The pole order is exactly \(L\operatorname{ord}_\epsilon\tau\)
since the two leading entries \(Lf,f'\) cannot both vanish.
In fact \(f(0)\ne0\). Otherwise the leading plane Hessian has
determinant \(-L^2 f'(0)^2\ne0\), contradicting (1).
Hence \(S=P_u/P_r=S_0(u)+O(\tau)\) with \(S_0=f'/(Lf)\).
The leading plane determinant equation gives \(S_0'(u)=O(\tau)\)
along the arc. Thus \(S_0(u)-S_0(0)=O(\tau)\) too, by Taylor
expansion, also when \(S_0\) is constant. The slope therefore
departs at order at least \(\operatorname{ord}_\epsilon\tau\).
Projective order survives an invertible change of plane frame,
so this is at most one. This proves the consequence.

## 4. Comparing two ends

We construct selected folds with \(A=2d\) for \(d\omega_1\),
and for \(d\omega_4\) when \(d\ge2\). Use \(r=\epsilon\)
in the respective radial coordinates in §3. The tail variables
below are those in [the end determinant proof](WALL_FOLD_F4_END.md),
§1. Divide by scale and strip \(r^{-2d}\) **after** taking
log derivatives. Eliminate the radial Hessian pivot and divide
by \(r\). The resulting three angular entries in matrix form are
\[
      D^2P_*+r(D^2 Q_*-c\,DP_*(DP_*)^t)+O(r^2),
      \qquad c=((2d-1)/(2d))^2 ,
\]
using the first two centered layers there. Tail signs keep the
plane separate from the other two directions. In both cases solve
the remaining **plane** diagonal entry equal to zero. At a simple
initial angular zero this gives an analytic angular argument, and
the plane kernel has angular component one and radial component
\(O(r)\). The third derivative on it has order one with leading
coefficient the third angular derivative of \(P_*\), nonzero by
simplicity. The projective target leaves the radial line at exact
order one because the first angular derivative is also nonzero.
Its pole order is \(2d\). The **normal** direction also departs from
its limiting line at order exactly one. Indeed the mixed plane entry
after normalization has linear term given by \(1-2d\) times the
first angular derivative of \(P_*\), nonzero.

* For node 1 the angular letter is \(z\). In the C3 coordinates
  \(X_j=z_j+z_j^{-1}\), take \(z_1=z\) or its inverse. The other
  two letters are one. These correspond to the half difference of
  the first two orthogonal coordinates and the half sum and half
  difference of the last two. Here \(P_*=\prod X_j+\sum X_j\).
  Take \(z=i\), so the angular function \(5X_1+4\) passes both
  derivative tests. The other two diagonal Hessian entries are
  two, with zero off-diagonal. This gives an ambient ordinary
  fold, with leading target on a diagonal.
* For node 4 use \(z_1=w\), again with the other two letters one,
  and put \(b_j=z_j^{1/2}+z_j^{-1/2}\). The angular function
  \(P_*=\prod b_j=4b_1\) has second derivative \(b_1\) in log
  \(w\). Take \(w=-1\) on a local square-root cover. The derivative
  tests hold. The other two Hessian entries of \(P_*\) along this
  plane are also \(b_1\). For \(d\ge2\),
  \(Q_*=e_3(X)+e_2(X)+3e_1(X)+5\) in elementary symmetric
  polynomials, with Hessian diagonals \(-22,-2,-2\) at
  \(X=(-2,2,2)\), and the square of the first log derivative of
  \(P_*\) is \(-16\). All tail mixed entries vanish. The plane
  equation gives \(b_1=(22-16c)r+O(r^2)\). Thus the other two
  entries start with \((20-16c)r\ne0\) to first order. This is
  again an ambient ordinary fold, now with axial leading line.
  For \(d=1\) this tail test fails, which is why we avoid
  selecting that entry.

Select the larger multiple, using node 1 in a tie. That convention
always avoids selecting \(\omega_4\) for distinct end entries.
If \(d>m\), §3 excludes coincidence. If \(d=m\), the selected
target is diagonal and the candidate is on node 4. Only its axial
side could give \(L=2m\). But that exposes just the axial vertex,
so the leading target is axial. This finishes the end pairs.

## 5. Comparing a strict entry with an end

Choose the strict octagon fold of §2. By §3 a coincident end must have
\(2m\ge A=3a+b\ge5\), so \(m\ge3\). We exclude this with the
compact comparison. This step uses the original normalization.

Use the short coroot axis \(2e_1\). Let \(H_\lambda\) be the
maximum of the normalized compact target coordinate
\[
   \frac{E[X\sin(\theta X)]}{E[X^2]},\qquad
   X=(\mu,2e_1),\quad \sigma^2=E[X^2]=
                  (\|\lambda\|^2+2(\rho,\lambda))/13 ,
\]
with weights sampled according to multiplicity. Equality of branches
forces equality of these heights by the
[compact comparison](EXCEPTIONAL_DOMINANCE_AUDIT.md). For detail,
the [all-weight peak proof](WALL_FOLD_F4_PARITY.md) supplies
a compact ordinary fold at the maximum for **each** weight,
including the walls. At the larger peak specialize the other
odd ramification count onto that smooth graph, now using all three
tail signs and compact conjugation. The torus specialization
works as in §1. An invariant order would be axial, excluded by
nonzero pairing. For conjugation one may take real graph coordinates
using the imaginary target frame. Odd degree leaves a fixed point
over real residue, since each extension degree stays odd and the
final residue over \(\mathbb R\) is trivial. Equivalently one
works with a conjugation-stable odd factor over complex series
and descends to \(\mathbb C\), where conjugation acts in the
usual way. The tail signs force the axis, and conjugation forces
compactness. Thus the second map would have to attain the larger
height on its own compact axis.

The estimates needed here are
\[
     \sigma H>0.60\quad\text{for strict weights},\qquad
     \sigma H<0.69\quad\text{for the ends with }m\ge3.
\]
The [checker](tools/check_wall_f4_joint.py) proves the finite
inequalities as follows. Above and including variance 15 the
first estimate follows from the all-weight peak proof. For the
second, that proof puts the maximum at \(0<\sigma\theta<1.07\).
Use the global degree-nine sine majorant on positive arguments,
pairing opposite weights. For \(s=\sigma\theta\) this bounds
\(\sigma H\) at the maximum by
\[
   \sum_{j=0}^{4}\frac{(-1)^j s^{2j+1}}{(2j+1)!}
                \frac{E[X^{2j+2}]}{\sigma^{2j+2}} .
\]
Subtract this from \(0.69\) and multiply by \(\sigma^{10}\).
The Bernstein coefficients over \([0,1.07]\), using the exact
moment polynomials of the peak proof, have positive coefficients
in \(m-7\) for node 1 or \(m-10\) for node 4, the respective
thresholds. Below variance 15 use the same axis alternant as in
the peak proof. In the variable \(\cos\theta\) the squared expression
is a polynomial. A rational test point suffices for each required
lower bound. For the upper bounds the checker excludes real roots
of the difference on \([-1,1]\) and checks the sign at zero.

Now \(\|\lambda\|^2\le A^2/8\) and \(2(\rho,\lambda)\le30 A/7\).
Check the four fundamental weights and use the triangle inequality.
For the end \(\eta\), \(13\sigma_\eta^2\ge m^2+11m\).
Consequently
\[
 \frac{\sigma_\eta^2}{\sigma_\lambda^2}
       \ge \frac{A/4+11/2}{A/8+30/7}
       > (0.69/0.60)^2
\]
using \(A\ge5\). Its compact height is strictly smaller. This
excludes coincidence between these two entries, each of which has a
unique nonconical branch.

## 6. Middle entries and ends

Order both shapes by decreasing \(A\), using \(3a+b\) on octagons
and \(2m\) on end squares. Put any end first in a tie, with node 1
preceding node 4. Then a selected middle fold cannot see odd sign
in a later end by §3, since its pole order exceeds that end bound.

Conversely select an earlier end fold of §4 and suppose it sees
odd sign in a later middle entry with coordinates \((a',b',h',k')\).
We have \(A=2d\ge3a'+b'\), so the selected entry is never
\(\omega_4\). Work over **complex** series in (1).
Both chart orders positive are impossible because that would give
the octagonal vertex line from the leading gradient. It is neither
axial nor diagonal. Thus we are again at
\(P=\tau^{-L}(f(u)+O(\tau))\), now with
\[
       L\in\{2a',a'+b'\},\qquad L<A .
\]
As in §3 a nonvanishing \(f(0)\) is impossible by the slope test.
A simple zero is impossible by the Hessian test. We need two more
observations.

**No triple angular zero.** On both edges use the pinned character
formula (3) of the [strict comparison](F4_JOINT_BRANCH.md).
The three positive shifted frequencies \(E_1>E_2>E_3\) have
\(E_1-E_2=1\), since the outside ordinary labels are zero.
Set \(x_i=E_i^2\) and \(c_i=1/\prod_{j\ne i}(x_i-x_j)\).
Writing \(t=e^s\), a triple zero of \(f\) requires at least a
triple zero of the numerator
\(\sum c_i\sinh(E_i s)/E_i\), even through denominator zeros.
The value and second derivative imply
\(\sinh(E_i s)/E_i=C\) independent of \(i\), since
\(\sum c_i=\sum c_i x_i=0\).
The first derivative implies \(\cosh(E_i s)=D+F x_i\)
for constants \(D,F\). Thus
\[
                       (D+F x_i)^2=1+C^2 x_i .
\]
Three distinct arguments force polynomial identity. Hence
\(F=C=0\) and every \(e^{E_i s}\) is the same sign. The unit
gap gives \(t=1\), impossible since the angular character at one
is nonzero.

**An exact double zero forces odd pole order if the departure is
fast enough.** Suppose \(f(u)=c u^2+O(u^3)\), \(c\ne0\).
The plane determinant after stripping \(\tau^{-2L}\) at \(\tau=0\)
is
\[
          L^2(ff''-(f')^2)=-2L^2 c^2 u^2+O(u^3).
\]
By Weierstrass preparation and the quadratic formula its two
roots are power series in \(\rho=\sqrt{\tau}\), including the
possibility of coincidence. The angular Hessian pivot after the
same entry normalization as in §3 is a unit. Thus both the target
and its kernel line are Laurent series in \(\rho\). Write \(B\)
for the pole order of the target in \(\rho\). We have \(B<2L\)
since \(f(0)=f'(0)=0\). Write \(j\ge1\) for the order at which
the projective normal leaves its limiting line in \(\rho\).
These statements can be read along the given Puiseux series,
since substitution of a parameter of positive order multiplies
all orders by that order. The selected end has normal departure
of order one, so
\[
                          A=B/j,\qquad B<2L<2A .
\]
Thus \(j=1\). But the limiting kernel line is radial, and its
angular-to-radial ratio is
\[
             -P_{ru}/P_{uu}=-L u+O(u^2,\tau)
\]
in the log frame of §3. Hence \(u\) has exact order one in
\(\rho\). Now \(P_u\) has pole order \(2L-1\) while \(P_r\) has
strictly smaller order. This forces \(A=B=2L-1\), contradicting
\(A=2d\). This finishes the middle versus end comparison.

## 7. Passing to the product

For each entry use a general meridian on its selected irreducible
branch. If \(\omega_4\) is present it is last. There use its
[compact odd branch](WALL_FOLD_F4_PARITY.md). By §§2–6 the
meridian signs are triangular with ones on the diagonal in
\(\mathbf F_2\). This gives the full product of signs on the
ordered base. No assumption that every later meridian acts
trivially on earlier sheets is needed.

Each individual projection is symmetric, of degree at least
five by the cited individual proofs. For such groups full
independent signs suffice. Induct on the list. If the final
subdirect product were proper, Goursat's lemma would give a
nontrivial common quotient of the last symmetric group and the
preceding product. Every nontrivial quotient of that symmetric
group has a sign quotient. The induced equality of nonzero
characters to the group of order two would contradict independent
signs. This proves the result on the ordered base. The other bases
follow by the same comparison as in the strict theorem.

These conclusions allow arbitrary **lists** in the stated range.
We do not deduce joint independence for the other walls from the
[individual finite-exception theorem](WALL_F4_THREE.md).
The extension linked above handles arbitrary positive rescalings,
which the compact estimate in §5 does not cover on its own.

Run `sage -python tools/check_wall_f4_joint.py` for the exact checks.
Besides the compact estimates the checker verifies the two hyperbolic
identities symbolically. It computes full F4 weight moments for the
end folds and middle layers in small degrees. This includes the failed
first tail test at the fourth fundamental weight. It also checks
simple and double root bounds on actual pinned B3 and C3 characters.
