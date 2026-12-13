# Independent review of the simultaneous F4 argument

## Conclusion and scope

I found no gap in the independent-sign argument of
[the all-weight proof](WALL_F4_JOINT_ALL.md). Its earlier inputs
are [the first wall comparison](WALL_F4_JOINT.md) and
[the strictly dominant comparison](F4_JOINT_BRANCH.md).
Here is a second route with a stronger scale statement. In
particular the independent-sign conclusion can be obtained without
using irreducibility of the end Jacobians or the compact moment
estimates for unbounded weights.

**Independent-sign theorem.** Use complex simply connected F4,
with character lattice equal to the root lattice. For any finite
list of nonzero dominant integral highest weights and constants
\(\kappa_\lambda\in\mathbb C^\times\), consider the maps
\[
          t\longmapsto D P_\lambda(t),\qquad
          P_\lambda=\kappa_\lambda\chi_\lambda .
\]
Here \(D\) means logarithmic differentiation and the target frame
is common to all entries. Identify two entries only when their
weights agree and their constants agree up to sign. Then the
permutation signs of the inverse points are independent on the
ordered Cartan. In particular, **if** the single-entry groups are
symmetric, the joint geometric group on these entries is the
direct product of the symmetric groups. The product conclusion
then holds also on the simultaneous Weyl quotient and Lie algebra
bases. Restore identified entries diagonally, using inversion
for a change of sign.

The [Kostant–Michor construction](https://arxiv.org/abs/math/0109066)
and [Rogers's weight formula](https://arxiv.org/abs/1701.01538)
give the torus maps of interest after fixed target identification
and positive trace normalization. Arbitrary complex scalings above
are extra target homotheties. They are not an assertion about
which coefficients occur as trace normalizations. Every character
here is self-dual since \(-1\) belongs to the Weyl group, explaining
the sign identification. The comparison and proof below are project
deductions. No literature priority is asserted.

The independent work here includes the direct end comparisons
of §§3–4 and a determinant calculation for the changing pin in
§6. The geometric and octagonal arguments audit existing proofs.
No individual alternating or symmetric group computation is used
to obtain the signs. The product implication is conditional only
on the separate individual results. We do not determine how many
critical points lie over a general branch value.

## 1. From an odd sign to a point with prescribed conormal

In standard orthogonal coordinates write
\(\lambda=(a,b,h,k)\), \(a\ge b+h+k,\ b\ge h\ge k\ge0\).
The simple roots are \(e_2-e_3,e_3-e_4,e_4\) and
\((e_1-e_2-e_3-e_4)/2\). Let the two independent tail sign
changes act on positions three and four. Their entire fixed
torus has character lattice with basis
\(-\beta_1=(e_2-e_1)/2,\ -\beta_2=-e_2\). Indeed the differences
under these signs include \(e_3,e_4\) by using half roots,
and these generate the full tail sublattice. Denote the two
letters by \(z,w\). Similarly the three signs on positions
two through four have fixed torus with character generator
\(e_1/2\). Both computations use the actual lattice, including
any possible torsion in the quotient. There is none here.

We justify the specialization used throughout. A nonzero character
of the indicated highest weight has positive definite moment
matrix at the identity before multiplication by its scale,
since the weight orbit spans. Thus its gradient is dominant and
generically finite. Suppose an ordinary ambient fold fixed by the
signs has target \(T\) and normal \(v\) in the fixed subspace.
An ordinary fold means a corank-one differential with the kernel
transverse to its smooth critical divisor and nonzero second
normal derivative. We use either a constant point on the fixed
axis with nonzero target, or a fixed-plane point over
\(K=\mathbb C((\epsilon))\) with nonconstant projective target.
In the latter case \(v\) annihilates \(T'\). Hence \(v\cdot T\ne0\),
since \(T,T'\) are independent in that plane. On the axis
\(v\cdot T\ne0\) directly. The algebraic branch is nonconical,
since a conical branch has its radial vector tangent on every
smooth local graph, by closure from general smooth points.

At a general point of this branch no candidate map can have
escape, by the [log residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The sign of a meridian for a candidate is consequently the parity
of the geometric count of critical inverses, each weighted by
its generic ramification index minus one. This is the ordinary
one-variable inertia calculation transverse to a general smooth
branch point in characteristic zero. Only critical components
dominating the branch enter. Each is generically separable onto
the branch. Its tangent image at a general point therefore equals
the target tangent hyperplane. The full differential, being
singular there, has that same image.

**Specialization claim.** An odd count yields a point fixed by
the signs over complex Puiseux series, or over \(\mathbb C\) in
the constant case, satisfying
\[
                         DP=T,\qquad D^2P\,v=0.                   \tag{1}
\]
If the resulting point is itself an ordinary fold, its full
ambient image germ must agree with the selected one. In the
self-comparison, if the sign exponent were even we could instead
discard the selected critical section of weight one, and apply
the claim to the odd remainder. This point could not then be the
discarded one.

Here are the details needed for this use of
[weighted parity](WEYL_PARITY_AUDIT.md).

1. Use the smooth graph of the selected fold. Vary three
   independent output coordinates, taking eigenvectors for the
   signs, and solve for the remaining fixed coordinate. Use
   formal power series over the field of the fold. Their generic
   point is generic on the algebraic branch since the three free
   coordinates are independent. The graph and selected section
   are invariant by uniqueness of the ordinary fold germ.
2. Pass to the iterated Laurent series field in the three
   variations. The sign group acts semilinearly and preserves
   each valuation. The generic finite separable critical fiber
   splits into field factors, counted with the indicated weights.
   Odd total degree requires an invariant factor of odd weight
   and odd degree. This does not assume that a fixed geometric
   point descends to the original field.
3. Take residues successively. Completeness gives a unique
   extension of each discrete valuation, and degree equals
   ramification index times residue degree in residue
   characteristic zero. The residue extensions stay odd and
   the actions descend. An escaping character order would
   give an invariant nonzero cocharacter \(u\). Indeed the
   extended valuation is preserved. The Laurent chain rule
   for \(dP=DP\cdot d\log t\) says \(u\cdot\overline{DP}=0\),
   by taking the logarithmic residue. This works in each
   complete equal-characteristic field using a uniformizer
   and coefficient field. The target is regular in the
   variations, so this would still give \(u\cdot T=0\).
   No fixed nonzero cocharacter annihilates the specified
   target. Thus every step stays inside the torus.
4. In the last residue the sign group is linear over the base
   field and acts trivially, since the automorphism group of
   an odd-degree extension has odd order. Complex Puiseux
   series suffice. The generic conormal condition specializes
   because the chosen graph normal is regular in the variations.
   Symmetry of the log Hessian gives (1).
5. At a limiting ordinary fold the three independent outputs
   together with the critical determinant are local coordinates
   on the source. Their Jacobian is invertible by transversality
   and the particular conormal in (1). The implicit section
   over the last residue hence lifts uniquely through each
   reverse valuation step, by Hensel lifting. Equivalently take
   its formal expansion over the finite extension of the final
   residue, lifting the finite separable coefficient extension
   at each step by Hensel's lemma. The remaining output agrees
   in the iterated field, so agrees as a formal graph in all
   three parameters. This proves the assertion about the germ
   and forbids a second section specializing to the discarded
   fold.

The hypothesis is the parity of the ramified **ambient** fiber.
A parity count of a two-variable gradient alone would not give
this claim.

## 2. Comparison invariant and ordering

A decreasing nonnegative functional in the first two coordinates
is dominant in F4. The projected polygon is therefore the signed
permutation polygon of \((a,b)\). It is square on the end rays
\(d\omega_1,d\omega_4\) and otherwise octagonal with \(a>b>0\).
Order by decreasing
\[
 A=2d\ \text{on the ends},\qquad
 A=d_1+d_2=3a+b,\quad d_1=2a,\ d_2=a+b\ \text{on octagons}.
\]
Put ends first in a tie with node 1 before node 4. At \(\omega_4\)
use decreasing absolute scale. Other ties are arbitrary.

Except at \(\omega_4\) we select fixed-plane ambient folds
whose targets have pole \(A\). Both the projective target and
its projective normal leave their limiting lines at order one.
In testing (1) we may move the candidate valuations into the
plane chamber by signed permutations, moving the target and
normal in the same frame. Both chart orders are then nonnegative,
at least one positive because \(DP\) diverges.

We also compare the second differential of the graph in a
unit tail output direction. Prescribe a line in the three free
outputs varying just this direction. Its lift to the branch
is a curve \(T(s)\) whose first derivative is that same tail
direction. Let \(T_*\) be a plane component with full pole
and normalize \(v\) to have a nonzero finite limit. At an
ordinary fold with scalar invertible tail Hessian \(H_0\)
in orthonormal coordinates the invariant used in the all-weight
proof is
\[
         \mathcal B=T_*\, v\cdot T''(0)
                    =T_* D_v H_0/H_0^2 .                         \tag{2}
\]
Indeed simultaneous tail negation and uniqueness of the lift
**on the critical divisor** force its first source derivative
to be purely in the tails, of length factor \(1/H_0\).
Differentiating the gradient a second time and pairing with
\(v\) kills any source acceleration. Hold \(v\) fixed in
\(D_v\). The scalar tail form follows from signed permutations.
Changing the orthogonal tail frame by a common constant or
normalizing the conormal by a unit does not change the order
in (2). Identical ambient germs give the same order.

## 3. An independent B3 edge obstruction

We need the end-edge facts of §3 of the first wall comparison.
For an end candidate \(m\omega_1\) or \(m\omega_4\), both chart
orders cannot be positive. At the vertex, with the radial
factor stripped, the first angular correction is \(5w\) or
\(4z\), respectively. Its angular second derivative at **fixed
centered radial coordinate** has the same order and is nonzero.
All higher radial grades contain \(w^2\) or \(z^2\) respectively
in the corner polynomial. The radial pivot is a unit and its
correction to that angular entry is higher order. Thus (1)
cannot hold.

On an open edge use a radial parameter \(r\) of positive order
and a unit angular letter \(x\), writing
\(P=r^{-L}(f(x)+O(r))\) up to scale. The radial order \(L\)
is at most \(2m\). Axially use \(r=z w^{1/2}\) and \(x=w^{-1}\).
Diagonally use \(r=zw\) and \(x=z^{-1}\). The square root is
local. These centered variables remove angular monomials
from the leading Levi characters. The corresponding values
of \(L\) are \(2a\) and \(a+b\).

An exposed vertex gives constant \(f\). The two nonconstant
possibilities are the B3 character of weight \(m\omega_1\)
on the axial side of node 1 and the C3 character of weight
\(m\omega_1\) on the diagonal side of node 4, evaluated at
\((x,1,1)\). Both have only simple zeros. To check the latter
assertion, put \(x=e^{2s},\ n=2m+5,\ j=3\) in B and
\(x=e^s,\ n=m+3,\ j=2\) in C. With
\(c=(n^2-1)/(j^2-1)\) the numerator is proportional to
\[
     \sinh(ns)/n-c\sinh(js)/j+(c-1)\sinh s .
\]
This follows from the Weyl alternant or the generating functions
below. At \(x=1\) the character is positive. At \(-1\) the B
numerator is a nonzero multiple of
\(\pm 1/n+c/3+c-1\), while in C its derivative is proportional
to \((-1)^n-2c+1\ne0\) and the denominator has a simple zero.
At a putative remaining double zero substitute the numerator
and derivative equations into
\(\cosh^2(ns)-\sinh^2(ns)=1\). For \(b=\cosh s\) the results are
\[
    (n^2-1)b^2=n^2-4\quad(\mathrm B),\qquad
    (n^2-1)b^2+2b+2-n^2=0\quad(\mathrm C).
\]
In B, \(x+x^{-1}=4b^2-2\) would be rational nonintegral.
In C, \(n^4-3n^2+3\) lies strictly between
\((n^2-2)^2\) and \((n^2-1)^2\), so \(2b\) would have
nonintegral trace \(-4/(n^2-1)\). Both contradict integrality
since \(x^m f(x)\) is monic integral with constant one.

A simple zero makes the leading plane Hessian invertible,
by its determinant \(-L^2(D_x f)^2\) there. If \(f\ne0\)
at the angular limit, radial output has full leading order
and the slope is \(S_0(x)+O(r)\) with \(S_0=D_x f/(Lf)\).
The normalized Hessian equation gives \(D_x S_0=O(r)\)
on the arc. Thus \(S_0(x)\) differs from its limiting value
by \(O(r)\) as well, by the one-variable Taylor expansion,
including when constant. First-order projective departure of
the selected target implies \(\operatorname{ord}_\epsilon r\le1\),
hence \(A\le L\). This also works for any nonvanishing leading
face on an octagonal candidate.

### The derivative obstruction needed for the same end

**Lemma.** In the B3 case just described,
\(G_m(x)=x^m f(x)\) has squarefree derivative for every \(m\ge1\).

The generating function in \(m\) is
\[
 \sum_{m\ge0} G_m(x)t^m
       =\frac{1-x^2t^2}{(1-xt)^5(1-x^2t)(1-t)}
\]
by the symmetric powers of the vector representation and
removal of the trace. In C3 the analogous series omits the
numerator and changes the exponent five to four. In particular
\(G_m\) has nonnegative symmetric coefficients and extreme
coefficients one. Write \(n=2m+5,\ A_1=n(n^2-1)/24,\
B_1=n(n^2-9)/8\). By the sine formula or summing this rational
series, \((x-1)^5G_m(x)=U(x,x^m)\), where
\[
  U(x,w)=w^2 x^5-1-A_1 w(x^4-x)+B_1 w(x^3-x^2).
\]
The values \(x=0,1\) cannot be repeated critical points.
For \(m=1,2\) the polynomials are
\(1+5x+x^2\) and \(1+5x+15x^2+5x^3+x^4\), with
squarefree derivatives.

Suppose \(m\ge3\). Set \(\mathcal D=x\partial_x+m w\partial_w\)
and \(V=(x-1)\mathcal D U/x-5U\). A repeated critical point
requires \(V=\mathcal D V/w=0\) at \(w=x^m\).
For \(z=(m-1)(x-1)\) define
\[
 \begin{aligned}
 Q_m(z)={}&72(m-1)^2-4(m-1)(11m-32)z
                +4(5m^2+2m+38)z^2\\
          &-(11m^2+49m+78)z^3+2(m+2)(m+3)z^4 .
 \end{aligned}
\]
The quadratic-linear resultant in \(w\) is
\[
 \operatorname{Res}(V,\mathcal D V/w)=
   -\frac{m(m+1)(m+2)(m+3)(m+4)(2m+5)^2}{36}\,
             x^4(x-1)^5\,\frac{Q_m(z)}{(m-1)^2}.
\]
Thus \(Q_m(z)=0\). It has no nonpositive real roots and positive
ones give \(G_m'(x)>0\). Its signs at \(2,23/10,18/5,15/4\)
are \(+,-,-,+\), as is seen by expanding in \(m-3\).
If a nonreal pair remains, the other two roots lie respectively
in \((2,23/10)\) and \((18/5,15/4)\). The sum of all four
exceeds \(53/10\) by the displayed coefficients. Hence for a
nonreal root
\[
      \Re z>-3/8,\qquad
      |z|^2< \frac{5(m-1)^2}{(m+2)(m+3)} .
\]
The second inequality uses the product of the roots. Write
\(x=r e^{i\theta}\), taking the conjugate if needed. Then
\(\log r>-3/(8m-11)>-1/m\) and
\(0<\theta<16\sqrt5/(13m)<\pi/m\), since
\(\Re x>1-3/(8(m-1))\ge13/16\).

Write \(c_j=[x^{m+j}]G_m=[x^{m-j}]G_m\). Pairing symmetric
terms gives
\[
  \Im\big(e^{-im\theta}xG_m'(x)\big)
   = r^m\sum_{j=1}^m c_j
       \big((m+j)r^j-(m-j)r^{-j}\big)\sin(j\theta)>0.
\]
Indeed all sines are positive, \(c_m=1\), and for \(j<m\)
use \(\log((m+j)/(m-j))>2j/m\). This proves the lemma.

For the axial B3 face to give a diagonal limiting target one
needs \(D_x f=\pm m f\), since its two orthogonal leading
components are \(m f,D_x f\). The Hessian equation also gives
\(D_x^2 f=m^2 f\). Thus \(x^{\mp m} f\) has vanishing first
and second derivatives. Inversion exchanges the signs because
\(f(x)=f(x^{-1})\). The lemma rules out this competition.

## 4. Direct selection and separation on the ends

For node 1 take \(r=zw,\ t=z\) and for node 4 take
\(r=z w^{1/2},\ t=w\). This reverses the angular letters
relative to §3. Set \(L=2d\). In the centered chart write
\[
         P=\kappa r^{-L}(1+rP_*(t)+r^2Q_*(t)+O(r^3))
\]
on the fixed plane. The separate tail derivatives below are
taken on the ambient map, using the centered frames of
[the end calculation](WALL_FOLD_F4_END.md), §1.

* On node 1 use \(t_0=i\). The C3 first layer is
  \(X_1X_2X_3+X_1+X_2+X_3\), \(X_j=t_j+t_j^{-1}\).
  Its plane value is \(5X_1+4\). The second layer is
  \(1+\chi_{\mathrm{Ad},C3}\) for \(d=1\), and
  \(1+\operatorname{Sym}^2 P_*\) otherwise. Indeed the extra
  grade-two root is the highest root, and only at \(d=1\)
  does the shifted numerator enter, in which case the zero
  layer of the adjoint gives the formula directly.
* On node 4 with \(d\ge2\) take \(t_0=-1\) and its local square
  root \(i\). Here \(P_*=\prod b_j\) for
  \(b_j=t_j^{1/2}+t_j^{-1/2}\). Its plane value is \(4b_1\).
  The second layer is the sum of the B3 vector character and
  the spin symmetric square, or \(e_3(X)+e_2(X)+3e_1(X)+5\).
  The seven extra grade-two roots give the vector character.

In both rows the angular second derivative of \(P_*\) has a
simple zero at \(t_0\) and \(p=D_tP_*(t_0)\ne0\). After stripping
\(\kappa r^{-L}\), eliminating the radial pivot and dividing by
\(r\), the plane critical equation reads
\[
   D_t^2P_*+r\big(D_t^2Q_*-((L-1)/L)^2(D_tP_*)^2\big)+O(r^2)=0 .
\]
Hence \(t=t(r)\) is uniquely determined near \(t_0\). Use
\(r=\epsilon\). In the normalized plane Hessian the mixed
entry has nonzero linear term \((L-1)p r\), using
\(D_r=-r\partial_r\). This gives first-order departure of the
kernel from the angular direction. The normalized third derivative
on it starts with \(rD_t^3 P_*\ne0\) to first order.
Tail entries separate by symmetry. For node 1 they start in
order one with coefficient \(2\), of nonzero angular derivative
\(8i\), in the C3 frame. For node 4 the diagonal second derivatives
of \(Q_*\) at this point are \(-22,-2,-2\) and \(p^2=-16\).
The plane equation gives \(b_1=(22-16((L-1)/L)^2)r+O(r^2)\).
Thus both tail entries have order two with nonzero coefficient
\(20-16((L-1)/L)^2\), whereas their kernel derivatives have
order one. This proves ordinary ambient folding and gives
\[
                   \operatorname{ord}_\epsilon\mathcal B
                      =-1\text{ on node 1},\quad -3\text{ on node 4}.
                                                                    \tag{3}
\]
The leading target is diagonal on node 1 and axial on node 4.

Consider any competing end at this or a later place in the
ordering, including another section of the selected end itself.
By §3 its label \(m\) satisfies \(2d\le L_{\rm cand}\le2m\).
Thus \(m=d\). In a tie between different ends the selected one
is node 1. Only the axial side of node 4 could reach height
\(2d\), and it has axial leading line. For the same end,
the only remaining possibilities are the selected centered
vertex charts. Indeed on node 1 the other edge was excluded by
the B3 derivative lemma. The stabilizer of the limiting line
in signed plane permutations is generated by overall inversion
and a reflection fixing the radial direction. We may therefore
place the candidate in the same chart using just the identity
or inversion. Its target then equals \(\sigma T\), \(\sigma=\pm1\).

Use the plane outputs \(R=D_r P,\ U=D_t P\), and slope \(S=U/R\).
Put \(a_*=P_*(t_0)\), \(q=D_tQ_*(t_0)\). Along the critical
curve, since \(D_t^2P_*(t_0)=0\),
\[
 \begin{aligned}
 S &= (p/L)r+O(r^2),\\
 R S^L &= \kappa L(p/L)^L
       \left(1+\left[Lq/p-(L-1)^2 a_*/L\right]r+O(r^2)\right).
 \end{aligned}                                                     \tag{4}
\]
In particular the projective departure has order one. The
candidate must approach a zero of \(D_t^2P_*\), hence the
same point at node 4 with our choice of local square root,
or \(i,-i\) at node 1. The leading term of (4) forces
\(\kappa_{\rm cand}=\sigma\kappa\), since \(L\) is even and the
possible \(p\)'s differ by sign. At node 1 we must distinguish
the two points. Here \(p=\pm10i,\ a_*=4\) and \(q/p=4/5\)
for \(d=1\), \(4\) otherwise. For the adjoint use the term
\(X_2+X_3=4\) in its derivative with respect to \(X_1\) at
\(X_1=0\). For the symmetric square use
\((P_*^2+P_*(t_1^2,t_2^2,t_3^2))/2\). The bracket in (4)
is nonzero in both cases. The coefficient linear in \(S\)
therefore distinguishes \(p\) from \(-p\), because
\(r=L S/p+O(S^2)\). With the same \(p\), the slope fixes \(r\)
and then \(t\) uniquely. In the self-comparison \(\sigma=1\),
so we obtain precisely the discarded section. Thus an end
competitor cannot supply an odd remainder or an odd sign at
any later end. No branch uniqueness input was used.

### The fourth fundamental weight itself

This entry can be ordered last, apart from copies at other
scales. Use all three tail signs. The 26 weights of the minimal
representation are the short roots and two zeros. On the
fixed axis with letter \(s=e^{i\theta}\) for \(e_1/2\) its
character is
\[
                       8+s^2+s^{-2}+8(s+s^{-1}).
\]
Write \(c=(s+s^{-1})/2\). The critical equation on that axis
is \(2c^2+2c-1=0\). Choose \(c_+=(-1+\sqrt3)/2\) and
\(0<\theta<\pi\). The critical point is simple, the three
transverse diagonal entries before scaling are \(2+4c_+\),
and the axial target is nonzero. It is an ambient ordinary
fold. The two critical possibilities \(c_\pm=(-1\pm\sqrt3)/2\)
give unscaled target magnitudes proportional to
\[
                     |c_\pm+2|\sqrt{|1-c_\pm^2|}.
\]
This formula includes the noncompact torus points over \(c_-\).
Since \(1-c_\pm^2=\pm\sqrt3/2\), the first magnitude is
strictly larger. For \(c_+\) the two points give opposite
values. By decreasing absolute scale, no later copy can
give the chosen value unless its scale agrees up to sign,
and in the same entry there is only the chosen point.
The axis case of §1 gives the required odd sign and separation.

For the original positive scales, there is also a short way to
handle repetitions if one retains the old end inputs. A unique
nonconical branch cannot be preserved by a positive homothety
other than one. Its powers would be Zariski dense in the scalar
group and the branch would be a cone.

## 5. Audit of octagonal corners

For clarity we record the details needed from
[the strict proof](F4_JOINT_BRANCH.md), §§1, 3 and 6,
when the chamber has walls. Center the plane letters keeping
the pure orthogonal tail logs \(t=(t_3,t_4)\). Put
\(U=z^{-d_1}w^{-d_2}\). Then
\[
 P=\kappa U H(t)\big(1+z V_1(t)+w V_2(t)+O((z,w)^2)\big).
\]
Here \(H\) is the B2 character of weight \((h,k)\). The two
first ratios are the spin and vector characters, respectively,
at nodes 4 and 1. If the ordinary outside label is zero,
subtract the Cartan summand from the product with \(H\)
before dividing by \(H\). Both rules follow independently
from the two degree-one slices of the Weyl formula. If a
subtraction occurs then \(H\ne1\). The residual character is
nonzero by the deficit computation below, so both ratios
are positive at all real tail logarithms.

Set \(\lambda_0=(a,b)=\sum d_i\beta_i\),
\(v=v_0+\epsilon v_1\) with \(v_0\ne0,\ \lambda_0(v_i)=i\)
for \(i=0,1\). On the fixed plane solve \(D^2P\,v=0\).
Write \(X_i=z_i V_i(0)\beta_i(v_0)\), \(z_1=z,z_2=w\).
The linear equations are
\[
      X_i=d_i(X_1+X_2-\epsilon).
\]
Their unique solution gives \(X_i=d_i\epsilon/(A-1)+O(\epsilon^2)\)
on the analytic lift. This uses only \(A>1\) and nonzero
\(\beta_i(v_0)V_i(0)\). The normalized third derivative in
the kernel has first coefficient
\(-\sum d_i\beta_i(v_0)^2/(A-1)\ne0\) after removing
\(\kappa U H(0)\), using a real \(v_0\).
The target has pole \(A\), interior limiting line
\((a,b)\), and projective departure of order one. Indeed its
two simple components divided by \(d_i\) differ to first
order since \(\beta_1(v_0),\beta_2(v_0)\) have opposite signs.
The normalized pairing with \(v\) starts with
\(-\epsilon/(A-1)\).

For \(H\ne1\) the tail second moment at zero is positive
definite. Its kernel derivative after division by \(\kappa U\)
has order at least one, giving \(\mathcal B=O(\epsilon)\).
For \(H=1\) both outside labels are positive. The first
tail Hessian term in these units is
\(\sum c_i z_i V_i(0)\) with \(c_1=1/4,\ c_2=2/5\).
It cannot cancel since \(c_2/c_1\) is not a rational square,
whereas the ratio of the two other multipliers to first
order is \(-d_1^2/d_2^2\). The kernel derivative has first
coefficient \(-\sum c_i d_i/(A-1)\ne0\). Thus the fold is
ordinary also in this case, with
\(\operatorname{ord}_\epsilon\mathcal B=-1\).

An end candidate for this selection has \(2m<A\) by ordering
and is excluded by §3. For an octagonal candidate with both
chart orders positive, its leading target is a single vertex
line, excluding an end selection. Its vertex monomial has
pole exactly \(A\). At the candidate the normalized pairing
\(v\cdot DP/U\) has order one, and by (1) both chart log
derivatives of this polynomial, holding \(v\) fixed, are
\(d_i\) times itself using the candidate exponents. Hence
both chart orders are at most one. Ordering by height forces
equality in each and in the heights. Matching limiting lines
gives identical \(a,b\). Only identity or overall inversion
is now possible in the plane chamber. The prescribed normal
equations are unchanged by overall sign of the normal.
They have the unique corner solutions just described, even
among complex Puiseux series. In the same-entry test the
opposite orientation cannot occur since the prescribed
target is nonzero.

For different entries the first chart coefficients are real
of the same respective signs for both solutions. The vertex
exponents are integral on the true plane lattice. Thus matching
the leading outputs forces \(\sigma\kappa_{\rm cand}/\kappa\)
positive real, with \(\sigma\) the transported target sign.
When \(\sigma=-1\), choose full inversion on all four
coordinates, which has the required plane action and also
negates the tail outputs. Thus we may replace the transported
candidate potential by \(\sigma P_{\rm cand}\) and divide both
potentials by \(\kappa\), preserving ambient graph equality.
By (2) one trivial and one nontrivial tail character cannot
match. Two trivial tails already mean equal weights, so the
prescribed solution determines the scale too.

For nontrivial tails, equality of ambient graph germs is
essential. To see the implication explicitly write \(F_i'\)
for the negatives of the \(z,w\) log derivatives and use
\[
 Y_*=F_1'/d_1,\quad W=F_2'/(d_2 Y_*)-1,\quad
 \xi=F_{\rm tail}/Y_*,\qquad X=z V_1/d_1,\quad Z=w V_2/d_2.
\]
The leading critical equation for the output coordinates
\((dY_*/Y_*,dW,d\xi)\) is
\((d_1 Z+d_2 X)\det D^2\log H=0\) up to sign.
The tail dependence of \(V_i\) gives no linear correction
since the \(dW\) row and the plane entries of \(d\xi\) both
start in positive degree. The determinant is nonzero at the
tail origin. Consequently \(W=X-Z+O((z,w)^2)\) and \(\xi\)
are local coordinates on the critical closure,
\(X=d_1 W/A+O(W^2)\), \(Z=-d_2 W/A+O(W^2)\).
The regular extensions of \(W^A Y_*\) agree at the two
corners. Indeed translate \(W\) by its common fold value,
of positive \(\epsilon\)-order, and use equality of the
graphs over the Laurent field. Translating back in the
completed ring over \(\mathbb C[[\epsilon]]\) proves the
claim. This step would fail if one compared only the
one-parameter values.

The values at \(W=0\), after removing a common constant, are
\[
         C H(t_H(\xi)) V_1(t_H(\xi))^{d_1} V_2(t_H(\xi))^{d_2},
                 \qquad t_H=(\nabla\log H)^{-1},
\]
where \(C>0\) denotes the adjusted scale. These functions are
positive analytic on the real interiors of the weight polygons
of \(H\). The log character is strictly convex by the covariance
formula, and subtracting the linear form of an interior point
gives a coercive function, proving the inverse assertion.

The positive axis and diagonal recover the distances given by
\(h\) and \(h+k\). On either ray symmetry and strict convexity
keep the inverse on the same ray, going to infinity at the
boundary. For a subtracted coefficient the top deficit relative
to the two highest weights is the attachment root if its
ordinary label on \(H\) is positive. Indeed restriction to
the other simple face cancels and at this root multiplicity
drops from two to one. Otherwise both simple deficits are
necessary and their sum occurs. At that sum the product has
coefficient three and the Cartan summand two, by the first
simple strings and the root equal to their sum. With simple
roots \(e_3-e_4,e_4\) this gives axis growth rates for \(V_1,V_2\)
in \(\{1/2,-1/2\},\{1,0\}\), respectively. Thus the total
rate is \(h\pm a\) or \(h\pm a+(a+b)\), always nonzero
because \(h\le b<a\). On the diagonal the two rates are
nonnegative and the \(H\) rate is positive. Positivity of
weight coefficients prevents cancellation of any leading
rates. Different distances on either ray would force a positive
finite value to equal a function approaching zero or infinity.
So \(h,k\) agree. Evaluation at zero identifies the adjusted
scales, as required.

## 6. Audit of an octagonal competitor on an edge

This is the only remaining location for (1). Use the centered
axial and diagonal coordinates of §3. The angular argument is
\(x=x_0 e^u\). Write \(D_r=-r\partial_r,\ D_u=\partial_u\).
For the candidate \(L=2a'\) or \(a'+b'\) is strictly smaller
than the chosen \(A\). A nonvanishing leading angular character
\(f(u)\) is impossible by the slope test in §3, and a simple
zero by its leading determinant. We check each higher order
because a higher angular zero need not imply a persistent
zero of the full character.

### Double zeros

For \(f\) of exact order two, the leading plane determinant
\(L^2(ff''-(f')^2)\) has order two as well. Weierstrass
preparation and the quadratic formula give \(u\) as a power
series in \(\eta=\sqrt r\). Both the target and its normal
line are Laurent in \(\eta\), since the angular pivot is a
unit after normalization. Write \(B\) for the target pole
order and \(j\) for the normal departure order in \(\eta\).
Then \(B<2L\), and \(A=B/j\) by the exact normal departure
of the selection. Thus \(j=1\). The kernel's angular-to-radial
ratio is \(-Lu+O(u^2,r)\), so \(u\) has order one in
\(\eta\). The leading target is angular with \(A=2L-1\).
This excludes octagonal selections by the limiting line and
end selections by parity of \(A\).

### Higher zeros and the first changed coefficient

Write \(p_i\) for the shifted Dynkin labels of the candidate.
The retained face is B3 axially and C3 diagonally. Let
\(p=p_4\) or \(p_1\) respectively. In either case \(L>p\)
for every octagonal candidate, directly by substituting the
four fundamental weights. The shifted frequencies are
\[
 \begin{array}{c|ccc}
       & E_1-E_2&E_2-E_3&E_3\\\hline
  \mathrm B &p_1&p_2&p_3/2\\
  \mathrm C &p_4&p_3&p_2 .
 \end{array}
\]
The full centered Weyl expansion, now with tail logs
\(\mathbf y=(y_2,y_3)\), is
\[
 \kappa^{-1}r^L P
     =V(r,u,\mathbf y)\big(f(u,\mathbf y)
                   +r^p B(u,\mathbf y)+O(r^{p+1})\big),\quad V=1+O(r).
\]
Grouping the numerator over the retained Weyl group and
removing its denominator gives genuine Levi characters even
where that denominator vanishes. Centering removes the entire
orthogonal exponent. The remaining inverse denominator is
\(V\), a common unit. The first nonidentity coset has precisely
the omitted simple reflection, since the first omitted cost
is at least \(p\), with equality allowing only commuting
earlier steps absorbed into the retained group. Its three
frequencies are all raised by \(p/2\) or \(p\), respectively.
\(B\) includes the numerator sign.

In the pinned one-variable specialization the sine numerator
and denominator, up to constants, are
\[
    \sum_i c_i \sinh(E_i s)/E_i,\qquad
    D=(x+x^{-1}-2)^2
          \begin{cases}
             x^{1/2}-x^{-1/2}&\mathrm B,\\
             x-x^{-1}&\mathrm C ,
          \end{cases}
\]
where \(s=\log x,\ c_i=1/\prod_{j\ne i}(E_i^2-E_j^2)\).
A triple or higher zero forces the three phases \(x_0^{E_i}\)
to be the same sign. The value and second derivative equations
make the three \(\sinh(E_i s)/E_i\) equal to one constant \(C\).
The first derivative makes the three \(\cosh(E_i s)\) affine
in \(E_i^2\). Squaring that affine function gives \(1+C^2 X\)
at three distinct \(X=E_i^2\), hence identically. The common
sign condition follows. The point \(x_0\) is a root of unity
of order \(n>1\). At one the pinned character has nonzero
dimension, choosing the lift at the identity.

If the first changed frequencies still have a common sign,
the conditions are
\[
   n\mid p_1,p_2,p_3,p_4\quad(\mathrm B),\qquad
   n\mid 2p_1,2p_2,p_3,p_4\quad(\mathrm C).
\]
Both conditions are Weyl invariant by the reflection matrices.
In the second, the double bond doubles the long coefficient
when updating a short label. Thus every retained coset has
the same vanishing order \(m=5-\operatorname{ord} D\),
since \(\sum c_i E_i^4=1\), and \(\operatorname{ord} D\)
is zero or one. On the plane the normalized potential is
\(u^m\) times a unit. The plane determinant after normalization
is \(u^{2m-2}\) times a unit by its leading coefficient
\(-mL^2\) times the square of the unit value at the origin.
At \(u=0\) the plane gradient vanishes. This excludes persistence.

Otherwise \(D(x_0)\ne0\), since a diagonal pin at \(-1\)
would persist. In the three-letter sine alternant the angular
row of the old numerator is, up to a common sign, its row
at \(e^u\). Comparing with the denominator at the identity
and at the pin gives a unit times
\(u(u^2-y_2^2)(u^2-y_3^2)\). Indeed the numerator at the
identity is its denominator times a character of nonzero
dimension. Cancel the two identical tail factors and the
tail Vandermonde to obtain these remaining zeros. Hence
\[
       f(u,0)=C u^5+O(u^6),\quad
       f_{y_2 y_2}(u,0)=-2C u^3+O(u^4),\qquad C\ne0.
\]
For \(B\) the three phases still agree but are no longer
signs. Its numerator constant is nonzero by the positive
second divided difference of \(X^{-1/2}\). Its derivative
is zero by \(\sum c_i=0\), with the new frequencies.
Thus \(B_0=B(0,0)\ne0\) and \(B_u/B_0=-D_s/D\) at the pin.
This ratio is imaginary and can vanish only at the axial
pin \(-1\). Indeed the two log denominator derivatives are
\((5/2)\coth(s/2)\) and \(2\coth(s/2)+\coth s\).
Vanishing of the latter would require the algebraic integer
\(x_0+x_0^{-1}\) to be \(-4/3\).

### Critical balances and independent pin identity

Normalize the plane determinant by \(r^{2L}/\kappa^2\).
Direct differentiation gives
\[
    -5L^2 C^2u^8+20C(L-p)^2 B_0 u^3r^p
       +O\big((u,r)(u^8,u^3r^p),r^{2p}\big).
\]
If \(u^3\) is larger than \(r^p\) in the valuation sense,
the two displayed terms must balance and \(u^5\) has the
order of \(r^p\). The leading target is angular, so the
selection is an end. The angular pivot and scalar tail
entry in normalized units start with \(20Cu^3\) and
\(-2Cu^3\). The kernel is
\(D_r+(-Lu/4+o(u))D_u\). Along it the logarithmic rates of
the two balancing terms differ by \(5L/4-p\ne0\), while
the errors remain higher. Thus the competitor is an ordinary
fold. The derivative of the tail entry is \(O(r^{-L}u^3)\)
and the target has order \(r^{-L}u^4\). Equation (2) gives
\(\mathcal B=O(u)\), contradicting (3) on equal germs.

If \(u^3=O(r^p)\), after division by \(\kappa r^{p-L}\)
the target tends to \(((L-p)B_0,B_u)\). A chosen limiting
line is real projectively, even at arbitrary complex scale.
Thus only the axial pin \(-1\) remains and the selection
is on node 4, \(d\ge2\). The changing condition gives odd
\(p\). The scaled radial Hessian entry tends to
\((L-p)^2 B_0\) and the mixed entry is \(O(u,r)\).
For \(p\ge3\) the kernel departure is \(O(r)\), but
\(\operatorname{ord}_\epsilon r=A/(L-p)>1\). Hence \(p=1\).

Here is a separate verification of the two delicate Hessian
identities, independent of the radial Laplacian. Let \(E'\)
denote the three increased B3 frequencies. Directly,
\[
 \frac{B_{uu}}{B_0}=-\frac{E'_1E'_2E'_3}{E'_1+E'_2+E'_3}-\frac54,
 \qquad
 \frac{B_{uu}+10B_{y_2 y_2}}{B_0}=\|E'\|^2-\frac{35}4>0.        \tag{5}
\]
Indeed take a sine alternant at frequencies \(e=(e_i)\).
At the axial pin write \(a_i=\sinh(\mathrm i\pi e_i)\),
where \(\mathrm i^2=-1\). At \(E'\) these values are all
the same, and at \(\rho=(5,3,1)/2\) they are proportional
to \(1,-1,1\). Use columns in the following determinants,
with powers and products taken entrywise. The ratios of the
second angular derivative and of the next pure tail coefficient
to the leading tail coefficient are, respectively,
\[
   R=\frac{\det(e^2 a,e^3,e)}{\det(a,e^3,e)},\qquad
   T/20=\frac{\det(a,e^5,e)}{20\det(a,e^3,e)} .
\]
These follow by extracting \(y_2^3 y_3\) and \(y_2^5 y_3\).
In the Weyl quotient subtract the denominator ratios. The
first angular derivatives vanish and each tail second
derivative contributes the factor two, so the two ratios
to subtract are \(R\) for \(B_{uu}/B_0\) and \(T\) for
\(10B_{y_2 y_2}/B_0\). Vandermonde division gives
\(R=-\prod E'_i/\sum E'_i\) at \(E'\), and \(R=5/4\)
at \(\rho\). Finally \(R+T=\sum e_i^2\) by differentiating
the determinant under simultaneous left multiplication by
\(I+s\operatorname{diag}(e_i^2)\). The third differentiated
column repeats the second. This proves (5). Positivity in
the second identity uses the nontrivial new dominant weight.

Eliminating the radial pivot gives \(20C u^3=-r B_{uu}+o(r)\),
so \(u\) has order \(1/3\) in \(r\). In units of
\(\kappa r^{1-L}\) the mixed entry starts with
\((3L/4-1)B_{uu}u\), nonzero to first order. The kernel
\(D_u+O(u)D_r\) therefore departs linearly in \(u\), so
\(u\) has order one in \(\epsilon\). The tail Hessian in
these same units tends to \(B_{y_2 y_2}+B_{uu}/10\ne0\).
The angular Schur complement in units of \(\kappa r^{-L}\)
has kernel derivative starting with \(60Cu^2\). Indeed in
weights one on \(u\) and three on \(r\) the eliminated
correction has weight at least five since the mixed and
radial entries start in weights four and three. Their
weighted initials have nonvanishing radial denominator along
the balance. This proves ordinary folding. The kernel
derivative of the unscaled tail Hessian is \(O(r^{-L}u^2)\).
Consequently (2) gives \(\mathcal B=O(u^2/r)=O(\epsilon^{-1})\),
incompatible with order \(-3\) in (3).

## 7. Product conclusion and checks

The self-tests exclude any odd remainder. Thus each selected
meridian has odd sign in its own entry. Every later sign
is even by the comparisons. The resulting triangular matrix
over \(\mathbf F_2\) gives all signs independently. This
does not require a meridian to be a single transposition.
For individual symmetric groups, apply Goursat's lemma
inductively. Every nontrivial quotient of a symmetric group
has a quotient of order two, including in degrees two
through four. A nontrivial common quotient with the preceding
product would contradict independence of the signs.

One can remove further proper closed sets from the common
finite étale base without decreasing the geometric monodromy.
Over the Weyl-free regular semisimple locus the ordered base
pulls the simultaneous quotient covers back to the given torus
covers. Over a regular semisimple Lie value every inverse
commutes with its target by equivariance, hence lies in the
centralizing torus. Ordering the Cartan gives the same covers
there as well. Thus the ordered product already attains the
largest possible group on the other two bases. Inversion
commutes with these identifications and restores the copies
with opposite scales.

### The branch support detects the weight

Let \(O_\lambda\) be the reduced union of nonconical divisors
where a general meridian for \(D\chi_\lambda\) acts oddly.
Then
\[
     c O_\lambda=d O_\mu
        \quad\Longleftrightarrow\quad
     \lambda=\mu,\qquad c/d\in\{1,-1\}.
\]
Indeed the selected meridians are all nonconical. For two
distinct entries after identification, the earlier meridian
detects one support but not the other. Inversion supplies
the converse. More generally the square classes of the
reduced equations of these scaled supports are independent
by the same triangular valuations. This conclusion needs
no determinant irreducibility. Wherever there is a unique
nonconical branch, the result identifies that hypersurface
up to scalar homothety and shows its scalar stabilizer is
exactly \(\{1,-1\}\).

### Reproduction

Run the [audit checker](tools/audit_f4_joint_review.py) in
Python with SymPy and assertions enabled.

~~~sh
python tools/audit_f4_joint_review.py
~~~

The symbolic checks compare both axis numerator formulas to
ordinary generating functions, verify the simultaneous zero
equations, the quartic resultant, all four sign inequalities,
and both determinant identities in (5). A separate integer
Freudenthal calculation works directly with doubled orthogonal
F4 coordinates. It checks the first two end layers at labels
\(1,2,3,5\), the full minimal axis, and the first tail
exponents at a weight in every octagonal support. Exact
quadratic-field moments test the axial and diagonal changing
pins, including \(p=3\), and the diagonal persistent pin.
All passed. These checks test sensitive coefficients. The
all-label claims use the preceding arguments.

The older compact comparison in §5 of the first wall note
was designed for the original trace normalization. It need
not compare independently scaled maps. The proof here also
avoids its auxiliary unbounded inequalities and finite peak
checks, which are not certified anew in this review. It uses
the high-pin geometry and critical graph comparison of the
three notes cited at the start, with the independent tests
above. It provides no extension to a different type or a
statement about an arbitrary sum of characters.
