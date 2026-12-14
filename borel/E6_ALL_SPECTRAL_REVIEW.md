# A Hessian differential and minuscule specialization on E6 Lie paths

## 1. A differential with fifteen times the pole divisor

Use the [path convention](E6_ALL_PATH_REVIEW.md), §§1–2,
with the split simply connected group of type E6 over a number
field, the trace-normalized maps for a finite list of distinct
nonzero highest weights, and a general **Lie** path on the smooth
projective curve \(Y\), with prescribed pole divisor \(A\) of degree
\(m>0\) and \(|A|\) base-point-free. Let \(f:X\to Y\) be the smooth
complete coset curve of a subgroup \(H\) of the geometric group,
allowing the Weyl marking. Suppose some packet projection of \(H\)
is intransitive. Use the constants convention of
[the interpolation theorem](E6_ALL_INTERPOLATION.md) when working
with arithmetic coset curves.

**Theorem (project deduction).** In this case one has a nonzero
inclusion
\[
                 f^*\omega_Y(15A)\longrightarrow\omega_X.     \tag{1}
\]
Consequently there are only finitely many points of \(X\) of
degree \(d<14m\) **with the same residue field as their image**.
In particular an intransitive specialization on any one packet
set occurs at only finitely many parameters in this range. This
last conclusion also holds after any fixed finite extension of
the field of constants. The theorem concerns intransitive
projections. Other subgroups require their own estimates.

For a selected packet entry \(\lambda\), let \(F\) be the
trace-normalized gradient on the effective torus, \(h=F(t)\)
in the marked Cartan \(V\) of dimension six,
\(B(t)=D_{\log}F(t)\), \(J=\det B\). Use the Weyl metric, with
roots of norm squared two, so \(B\) is symmetric up to the
same fixed nonzero scalar as the character Hessian. Write
\[
 \Phi(h)=\prod_{\alpha>0}(\alpha,h),\qquad
 I_j(h)=\sum_{\nu\in W\omega_1}(\nu,h)^j .
\]
The new coefficient attached to an inverse is
\[
 L(t)=
 \frac{\det[\nabla I_2(h),\nabla I_5(h),\nabla I_6(h),
             \nabla I_8(h),\nabla I_9(h), B(t)h]}
      {J(t)\Phi(h)} .                                         \tag{2}
\]
The determinant uses a fixed volume on \(V\). Its Weyl sign is
canceled by that of \(\Phi\). The degree count involves only
\(1+4+5+7+8+1=26\) powers of the target in the numerator,
apart from the factor \(B\). The denominator \(\Phi\) has degree
36. Its simple poles in the quotient (2) on the ordered Cartan
are allowed here because a Lie path transverse to the reflection
discriminant acquires its local marking after a double cover.

## 2. Orders of the coefficient

Every entry of \(B/J\) is, up to sign and transposition, a
five-row minor of \(B^{-1}\). These are precisely the coefficients
of wedges of five torus log differentials in the basis given
by wedges of five \(dh_j\), using constant linear coordinates.
We check their orders on the normalization of the projective
ordered target in the packet field.

* At any finite prime the torus log **five**-forms are regular.
  At an escaping place use the
  [face residue argument](E6_ALL_PATH_REVIEW.md), §3. In a
  monomial basis with one radial character and five angular units,
  the angular residues lie on the singular locus of a reduced
  Laurent face polynomial. This locus has dimension at most three.
  Thus the wedge of any four angular log differentials has zero
  restriction to the prime. The possible simple pole from the
  radial differential has zero residue. At a nonescaping place
  all six characters are units and regularity is immediate.
  If the ramification index is \(e\), the order of each entry
  of \(B/J\) is at least \(-(e-1)\). Indeed at general points
  the map has transverse coordinate \(z\mapsto z^e\) and five
  independent parameters on the divisor. The inverse change to
  the pulled-back affine differentials costs at most \(e-1\)
  once in any wedge.
* At a generic prime over infinity with pullback multiplicity
  \(e\), the \(dh_j\) are \(z^{-e}\) times a basis of log
  differentials along the reduced prime. In a chart where \(h_1\)
  has a pole, take \(1/h_1=z^e\) after absorbing a unit and use
  \(h_j/h_1\) for \(j>1\) as ordinary parameters along the prime.
  Their residues are independent by separability. All torus log
  differentials belong to that log lattice, so \(B/J\) vanishes
  to order at least \(5e\). The cost of the polynomial factors in
  (2), and the general nonvanishing of \(\Phi\) on the limiting
  direction, give
  \[
                   \operatorname{ord}L\ge(5-26+36)e=15e .
  \]

At finite primes off the root walls, (2) has order \(>-e\).
At a general root wall the bound is \(>-2e\), since the extra
factor \(1/\Phi\) costs exactly \(e\). Pass to the full Galois
curve with the marking. Away from poles, a general Lie path
has a regular local marking off the reflection discriminant.
At each transverse discriminant crossing the marked arc is
transverse to one root wall after a double base change. This is
the local model of the reflection quotient, using the
submersion of the adjoint quotient at a general point of the
Lie discriminant. Consequently each \(L\) has order strictly
greater than minus the ramification index over the **original**
parameter, including at these crossings. The general path meets
only the general divisorial loci required here, by §2 of the
path argument. At a pole of multiplicity \(a\) the rescaled
target has a regular semisimple limit with general marked
direction. Contact of order \(a\) multiplies the bound at
infinity by \(a\) relative to the new covering index, as is
seen by base-changing \(z^e\) to a unit times the \(a\)-th
power of a local parameter.

Take a nonempty proper invariant set \(I\) in the chosen packet
entry and sum \(L(t_i)\) over \(i\in I\). This sum \(U\) descends
by \(H\)-invariance. At a point of \(X\) with ramification index
\(b\) the estimates are therefore
\[
 \operatorname{ord}U\ge
 \begin{cases}
 -(b-1)&\text{away from the poles},\\
 15ab&\text{above a pole of multiplicity }a .
 \end{cases}
\]
Indeed the strict finite bound survives summation and division
by the index in the Galois curve above \(X\). These are sufficient
orders for \(\beta\mapsto U f^*\beta\) in (1).

## 3. Why the determinant is nonzero

On a general root wall \(\alpha^\perp\) the first five columns of
(2) span \(\alpha^\perp\). They lie there by reflection invariance.
For a short integer check take \(\alpha=\alpha_1\) and
\(((h,\alpha_i))_i=(0,1,3,7,11,13)\). In simple-root coordinates
take \(v\) through the orbit of \(3\omega_1=(4,3,5,6,4,2)\).
For \(j=2,5,6,8,9\), the gradients multiplied by \(3^j/j\)
are \(\sum v(v,h)^{j-1}\). The last five components of these
vectors give the following rows modulo 101.
\[
 \begin{pmatrix}
 22&34&91&51&23\\
 57&39&26&64&61\\
 81&49&40&23&95\\
 82&22&47&86&42\\
 71&44&92&20&39
 \end{pmatrix},
 \qquad \det=86\pmod{101}.
\]
One can reproduce this by closing the starting vector under
\(v_i\leftarrow-v_i+\sum_{k\sim i}v_k\), changing only coordinate
\(i\), with edges \(13,34,45,56,24\). There are 27 distinct
vectors. Root transitivity suffices for all walls.

It remains to find a regular inverse of a general point of a wall
at which \((B\alpha,h)\ne0\). We can suppress the common nonzero
normalization of gradient and Hessian in this test.

**Weights other than the 27 and its dual.** Use the edge in
[the polynomial Lie comparison](E6_ALL_AFFINE_REVIEW.md), §2,
including its transverse perturbation. Write \(\delta=\alpha_i\),
\(d=(\lambda,\delta)>0\), choose the root \(\alpha\) there
with \((\alpha,\delta)=1\) and \(q_0=(\lambda,\alpha)\ge\max(d,2)\).
With \(x=t^{-\delta}\), \(\partial=x\,d/dx\),
\(S=1+x+\cdots+x^d\), let \(\xi\) be a simple zero of
\(C=q_0 S-\partial S\), with \(S(\xi)\ne0\). Along the perturbed
solution of \((\alpha,h)=0\), the leading terms after division
by \(t^\lambda\) are
\[
                       h:\ S(\lambda-q_0\delta),\qquad
                B\alpha:\ -\delta\,\partial C
                 \quad\text{at }x=\xi .
\]
Indeed the edge gradient is \(\lambda S-\delta\,\partial S\)
and differentiating its normal component before monomial
division gives \(\lambda C-\delta\,\partial C\).
Their pairing is
\(-S\,\partial C\, (d-2q_0)\ne0\).
The perturbation is regular by the transverse Hessian calculation
there. Thus the nonzero pairing holds on an open of an inverse
component dominating the wall.

**The two minuscule weights.** The six weights paired to one
with \(\alpha\) have the form \(v_i+\alpha/2\) where
\(v_i\in\alpha^\perp\). They form a regular simplex in the sense
that \((v_i,v_i)=5/6\), \((v_i,v_j)=-1/6\) for \(i\ne j\).
In fact differences are nonzero root-lattice vectors of squared
norm at least two, so all off-diagonal pairings are at most
\(-1/6\). Nonnegativity of the squared norm of the sum forces
equality throughout. The one relation is \(\sum v_i=0\).
After a finite isogeny write \(z=t^{\alpha/2}\), \(u_i=t^{v_i}\),
\(P=\sum u_i\). These coordinates range over all nonzero values
subject to \(\prod u_i=1\) by the rank and relation. The character is
\[
                        \chi=(z+z^{-1})P+Q_0 ,
\]
where all exponents of \(Q_0\) are perpendicular to \(\alpha\).
On \(P=0\) the gradient lies in the wall and
\[
             h=(z+z^{-1})D P+D Q_0,\qquad
             B\alpha=(z-z^{-1})D P
\]
use logarithmic derivatives. Choose the \(u_i\) equal to three
ones and three minus ones times a common factor \(c\) with
\(c^6=-1\). Then \((D P,D P)=6c^2\ne0\), so the pairing is
nonzero for general \(z\). The equation \(P=0\) is simple at
that point and \(z-z^{-1}\ne0\). Since the
[minuscule maps are finite](E6_FULL_VOLUME.md), the component
dominates the wall. Separability on the component and the simple
normal equation give regularity generically.

This proves that the numerator of (2) is nonzero even somewhere
above a **general** wall, so \(L\) is nonzero in the packet field.
A general path retains a nonzero value at an ordinary parameter.
If the sum \(U\) vanished identically, the full symmetric packet
action on the path would give vanishing of all \(|I|\)-subset
sums. Exchanging one letter forces all values equal and then
zero, a contradiction. This argument only requires nonvanishing
of \(L\).

## 4. Arithmetic implication

The independent function \(q=\sum_{i\in I}\chi_\lambda(t_i)\)
has poles bounded by \(f^*A\) and is outside the geometric
base field by the character argument in
[the interpolation theorem](E6_ALL_INTERPOLATION.md), §3.
Its §2 applies with \(6\) replaced by \(15\). For clarity,
a moving sum of two prime divisors of degree \(d\) gives the
same three simple-pole interpolants
\[
             P_j\in H^0(Y,\mathcal O_Y(S-(15-j)A)),
             \qquad j=0,1,2,\qquad \deg S=2d .
\]
The dependence has full support because \(d<15m\).
The double-pole cancellation puts \(P_0P_2-P_1^2\) in
\(H^0(Y,\mathcal O_Y(S-28A))=0\) for \(d<14m\).
Thus \(P_1/P_0\) interpolates the character sum with poles
bounded by \(A\) plus an effective divisor of degree at most
\(d-15m/2\). Two choices with the first prime fixed agree
at \(d\) points and their difference has pole degree at most
\(2d-14m<d\). This forces equality and then descent of \(q\),
which is impossible. The published arithmetic input is
Mordell–Lang as in the cited proof. The finitely many subgroups
and the constants argument there give the asserted restriction
on specialization. No effective list of exceptions results.

## 5. A separate bound on gonality for paths of arbitrary degree

The [stronger Hessian argument](E6_ALL_HESSIAN.md) raises (1)
to \(21A\) and the arithmetic threshold to \(d<20m\). Here is
a different consequence of the
[minuscule specialization](E6_ALL_SPECTRAL.md), concerning
**all** geometric pencils and therefore also points whose
residue field grows. Continue with an intransitive packet
projection and put \(n=\deg f\).

**Gonality estimate (project deduction).** The general path of
§1 satisfies
\[
 \operatorname{gon}(X)\ \ge\
 \begin{cases}
     \min(25m,n) & \text{if all poles are simple},\\
     \min(25m,n/2) & \text{in general}.
 \end{cases}                                                  \tag{3}
\]
In particular when \(2d\) is strictly below the stated bound
there are only finitely many degree-\(d\) points on the coset
curve, without the condition on their images, by the moving
sum argument of [the interpolation theorem](E6_ALL_INTERPOLATION.md),
§2. The bound concerns the geometric coset curve for each fixed
general path, and holds simultaneously for all subgroups in
the specified finite list.

### Checking the line input

The minuscule marking curve on a general Lie line has gonality
25 as claimed in [the spectral proof](E6_ALL_SPECTRAL.md),
§2. Here is an alternative way to do the collinearity test.
Use \(C_0\) for this normalized plane curve of degree 27,
with affine coordinates \(s,q=(\omega_1,h)\). The positive
product of the 16 roots pairing to one with \(\omega_1\)
gives the indicated canonical isomorphism
\(\omega_{C_0}=f_0^*\mathcal O(14)\). A fiber of a pencil
of minimum degree \(k\le24\) therefore has dependent evaluations
on the polynomials in \(s,q\) of degree at most 14. Its general
points have distinct plane images since the plane map is
birational and there is just a finite exceptional set. Any
canonical dependence must use every point by minimality and
Riemann–Roch.

For any such plane point \(x\), take the \(k-1\) others grouped
on the lines through \(x\). If no group has size 15 or more,
place each group consecutively in a list and add blanks at
the end to get 28 entries. Pair the two halves entry by entry.
The separation of indices is 14, so no pair has two members
of the same group. The lines through each pair, using any
suitable line for a singleton and ignoring empty pairs,
yield a product of degree at most 14 vanishing on all the
others and missing \(x\). This contradicts the full support
of the dependence. Thus **each** point is on a line containing
at least 16 points. Two distinct such lines would require at
least 31 points. Hence there is one line through each pencil
fiber. As in the spectral proof, \(27-k<k\) makes the residual
divisor fixed. Its length at least three contradicts the
maximum common length two on the normalization of two distinct
line sections. The latter bound follows from immersion and the
absence of triple coincidences on a general line. Conversely
there is a singular plane point since the arithmetic genus
325 exceeds the geometric genus 190. Projection there has
degree 25 by the same maximum length calculation.

For the general Lie line coset curve \(C\), the scaling
valuation proof in §§3–4 of that note gives
\(\operatorname{gon}(C)\ge25\). The conjugation choice
there is valid even when the minuscule colors have multiplicity
one, since outside the specified orbit the capacity is then
\(p-27\ge p/2-1\). The full symmetric action makes the chosen
conjugation possible. The degree comparison only needs one
valuation whose residue field contains the minuscule marking
field. A direct valuation proof avoiding a choice of semistable
model is given in [the Lie review](E6_ALL_LIE_REVIEW.md), §3.

### Pulling the line back and controlling new pencils

Choose \(u:Y\to\mathbb P^1\) with pole divisor exactly \(A\)
and choose the general Lie line so that its finite bad set
avoids all finite branch values of \(u\). Among the paths
under consideration is the composition of this line with \(u\).
The line splitting field is disjoint from the Galois closure
of \(\mathbb C(Y)/\mathbb C(u)\) since their intersection
could ramify only at infinity. This is the disjointness in
[the path proof](E6_ALL_PATH_REVIEW.md), §2. Thus the coset
curve of this composed path is the connected normalization
\(Z\) of \(C\times_{\mathbb P^1}Y\).

Consider any pencil \(z\) of degree \(k\) on \(Z\). Every
intermediate field between \(\mathbb C(C)\) and \(\mathbb C(Z)\)
comes from an intermediate curve \(Y'\) of \(u\). Indeed the
Galois closure for \(Y\) has unchanged group and unchanged
subgroup defining \(Y\) after extending the base to \(C\),
by disjointness. Apply this to \(\mathbb C(C)(z)\), writing
\(Z'\) for the normalization of \(C\times_{\mathbb P^1}Y'\).
Put \(\ell=\deg(Y'\to\mathbb P^1)\), \(a=m/\ell\). Then \(z\)
on \(Z'\) has degree \(k'=k/a\). If \(\ell=1\), this is a
pencil on \(C\), giving \(k\ge25m\). Otherwise the map to
\(C\times\mathbb P^1\) given by the projection and \(z\)
is birational onto its image by construction. Adjunction on
that surface gives
\[
           g(Z')\le \ell g(C)+(\ell-1)(k'-1).
\]
Indeed the image has degrees \(\ell,k'\) over the two factors
and its arithmetic genus is the right hand side, an upper
bound for its normalization. Equivalently the total ramification
of \(Z'\to C\) is at most \(2(\ell-1)k'\).

Let \(r'\ge1\) count the points above infinity on \(Y'\).
Riemann–Hurwitz gives finite ramification of \(Y'\to\mathbb P^1\)
equal to \(2g(Y')+\ell+r'-2\). Every such contribution occurs
\(n\) times over \(C\), by the disjoint finite branch sets.
Thus
\[
   k'\ \ge\ \frac{n(2g(Y')+\ell+r'-2)}{2(\ell-1)}
           \ \ge\ \frac n2 .
\]
When \(A\) is reduced, \(r'=\ell\) and this gives \(k'\ge n\).
Multiplication by \(a\) proves (3) for \(Z\). In particular
no primitivity assumption on \(u\) or its complete linear
system is required.

Finally these bounds pass to general section vectors. The
composed path lies in the open of transverse finite intersections
and general limiting directions by construction. The normalized
curves form a smooth proper family locally on this open. At a
finite crossing one pulls back a general branch chart with
transverse equation \(z^e=t\). At a fixed pole of multiplicity
\(b\) the equation is \(z^e=t^b\) up to an invertible factor,
which can be absorbed locally. Normalizing separates
\(\gcd(e,b)\) smooth branches with fixed exponents, uniformly
in the parameters. These charts describe the normalization of
the finite pullback over the parameter open times \(Y\), giving
the desired smooth fibers and properness. The locus carrying a
pencil of degree at most any fixed bound is closed there by
the proper relative symmetric product and the closed condition
\(h^0\ge2\) on its universal effective divisor. This proves (3)
on a nonempty Zariski open.
