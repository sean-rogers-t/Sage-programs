# Independent checks on the F4 monodromy argument

This note audits the passage from the determinant inputs to the
geometric action on actual inverse points. It also checks §§2–3
of [the mixed edge argument](F4_MIXED_EDGES.md). The map is
the [Kostant–Michor trace projection](https://arxiv.org/abs/math/0109066)
with [Rogers's coordinates](https://arxiv.org/abs/1701.01538).
The arguments below are project deductions. The independent
route in §4 simplifies one angular separation proof. The group
bounds in §5 also work for the four fundamental weights. These
checks are internal and do not establish a priority claim.

## 1. Two checks on the mixed edges

Here \(p,i,q,r\) are in chain order starting at the active pair,
and \(h=-C_{iq}=1,2\). We use the notation and equation numbers
of [the edge proof](F4_MIXED_EDGES.md).

### Lower roots

At zero \(p\)-deficit, direct enumeration of the roots of
\(q\)-grade one gives \(S_h(x)P\), with \(P=z+z^{-1}\).
At grade two the roots give \(x P_2\) or \(x^2\) respectively,
where \(P_2=z^2+1+z^{-2}\). The positive-root model used for
this check has the 24 signed coordinate pairs, eight unit
coordinate vectors with signs, and sixteen half-sign vectors.
After division by the Levi denominator on \(i,r\), the first
three numerator coefficients are \(S_v,-S_{v+h}P,S_{v+2h}\).
The charged Weyl terms come from the identity, \(s_q\), and
\(s_qs_r\). An \(i\) step before \(q\) already raises its cost
above two because \(v\ge1\). At a nontrivial \(v\)-th root,
\(S_{v+j}=S_j\). The pure second coefficient from these terms
and the first-grade roots is
\[
 S_{2h} -\tfrac12\big[S_h(x)^2(P_2+1)-S_h(x^2)(P_2-1)\big].
\]
Adding the grade-two roots gives \(0\) and \(-x S_2(x)P_2\)
respectively. In particular one must allow vanishing at primitive
cube roots in the second orientation.

The logarithmic Schur computation can use any charged radial
direction pairing to one with the height. At order zero its
gradient is minus one and only the \(x\)-entry of the log
Hessian survives. Hence the inverse pivot has \(xx\)-entry
\(1/H\), \(H=D_x^2\log S_v\). At \(x=\zeta\) with
\(\zeta^v=1,\ \zeta\ne\pm1\), the first angular coupling has
only its \(x\)-component, \((D_xT)M Z D_zP\), since \(T=S_v-1\)
vanishes. The other null direction has a nonzero first diagonal
term proportional to \(Y(1+\zeta)\) and no first angular coupling.
Thus at degree three of the residual determinant the coefficient
of order two in the angular entry must vanish as a polynomial,
including at \(Y=0\). This proves (3) without division by \(Y\).
Using
\[
 H=-v(v+2)\zeta/(1-\zeta)^2,\qquad
 D_xT=-v\zeta/(1-\zeta)
\]
gives (4) at \(P=0\). Rationality of
\(1-1/(2+\zeta+\zeta^{-1})\) leaves precisely \(0,1/2,2/3\)
by integrality of \(\zeta+\zeta^{-1}\). Twice these numbers
cannot equal \(v/(v+2)\).

### The two moving face germs

With two free letters the face weights have the same two omitted
coordinates. Three such columns and one column of the first
transverse layer have determinant, up to sign, equal to the
affine area determinant times the other omitted height. This
proves the two separate coefficient tests (6) after squaring and
summing. Factoring out the nonzero restriction of \(A\) is
legitimate, since transverse degree zero of the full determinant
is identically zero. The curvature test (7) uses the log Hessian
with the gradient retained as a border. After the nonzero face
direction is eliminated, the restriction to the kernel and two
transverse directions begins with a diagonal matrix of linear
forms, by the subtractions in the edge proof. The order-two
bordered determinant has just the three terms arising from the
three squared gradient entries. The reciprocal sum with two
nonzero monomials in independent letters has a torus zero.
Thus the adjusted kernel entry must vanish. No assertion about
a globally chosen smooth branch is required.

On the \(p,i\) face the first \(p\)-order is \(S(1+x)\).
At \(x=\zeta\), \(\zeta^{v+1}=1,\ \zeta\ne\pm1\), the other
test factor \(L_q\) is a unit. Therefore any occurrence in \(A\)
takes the simple germ \(G=0\). If \(\zeta^{u+1}=1\), reflection
in the A2 orbit transfers the factor \(x-\zeta\) to the other
edge, where it is excluded by the separate upper-string test.
Otherwise the first failed cancellation in the grouped A2
numerator at \(x=\zeta\) occurs at \(y^{u+1}\), from the
shifted reflection with coefficient \(-S_{v+u+1}(\zeta)\ne0\).
Use \(t=f_0\) and \(\log(x/\zeta)=X(t,y)\). Write \(B=D_x f_0\).
In the tangent frame \(D_x,D_y|_t\) the second column of the
log Hessian is \((B'/t,-BX''/t)\), with primes denoting
\(D_y|_t\). The off-diagonal correction to its Schur complement
multiplied by \(t/y\) is \(O(ty)\), since \(B'=O(y)\).
Now \(X_t=1/B\),
\(X(0,y)=K_0 y^{u+1}+\cdots\), and
\(B(0,y)=\beta(1+(1+\zeta)y+\cdots)\).
The two leading terms are exactly
\(-\beta(u+1)^2K_0 y^u+(1+\zeta)t\), so \(t\) has order \(u\).
The kernel has \(D_x\) coefficient \(O(ty)\) in this frame.
Consequently it differentiates \(\log t\) by \(O(y)\), and
(7) tends to \(-a_p=0\), impossible.

At the isolated end \(r\) the \(y\)-coefficient of \(f_0\) is
\(S-1\). It is nonzero at every root in question. Thus \(G\)
is a unit there by (6). The occurrence of an edge root now
forces the simple moving germ \(f_0=0\), since the transverse
\(p\)-coefficient is \(f_0\) itself. For the full normalized
character the first transverse term on this germ, of total
cost \(s=v+1\), is \(-I^s f_0^+\). This follows by taking the
first \(i\)-reflection in a reduced word. A prior adjacent step
raises its cost. A prior \(r\) step alone commutes past it.
All terms with no such reflection vanish on the chosen germ.
The \(q\)-label in \(f_0^+\) increases by \(s(2/h)\), so its
linear \(y\)-coefficient at \(x=\zeta\) vanishes, unlike that
of \(f_0\). Thus the coefficient \(c(y)\) in (8) is nonzero
for a general nearby \(y\).

For a separate check of the last determinant comparison, keep
the frame at **fixed \(t=f\)** until all derivatives are taken.
The second derivatives of the implicit inverse give \(f''\)
on its three tangents equal to \(-BX''\). The omitted height
on these tangents becomes \(v_0=a_\eta+a_rX'\), proving (9)
directly by differentiating the highest monomial. At order zero
the \(x,y,P\) pivot determinant is
\(B_*^3 a_p^2D_y^2X_*\ne0\). The remaining tangent can kill the
\(x\)-coupling exactly, using the \(P\) entry of that pivot.
Its \(v_0\)-pairing is \(O(\epsilon)\) and its other couplings
are \(O(\epsilon^s+t\epsilon)\). Their squares are contained in
the error ideal \((\epsilon^{s+1},t\epsilon^2,t^2\epsilon)\).
The leading kernel diagonal is therefore
\[
   -B_* c s^2 a_p^2 I^s\epsilon^s+
          (a_p^2 L I+a_i^2 P)t\epsilon .
\]
This uses \(X_t|_{t=0}=(B|_{t=0})^{-1}\) before taking
log derivatives. The first term rules out \(t=0\) identically. Analytic \(t\)
along the lift must
start in total degree \(s-1\), as seen by comparing the two
valuations. The initial coefficient would have to divide the
pure \(I^s\) term by a linear form with nonzero \(P\)-coefficient.
Analyticity in the two transverse letters prohibits that division.
This also treats \(s=2\), where the \(t^2\epsilon\) error has
strictly higher order. I found no gap in these two face arguments.

## 2. The intermediate extension and adjunction

Let \(E=\mathbb C(V)\subset M=\mathbb C(T)\) come from the
gradient. The derivative at the identity has full rank by the trace
form, so the extension is finite and separable. For a transitive
action the blocks through the marked embedding correspond to
subgroups between its stabilizer and the full Galois group of a
normal closure, hence to fields \(E\subset D\subset M\).
Equivalently \(D\) consists of rational functions constant on
each block in the generic geometric fiber. A Weyl return conjugates
the ordered group to itself, because it covers a Weyl automorphism
of the marked target. It permutes orbitals and thus preserves the
partition into components of the graph of swaps preserving every
orbital. The description by constant values gives Weyl stability
of \(D\), even though the Weyl transformations also act on \(E\).
A disconnected graph means \([D:E]>1\).

If a general point of a prime \(K\) above an affine divisor gives
an ordinary fold whose exchanged letters are in the same block,
the local index of \(M/D\) there is two. Indeed in a punctured
transverse disk the index over \(E\) of a letter is its cycle
length and the index of its block is the cycle length on blocks.
Their quotient is the relative index. This follows also from
the tame DVR description after unramified base change and
multiplicativity in the tower. Conjugate residue embeddings of the
same prime have the same relative index. Other cycles of the
same meridian play no role in this inference.

Here is a fuller audit of [the strict adjunction inequality](WALL_ADJUNCTION.md)
for F4. Normalize \(\mathbb P(\mathbb C\oplus V)\) in \(D\)
and resolve, keeping the smooth open unchanged. The pullback
\(L\) of the hyperplane class is free, big and nef, with
\(L^4=[D:E]=N>1\). Pullbacks of general successive hyperplanes
give smooth connected cuts of dimensions three, two, one.
Smoothness follows by Bertini. At each step connectedness also
follows from the restriction sequence, duality and
[Kawamata–Viehweg vanishing](https://homepages.math.uic.edu/~ein/DFEM.pdf#page=124),
as \(L\) stays big and nef on the cuts. The curve misses the
image of the singular set of the normalization by dimension and
finiteness. The resolution is unirational by dominance from the
torus, so its irregularity is zero by pullback of regular
one-forms and Hodge symmetry. For cuts down to the surface
the same sequences give \(H^1(\mathcal O)=0\), since in
dimension \(j\ge3\) both \(H^1(-L)\) and \(H^2(-L)\) vanish.

If the curve has genus zero, the restriction sequences for \(L\)
lift all its sections, adding one at each step. Thus the full
system has \(N+4\) sections and descends to the normalization
by normality. It defines a finite map there, since the original
linear subsystem already does. The image in \(\mathbb P^{N+3}\)
has degree at least \(N\) by nondegeneracy, so it has degree
\(N\) and the complete map is birational. It is Weyl equivariant
and the old map is projection from a disjoint center. Apply
[the minimal degree classification, Theorem 0.1](https://arxiv.org/pdf/math/0404517#page=2).

* For degree at least three the scroll case has a unique ruling
  sweeping out the variety by linear three-spaces. To see this
  also on a cone, project from the vertex onto the smooth
  scroll of dimension \(t\), associated to the positive summands
  on \(\mathbb P^1\). Any linear three-space projects to a
  linear space of dimension at least \(t-1\). For \(t\ge3\)
  its projection to the base curve is constant since projective
  space of dimension at least two has no nonconstant morphism
  to \(\mathbb P^1\). For \(t=1\) the smooth base scroll is
  a rational normal curve with no line. For \(t=2\) a transverse
  line of degree \(e\) over the ruling would give a quotient
  \(\mathcal O(ae)\oplus\mathcal O(be)\to\mathcal O(1)\),
  \(1\le a\le b,\ a+b\ge3\). Only \(e=a=1\) is possible,
  and the line is unique, so these extra spaces cannot sweep.
  This proves uniqueness of the moving ruling. Its projected
  images are a nonconstant family of hyperplanes and the Weyl
  group acts on the parameter \(\mathbb P^1\). Four mutually
  orthogonal long reflections have commuting involutive images
  in \(\mathrm{PGL}_2\), where an elementary abelian 2-group
  has order at most four. Indeed diagonalize one involution and
  inspect the diagonal and anti-diagonal centralizer. Thus the
  kernel contains the product of some orthogonal pair, using
  conjugacy if one image is trivial. All orthogonal long
  pairs are conjugate by signed permutations and a half-root
  reflection. Their products include the even sign changes
  and double transpositions on the four coordinates. This
  subgroup acts irreducibly on \(V\), by distinct sign
  characters and transitivity. The only invariant hyperplane
  in projective target is infinity, a contradiction.
* A cone over the Veronese surface has an invariant vertex line.
  Finiteness projects it to an invariant projective line,
  impossible in \(\mathbb C\oplus V\).
* A quadric yields a quadratic extension by the square root of a
  homogeneous quadratic discriminant on the projective target.
  The center is a point off the quadric, so this follows by
  completing the square. An identically zero or square
  discriminant cannot give the field. Its divisor is invariant,
  and each reflection acts with sign \(+1\) on the equation.
  A minus sign would require all mirrors of its length to divide
  the quadratic. Thus on the affine chart it is, up to scalar,
  \(q(y)-c\) for an invariant Euclidean square \(q\), by
  irreducibility of \(V\). A pure constant cannot give a field.
  Now \(q(F)-c\) must be a Laurent square by integral closedness.
  If \(c=0\), its quadratic leading term at the identity has
  rank four, impossible. Otherwise restrict to the coroot of
  the highest long root. The perpendicular reflections force
  the output to this line. Its scalar Laurent polynomial has
  top exponent \(D_0=2d_1+3d_2+2d_3+d_4\), and also exponent
  \(D_0-2>0\) by the root string in every mixed support.
  Coefficients at positive exponents cannot cancel, since
  they are proportional to exponent times multiplicity.
  The two factors of the difference of squares would both
  be units, allowing only opposite powers. For completeness
  if \(D_0=2\) use any odd pairing, present because weight
  differences span the root lattice and this coroot pairs
  primitively. At \(D_0=1\) the weight is \(\omega_4\),
  and the short coroot \(2e_1\) sees exponents one and two
  on the short-root orbit.

Thus the curve has positive genus. Its nonzero canonical form
lifts by adjunction to a section of \(K_Y+3L\) on the resolution
\(Y\). The successive obstructions vanish by the surface
irregularity calculation and then by Kawamata–Viehweg vanishing.
In the affine frame, pulling back to \(T\) gives \(f\Omega\)
with \(\Omega\) an invariant log volume. This section stays
nonzero by separability. The rational map to \(Y\) extends over
each source DVR by properness, hence locally at each prime
generic point. It follows that \(f\) is Laurent and divisible
by the equation of \(K\), because the local pullback of a
canonical form contributes at least one zero at relative index
two. The image of the prime is divisorial on the intermediate
normalization by finiteness over the target, so it is generically
smooth and unaffected by resolution.

At a primitive toric order \(-v\) the affine hyperplane frame
has order \(h_P(v)\), the support function of the weight hull.
The largest weight pole occurs since the face gradient is
nonzero as a Laurent vector at the generic angular point.
The invariant log volume has order minus one. Therefore
\[
                  h_{\mathcal N(f)}(v)\le 3h_P(v)-1.
\]
Applying this to the facet normals and using Minkowski addition
puts a translate of \(\mathcal N(K)\) in the interior of \(3P\).
This is exactly the strict width contradiction required in
[the mixed geometry proof](F4_MIXED_GEOMETRY.md). No claim of
affine properness of the gradient, or regularity of a map on the
whole toric boundary, enters this calculation.

## 3. Lifting the marked calculation

The construction is equivariant. A group inverse centralizes its
target since the element fixes itself under conjugation. Over a
regular semisimple Cartan element the centralizer is its fixed
maximal torus. Over this open, pulling the family on the
simultaneous quotient back to the ordered Cartan recovers the
marked inverse problem because the Weyl action on regular
Cartan elements is free. The Lie algebra inverse problem
restricts to the same family there as well, or one can pull
back along \(G/T\times\mathfrak t_{\rm rs}\to\mathfrak g_{\rm rs}\)
and hold the first coordinate fixed. Deleting further exceptional
sets does not shrink the resulting permutations. Full symmetric
action on that common open therefore implies the same group on
both other bases. There is no multiplication of degrees by the
order of the Weyl group.

The finite angular lattice changes in the proofs are separate.
At fixed nonzero radial leading coefficient, the cover kernel acts
freely on its possible radial choices on either kind of ray.
Indeed the active root has angular class of order two at an end,
and of order six in the middle, equal to the entire inactive
weight-to-root index in each case. Thus one chooses one radial
representative per orbit and **retains all** angular inverse
points. The opposite sign is a different chart. In the mixed
cases \(\lambda/g\) is primitive in the original root lattice.
Angular weight letters there are auxiliary only. The masses with
the inactive root letters determine a point of the original
torus wherever the masses are nonzero. This matters especially
in the conormal specialization, where artificial sign choices
on the angular cover would produce false coincidences.

## 4. Direct angular separation on the two outer rays

This is a shorter independent route for
[the end monodromy proof](WALL_FOLD_F4_END_SYMMETRIC.md).
It avoids the general rank-three classification. Take the leading
angular log gradient \(DP\) on the inactive **weight** torus.
In both cases \(P\) is self-dual, and the deck involution
\(j\) is central minus times inversion. We show that over a
general point of any nonconical branch the angular map has only
the two ordinary folds exchanged by \(j\), and that no such
branch coincides across scales whose ratio is a root of unity
other than a sign.

### C3

The letters \(x,y,z\) are vector letters. Write
\(X=x+x^{-1},Y=y+y^{-1},Z=z+z^{-1}\), so
\(P=XYZ+X+Y+Z\). Every proper face has smooth zero set. On a
facet, after stripping a monomial, the equation is \(XY+1=0\),
where vanishing of both angular derivatives would require both
letters pinned at signs, impossible. Edges have simple strings.
Thus there is no escape over any finite target by the exposed
gradient test. The leading degree is \(48\), by the normalized
volume of the cube of radius one and absence of initial common
zeros for any nonzero order. Each derivative has the full cube
since every vertex has all entries nonzero.

Use the single angular critical component established by the
[modulo 11 test](WALL_FOLD_F4_END.md). At equal letters take
\(X=\sqrt{7/3}\). The log Hessian has row sum \(X(3X^2-7)=0\)
and diagonal minus off-diagonal \(5X\ne0\). The derivative of
the row sum under common scaling is nonzero, giving a fold
with normal \((1,1,1)\) and nonzero diagonal output paired with
this normal.

Suppose another critical point generally maps to the same output
multiplied by a fixed scalar of modulus one. The normals are
the same for a scalar translate of a branch. At a general smooth
branch point the Hessian kills this normal, by differentiating
the critical image. Specialize the first point to the chosen fold,
using curve selection. The second stays in the torus by the face
test. Thus at its limit the three gradient entries are equal and
the Hessian kills the all-ones vector.

Put \(s=x+y+z,\ t=xy+xz+yz,\ q=xyz\). Directly
\[
        qP=q^2+1+s^2+t^2-t-qs,\qquad
        D_xP-D_yP=(x-y)(2s-q+z(2t-1))/q .
\]
If \(x\ne y\), the bracket and its derivative under common scaling
both vanish. The degree-one and degree-three parts must therefore
vanish separately, giving \(2s=z,\ 2zt=q\). Three distinct
letters contradict the cyclic equations. If \(x=y\ne z\), use the
distinct pair \(x,z\). The remaining equations become
\(3x+2z=0,\ 2x+3z=0\), impossible in the torus. Thus all letters
are equal. Now \(X(3X^2-7)=0\). At \(X=0\) each output has
modulus \(2\), whereas the chosen modulus is
\((10/3)\sqrt{5/3}\). The other two \(X\)'s give the chosen
triple only up to sign, since
\(D_xP=(x-x^{-1})(X^2+1)\). At each sign exactly two possibilities
remain, exchanged by \(j\). Both are simple folds. Local injectivity
on each critical germ prevents any further generic point through
either limit.

### B3

Use the same vector letters, with the spin choice retained. Now
\(P=\prod(x_i^{1/2}+x_i^{-1/2})\), and use vector logs. Put
\(r_i=(x_i-1)/(x_i+1)\). On \(P\ne0\),
\(D_iP=P r_i/2\). Given \(y_i=2D_iP\) and \(Q=P^2\),
\[
                      \prod_i(Q-y_i^2)=64Q^2 .
\]
For general output there are three distinct roots, seen also by
taking all \(y_i=1\), and for each there are two signs of \(P\).
The letters \(x_i=(P+y_i)/(P-y_i)\) are then fixed, and \(P\)
specifies the spin lift. This gives degree six.

The only angular critical component on the vector torus of
interest is \(X+Y+Z=2\), by the
[spin determinant](WALL_FOLD_F4_END.md). The other components
are contracted. Every component above this one on the spin
torus reaches a diagonal point \(X=Y=Z=2/3\) by finite
surjectivity, choosing equal vector letters. Here \(r^2=-1/2\).
The log Hessian has row sum \(P(1+2r^2)/4\) and diagonal minus
off-diagonal \(P(1-r^2)/4\). Thus the common scaling is again
a transverse kernel and the output pairs nontrivially with it.

Under the same specialization as for C3, a competitor cannot
escape. If \(P\) has a pole then every \(r_i\to0\), forcing all
letters to one, impossible. If \(P\to0\) then each \(r_i\) has
a pole since the three outputs are nonzero. All letters then
tend to minus one, where the gradient vanishes. If \(P\) has
a finite nonzero limit then all limiting \(r_i\) agree.
An escaping letter would force all \(r_i\) to the same sign
\(1\) or \(-1\) and \(P\) to have a pole. All limits therefore
lie in the torus with equal vector letters, and the common
kernel forces \(r^2=-1/2\). Those choices and the spin signs
give just the two output signs with exactly two points at each,
again exchanged by \(j\). Local injectivity on the critical
germs completes this case.

### Moving the two folds independently

Write the first radial layers as
\(s^{-2d}(1+sP+s^2Q_2+\cdots)\), and \(c=1-1/(2d)\).
The angular change after eliminating the radial variable in a
chart of leading scale \(\rho\), up to fixed coordinate signs,
is
\[
         \epsilon\rho^2\big(DQ_2-c^2 P DP\big)+O(\epsilon^2).
\]
Indeed the radial correction to \(s/(\epsilon\rho)\) is
\(\epsilon c\rho P/(2d)\), and division by the radial output
contributes \(-\epsilon c\rho P\) to the angular multiplier.
The displayed first change is odd under \(j\). To check that its
normal entry is nonzero it suffices to evaluate on the diagonal
fold just used, where the critical point's motion itself has zero
normal velocity. The ratio \(Q_2'(X)/(P(X)P'(X))\) is
\(9/40,17/16\) in C3 and \(9/32,43/32\) in B3 for \(d=1\) and
\(d>1\) respectively, agreeing with the independent direct
calculation in [the checker](tools/check_f4_mixed_geometry_audit.py).
None equals \(c^2\). Thus both simple fold germs deform to distinct
branch germs. Distinct radial copies were already separated at
leading order because the signs have been absorbed in the radial
quotient.

For each leading angular cover the identity gives a local inverse
at zero, so [conical inertia](CONICAL_INERTIA_THEOREM.md)
makes the normal closure of its nonconical meridians transitive.
Each such meridian exchanges two pairs of letters by simultaneous
disjoint transpositions. Both of those single transpositions
are available separately on this selected copy after deformation,
fixing every other selected copy, by taking the two small loops
about the separated folds. Lift finitely many paths conjugating
the leading exchanges, using compactness and the implicit function
theorem over their regular parts. The graph of the resulting
single swaps in each copy is connected since it contains the edges
of a transitive family of products of swaps. This gives precisely
the required independent symmetric actions on the \(2d\)
distinguished sets. There is no claim about the action on points
outside the sets. The residue argument of
[§5 of the mixed proof](F4_MIXED_GEOMETRY.md) still applies,
subtracting the residue vector permuted by the **actual** subgroup
exchange after separating the deformed folds. The leading volume
entries at the two sides of the chosen fold differ.

For the inner rays the line and conic proof in
[the internal argument](WALL_FOLD_F4_INNER_SYMMETRIC.md)
already supplies the simple exchanges on each selected copy.
One check on the field extension there is that the curve
\(u^6=R\) stays connected. On the source line or conic the
pole orders of \(R\) include \(2k\) and \(3\), where \(k=1,2\).
It can therefore be neither a square nor a cube. In a complex
function field this gives degree six for adjoining the sixth root.
On the resulting connected covering of the \(u\)-line, inertia
at zero vanishes since all zeros of \(R\) have order six.
All finite nonzero branch points give single transpositions.
These alone generate the monodromy since finite meridians
generate the fundamental group of a punctured affine line.
Transitivity therefore makes the group symmetric.
The cubed angular equation retains exactly one of the three
choices of \(Z\), since \(3\nmid2k\), and \(w\) is then unique.
This covers \(d=1\) as well, with the determinant input for those
two weights from the
[full-width check](F4_FUNDAMENTAL_MONODROMY.md).

In both kinds of ray the reduced irreducible torus determinant
permits the sole-nonconical-prime argument of
[the mixed proof, §6](F4_MIXED_GEOMETRY.md), since at least one
actual ordinary fold occurs with both local letters in a single
orbital graph component. To use a general meridian, vary the
leading critical value and \(\epsilon\) as in §4 there. The leading
nonconical normal pairing gives independent branch parameters.
The graph argument avoids a separate need for the full Jacobian
primitivity criterion.

## 5. Finite doubly transitive alternatives, including small weights

Use [Buekenhout and Van Maldeghem, Table 4](https://cage.ugent.be/~hvm/artikels/36.pdf#page=16)
for the almost simple cases. The affine cases have their natural
embedding in the affine group of the regular elementary abelian
socle. In the almost simple case one can pass directly to the
simple socle. The quotient is solvable by the Schreier theorem
([Tsang, Lemma 3.2](https://arxiv.org/pdf/2001.05718#page=5)).
Indeed, if a subgroup induces \(S_m^b\) on \(b\) selected disjoint
sets of size \(m\), its intersection with the socle still induces
at least \(A_m^b\) for \(m\ge5\). This follows either from the
derived series or from perfectness. Thus field automorphisms
and other outer extensions do not affect the required lower bound.
This observation also works on the derived subgroup
\(\mathrm{PSL}_2(8)\) in the small Ree action, with solvable
quotient.

The unitary, Suzuki and Ree point stabilizers in their natural
rank-one actions are solvable. In particular each fixes an
isotropic point or its rank-one analogue and has the unipotent
group with torus quotient. For the small Ree action the order of
a point stabilizer in \(\mathrm{PSL}_2(8)\) is \(504/28=18\).
None can supply \(A_{m-1}\) for \(m\ge6\).
Among the isolated cases, the orders in rows TS7–TS14 have no
factor \(13,11^2\) or \(5^2\). For the largest such case see
[the ATLAS entry on \(M_{24}\)](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M24/).
The last two, [HS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/HS/)
and [Co3](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Co3/),
have no factor \(13,11^2\) or \(5^4\), and their degrees exceed
96. These exclusions use actual orders after passing to the
socle, not the order of a conjectured subgroup of the ambient
action.

For the remaining cases let \(\mathcal D\) be the dimension of
the natural vector space in projective coordinates. Affine degree
\(p^a\) gives \(\mathcal D=a+1\), while the projective point or
dual action has degree \((q^{\mathcal D}-1)/(q-1)\). The binary
symplectic action has \(\mathcal D=2e+1\) and degree
\(2^{e-1}(2^e\pm1)\). Indeed quadratic forms with fixed
polarization differ by linear forms, giving an affine space
of dimension \(2e\) over the prime field.

Here are the relevant steps in the
[configuration estimate](REGULAR_ALTERNATING_THEOREM.md).
Each selected set spans at least \(m-1\) vector dimensions for
\(m\ge8\), and at least three for \(m=6\), under alternating
permutations alone. If the span has dimension \(k\), all subsets
of size \(k\) are independent by transitivity on subsets. When
\(2\le k\le m-4\), a three-cycle outside a frame consisting of
\(k+1\) points could not move any point in the span. For \(m\ge8\),
the cases \(k=m-3,m-2\) reduce to this one on the complementary
column configuration. A basis of the kernel of the \(k\)-by-\(m\)
representative matrix gives its rows. Complementary minors give
uniformity, and each column permutation with rescalings induces
the corresponding permutation with inverse rescalings on the
kernel configuration. This works over the original finite field.
For \(m=6\) the first frame argument already excludes \(k=2\).

These dimensions add. Fix all preceding sets pointwise. The
action on their span is diagonal in a basis chosen from them.
The next set cannot lie in this span since its induced action
contains a nonsolvable alternating group. By transitivity all
its points therefore survive projection modulo the span. If
two projected points agree, double transitivity makes them all
agree, giving only a solvable triangular action on the enlarged
span. Otherwise apply the same bound to the projected set.
This explains why actions on actual subsets, even while the
remaining sheets move, suffice.

For the eleven supports of size at least two, \(m\ge14,\ b=2g\)
by [the mixed proof](F4_MIXED_GEOMETRY.md). The bound on the
remaining alternatives is \(n\ge7\cdot2^{b(m-1)-5}\).
For instance in the symplectic case \(e\ge3\) gives
\(2^{e-1}(2^e-1)\ge (7/8)2^{2e-1}\). The other two bounds are
larger. This is incompatible with the toric box bound in that
proof. On the four rays take \(b=2d\), with \(d\) the positive
ordinary label.

* At the two inner nodes \(m=12,48\) gives
  \(\mathcal D\ge22d\). Already \(d=1\) requires group order
  divisible by \(11^2\). The remaining exponential bound exceeds
  the volume bound at \(d=1\) since
  \(7\cdot2^{17}>24\cdot6\cdot12\cdot16\cdot8\).
* At node 1, \(m=48\), so \(\mathcal D\ge94d\).
  The volume upper bound is \(384d^4\), again excluded even
  at \(d=1\). For both of these tests the bound on the right
  grows by a factor at most 16 per step.
* At node 4, \(m=6\), the volume upper bound is \(96d^4\).
  For \(d\ge2\), order divisibility by \(5^4\) excludes all
  isolated actions. Here \(\mathcal D\ge6d\). The respective
  affine, projective and symplectic lower bounds are
  \[
     2^{6d-1},\qquad 2^{6d}-1,\qquad
     2^{3d-1}(2^{3d}-1).
  \]
  For the third bound, \(2e+1\ge6d\) implies \(e\ge3d\)
  by integrality. All three exceed the volume bound already
  at \(d=2\) and the ratio increases thereafter.
  For \(d=1\) the degree bound 96 excludes HS and Co3 and
  \(5^2\) excludes the other isolated cases. The only linear
  possibilities by degree and dimension are affine over
  \(\mathbb F_2\) in dimensions 5 or 6, projective with
  \(\mathcal D=6,\ q=2\), and symplectic with \(e=3\).
  Neither \(|\mathrm{GL}_6(2)|\) nor \(|\mathrm{Sp}_6(2)|\)
  is divisible by \(5^2\), by their product formulas. Thus
  even \(A_6^2\) is impossible.

For clarity on the last two volume estimates, the short orbit
hull lies in \(|x_i|+|x_j|\le1\) for all distinct pairs. This
body has Euclidean volume
\(16\cdot4\int_0^1\min(t,1-t)^3\,dt=2\) by choosing a largest
coordinate and signs. The F4 lattice has covolume \(1/2\).
The long orbit hull is the rotated \(\sqrt2\) multiple of the
short one. This follows by a \(45^\circ\) change of frame in
each of the two disjoint coordinate planes. Thus the degree
bounds \(96d^4,384d^4\) only need containment in the displayed
body. Equality of the degree with normalized volume is unnecessary.

## 6. Oddness, including possible extra branch primes

I checked the hypotheses of [the complete F4 sign test](WALL_FOLD_F4_PARITY.md)
and reran its two arithmetic routes. The axis \(a=2e_1\) is
primitive. Differences under each of the last three independent
coordinate signs include the corresponding \(e_j\) by using a
half root, and generate the entire lattice perpendicular to \(a\).
Thus the fixed torus is connected and its compact points form
one circle of period \(2\pi\). On this circle the transverse
mixed derivatives vanish by symmetry.

Here are details of the analytic checks. The normalized axial
weight variable \(U\) has variance one and \(\sigma^2\) before
normalization is \(((\lambda+\rho)^2-39)/13\). Write
\(M_j=E(U^j)\). The alternant argument of
[the moment proof](F4_WEYL_PARITY.md) computes all raw moments
through ten as polynomials by invariant interpolation. As an
independent dimension check, signed permutations first give
symmetric polynomials in four squares. Invariance under the one
half reflection \(x\mapsto x-\frac12(\sum x_j)(1,1,1,1)\)
gives additional linear equations. Sampling those equations on
sorted tuples in \(\{0,\ldots,4\}^4\) of even sum bounds the
dimensions in degrees \(0,2,\ldots,10\) from above by
\(1,1,1,2,3,3\). In those degrees the indicated monomials in
the norm square and long-root sixth and eighth sums are invariant
and attain these ranks on twice the five interpolation vectors.
This proves the necessary basis assertions independently of a
table of invariant degrees.

For \(\sigma^2\ge15\) the positive-coefficient tests on the four
translated label charts give for \(f(t)=E[U\sin(tU)]\)
\[
 \begin{split}
 f(1)&>0.605,\\
 M_4-1.07^2M_6/6&>0,\qquad 1-1.07^2M_4/6>0,\\
 f'&<0\ \text{on }[1.07,1.5],\qquad
 f<0.605\ \text{on }[1.5,2.22].
 \end{split}
\]
The first derivative test uses the upper Taylor polynomial for
cosine through degree eight. The last bound uses the independent
majorant for nonnegative \(x\),
\[
 x-x^3/6+x^5/120-0.87x^7/5040+x^9/725760\ \ge\ \sin x ,
\]
checked against the degree-25 Taylor upper bound up to seven and
against one thereafter. Concavity follows on \(0<t\le1.07\)
from \(f''(t)\le-t(M_4-t^2M_6/6)\).
Also \(\sin x\ge -x/4\) for \(x\ge0\), by the sign up to
\(\pi\), the tangent estimate \(-x+\pi\) up to four, and the
bound minus one thereafter. Thus negative values in this initial
range cannot tie the maximum in absolute value.

For \(2.22/\sigma\le\theta\le2\arccos(1/4)\), the normalized
\(\mathrm{SU}_2\) derivative estimate gives
\(1.08/(\sigma\sin\theta)<0.60\). Check the endpoints using
\(\sigma\sin(2.22/\sigma)\ge2.22-2.22^3/90\) and
\(\sin(2\arccos(1/4))=\sqrt{15}/8\).
The estimate follows by multiplying the normalized character
derivative by the sine and bounding
\(\cos x-b\sin(x)/x\), \(0\le b\le1\), using
\(\sqrt{1+1/2.5^2}<1.08\) for \(x\ge2.5\), and
\(x^2/3-x^4/30+x^6/840<1.08\) below 2.5 for the endpoint
\(b=1\). The latter comes from
\(x\int_0^1 t\sin(tx)\,dt\). For the remaining interval to
\(\pi\), sum the estimates for the eight half roots with
positive first coordinate. Their coroots sum to \(4a\) and
each sees half the axial angle, giving
\(2\cdot1.08/(\sigma\sin(\theta/2))\le 8\cdot1.08/15<0.60\).
Each individual transverse displacement commutes with its
chosen root subgroup, which suffices for the trace bound on
multiplicity spaces. No mutual commutation is needed.

The small-variance replay finds 183 nonzero weights. On the
positive half-circle the scalar is proportional to
\(\sin\theta\,u(\cos\theta)\), and its derivative is proportional
to \(h(t)=t u(t)-(1-t^2)u'(t)\) with \(t=\cos\theta\).
The exact test compares \((1-t^2)u(t)^2\) at every real critical
argument. For the unique winner \(u>0,\ h'>0\), giving the
correct sign and simple maximum since \(dt/d\theta<0\).
The cosine upper bound certifies the normalized position
\(t_*<1.35\) in the original scaled-angle notation. The checker
also obtains \(M_4<3\) here. A second method uses rational
resultants and modular witnesses. Thus in both variance ranges
the winner is unique over the full compact circle by oddness,
and the transverse Hessian on any normalized direction \(V\)
has strictly positive entry
\[
       E[V^2\cos(t_*U)]\ \ge\ 1-t_*^2 M_4/6.
\]
Indeed \(E[U^2V^2]=M_4/3\) for orthogonal variance-one directions
by polarization of the unique quartic invariant. The winner
is an ordinary fold whose normal pairs nontrivially with its value.

The last step is [weighted parity](WEYL_PARITY_AUDIT.md).
Count all generic ramified torus points over this branch with
weights \(e-1\), including components of higher index. On a
general point there is no divisorial escape since the branch is
nonconical. The chosen smooth local image germ is invariant under
tail signs and compact conjugation \(t\mapsto1/\bar t\) on the
source, \(y\mapsto-\bar y\) on the target. Pull the generic
cycle on a proper closure to the fraction field of this germ
and specialize successively along a coordinate flag preserved
by the signs and conjugation. Such coordinates exist by averaging
real lifts of simultaneous eigenvectors. Degree is preserved at
each step using the ramification and residue degrees in the
finite normalization of the corresponding DVR. In particular one
does not count the reduced support of an exceptional fiber.

On an invariant complete toric compactification conjugation
negates every valuation cone, so no boundary point is fixed.
The only compact fixed torus point over the chosen output is
the winner. Its local critical map to the chosen germ is an
isomorphism, so precisely one section with weight one contributes
there. All other terms of the specialized cycle have even total
weight by the commuting involutions. The meridian sign is
therefore odd, even if other components over the same branch
have different indices. This argument concerns actual inverse
points. There is no even kernel cover to invalidate the sign.
Combined with §5 it yields the full symmetric group whenever
the determinant and lifting inputs of the respective supports
hold.

## Replays and scope

The following ran successfully in this audit.

~~~text
python -B tools/check_f4_mixed_geometry.py
python -B tools/check_f4_mixed_geometry_audit.py
sage -python tools/check_wall_fold_f4.py --independent
sage -python tools/check_wall_fold_f4_end.py
sage -python tools/check_wall_fold_f4_inner.py
sage -python tools/check_wall_f4_review.py
~~~

The first two are new checks on explicit algebra. The others
replay existing scripts, including the independent small-weight
parity test and the separate angular Hessian calculation.
The geometric arguments in this note require the cited theorems
and proofs in addition to those computations. The audit treats
the mixed lower-root and moving-germ tests and the downstream
implications. It takes the other determinant exclusions and
the final width alternatives as separate inputs. It gives
neither the inverse degree for every weight nor the number of
actual ramified points above a general branch point.
