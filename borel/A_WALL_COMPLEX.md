# The residual determinant at a simple type A vertex

## Statement

Work over \(\mathbb C\), in type \(A_{N-1}\) with \(N\ge5\) and
\(r=N-1\). Take a nonzero highest weight on a **genuine chamber
wall**, whose positive Dynkin labels occupy one interval \([a,b]\)
of at least two nodes. Write \(d_i\) for the ordinary labels and
\(P_i=d_i+1\). This is the simple-vertex case with at least two
active nodes. Use the Weyl character \(\Phi=\chi_\lambda\) and its
logarithmic Hessian determinant \(J\). The torus Springer–Cayley
map is its gradient times the trace scalar, by [Kostant–Michor,
§2.1](https://arxiv.org/pdf/math/0109066) and
[Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538).

At each active position \(i\) write \(k_i\) for one plus the
length of the inactive tail attached there, zero length allowed.
Thus \(k_a=a,\ k_b=N-b\) and \(k_i=1\) in between. Set
\(v_i=\sum_{j\sim i,\ d_j>0}k_j\). Factor off the distinguished
simple vertex prime \(K\) of \(J\). Normalize the remaining
product \(R\) in the lowering variables to have constant one.

**Proposition, project deduction.** If all positive labels are
even, then on every active edge the restriction is
\[
              R_i(x)=(1+x)^{m_i},\qquad
                  0\le m_i\le k_i+v_i-2 .                      \tag{1}
\]
In particular all nonreal roots, and all real roots other than
\(-1\), are excluded. With arbitrary positive labels the same
arguments through §7 leave at most the two primitive fourth roots
besides \(-1\), and give the upper bound \(r-k_i+v_i-2\) for
the multiplicity at \(-1\) when \(d_i\) is odd. The statement
on even labels does not use an exclusion at order four for
genuine string roots.

This transfers the local proofs for E in [missing ends](WALL_TERMINAL.md),
[arbitrary tails](WALL_SIMPLE_VERTEX.md) and
[effective bounds](WALL_EFFECTIVE.md). The changes and the
hypotheses of each use are given below. No group classification,
exponential height estimate or large-label threshold from those
notes is used. The conclusion concerns the whole remaining product
with multiplicities, not the number of its irreducible factors.

## 1. Independent check on the adjunction input

The [type A genus result](A_WALL_ADJUNCTION.md) is applicable
in these ranks even without the support restriction. Here are
the checks on its use of [adjunction](WALL_ADJUNCTION.md).
They are independent of the edge exclusion below.

* The trace form is a positive multiple of the permutation
  metric on the sum-zero space \(V\). The derivative at 1 is
  invertible. The weight hull \(P\) has zero in its interior
  by Weyl averaging and irreducibility. These statements still
  hold for any finite-dimensional representation with a nontrivial
  constituent. Positive multiplicities are used in the line test.
* For a Weyl-stable intermediate field strictly above the target,
  normalize projective target space in it. On a smooth resolution
  \(Y\) the hyperplane pullback \(L\) is free, big and nef.
  The successive Bertini cuts are smooth and irreducible down
  to a curve. The last line misses the image of the singular
  set by normality and finiteness. Rational domination by the
  torus gives zero irregularity on \(Y\), and duality with
  Kawamata–Viehweg vanishing preserves this down to the surface.
  Thus if genus were zero and the field degree were \(e>1\),
  restriction of sections gives \(e+1+(r-1)=e+r\) sections of
  \(L\). On the finite normalization this complete system has a
  finite map, whose image has degree at least \(e\) by its span.
  Since \(L^r=e\), the map is birational and the image is of
  minimal degree. These are the hypotheses of the classification
  used there.
* In the scroll case the equivariant ruling is impossible even
  for \(N=5\). A 5-cycle and its square are conjugate in \(S_N\)
  but nonidentity projective linear transformations of order five
  on a line cannot be conjugate to their squares. Thus \(A_N\)
  acts trivially on the parameter curve and fixes every projected
  hyperplane. Its double transitivity leaves only infinity.
  A Veronese cone vertex has dimension \(r-3\), impossible in
  the target by irreducibility and finiteness.
* A quadric would give a square \(F\cdot F-c\) in the Laurent
  ring, by integral closure and the absence of an alternating
  quadratic. The case \(c=0\) contradicts the rank of the initial
  quadratic at 1. For \(c\ne0\) let \(u_s\) have the first
  \(s\) entries \(N-s\) and the other entries \(-s\), \(s=1,2\).
  Write \(F(z^{u_s})=p_s(z)u_s\), by the two permutation groups.
  A difference of squares equal to a nonzero constant has both
  factors Laurent units. With \(p_s(1)=0,\ p_s'(1)=1\), this
  forces \(p_s=(z^{h_s}-z^{-h_s})/(2h_s)\) and
  \(c=-\|u_s\|^2/h_s^2\). Every nonzero exponent of the restricted
  character survives differentiation because its coefficient is
  a positive multiplicity times that exponent, up to a common
  scalar. The one-letter test gives \(N\nu_j\in h_1\mathbb Z\)
  on every weight \(\nu\), whence \(h_1\mid h_2\). But the norm
  ratio is \(2(N-2)/(N-1)\in(1,2)\).
* With positive genus, successive adjunction lifts the independent
  curve differentials to \(K_Y+(r-1)L\) by vanishing and surface
  irregularity zero. For a primitive toric order \(-u\) the
  affine frame vanishes to the support height \(h_P(u)\), since
  the nonzero top monomials stay distinct on that residue torus
  after a common shift. Pulling back a lifted section as
  \(g\Omega\) in this frame gives
  \(h_{\mathcal N(g)}(u)+1\le(r-1)h_P(u)\), using the simple
  pole of torus volume \(\Omega\). Its zeros at noncontracted
  affine primes have multiplicity at least their ramification
  index **over the intermediate field** minus one. This yields
  the strict interior translate and the count by linear
  independence. Neither a contracted divisor nor an unknown
  ramification index over the intermediate field can simply be
  included.

## 2. Letters and edge restrictions

At \(a\) the lowering roots are \(e_j-e_{a+1}\) for \(1\le j\le a\),
and at \(b\) they are \(e_b-e_j\) for \(b+1\le j\le N\).
At all other active positions use \(\alpha_i=e_i-e_{i+1}\).
The letters are \(y_l=t^{-\beta_l}\) for these roots.
Taking differences recovers the missing simple roots integrally.
Tail permutations act on their letters as full symmetric groups.
In this basis the coefficient \(A_l\) of \(\lambda\) is the
ordinary simple-root coefficient at its position divided by
\(k_i\), positive by the inverse Cartan matrix. Every weight
deficit has nonnegative coordinates. Indeed at a tail the
outermost letter coefficient is a simple deficit and symmetry
permutes the letters. The other positions are unchanged.
Thus \(f=t^{-\lambda}\Phi\) is polynomial and begins with
\(1+\sum y_l\) by the simple strings and tail symmetry.

Apply §1 of the [terminal proof](WALL_TERMINAL.md). To check
its hypotheses directly, Cauchy–Binet requires \(r\) independent
weights in each nonzero determinant summand. The union of their
lowering supports has size at least \(r-1\). For any positive
costs the minimum is therefore the sum of all but a most expensive
cost. The degree-\((r-1)\) initial of \(t^{-r\lambda}J\) is,
up to a nonzero scalar,
\[
                       \sum_l A_l^2\prod_{h\ne l}y_h .
\]
It has no monomial factor and is irreducible by inversion of the
letters. The unique factor carrying it is simple. For every other
factor the same supporting vertex works throughout the positive
cone, since each of the displayed monomials has coefficient
nonzero and there is no smaller support. Normalize their product
to constant one. Winding lifts this prime unchanged through finite
torus covers. The all-ones costs and each vector of twos with a
single one have a repeated maximum and give smooth torus zeros
in the corresponding initial, whose lifted winding vectors
generate \(\mathbb Z^r\).

At an active edge \(x=t^{-\alpha_i}\) write \(d=d_i,\ n=P_i\),
\(S=S_d=1+\cdots+x^d,\ \partial=x\,d/dx,\ W=S\partial^2S-(\partial S)^2\).
The linear coefficients of \(f\) in the remaining letters are \(S L_j\),
\[
       L_j=\begin{cases}
                 S_{d-1}/S &\text{same position},\\
                 1+x &\text{adjacent position},\\
                 1 &\text{elsewhere}.
             \end{cases}
\]
The same-position face is a symmetric power. At a different position
the shifted label is at least two and only denominator roots occur
in degree one, proving the other entries. The leading transverse
determinant is proportional to
\[
                W\sum_{j\ne i} A_j^2
                        \prod_{l\ne i,j} S L_l y_l .              \tag{2}
\]
Here \(i\) in the omitted indices means the chosen edge letter.
This follows by keeping two edge weights and using \(r-2\)
distinct transverse directions. Over \(\mathbb C(x)\) the sole
nonmonomial factor is simple, belongs to \(K\) by taking the
further initial at zero, and is preserved by the edge reflection.
That reflection replaces \(x\) by its inverse and multiplies
each other letter by a power of \(x\). Thus \(K\) is stable
up to units under every active reflection, and under tail
permutations by the vertex initial. This proves the Weyl stability
of the residual polytope up to translation. Centered at its vertex
barycenter it is the orbit hull of a dominant vertex whose active
labels are the degrees of the edge restrictions and whose other
labels vanish. This is exactly the argument of the terminal proof,
with no branching condition on the active chain.

The edge restriction of \(R\) divides the coefficient gcd in (2).
At \(-1\) omit a neighboring letter, possible since there are at
least two adjacent active positions. The bound is \(k_i+v_i-2\)
for even \(d\), from \(k_i-1\) shorter strings and \(v_i\)
neighbor multipliers. For odd \(d\) it is \(r-k_i+v_i-2\), from
\(r-k_i\) ordinary strings and \(v_i\) neighbor multipliers.
The other candidates are nonzero curvature roots of \(W\),
shorter-string roots, and genuine string roots.

## 3. Curvature and shorter strings

For a nonzero curvature root the hypotheses of the curvature proof
in §2 of [missing ends](WALL_TERMINAL.md) hold. The root is simple
and off the unit circle, and all the transverse layers are units.
The heights on each edge letter equal \(B>0\), and the sum over
the neighboring positions is \((k_i+1)B-n+1>0\) by the type A
Cartan equation, including both ends. The implicit continuation
test there forces
\(\Delta=\partial\log S-B+\sum_{j\ne i} A_j\partial\log L_j=0\).
Its proof only needs a choice of nonzero directions with the
reciprocal sum in (2) zero, available since \(r-1\ge2\).
Put \(z=S/n\), \(k=k_i\). At \(W=0\),
\(z^2=x^{n-1},\ x=(1-nz)/(z^2-nz)\) and \(\partial\log S=(nz-1)/(z+1)\).
Substitution gives
\[
 \Delta=\frac{-z(z-1)}{(z+1)(z^2-2nz+1)}
       \big((kB-n)(z+1/z)+B[n(1-k)+k+1]+n^2+1\big).
\]
This is exactly (5) of [effective bounds](WALL_EFFECTIVE.md),
§3, with only \(k\ge1\), rationality and \((k+1)B>n-1\) used.
For \(kB=n\) the bracket is positive. Otherwise \(z+1/z\)
is rational, forcing \(z\) and \(x\) real by \(|z|\ne1\).
Thus \(x<0\), \(n\) is odd, and \(x+1/x\le-3\) since it is
rational and integral by the monic \(W/x\) with constant one.
Writing \(x=-e^{2u}\) up to reciprocal would require
\(\cosh(nu)=n\cosh u\) with \(\cosh u\ge\sqrt5/2\).
As proved there this fails for \(n\ge7\), and the \(n=3,5\)
resultants force \(B=1/(k+2),3/(k+2)\), respectively, impossible.

At a nontrivial \(d\)-th root \(x\ne-1\) only \(m=k_i-1\)
extra letters have vanishing layer. For \(m\le1\) the gcd is
a unit. For \(m\ge2\) apply the local test of
[arbitrary tails](WALL_SIMPLE_VERTEX.md), §1. On the full
symmetric-power chain \(S=1\), the common ratio
\(l=S_{d-1}/S\) vanishes simply, and the log-coordinate Hessian
of \(\log S\) is \(-d(d+2)x/(x-1)^2\).
In the notation of its contrast pencil the two coefficients are
\(B_0=-2/x,\ C_0=-2/((d+2)x)\).
Both \(B_0\) and \(B_0+m C_0\) are nonzero.

For clarity, this test uses a nonsingular face Hessian, all other
linear ratios units, and a simple zero of the common ratio. The
leading transverse pencil at that zero, after removing a scalar
shift in the moving parameter, is
\[
    h\operatorname{diag}(p)+B_0\operatorname{diag}(p_j^2)
                       +C_0 pp^t
       \quad\text{on }\mathbf1^\perp .
\]
Its determinant is irreducible over the direction field by the
initial at equal letters, a reciprocal linear form after removing
monomials. The sum of its roots has a pole on \(\sum1/p_j=0\)
with numerator proportional to \(mB_0+m^2 C_0\). Any analytic
factor vanishing on the face would have to select these roots
together but have polynomial leading trace in the directions.
This excludes every such shorter root. In particular order four
in a shorter string causes no exception here.

## 4. Moving a genuine root

Suppose a genuine string root \(\zeta\ne-1\) occurs, of order
\(e\ge3\). Color a node blue when \(e\mid P_i\), red otherwise.
Inactive tails are red. A blue **single-letter** center can
transfer the root to its blue neighbor. To check the rank and
order issues use [missing ends](WALL_TERMINAL.md), §3, and
[arbitrary tails](WALL_SIMPLE_VERTEX.md), §2. At the A2 face
on \(x,y\) the normalized character is \(f_0=(x-\zeta)U(x,y)\),
\(U(\zeta,0)\ne0\). This follows from the A2 numerator with
both shifted labels divisible by \(e\). The transverse coefficient
using all outside letters once except one is divisible by the face
of \(R\) and is proportional to
\[
             f_0^r\det D^2\log f_0\ \prod L_l^{\{x,y\}} .
\]
Indeed the three face columns in the squared minor give the bordered
face Hessian and the omitted positive height. There is at least
one outside letter. Dividing by \(y\), the log Hessian determinant
is \((x-\zeta)^{-2}\) times a unit, because the \(y\)-linear
coefficient in \(\log U\) is \(1+x\). All other-position layer
ratios are units there.

Omit an extra letter of the receiving node if it has one. With
at most one extra, \(x-\zeta\) is therefore the only possible
local factor. Otherwise write \(m\ge2\) for the number of extra
letters, \(G\) for their common linear coefficient in the normalized
character and \(l=G/f_0\). The other candidate is \(G=0\).
For the two shifted labels \(n,d\ge3\) the local character is
\(x^{-(d-1)}s_{(n+d-2,d-1)}(1,x,xy,xp_1,\ldots,xp_m)\).
On \(G=0\), setting \(t=xy\), the two-box computation of
the longer-tail proof gives
\[
 \frac{x^d-x^{n+d}}{t^d}\longrightarrow
             -\frac{\zeta^{-1}-1}{1+\zeta^{-1}},\qquad
 B_0\longrightarrow -4\zeta,\qquad
 C_0=-(2+d^2)(1+\zeta)/y+O(1).
\]
Here \(G(x,0)=(1+x)S_{n-1}(x)\) has a simple zero.
The two removed boxes leave shifted parameters \(n-2,d-2>0\)
where required. The leading receiving-letter term at \(x=\zeta\)
is a nonzero multiple of \(s_{(d,1)}\), obtained in degree
\(d+1<n+d\), with the two mixed coefficients in ratio two.
Thus the test remains valid at \(e=3\). At a general point on
this germ \(f_0,\det D^2\log f_0\) and all other layer ratios
are units, and \(B_0(B_0+mC_0)\ne0\). Section 3 excludes the germ.
The A2 Weyl action transfers the remaining binomial to the
neighboring edge. The action sends the corresponding simple root
to the other simple root, so even the same \(\zeta\) can be used.

Move along the blue component up to a multiple position if
possible and use it as center \(i\). This puts the first red
neighbor in its tail, with shifted label \(h=1\). If the blue
component has no multiple position, it has a red frontier in
the active interval because at least one tail is nonempty.
Choose a smallest shifted label \(h\) there and a neighboring
blue center \(i\). This selection ensures an immediate red
witness of minimal cost. The root remains in \(R_i\) throughout.

## 5. Orders, arrivals and the matrix

We spell out the use of [missing ends](WALL_TERMINAL.md), §§4–6,
with [arbitrary tails](WALL_SIMPLE_VERTEX.md), §§3–4. Keep the
simple edge \(x\) at \(i\). Divide the other letters of this
position by \(x\). This change is invertible at \(\zeta\).
They are now the path variables in its inactive tail and have
cost one. Write the transverse variables \(\epsilon Y\),
and \(w=f,\ x=\zeta\exp X(w,\epsilon Y),\ X_0=X(0,\epsilon Y)\).
The edge zero is simple. Let \(H_j=h_{P_j}(Y_j)\) be the
complete homogeneous polynomial of degree \(P_j\) in the
letters at a different position \(j\). Write \(U_j\) for the
product of these on the path from the center to \(j\), excluding
the center, \(v\) for the first step and \(T_0\) for the sum
at immediate red positions of minimal label, including the
cost-one variables when used.

The first degree involving \(j\) in \(X_0\) is
\[
 s_j=\deg U_j+\begin{cases}0&v\text{ red},\\ h&v\text{ blue}.\end{cases}
\]
With red first step the part at this degree involving \(j\) is
\(U_j(\zeta^{P_v}-1)/P_i\). With blue first step it includes
\[
                  U_j P_v(\zeta^h-1)T_0/P_i^2.
\]
A same-arm witness gives an additional term only when the
next position beyond \(v\) is red of minimum shifted label
and on the path, or an inactive tail starts at \(v\).
The former does not use the contrasting immediate red variable.
In the latter case the multiple position is itself terminal and
\(h=1\). Its extra term is a nonzero multiple of
\(s_{(P_v,1)}(Y_v)\), since \(\zeta^{P_v+1}\ne1\).

Here the path argument needs just the tree, not three arms.
The shifted numerator at \(x=\zeta\) cancels in pairs unless
a red node occurs in the support of the inverse image of
\(\alpha_i\). The reverse chain of simple reflections back to
the first step increases its deficit by at least the red label.
Every counted position of the path must already contribute its
shifted label. An extra intervening step costs more. At the
minimal powers the connected path coefficient in the log of
the signed independent-set polynomial is \(-1\), giving the
two terms displayed above. For a tail position of shifted
label \(n\), use exactly the substitutions
\[
 Y^n\rightsquigarrow h_n(Y_1,\ldots,Y_k),\qquad
 Y^{n+1}\rightsquigarrow -s_{(n,1)}(Y_1,\ldots,Y_k)
\]
with the **shifted label increased by one** in the coefficient
of the second. These follow by alternating the consecutive
staircase on the inactive tail, taking its first or its second
member at the active reflection. Through \(n+1\) there is
no other incoming letter. Another active neighbor before that
reflection would cost at least two more, and a second reflection
through the tail reduces within its two permutation double
cosets. These are the exact hypotheses of §3 of the longer-tail
proof. They hold at \(n=2\) also. Since \(2n>n+1\), the
substitution is linear in implicit inversion through this order.
Consequently an arriving multiple block has leading displacement
\[
                 C h_n(Y)+E s_{(n,1)}(Y),\qquad C\ne0,           \tag{3}
\]
where the coefficients depend on earlier directions only.
The second term occurs only in the immediate blue case above.
For two letters \(s_{(n,1)}(p,q)=pq h_{n-1}(p,q)\).

At a cost \(s>1\) let \(D\) be diagonal on the remaining
letters, with entries \(L_j(\zeta)Y_j\). Use the active
ordinary multipliers \(1+\zeta\) or 1. All cost-one variables
are already pivoted. Let \(M\) be block diagonal, zero on
later positions and \(\partial f(\zeta,0)\) times the
log-coordinate Hessian of the displacement just found on
each arriving block. With \(A\) the remaining height vector,
put \(w=\epsilon^{s-1}Z\). The leading equation is
\[
                       A^t\operatorname{adj}(ZD-M)A=0.          \tag{4}
\]
In particular this is a pencil restricted to \(A^\perp\).
The log-coordinate shear of §5 of the terminal proof uses
only the invertibility of \(\partial f\) at the edge and
positive mixed heights. Earlier ordinary blocks are invertible
at their orders by the eigenvalue test below. Earlier cost-one
variables have independent diagonal linear terms by tail symmetry.
A mixed term involving a later position costs at least its
arrival order. Thus the earlier Schur corrections do not change
(4). There are \(r-k_i-1\) small roots in total by (2) for
generic directions, omitting an outside letter. Formula (4)
accounts for their number, the number arriving until the last
cost where it is one less.

If \(R_i(\zeta)=0\), analytic monic preparation at the simple
character coordinate \(w\) selects a nonempty collection.
At the earliest selected cost the leading nonzero roots must
form a monic factor over the rational direction field. The
sum of selected roots has polynomial coefficients in the
directions, by analyticity. A pole in its first nonzero
coefficient is impossible.

## 6. All but the single final pair

Here are the checks on applying the pencil arguments of
§§6–7 of the terminal proof and §4 of the longer-tail proof.
They apply over generic complex directions.

* At a multiple position of \(l\) letters use a common small
  scale so that only \(h_n\) contributes first in (3).
  The two generalized eigenvalues at the all-ones shape
  are \(A_*=\binom{l+n}{n-1}\) on contrasts and
  \(A_* n(l+1)/(l+n)\) radially. Perturb the shape by
  \(\delta_j\). The first contrast splitting has nonzero
  compressed diagonal coefficient
  \([s^n]2(1-s)^{-l}t^2(1+t)\), \(t=s/(1-s)\).
  For a contrast eigenvector \(u\), the first variation of its
  coordinate sum is
  \(- (n-1)\delta^t u/(n(l+1)/(l+n)-1)\), nonzero generically.
  Hence all eigenvalues are generically simple and nonzero,
  and all eigenvectors pair with the height. Scaling individual
  blocks separates their spectra since \(n\ge2\).
* At a nonfinal arrival one later variable rationally controls
  \(\sum_{\rm later} A_j^2/D_{jj}\). The nonzero part of
  (4) is primitive linear in that variable after replacement,
  since every pole of the arriving resolvent is genuine by the
  eigenvector pairing. Its leading roots are therefore selected
  together. Their sum has a pole on
  \(\Sigma=A^t D^{-1}A=0\) provided
  \(R_*=A^tD^{-1}MD^{-1}A\ne0\), independent of later letters.
  At a multiple position the coefficient of the reciprocal
  of one vanishing letter contains the nonzero polynomial
  \(C h_{n-1}\) of the others plus higher degree. At a
  single position with \(n>2\) a positive power of its own
  variable suffices. This covers the even-label case completely.
  With arbitrary labels, simultaneous single arrivals of label
  two use the noncancellation in §6 there. An immediate label
  two cannot be blue. Red arms have distinct preceding paths
  unless both are immediate, where the phase and layer agree.
  On a blue arm retain the contrasting immediate red term.
  Its blue preceding variable cannot occur on the red arm.
* If two positions are final they are the two endpoints of
  the active interval. At least one is multiple because there
  is an inactive tail. In particular **two final single
  positions never require the E comparison**. In a multiple
  position eliminate one coordinate \(q\) by the height
  relation. At \(q=0\) the remaining pencils separate.
  As in §4 of the longer-tail proof, each eigenvalue of the
  shortened block crosses each of the other block simply
  by varying one scale, with nonzero first coupling.
  For the contrast branches that coupling divided by
  \(A_*\delta^t u\) at first order is
  \((2l+n)(n-1)(l+n+1)/(l(l+n)(l+n-1))>0\)
  with \(l\) now the shortened size. The radial branch pairs
  already at equal letters, including \(l=1\).
  The leading local discriminant is a squared difference
  plus a nonzero multiple of \(q^2\) after a linear change.
  The nonsquare germ forces joint selection, connecting the
  two blocks. A trace pole on \(\Sigma=0\) follows by
  canceling \(1/q\) against the reciprocal of a letter of
  the other block. The first block coefficient varies in its
  remaining letters whereas the other is independent of them.
* A lone final single position gives no root. A lone final
  position of size \(l\ge3\) uses the compressed diagonal
  initial at equal letters as in §3 above. Its restricted
  pencil is irreducible. For the trace obstruction take
  \(l-1=e_0\ge2\) letters equal to one and the last equal
  to \(-1/e_0\). The height denominator vanishes, while
  the leading numerator contraction is strictly positive.
  In the generating function in §4 of the longer-tail proof,
  the coefficients of
  \(e_0/(1-s)+1/(1+s/e_0)\) are positive,
  those of \((1-s)^{-2}-(1+s/e_0)^{-2}\) are positive in
  positive degree, and \((1-s)^{-e_0}(1+s/e_0)^{-1}\)
  has positive coefficients by grouping one pair of factors.
  This verifies the test at every \(n\ge2\).

## 7. The single final pair and small orders

Use [missing ends](WALL_TERMINAL.md), §8. For a lone final
pair \(p,q\) of shifted label \(n\) and equal height \(A_0\)
the sole leading root is proportional to
\[
   \frac{(\partial_p-\partial_q)^2(C h_n+E pq h_{n-1})}
                  {L(p+q)},\qquad \partial_p=p\,d/dp .
\]
At \(p=1,q=-1\) the first numerator is nonzero for even
\(n\), and the second for odd \(n\ge3\) when \(E\ne0\).
Thus \(n\) is odd, \(E=0\), excluding an immediate blue pair.

For a nonimmediate pair the shifted-label coefficient comparison
gives \(C'/C=1\), using on a blue arm just the immediate red
term from §5. The denominator data are \(L=1,\ g_2=1/2\).
For an immediate pair the first step is red and one has
\[
        C'/C=(\zeta^{n+1}-1)/(\zeta^n-1),\qquad
        L=1+\zeta,\quad g_2=(1+\zeta^2)/2.
\]
These are the pure quadratic coefficients of the log layer
and the shifted substitution above. At the next order a
necessary cancellation from (6)–(7) of that proof is
\[
     \frac{C'}{CL}=
     \frac{4g_2}{L^2}\frac{(n+1)^2-3}{n-1}
                     +\frac{2(n+2)}{A_0}.                     \tag{5}
\]
The key order check is that the contraction orthogonal to the
mixed heights picks up the perpendicular correction
\((A_0-\epsilon Lq,-A_0+\epsilon Lp)\) in the pure pair
terms. Each mixed entry to earlier pivots has final degree
at least \(n\) at this cost, using the already regular
leading quotient of degree \(n-1\). The earlier inverse
at the potentially relevant order has no final variable.
Thus the pivot correction cannot affect degree \(n+1\),
also when a cost gap is one. This verifies the use of the
next coefficient with arbitrary earlier tail lengths.

In the nonimmediate case the right side is strictly above
the left side 1. In the immediate case use the cyclotomic
conjugate \(\zeta=e^{2\pi\mathrm i/e}\), legal since all
heights are rational. Then \(4g_2/L^2=2\cos(2\pi/e)/(1+\cos(2\pi/e))\).
For \(e\ge5\) the first term on the right exceeds two
already at \(n=3\), and increases. The absolute value on the
left is at most two by \(|\zeta^n-1|\ge|\zeta-1|\) and
\(|1+\zeta|>1\). For \(e=3\) the left side is zero or one
and \(n\ge5\) since \(n\) is red. The Cartan equation on the
two-letter end gives \(3A_0>n-1\). Therefore the right side
is less than
\[
              \frac{-2n^2+2n+16}{n-1}<0 .
\]
This exhausts the genuine roots when the active ordinary
labels are even. Then each \(P_i\) is odd, so a genuine
root of order four cannot occur. This proves (1).

For other labels the remaining \(e=4\) case requires
\(n\equiv1\bmod4\), \(n\ge5\) and \(A_0=2(n+2)\).
Indeed even \(n\) has already been excluded, and the left
side of (5) is zero or one while the right side is now
\(2(n+2)/A_0\). This is the only remaining nonreal case
at this step.

## 8. The apparent fourth-root resonance

**Extension.** On the same genuine simple walls the conclusion
that \(-1\) is the only possible edge root holds for **all**
positive active labels. Hence
\[
 R_i(x)=(1+x)^{m_i},\qquad
        m_i\le \begin{cases}
                  k_i+v_i-2&d_i\text{ even},\\
                  r-k_i+v_i-2&d_i\text{ odd}.
                \end{cases}
\]
The proof of (1) in the even case is independent of this section.

Take the remaining configuration from §7. The lone final
arrival is an immediate red pair of cost \(n\equiv1\bmod4\),
\(n\ge5\), at height \(a=2(n+2)\) on each letter. Its
neighbor, the center, has shifted label \(M\) divisible by four.
Take \(\zeta=\mathrm i\) by conjugation. A putative analytic
factor at the edge can select no earlier root by §6, so selects
exactly one small root \(w\) of order \(n-1\) in generic directions.
By monic preparation this root is analytic in all the transverse
variables. We will compare three further orders.

### Keeping just the two final directions

We justify the higher-order comparison before computing it.
Use the notation of §5, and denote the unscaled pair variables
by \(p,q\) and all other transverse variables by \(z\).
The degree *in the pair* counts powers of \(p,q\) only.
Under a common scaling by \(\epsilon\), the coefficient in order
\(j\) of an analytic function is homogeneous of degree \(j\)
in all the directions. We use the same variable names for the
directions. Inverse earlier blocks may introduce denominators
in \(z\). Simply setting \(z=0\) before eliminating them would
therefore be unjustified.

Write \(B=f_X\), with \(X\) the edge log coordinate, and
\(B_0=B|_{w=0}\). For angular log differentiation at fixed
\(w\) use primes. In these coordinates set
\[
       v=A+\alpha X',\qquad g=(\log B)',\qquad
           m=(1-\alpha w/B)v-g ,
\]
where \(A,\alpha\) are angular and edge heights respectively.
Change angular vectors by adding \(X'_j\) times the edge
vector. In the Hessian divided by the vertex monomial the
mixed column is \(-Bm\) and the angular block is
\[
                           -B X''+w vv^t .
\]
These follow directly from \(f(X(w,p,q,z),p,q,z)=w\).
Use the unit two-by-two pivot on the edge and the \(p\)-letter.
Take the other angular vectors
\[
          r_0=m_q e_p-m_p e_q,\qquad
          u_j=e_j-(m_j/m_p)e_p \quad(j\text{ earlier}).
\]
They are perpendicular to \(m\), so the form \(v\) acts on
them as \(g/(1-\alpha w/B)\). This has positive order.
The coupling to the pivot is \(O(\epsilon^n)\) on these
vectors, since every entry of \(X_0''\) with a pair derivative
has pair degree at least \(n\), \(X=X_0+w/B_0+O(w^2)\),
and angular derivatives of analytic functions have positive
order. The pivot correction costs at least \(2n\).

The block on these vectors is therefore the restriction of
\[
              -B_0 X_0''+ w(\log B_0)''                         \tag{6}
\]
through order \(n+3\) in entries involving \(r_0\).
Indeed \(-B_0(1/B_0)''=(\log B_0)''-g_0g_0^t\) with
\(g_0=(\log B_0)'\), and the last term cancels against the
restricted outer product. Terms of size \(O(w^2\epsilon)\)
and replacing \(B\) by \(B_0\) against a pair derivative of
\(X_0''\) cost at least \(2n-1>n+3\). Earlier-earlier
entries need only their leading orders, all below \(n\).

In the earlier block, entries \(i,j\) cost at least
\(\max(s_i,s_j)\), and the leading equal-cost diagonal
blocks are invertible, independent of \(p,q\) by §5.
Dividing column \(j\) by \(\epsilon^{s_j}\) therefore gives
a block triangular reduction with invertible diagonal blocks.
The inverse before that division has poles of order at most
\(n-1\) and its Laurent coefficients are polynomial in the
pair directions over the earlier direction field.

We claim the homogeneous terms \(w_j\) of the root have pair
degree at least \(n-1\) for \(n-1\le j\le n+2\).
Suppose inductively this holds in the earlier orders and
temporarily truncate \(w\) before degree \(j\).
In (6) a mixed entry involving \(r_0\) has pair degree at
least \(n\), because a pair derivative contributes at least
one pair letter in the second term. Thus the earlier Schur
correction to the scalar entry has pair degree at least
\(2n\), even though the earlier inverse may have poles in
the other letters. Restoring \(w_j\) changes the mixed entries
and earlier block at order at least \(j+1\). Indeed the
\(w\)-dependent angular corrections in the restricted block
carry a positive-order angular derivative, and changes of the
basis vectors multiply positive-order entries. Consequently
the change in the Schur correction costs at least
\(j+1+n-(n-1)=j+2\) from a mixed entry or
\(2n+j+1-2(n-1)=j+3\) from the inverse. These estimates also
follow by the inverse difference identity.

The only new term at order \(j+1\) in the scalar equation
is therefore \(a^2(1+\zeta)(p+q)w_j\), since the first
pair layer of \(\log B_0\) is \((1+\zeta)(p+q)\).
The changes in \(r_0\) itself multiply entries of order
at least \(n\). All other terms in this equation have pair
degree at least \(n\), giving the induction including its
initial step.

In particular through order \(n+3\) the mixed Schur correction
has no pure pair contribution since \(2n>n+3\).
One can now extract pure pair terms of (6) on \(r_0\), thus
setting \(z=0\) **only there**. The coefficient \(w_j\)
in these terms is the polynomial restriction \(w_j(p,q,0)\).
All derivatives used below are taken in log coordinates
before evaluating at a point.

### The two-letter rational calculation

On this face the normalized character is
\[
 x^{-(n-1)}s_{(M+n-2,n-1)}(1,x,xp,xq).
\]
Let \(L=1+\zeta,\ P=Lp,\ Q=Lq\).
The Weyl alternant on these four letters gives, in pair degree,
\[
 \begin{split}
 X_0 &= c\big(h_n(P,Q)-PQ h_{n-1}(P,Q)\big)
                                 +O((P,Q)^{n+4}),\qquad c\ne0,\\
 B_0 &=
 \frac{-M/(1-\zeta)}
 {(1-p)(1-\zeta p)(1-q)(1-\zeta q)}+O((P,Q)^n).
 \end{split}                                                     \tag{7}
\]
For a direct check take the exponents \(M+n+1,n+1,1,0\).
After dividing by the Vandermonde on the last two letters,
the choices \((1,0),(n+1,0),(n+1,1)\) for that block give
the normalized numerator through degree \(n+3\),
\[
    1-x^M+(x^{M+n}-1)h_n(p,q)
                    -(x^{M+n+1}-1)pq h_{n-1}(p,q).
\]
Other choices cost at least \(n+M\). Since \(2n>n+3\),
substitution into the implicit equation uses only the
linear edge derivative and these terms at \(x=\zeta\).
Here \((\zeta^{n+1}-1)/(\zeta^n-1)=L\), proving (7).

To the precision needed for the numerator, the two mixed
heights are \(a-g(P),a-g(Q)\), where
\[
 g(T)=T-\tfrac12T^3-\tfrac12T^4,\qquad
 d(T)=Tg'(T).
\]
Indeed the \(j\)-th coefficient of the log derivative of
the displayed denominator inverse in (7) is
\((1+\zeta^j)/L^j\) in rescaled variables, and the other
terms of \(m\) alter it only in degree \(\ge n-1\).
This is at least four, and degree-four errors in \(r_0\)
cost at least \(n+4\) in the scalar contraction. The
Hessian of \(\log B_0\) is diagonal with entries \(d(P),d(Q)\)
through degree four.

Put \(u=a-g(Q),\ v=a-g(P)\). The second term of the scalar
contraction of (6) is the pure root times
\[
                       T(P,Q)=u^2 d(P)+v^2 d(Q)
\]
through order \(n+3\). Its linear part is \(a^2(P+Q)\).
On the branch \(T=0\), the first term of (6), after dividing
by the unit \(-cB_0\), forces
\[
   (u,-v)\,D^2_{\log}\big(h_n(P,Q)-PQ h_{n-1}(P,Q)\big)
                      (u,-v)^t=O(P^{n+4}).                      \tag{8}
\]
Here \(u,v\) are multipliers **after** taking the Hessian.
Set \(P=t,\ Q=-tY\). Solving \(T=0\) successively gives
\[
 Y=1+\frac4a t+\frac{16}{a^2}t^2
                +\left(-4+\frac{10}a+\frac{68}{a^3}\right)t^3+O(t^4).
\]
The left side of (8) divided by \(t^n\) equals
\[
 \sum_{j=0}^n(-Y)^j\big(un-(u+v)j\big)^2
       -t\sum_{j=1}^n(-Y)^j\big(u(n+1)-(u+v)j\big)^2 .
\]
At order \(t\) its coefficient is
\(a(n^2-1)(a-2(n+2))\), recovering the resonance. But **at**
\(a=2(n+2)\) the coefficient at \(t^3\) is
\[
 \frac{(n+1)(24n^5+166n^4+334n^3+109n^2-207n-84)}{3(n+2)}>0 .
\]
For reproducibility, expand \(Y^j\) by the first four binomial
terms, then replace each \(\sum_{j=0}^n(-1)^j j^k\),
\(0\le k\le5\), by
\(\sum_{b=0}^{(n-1)/2}((2b)^k-(2b+1)^k)\), restoring
the missing \(j=0\) term in the second sum. This is an
identity in the odd integer \(n\), also checked symbolically
below. The nonvanishing contradicts (8). This proves the
extension and does not use any rank cutoff or the finite
exceptional-diagram enumeration in [the E proof](WALL_FOURTH.md).

## 9. Independent controls and limits

Run [the exact checker](tools/check_a_wall_complex.py) using

    python -B tools/check_a_wall_complex.py

Besides the symbolic all-\(n\) coefficient calculation, it
forms actual \(\mathrm{SL}_5\) logarithmic Hessian determinants
directly from the weights, obtained by interlacing integer
rows. For labels \((0,d,e,0)\) the shape is
\((d+e,d+e,e,0,0)\). For a weight with occupancies \(\nu_i\)
the four lowering exponents are
\((d+e-\nu_1,d+e-\nu_2,\nu_4,\nu_5)\). The second
variable is the edge, and the three transverse letters are
\(T,T,Tu\) in order. Weight enumeration is truncated only
after discarding terms whose transverse degree exceeds
the order needed in the determinant.

On these tests the small edge root is simple after extracting
the transverse order. Its coefficient at degree \(j\) must
be polynomial in \(u\) of degree at most \(j\) if the branch
is analytic in all the letters. The checker takes differences
of order \(j+1\) on consecutive integers, using exact arithmetic
in the quadratic cyclotomic field.

| Labels | Order of \(\zeta\) | First failed polynomial test |
| --- | ---: | ---: |
| \((0,2,2,0)\) | 3 | 3 |
| \((0,2,4,0)\) | 3 | 5 |
| \((0,43,8,0)\) | 4 | 10 |
| Same, compressed to the edge and final pair | 4 | 11 |

The last two rows have \(n=9,\ a=22=2(n+2)\), so the
apparent resonance occurs in actual type A data. In the
compressed determinant keep the leftmost letter at zero,
use the total left height for the edge, and compute the
three-by-three log Hessian from the resulting face weights.
The first failed test is precisely \(n+2\) there. Earlier
letters can cause an **earlier** failure on the full branch,
consistent with the proof that they cannot repair the pure
pair obstruction. The controls check this comparison but
do not replace the arbitrary-rank argument.

This note leaves the real root \(-1\) for a separate test.
It does not infer a monodromy group from the edge bound
alone. It makes no assertion for disconnected active support
or a single active position.
