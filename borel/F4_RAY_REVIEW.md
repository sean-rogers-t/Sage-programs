# Independent review of the four fundamental rays of F4

Work over \(\mathbb C\) in Bourbaki order, with \(X^*(T)=P=Q\),
the entire F4 root lattice. Let \(\lambda=d\omega_i\) with \(d\ge1\)
integral, \(\Phi=\chi_\lambda\), \(F=D\Phi\) in logarithmic coordinates
and \(J=\det D^2\Phi\). The fixed trace normalization of the
[Springer–Cayley map](https://arxiv.org/abs/math/0109066) is an
invertible change of target in the [torus formula](https://arxiv.org/abs/1701.01538).

The [end](WALL_FOLD_F4_END.md) and [inner](WALL_FOLD_F4_INNER.md)
determinant arguments, with the checks below, give one reduced
irreducible \(J\) on this torus. The closure of \(F(J=0)\) is the
unique nonconical branch divisor on the ordered Cartan.
The geometric permutation group
on the \(N=[\mathbb C(T):\mathbb C(F)]\) actual inverse points is
\(S_N\) on the ordered Cartan, simultaneous quotient and Lie algebra
bases. This uses the [common oddness theorem](WALL_FOLD_F4_PARITY.md)
as an input.

This review supplies a direct treatment of the two inner rays at
\(d=1\), a shorter proof of separation for the angular line and conic,
and checks the passage to the permutation result. It requires neither
the fundamental degree computations nor a global count of folds.
It allows conical escape and makes no literature priority claim.

## 1. First layers on the correct lattice

At the active node \(i\) put \(a=[\lambda]_i\) in simple roots,
\(s=t^{-\lambda/a}\). On the separated torus write
\[
       s^a\Phi=1+sP_1+s^2 Q_2+\cdots .
\]
The angular Schur complement after eliminating the radial entry,
removing the highest monomial per matrix entry and dividing the
complement by \(s\), starts with
\[
       D^2 P_1+s\{D^2 Q_2-(1-1/a)^2 DP_1(DP_1)^t\}.
\]
Its determinant gives the normalized first initial up to a unit.
For factorization first use the **inactive root lattice**.
Only the angular computations use its weight cover. This is
legitimate because the active simple root together with the
inactive root basis generates \(Q\). After removing any factor's
least active monomial, its active initial lies in the inactive root
ring up to a monomial. The same applies to a product, since least
orders add.

At node 1 the angular \(P_1\) is \(XYZ+X+Y+Z\) with \(X=x+x^{-1}\)
and likewise for \(Y,Z\). The width check below proves irreducibility
of its Hessian determinant even on the C3 weight torus. At node 4,
in vector letters \(x,y,z\) and using half logs, the angular
determinant is \(16P_1(X+Y+Z-2)\). Here
\(P_1=\prod_{u=x,y,z}(u^{1/2}+u^{-1/2})\).
This gives the four distinct factors on the B3 root torus in
[the end proof, §1](WALL_FOLD_F4_END.md). In particular the last
one has an octahedral hull with primitive edges. In any lattice
splitting a triangular face assigns all three edges to one summand,
so by adjacency it assigns all edges. At \((-2,3,1)\) in \(X,Y,Z\)
the direction with \(D_n X=0,D_nY=5,D_nZ=-3\), having zero first
log component, kills the first Hessian and pairs to zero with the
gradient. The restriction of \(Q_2\) on \(X=-2\) is \(Y+Z\) at
\(d=1\), and \(-(Y-1)(Z-1)\) for \(d\ge2\). Thus
\(D_n^2 Q_2=12,36\), respectively. Nonzero radial derivative
forces the two meeting factors into the same simple global factor,
and the permutations of \(X,Y,Z\) join all four.

### Inner first initial

Set \(k=2\) at node 2 and \(k=1\) at node 3.
Write \(P_1=AB\), \(A=w+w^{-1}\),
\(B=h_k(X,Y,Z)\), \(XYZ=1\), with \(h_j\) complete symmetric.
Put \(S=X+Y+Z\), \(T=XY+YZ+ZX\), and in the two independent
A2 logs use
\[
 g=DB,\quad H=D^2B,\quad n=(g_2,-g_1),\quad
 R=n^t H n,\quad L=B\det H-R.
\]
The Hessian determinant is \(A K_0\), \(K_0=A^2 L+4R\).
Direct differentiation gives

| \(k\) | \(B\) | \(\det H\) | \(L\) |
|---|---|---|---|
| 1 | \(S\) | \(T\) | \(9\) |
| 2 | \(S^2-T\) | \(4TS^2+8T^2-35S\) | \(9(S^3+2ST+5)\) |

In the second row \(L\) is primitive linear in \(T\) and
\(B\det H\) is nonzero at \((S,T)=(1,-3)\) on \(L=0\).
Coprimality persists on the weight torus because the map to \(S,T\)
is finite, by the cubic with roots \(X,Y,Z\) and product one.
The quadratic \(w^2 K_0\) in \(w^2\) is therefore primitive.
Its discriminant \(16 B(\det H)R\) has a simple zero by the
first two rows of the next table. Thus \(K_0\) is irreducible
even after using the A2 weight lattice while retaining the A1
root \(w^2\). Its terms have trivial A2 central class since
they have degree \(3k\) before \(XYZ=1\) is imposed. This proves
the required irreducibility on the root torus. The other factor
is \(1+w^2\) up to a monomial.

### Smoothing, including both fundamental weights

In the table \(D_Y\) holds \(X\) fixed with \(Z=(XY)^{-1}\).
All entries are modulo 29. Each row gives a zero of \(f\)
with the indicated nonzero derivative and test value.
Lift the simple zero with \(X\) fixed. Equivalently a squarefree
local root of the cleared one-variable polynomial lifts by Hensel
and the lifted root is algebraic, so these are characteristic-zero
existence certificates.

| \(k\) | \(f\) | \((X,Y,Z)\) | \(D_Y f\) | test | value |
|---|---|---|---:|---|---:|
| 1 | \(B\) | \(5,26,27\) | 28 | \((\det H)R\) | 26 |
| 2 | \(B\) | \(1,12,17\) | 24 | \((\det H)R\) | 3 |
| 1 | \(R\) | \(3,11,22\) | 20 | \(n^t D^2 U n\) | 4 |
| 1 | \(R\) | \(3,11,22\) | 20 | \(n^t D^2 U_* n\) | 28 |
| 2 | \(R\) | \(2,10,16\) | 15 | \(n^t D^2 U n\) | 15 |
| 2 | \(R\) | \(2,10,16\) | 15 | \(n^t D^2 U_* n\) | 16 |

For \(d\ge2\), \(U=Q_2|_{A=0}\) is \(-h_2(X,Y,Z)\) at \(k=1\)
and \(-h_2(X^2,Y^2,Z^2)+h_2(X^{-1},Y^{-1},Z^{-1})\) at \(k=2\).
These are from the grade-one symmetric square and grade-two roots.
At \(d=1,k=2\) the shifted numerator subtracts
\((A^2-1)h_4(X,Y,Z)\) from \(Q_2\), giving
\(U_*=U+h_4(X,Y,Z)\) on \(A=0\). In all three cases the test
is the ordinary smoothing test. At \(A=0,R=0\) the first Hessian
has only a coupling \((D_w A)g\) between the A1 and A2 directions,
of total rank two. Its kernel \((0,n)\) kills the outer square
in the Schur correction, so the test proves that the derivative
of the normalized determinant is nonzero.

The special case \(d=1,k=1\) needs a different order.
Here \(Q_2=A^2T\), and all odd layers vanish identically on
\(w=\sqrt{-1}\) by A1 symmetry and the A1 central class.
The fourth layer there is
\[
             U_*=h_2(X^{-1},Y^{-1},Z^{-1})=T^2-S .
\]
Thus at this **fixed** \(w\) the A2 block of the divided Schur
complement begins with \(s^3 D^2 U_*\). The radial couplings
to A2 before division are \(O(s^4)\), so their correction cannot
affect that term. The mixed A1–A2 row tends to \((D_w A)g^t\).
Expansion gives determinant
\[
        -s^3(D_w A)^2 n^t D^2 U_* n+O(s^4).
\]
At the indicated \(R=0\) point this is \(s^3\) times a unit of
the local analytic ring with \(w\) fixed. If \(K_0\) and \(A\)
came from different global factors, the normalized factor with
initial \(K_0\) would restrict at \(s=0\) to a unit times \(4R\).
Since \(D_Y R\ne0\), it would have a zero \(Y(s)\) for every
small \(s\) with \(X\) fixed. This contradicts the unit calculation.
Thus both inner initials join into a single simple global factor
also at \(d=1\).

For the fundamental layers the [checker](tools/audit_f4_ray_review.py)
uses the roots with four zero weights for the adjoint and the
short roots with two zeros for the 26. The latter follows by its
dimension and the short-root orbit. It reconstructs
\[
  \chi_{\omega_2}=\bigwedge^2\chi_{\omega_1}-\chi_{\omega_1},
  \qquad
  \chi_{\omega_3}=\bigwedge^2\chi_{\omega_4}-\chi_{\omega_1}.
\]
Indeed the wedge of a highest vector with its first simple lowering
is highest of the indicated middle weight. The adjoint occurs by
the bracket in the first case and by the infinitesimal orthogonal
action in the second. For the latter, the invariant form of the
self-dual 26 pairs the extremal lines for the short root
\(\omega_4\) and its negative. Its restriction to the corresponding
three-dimensional root string is nondegenerate by irreducibility
for that root \(\mathrm{SL}_2\), so the form is symmetric. The
Weyl dimensions exhaust each exterior square. For instance to
verify the fourth layer at node 3, retain simple-root coefficient
\(6-4=2\) there. A weight with Dynkin labels \((a,b,c,e)\) contributes
\(w^e X^{a+b}Y^a\). Reduce the sum modulo \(w^2+1\).

### Separate width certificates

Here are independent sections modulo 29 using the
[full-width lemma](EXCEPTIONAL_GAUSS_WORK.md).
Use \(z\,t^v\), in vector letters on C3 and simple-root letters
on F4. In the last column use \(z_0\,t_0^v\).

| determinant | \(v\) | width | \(z\) for irreducibility | \((z_0,t_0)\) for a smooth zero |
|---|---|---:|---|---|
| C3 angular | \(1,1,0\) | 10 | \(1,26,13\) | \((1,28,26),25\) |
| F4 node 2, \(d=1\) | \(1,0,0,0\) | 24 | \(1,18,8,13\) | \((1,9,4,16),23\) |
| F4 node 3, \(d=1\) | \(1,0,0,0\) | 16 | \(1,27,24,17\) | \((1,5,19,28),14\) |

In C3 only two weights reach height two, so three independent
weights have height sum at most five. In F4 the direction is
\(e_1+e_2\), with heights at most three and two respectively.
In each case the Weyl orbit contains the signed coordinate pairs
whose squares span the symmetric square. If there were two
nonunit factors, some direction in this orbit would have positive
width on both since the product of two nonzero linear forms
cannot vanish on the whole orbit. Weyl transport supplies an
irreducible section preserving both widths. This proves
irreducibility modulo 29. A smooth rational zero excludes splitting
over the algebraic closure by Frobenius transitivity. For lifting
any two putative characteristic-zero factors, rescale them at a
place over 29 to have nonzero reduction. Additivity and the full
widths ensure neither reduces to a unit. This proves geometric
irreducibility with multiplicity one. The two middle rows give a
second route to the only input needed from the
[fundamental calculation](F4_FUNDAMENTAL_MONODROMY.md).

## 2. Crossing the wall and excluding extra factors

The [Newton formula](WALL_DET_NEWTON.md) is particularly simple
with one active node. Adding a cost there raises all path lengths
equally. The support function is additive between this valuation
and every dominant valuation, including those on walls. Hence all
factors outside the simple factor of §1 expose single vertices
throughout the open dominant chamber.

On the ends the adjacent-wall initial consists, up to a unit,
of \(WT^2\) times the angular determinant as in
[§2 of the end proof](WALL_FOLD_F4_END.md), now with \(S\) the
active string, \(T=S-1\), \(W=S\partial^2 S-(\partial S)^2\).
The angular part is nonmonomial, independent of the active letter
and fixed by the active reflection up to a unit. Perturbing by
positive active cost retains that whole part. Thus the first-layer
factor is invariant up to a unit under the active reflection. On
the inner rays the same step uses the unique transverse linear
factor of [equation (4)](WALL_FOLD_F4_INNER.md). Here both
\(q\) and \(qr\) have coefficient \(MT\), so the extra \(M\)
inside the linear factor must be retained. Its small-positive-cost
initial still has two terms. In both settings the inactive reflections
already preserve the factor by uniqueness.

Consequently the remaining product, centered at its hull barycenter,
has orbit hull of \(l\omega_i\). Indeed its dominant vertex is fixed
by the inactive group and all chambers expose translates by the
Weyl action of this vertex. Reflection differences are in \(Q\),
so \(l\) is integral. Evaluation at the identity, where \(J\ne0\),
removes possible scalar characters. The active edge consequently
has degree \(l\), and a nonconstant remainder must supply a root
of the corresponding edge initial.

The independent root list check verifies the two layers at every
nontrivial \(d\)-th root simultaneously by substituting
\(S_{d+j}=S_j\). The shifted numerator through cost two has only
words of length at most two because every prefix root of a minimal
left Levi representative costs at least one. In the determinant
pencils, after dividing off the common transverse order two, the
total order at a lower-string root away from \(M=0\) equals
the order on the transverse-zero section. Each factor must attain equality separately
by additivity. Hence its leading polynomial in the scaled active
displacement is monic after constant rescaling when its edge
restriction depends only on the active letter. The next coefficient
uses just the linear transverse layer. This justifies specializing the
pencils in [§3 on the ends](WALL_FOLD_F4_END.md) and
[§5 in the middle](WALL_FOLD_F4_INNER.md), where the leading
coefficient of each full pencil stays generically nonzero.
The pole tests exclude the parallel or radial root. At the ends
the perpendicular root for \(k=2\) has a pole at \(y=-4\), and the
\(k=1\) slope \(4+y\) is not proportional to \(2+y\).
For inner labels the sole candidate \(2\delta vP_0\) fails the
full polynomial identity by the \(u=0\) or \(\delta=0\) test there.

There is a small simplification to the curvature test on node 3.
With \(t_0=S(\xi)/(d+1)\) as in §4 of the inner proof, vanishing of
the scalar would require \(5d-1\mid44\), hence \(d=9\) for \(d\ge2\).
Then \(t_0+t_0^{-1}=11\), so \(t_0\) is real nonzero.
The expression for \(\xi\) in terms of \(t_0\) makes \(\xi\) real,
and \(t_0^2=\xi^9\) gives \(\xi>0\). But
\(W=\sum_{j<l}(j-l)^2 x^{j+l}\) on \(0\le j,l\le d\) is positive
there. The other curvature scalars are nonzero directly.

Finally for \(d=1\), \(W=T=x\). Only node 3 has the candidate
\(1+x\) from \(M\), with multiplicity at most one. On the A2 face
of [§6 in the middle](WALL_FOLD_F4_INNER.md) this requires the
factor \(E_1\). But \(G/y\) at \(x=-1,y=0\) is \(-1\), and
\(N\bmod E_1=-E_3 H_0=-E_3\). This excludes it. For general \(d\)
the same test and the cubic local-order exclusion in §6 apply,
with the special \(d=2\) B2 calculation checked again using the
exterior cube of the seven B3 vector weights. In particular the
two-letter restriction of \(N\) is \(TM\) and has order at most
two at \(-1\), while the smooth candidate \(E_1^3+\gamma E_3\)
for \(\gamma\ne0\) would require order three in one factor.
This completes the checks of reduced irreducibility.

## 3. Separation of the inner angular covers by varying the line

Use the variables of [the inner permutation proof](WALL_FOLD_F4_INNER_SYMMETRIC.md),
§2. For angular target \((a u,u,c u)\) in the independent logs,
\(x=X/Z,y=Y/Z\), let \(p=h_k(x,y,1)\),
\(g=(2D_x+D_y-k)p\), \(h=(D_x+2D_y-k)p\).
On \(h=cg\) homogenize in \(x,y,z\). The equation is
\[
             u^6=R=\frac{64(pg)^6}{(xyz)^{2k}(p^2-a^2g^2)^3}.
\]
For a finite nonzero regular value with \(a\ne0\), the excluded
factors are units. Cubing the squared condition for \(w+w^{-1}\)
and \(w-w^{-1}\) loses no points. Exactly one lift of the cube
root for \(Z\) works because \(3\nmid 2k\), and the two equations
then recover \(w\). The equivalence also holds locally analytically
at the finite nonzero collisions. Since \((a,u,c)\mapsto(au,u,cu)\)
has determinant \(u^2\), a simple critical point of \(R\) there
gives an ordinary fold as the directions vary.

Here is a smaller replacement for the critical-value ratio calculation.
At \(a=7,c=3\) the line and conic parametrizations are
\[
 (t,3t-2,1),\qquad
 (A-B,A-tB,A),\quad A=2t^2-2t-6,\quad B=5(t-3).
\]
The three quadratic forms are independent, so the latter is a smooth
conic. The same construction by lines through \((1,1,1)\) works
for nearby \(c\). Use
\[
 D=pg(p^2-a^2g^2)xyz,\qquad C=D R'/R
\]
with ordinary derivative in \(t\). Directly modulo 29 the degrees
of \(D,C\) are \(6,5\) for \(k=1\) and \(21,20\) for \(k=2\).
Both polynomials are squarefree and coprime in each case.
The homogeneous degree of \(D\) is \(4k^2+3k\).
At infinity \(z=0\) on the line and \(x=z\), hence \(g=0\),
on the conic, also in characteristic zero. Thus the degree test
gives exactly one further simple zero at infinity. This accounts for every zero and pole,
without a base point. The counts are \(2k^2\) zeros of order six,
\(3k\) poles of order \(2k\) and \(2k^2\) poles of order three.
In particular the degree is \(12k^2\). The \(4k^2+3k-2\)
zeros of \(C\) account for all further ramification by
Riemann–Hurwitz.

In each quotient by \(C\), the characteristic polynomial of
multiplication by \((g/p)^2\) is squarefree modulo 29. All these
tests lift to characteristic zero since the degrees hold, the
inverted factors are units and the discriminants are nonzero.
Thus the corresponding slopes are distinct for general directions.
For varying \(a\) with \(c\) fixed, each simple critical argument
\(t_j\) continues locally and
\[
 \frac{d}{da}\log R(t_j)
      =\frac{6a(g/p)^2(t_j)}{1-a^2(g/p)^2(t_j)} .
\]
The motion of \(t_j\) contributes zero by criticality. The right
sides are distinct because this fractional linear function is
injective for \(a\ne0\). No two critical values can therefore
have **any fixed nonzero ratio identically**. For a prescribed
finite set of ratios the coincidence conditions are algebraic
on the finite cover ordering the simple critical points.
Removing their images leaves a nonempty open. Include 1 and all
ratios of the \(2d\) radial scales to the sixth power. This gives
all simultaneous separation required for any fixed \(d\).

The curve adjoining \(u\) is connected. Its function field over
the rational parameter field is cyclic of order dividing six.
If its order were \(m<6\), then \(u^m\) would belong to the base
field, forcing every order of \(R\) divisible by \(6/m\).
The pole orders \(2k,3\) forbid this. The projection to the
\(u\)-line is unramified over zero by the zero orders of \(R\),
and every finite nonzero branch value has one simple exchange.
These generate a transitive group and hence the symmetric group.
The disjoint finite nonzero branch values give independent
actions on all selected copies.

## 4. From these computations to actual permutations

Use the [geometric audit](F4_GEOMETRIC_AUDIT.md), §§3–5, in
conjunction with the [end](WALL_FOLD_F4_END_SYMMETRIC.md) and
[inner](WALL_FOLD_F4_INNER_SYMMETRIC.md) permutation proofs.

* In the scaled target \(\epsilon^{-a}(\lambda+\epsilon Y)\)
  now take \(a=[\lambda]_i\), with \(Y\) angular. The angular
  weight cover has kernel order two on the ends and six on the
  inner rays. The active root has angular class of that full order
  in each case. This kernel acts freely on radial leading choices.
  One representative retains **every** angular solution, and the
  opposite valuation gives the other sign, for \(2d\) selected
  sets of sizes \(48,48,12,6\) respectively at nodes \(1,2,3,4\).
* On the ends the diagonal conormal argument in §4 of the geometric
  audit compares every angular competitor of equal normal under
  unit-modulus scaling. In C3 the unequal-letter equations force
  both \(2s=z\) and \(2zt=q\) for each distinct pair, in the notation
  of that computation. In B3 nonzero equal limiting outputs and
  the cubic exclude escape. The only surviving scales are signs,
  and the two folded points at one sign are exchanged by the
  leading involution. The normal velocity ratios from the radial
  layers are \(9/40,17/16\) in C3 and \(9/32,43/32\) in B3 for
  \(d=1,d\ge2\) respectively. They differ from \((1-1/a)^2\).
  Thus the two exchanges separate in the deformed family.
  The leading nonconical meridians generate transitively with
  their conjugates by [conical inertia](CONICAL_INERTIA_THEOREM.md).
  Splitting each simultaneous exchange gives a connected graph
  of single swaps in each selected set.
* In either case finitely many compact paths joining the local
  exchanges can be lifted for one common sufficiently small
  nonzero parameter by the implicit function theorem. They may
  be perturbed off other exceptional strata while preserving the
  selected lifts. This realizes a subgroup inducing \(S_m^{2d}\)
  independently on the selected sets of size \(m\). It imposes
  no restriction on the other sheets.

Here the **top degree alone** simplifies the orbital argument.
For each orbital incidence matrix, sum the inverse pullbacks of
the invariant log volume along its row. On marking one source
point this is a rational top form by stabilizer invariance.
On the coordinate compactification it is logarithmic at worst,
since every summand is a wedge of logarithmic differentials in a
common finite extension. A pole or nonzero log residue downstairs
would persist upstairs by a local parameter change of positive
ramification index in characteristic zero. Along a torus prime,
a competing sheet with all coordinates units has zero residue.
An escaping one has nonzero order vector \(v\) and its exposed
gradient vanishes. This gives a proper equation on the leading
units invariant under \(v\)-scaling. Modulo this scaling their
transcendence degree is at most two. The top residue contracts
with \(v\) and requires three independent angular differentials,
so it too is zero. Thus the row sum has no torus poles, and is
a constant multiple of the invariant volume on the marked torus
by the trivial log canonical bundle of \((\mathbb P^1)^4\).
This proves the [orbital eigenvector assertion](BLOCK_LOG_TRACE_THEOREM.md)
without a reduced-face hypothesis for the top degree.

In the scaled comparison the same dimension count excludes all
unselected residues. Above the required height the exposed
gradient vanishes. At equal height a positive-dimensional face
would have to map into the line of \(\lambda\) at the leading
units. This is a proper scaling-invariant condition since a
positive-height affine hyperplane meets that line in at most one
point. A vertex must be \(\pm\lambda\). After inversion and an
inactive Weyl change make its valuation dominant. Its active cost
is positive and at most one. Equality gives the selected chart by
positivity of all simple coordinates of \(\lambda\). Below one,
the cheapest nonvertex layer must have zero projected gradient.
That equation is proper since the deficit \(\alpha_i\) occurs,
and its projected coefficient is nonzero, with distinct monomials
independent. Again only two angular parameters can survive.

Use fixed base-point labels for these residues as in
[the compact path argument, §3](WALL_DET_END_ALTERNATING.md).
The entries on the two sides of the chosen simple fold differ by
the opposite leading inverse derivatives. Subtracting the column
permuted by an actual exchange gives one pair difference, since
all unselected entries vanish. Each orbital matrix and its
transpose therefore preserve this pair line, so its transposition
preserves all orbitals.

Finally the degree exceeds one by the selected sets, and the
identity gives an étale local section at zero. Divisorial escape
is confined to homogeneous hyperplanes by the residue of
\(d\Phi=F\cdot d\log t\). [Conical inertia](CONICAL_INERTIA_THEOREM.md)
therefore forces a nonconical interior branch. Irreducibility of
\(J\) gives exactly one such branch and reducedness gives generic
index two. The selected actual fold persists to a general point
there, since the local critical map of an ordinary fold immerses
its three-dimensional image germ. All exchanged pairs over a
general branch value are conjugate by the connected open of this
one critical prime, as in
[the orbital proof, §5](DOUBLE_TRANSITIVITY_THEOREM.md).
Hence all these pairs and their translates preserve the orbitals.
Their graph is connected by conical inertia. Its swaps generate
the symmetric group **preserving the orbitals**, proving double
transitivity.

The finite classification and configuration bounds of
[the geometric audit, §5](F4_GEOMETRIC_AUDIT.md) now apply at
every \(d\). In particular the inner dimension bound \(22d\)
already gives \(7\cdot 2^{17}>24\cdot6\cdot12\cdot16\cdot8\)
at \(d=1\). The six-letter case at \(d=1\) requires \(5^2\)
in the group order. After the sporadic and rank-one exclusions,
the degree bound 96 and homogeneous vector dimension at least six leave
only affine dimensions 5 or 6 over the binary field, projective
dimension six in vector coordinates over that field, or binary
symplectic rank three. Both \(\mathrm{GL}_6(2)\) and
\(\mathrm{Sp}_6(2)\) have only one factor of five, excluding these.
For \(d\ge2\) the exponential bounds there exceed \(96d^4\).
This proves alternating containment. Apply
[oddness](WALL_FOLD_F4_PARITY.md), then the regular semisimple
marking comparison. The argument never requires an isolated
transposition on the entire fiber.

## Reproduction

Run `sage -python tools/audit_f4_ray_review.py` from this directory.
The [independent checker](tools/audit_f4_ray_review.py) uses
explicit roots, exterior powers and polynomial arithmetic. The
uniform arguments in the label and the geometric deductions are
separate from these finite tests. The angular separation by varying
the line suggests testing other low-rank residual covers by the
derivatives of their critical values whenever coincident scales
are the remaining obstruction.
