# Review of the two-label mirror proofs

This is an internal review in characteristic zero, using the local
notes and executable checks. It does not establish priority. The
[adjacent proof](WALL_FIELD_ADJACENT.md) and
[longer path proof](WALL_FIELD_PATH.md) together handle every rational
proportional direction with two growing E labels. Combined with the
[independent phase argument](WALL_FIELD_TWO.md), this leaves only
finitely many possible exceptions when every other label is bounded.
I found no failing implication in those two mirror proofs.

## Checks on the geometry

* In type A2 index the vertices by \((u,v)\) with distinct coordinates.
  The neighboring pole deletes the two vertices with \(u=1\).
  This leaves the long base from \(23\) to \(32\), of length \(a+b\).
  The functional comparing coordinates two and three is nonconstant
  on every original edge and keeps its full width. The two nonparallel
  legs of any summand contribute the same fraction by transverse
  balance. Hence a summand losing the whole long base would be a point.
* On a longer path, the highest-root pole retains exactly the vertices
  with one of the two chosen end indices. The common row fraction and
  common column fraction arguments still work for the shortest case
  \(n=4\), where two disjoint columns are exactly the complement of
  the two chosen rows. The surviving chord joins opposite extrema for
  the checked width. Even when \(a=b\), the removed corner of the
  rectangle gives a genuine new edge. One can expose first the
  triangle, then the desired side.
* Clearing scalar powers of the mirror parameter separately in every
  factor gives nonzero reductions. Their product remains nonzero in
  the Laurent domain. Newton width cannot drop for a factor when the
  total width is unchanged. This is the step that prevents a factor
  from hiding entirely behind deleted vertices. The argument requires
  only these particular width directions, and makes no assertion that
  all the face coefficients survive.
* In the pole expansion one can choose the normal coordinate
  \(h=\log x^\alpha\) even for the nonsimple path root. The root is
  primitive, a Weyl translate of a simple root with a Cartan entry
  \(-1\). Taking the leading coefficient of \(h^{-1}\) removes one
  normal denominator without any tangential linear correction.
  The other projected roots may coincide and are counted with
  multiplicity.
* In the common direction \(e=(1,-y/N)\), the mixed coefficient for a
  tangential kernel \(p\) and correction \(t\) is
  \(-[t(p)+g(p)t(y)]/N\), directly by multiplying the block matrix.
  At the crossing \(g_P(p)=g_Q(p)\) by contracting with \(y\).
  The \(s\)-derivative of the determinant on the simple tangential
  kernel is nonzero because the checked cubic difference cancels the
  derivative of the normalization. These facts give a nondegenerate
  ternary quadratic initial, excluding a rational linear factor.
  The homogeneous tangential factor is already irreducible over
  algebraically closed **constants** with the variables \(y\) free.
  A generic independent direction in the two-parameter lifting step
  keeps \(y\) generic when the radial parameter is first set to zero.
* A separate zero with simple derivative is required for the power
  substitution. On the two-parameter lift it gives order exactly one
  to the spectral root and order zero to the coefficient ratio, since
  both pole coefficients are units times powers of the transverse
  parameter. This checks Eisenstein for **all** divisibilities of
  the chord. Irreducibility before the power would by itself leave a
  gap. The cubic can be lifted at a different root by simplicity.
* In the passage back to actual indices, two independent labels need
  only be linearly independent together with 1 over the rationals in
  the ultraproduct. The proof that multiplication preserving their
  rational span must be scalar uses that the multipliers are given by
  rational numbers componentwise. It tolerates every relative rate
  and nonlinear relation. The line case has a single phase with
  primitive positive integral direction and fixed dominant offset
  after restricting to an unbounded tail. The countable-line
  contradiction excludes failure sets escaping every finite union
  of rational lines. It yields no numerical last exception.
* Co-ramified points from a discarded factor are allowed in the log
  tangent comparison. Injectivity on the kernel of the second
  projection only needs the conormal test on the selected side.
  Finite covers may split a phase divisor. Deck transitivity on
  its preimage implies homothety of each resulting Newton polytope.
  The exposed edge target is nonzero even at a repeated initial root,
  by independence of its two endpoint gradients. This suffices for
  the order comparison. Divisibility of the target difference uses
  irreducibility on the original graph after recovering an integral
  lattice action. Deck operations are free over general branch points,
  and escape is excluded there by the log residue. Thus the swap is
  a single swap on **packets**. The assertions about actual individual
  inverses use the separate [large E theorem](PRIMITIVITY_SUFFICES_E.md).

## Arithmetic review and replay

I read the modular tests and reran

~~~sh
python tools/check_wall_field_chord.py
python tools/check_wall_field_path.py
sage -python tools/check_wall_field_chord_sage.py
~~~

The first two passed on 18 adjacent and 46 longer paths at 257. The
independent Sage calculation passed on the same 64 pairs at 173. The
two implementations build the projections in different bases. The
Sage version uses the full pole matrix before removing the common
factor, differentiates normalized matrices, and contracts the mixed
block itself. This also tests the bookkeeping of signs between left
and right Weyl actions. The conditions are nonzero tests at good
points, a cycle argument and smooth modular lifts. A full-degree
squarefree pattern with one even cycle of length two supplies a
transposition by raising to the odd least common multiple of the
other cycle lengths. A long cycle and the cycle fixing a single
letter give double transitivity. Opposite discriminant characters
at the same prime exclude a square after extending constants, by
taking the ratio with independent arguments. Normality then gives
the full geometric symmetric group on the tangential pencil. The
crossing and zero certificates lift by nonzero derivatives, keeping
rank and any determinant of two tested coupling rows nonzero in a
common characteristic-zero field. No statement about arbitrarily
large labels follows merely from counting modular hits.

## Application and limit

The [specialization argument](WALL_FIELD_SPARSE.md) uses an
additional observation about the mirror proofs. In their
**unrestricted** phase tests the background enters through a nonzero
Levi dimension and the first correction, the Levi average of the
shifted weight. This remains valid with the actual full dominant
weight as background at each individual integer index. In particular
both active corrections are positive and neither the adjacent
coupling nor both longer-path couplings can vanish. This observation
concerns exact polynomial tests with a separate free phase. It
does not provide a threshold for the actual monodromy with other
labels varying.

Adding a third proportional label to the original mirror at once
can fail. For instance a direction supported outside the exposed path
is fixed by the path reflections. Roots in the omitted Levi vary
inside its orthogonal hyperplane, so the leading tangential
**log** Hessian difference has a common null direction. The
normalized Hessian then acquires another common direction at the
crossing by a radial correction. One cannot reuse a certificate
requiring the old simple crossing without resolving that additional
kernel or choosing a different degeneration.

The subsequent [three-label](WALL_FIELD_THREE.md) and
[interior](WALL_FIELD_INTERIOR.md) arguments address this
obstruction for all E triples. The [four-label extension](WALL_FIELD_FOUR.md)
does so for quartets containing at least two diagram ends.
