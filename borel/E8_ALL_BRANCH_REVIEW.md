# Independent checks of the E8 mixed-wall branch implication

The [branch implication](E8_ALL_BRANCH.md) uses one simple
first-layer prime before slicing and a width of at least \(7P\)
in one direction for the full prime carrying it. This audit
checks the intervening steps for the irreducible character of
each mixed E8 highest weight, with root lattice \(Q\) over
\(\mathbb C\) and ordered log-gradient target. It takes those
two determinant assertions and the separate oddness theorem as
inputs. No assertion about a full single transposition on an
actual meridian is needed.

## Two reconstructions

~~~sh
python -B tools/check_e8_all_branch.py
sage -python tools/check_e8_all_branch_review.py
~~~

The [first checker](tools/check_e8_all_branch.py) uses root
reflections, minuscule product models in simple pairings,
and dual orbits of proposed facets, checked one by one.
The [second checker](tools/check_e8_all_branch_review.py)
starts with the 112 signed two-position roots and 128 even
half-roots in Euclidean space. It computes all inequalities
of the first-root cones by exact polyhedral arithmetic and
projects the first roots orthogonally onto inactive spaces.
The two recover 225 mixed supports and 49 with no active
edge. The second checker reads each angular orbit from
its unique dominant representative and its cardinality.
Covariance is the squared radius divided by rank. Every
possible squared-ratio resonance is excluded directly by
testing the two active columns of the inverse Cartan
matrix. With an active edge and two masses a component
cannot meet both parents since the diagram is a tree.

All primitive facet normals are positive on each relevant
fundamental weight. The sum of these pairings has minimum
25, and the largest ratio of the fundamental height to
this sum is \(91/48\), agreeing with the coordinate-orbit
calculation. For the local degree proof one takes finitely
many general boundary points above a single general \(Y\).
The angular Jacobian at the identity proves dominance on
each boundary torus, since the facet span maps isomorphically
to the projected space. Locally the remaining radial monomial
has a zero of order \(u(\nu)\). The different boundary disks
count disjoint solutions, since they have distinct rational
vectors of orders with respect to the level. No assertion
about exhaustion of all solutions is used.

## Angular tests at infinity and at the bounded limit

For a proper exposed face of an A attachment the tied letters
number at most six. An elementary face with a single monomial
has no torus zero. For every other degree through complements,
the second checker verifies the gradient ideal contains one
after adjoining the inverse of the product of the letters.
At a face zero the log derivatives in trace-zero directions
suffice by Euler homogeneity. For half-spin the checker
constructs the convex hull of the parity signs. Below are
all nonsimplex proper faces. Entries give face dimension,
vertex count, number of fixed positions and multiplicity.

| Rank | Dimension | Vertices | Fixed | Count |
|---|---|---|---|---|
| 5 | 4 | 8 | 1 | 10 |
| 6 | 4 | 8 | 2 | 60 |
| 6 | 5 | 16 | 1 | 12 |

With the vector present its boundedness excludes one fixed
position and forces equal absolute orders with two. Then
the vector and spin pole orders agree, so the two rows
of the normal comparison kill their gradients separately.
With no vector the only remaining face has a single
divergent letter in rank five. The sum and difference
of the two spin levels recover the character and twice
its log derivative. A bounded lower level tending to zero
and derivative tending to zero force the character to
vanish, in contradiction to the active normal row.

One must check boundedness of each attachment before using
these face tests. On the three supports with two nondefining
components the right A2 sees two masses, one proportional to
the reciprocal sum with unit prefactor. At a putative escape,
its two tied terms have a pole in their difference. The
other mass uses a defining sum with a single dominant term,
so bounding that mass bounds its first derivatives on this
A2. They cannot cancel the reciprocal difference. Once the
A2 letters are bounded the common prefactor on its defining
sum is bounded, since the sum and its angular derivatives
cannot vanish simultaneously. Row 8 then forces
\(\kappa\to0\) in the branch comparison. The product at 5
has nonzero limit, so each factor is a unit. This also
bounds every external multiplier required in the left
component's maximal-pole test.

At finite limits the two possible solitary attachments admit
direct checks without classifying stationary points. For
\(f=e_2\) in five letters of product one put \(z=f\). The
ideal of log derivative differences with the product and
value equations contains
\[
                  (z^5-10^5)(16z^5+5^5).
\]
Adding \(z^5=10^5\) forces identical letters. For spin on five
vector letters \(x_i\), put \(t=\prod x_i\) and
\(f=e_1+e_3+e_5\), choosing chirality so the sum is
\(P=f/\sqrt t\). Invert \(ft\) and impose
\(2x_i\partial_i f=f\) for each \(i\). The resulting ideal
has quotient dimension 34 over \(\mathbb Q\) and contains
\[
                 (f^4-16^4t^2)(27 f^4+16^4t^2).
\]
Adding \(f^4=16^4t^2\) forces all the letters equal and
\(x_1^2=1\). Both calculations use ideal membership over
\(\mathbb Q\), so they apply to all complex points with
the indicated nonzero values. The only stationary solutions
of the required identity modulus thus have trivial root letters.

## Separation and transport checks

1. For an active edge one may cut any such edge. On the
   nonconical component the two inverse moment contractions
   have opposite nonzero values generically. The critical
   equation determines just a relative scale. Conditional
   angular equations then depend only on each block's own
   parameters. The product relation makes both angular ratios
   algebraic over the intersection of the two independent
   algebraic parameter fields, hence complex constants.
2. To check the [separation lemma](ADJACENT_ACTIVE_SINGLE_FOLD.md),
   specialize the internal weights of the gradient to the
   positive exponents of the integral product \(Q_B\), keeping
   the first angular tuple general. The common gradient is
   generic by the positive Hessian at one. Pairing it with
   the second tuple's valuation gives zero by the product
   relation, so every order vanishes. Each factor is a unit
   because all exponents are positive. At the specialized
   weights, write \(p=D\log Q_B\), \(d_i\) for the ratios of
   the second letters to the first. Then
   \(\sum p_i\,d\log d_i=0\) and exterior differentiation
   makes the logarithmic derivative matrix symmetric. Hence
   each ratio is killed by the radial Euler derivation in
   \(p\). It is algebraic over the projective direction field.
   The inverse section at one embeds the first field into
   Laurent series over this direction field, so the latter
   is relatively algebraically closed. Thus the generic
   direction curve is geometrically integral. On it the
   translation by the ratios, now constants after extending
   the direction field, preserves the finite radial map,
   hence has finite order. The ratios are roots of unity,
   and comparison of the monomials of \(Q_B\) forces them
   all to be one by lattice generation. Generic étaleness
   gives the unique lift back to varying masses. Blocks
   with no angular letters need no specialization.
3. For the orbital argument the top-degree residue is
   especially useful here. Already one nontrivial homogeneous
   relation among the leading units leaves at most six free
   angular units after the order scaling. Thus a higher
   exposed face, an equal-height nonvertex face or an early
   lowering contributes zero, with no assertion about
   ramification of its later terms. The difference of the
   two continued top residues at a selected fold is a
   simultaneous eigenvector for every orbital matrix and
   transpose. Commutation with its line projector proves
   membership of the swap in the group preserving all
   orbital relations.
4. In the actual moving fold the two analytic lifts remain
   in the same local degree-two neighborhood. A meridian
   exchanges them, possibly moving other labels. The orbit
   of one of these labels under inertia has size two, while
   its block in the graph of orbital-preserving swaps has
   orbit size one. The relative index two therefore holds
   on the specified source prime. This is the hypothesis
   used by [adjunction](WALL_ADJUNCTION.md), which applies to
   any Weyl-stable intermediate field in E8. Connectedness
   of this graph gives double transitivity. The other
   permutation-group input uses the independent actions
   on \(2g\) genuine subsets. The order comparison would
   lack its geometric dimension bound if these symmetric
   groups had been produced only as abstract quotients.

These checks concern the [mixed-wall implication](E8_ALL_BRANCH.md).
The first-layer prime, full width and simultaneous independence
of signs are separate obligations.
