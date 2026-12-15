# Independent review of the cut argument for a binary cubic

I checked [the larger-scalar cubic proof](A_STRICT_ALTERNATE_BINARY.md)
from the valuation inequalities and two-dimensional harmonicity.
I found no missing case, including the zero variation order
\(q=0\) with \(\gamma<b\). This is an internal review of a
project deduction, conditional on the common alternant and
cycle comparisons.

## Cycle estimates

In the proof's notation \(t=b-\gamma>0\), \(D=t+q\)
satisfy \(2t\ge D\) and \(3t>D\). Thus the pure cube of
the linear term cannot enter the log cubic even at
\(q=0\). The product of the linear and quadratic terms
has order greater than \(D\) as well. Every reference
entry in its gauge has positive order at least \(b-p\).
When \(q>0\) this exceeds \(q\), as required for the
normalized comparison. When \(q=0\) the comparison
uses discrepancy threshold \(D=t\) also on loops and
pairs, so there is no need for a positive lower bound
uniform in \(b,p\).

The equivalence of the low-pair definition with the pin
threshold follows from \(2u_{ij}<D\), since this already
requires tied growth. A crossing triangle has at least
two crossing pairs, forcing the product of its two
orientations to have order strictly larger than \(2D\).
The signed-sum test then leaves at most one orientation
at \(D\). A crossing four-cycle cannot contribute at
\(D\) either. With a low chord its product agrees with
the reference strictly past \(D\); without one the
unique possible minimum would have a nonzero squarefree
log coefficient, contrary to the missing quartic.
Removing opposite uses of a fixed crossing pair from
two different triangles gives just such a four-cycle.
The repeated derivative sign in (2) is also consistent
with direct expansion: on the two selected letters
\(i,j\) the term of \(Z_{(i,j,k)}\) is
\(-X_i^2X_j/2\), not its reversal. In particular only
a nonzero repeated derivative marks an orientation;
there is no implicit converse for a vanishing coefficient.

## Angles and the two exceptional cuts

On real lines in the complex plane write \(f(x)=-2x\)
in additive notation. Parallel crossing directions must
be fixed by \(f\), and distinct crossing directions have
exactly one orientation. Two incoming arrows to a vertex
of direction \(y\) would force a nonzero triple of
angle sum \(-3y\), impossible. Two outgoing arrows to
different directions similarly give a nonzero triple
because their angle sum is the difference of those
directions.

Choose a crossing arrow from direction \(x\) in clique
\(I\) to \(y\) in \(J\). Apart from the chosen vertex
in \(I\), all vertices outside \(J\) must share one
direction \(z\) with \(f(z)=y\). This is because \(y\)
is nonfixed and has already used its one incoming neighbor.
The direction \(z\) is different from both \(x,y\)
since \(f^2(y)=y\) would already imply \(3y=0\).
Outside \(I\) the directions are \(y\) and \(f(x)\).
A third clique would require \(z=f(x)\), hence \(x\)
nonfixed. There is then only one such outside vertex,
no further vertex in \(I\) can share its nonfixed
direction across a cut, and any additional \(y\) in
\(J\) would give a second arrow into the third vertex.
This would leave just three nonzero slots, impossible.

With two cliques, if \(I\) has another vertex then every
\(y\) in \(J\) enters it, leaving just one \(y\).
If \(J\) also has an additional vertex, its direction
\(f(x)\) cannot be \(x\) (a fixed direction would not
cross \(z\)). Thus it is unique by the incoming bound.
Its direction is different from \(z\) and it receives
every \(z\), so this case has sizes \(2,2\). Otherwise
one clique is a singleton. The vector sum on \(I\)
is nonzero since only one vertex has direction \(x\)
and the others are parallel to a different line.
Therefore the zero sum and the orthogonality to \(w\)
force equal growth on both cliques. Nonzero growth
in the sum-zero space requires one omitted slot of
different growth.

## A separate check of the one-slot degree loss

For a finite exponential sum with \(h\) leading
amplitudes, some moment of orders zero through \(h-1\)
is nonzero at their leading order by the Vandermonde
matrix. At scale \(\epsilon^d\) every strictly later
Taylor degree than this chosen moment costs more.
For a single numerator column, a second letter of
different growth forbids one extreme amplitude from
being minimal by the column repetition identity and
the strict exponent order. This bounds the residue
degree by \(n-2\), even if some amplitudes vanish.
The denominator loses exactly one degree for every
other member of the slot's positive pin cluster,
since \(d\) is chosen below all its positive orders.
Thus the resulting bound \(n-m_i-1\) is valid after
dividing the series, using multiplicativity of their
lowest nonzero polynomial residues.

The cubic under consideration has coefficient of
order \(3d-2b+q\) in this displacement variable.
This is less than zero by the chosen \(d\), and less
than the quadratic lower bound by \(d-b<0\).
So a nonfixed direction in the large cluster needs
degree at least three. A singleton cut has a nonfixed
slot in a cluster of size at least \(n-2\). The
remaining \(2,2\) cut has \(n=5\) and a nonfixed
slot with \(m_i\ge2\), plus the different-growth
omitted letter. Both contradict the respective bounds.
For one clique the equal-letter face character is
nonzero, so the initial exponent of the scalar
already bounds every Taylor derivative from below,
excluding the divergent cubic.

The proof by itself gives no exclusion when
\(q>0,\gamma>b-q\) or \(q=0,\gamma\ge b\).
In the adjusted radial setting those ranges can be
handled for the cubic by the separate angular
triple-vanishing test in
[the one-parameter reduction](A_STRICT_CONTACT_RADIAL_LINE.md).
