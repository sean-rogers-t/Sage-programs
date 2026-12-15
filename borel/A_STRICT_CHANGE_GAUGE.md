# An integral alternant gauge when the pin quadratic survives

This project deduction supplements the
[first active velocity proof](A_STRICT_SECOND_LARGE.md).
Use its hypotheses and notation, with \(k\ne0\).
We prove that the whole numerator matrix \(B\) admits an
integral diagonal gauge. Consequently its original entries
on maximal pin pairs all have order zero. No control of the
pin Taylor series beyond degree three is assumed.

Write \(D_*=p-\gamma>0\). Partition the active letters
into groups by equality of their limiting ratios to one
fixed active letter. At least two groups occur, since
otherwise the active roots have residue one and the
exposed character terms have a common phase. Indeed
differences of weights on this face are integral active
root combinations. Thus the scalar attains the minimum
monomial order, impossible since its order is positive
and the gradient has nonzero residue.

**Cycle bound.** Every active cycle crossing the groups
has order at least \(D_*\). Every cycle contained in
one group has order at least zero.

The proof below includes cancellations of pair products
at the threshold. Use \(\nu(0)=\infty\). Put
\(m_i=b_i/\lambda_i\) on the active slots, so that
\(m_i=a\) on singleton maximal pin clusters, henceforth
called singletons. The exact identities of the linked
proof give on active slots
\[
\begin{split}
 P_{ij}&=P^0_{ij}-u(k\lambda_i\lambda_j+o(1)),\\
 V_{ijl}+V_{ilj}&=u\lambda_i\lambda_j\lambda_l
                                   (m_i+m_j+m_l+o(1)).
\end{split}                                                    \tag{1}
\]
Here \(u=\epsilon^p/g(0)\), of order \(D_*\). An active
pair across groups has order \(D_*\) since the reference
has order at least \(2p\). For a triangle crossing the
groups the product of its two orientations has order at
least \(2D_*\) by the pair products. Their sum has order
at least \(D_*\), so both have order at least \(D_*\).

For one group choose a spectator \(l\) in another.
Conjugate diagonally so all \(B_{li}=1\) on this group.
Then \(V_{lij}=B_{ij}P_{jl}\), proving every internal
entry integral. A cycle crossing groups that admits a
chord between groups splits into two shorter such cycles
at the expense of one pair of order exactly \(D_*\).
Their two bounds therefore give the desired one. For
length at least five the chord graph is connected. This
leaves only the alternating four-cycle on two letters
in each of two groups.

## 1. Extreme rows

Let \(i,i'\) lie in group \(I\). On the slots outside
\(I\) define
\[
               x_j=\nu B_{ij}-\nu B_{i'j}.
\]
All entries in this definition are nonzero. The cost
of the cycle \(i,j,i',j'\) is exactly
\(2D_*+x_j-x_{j'}\), whether or not \(j,j'\) are in
the same group. A failure therefore supplies two slots
with \(|x_j-x_{j'}|>D_*\). This forces
\[
                \nu P_{ii'}>D_*,\qquad
                \nu P_{jj'}>D_*                                \tag{2}
\]
by splitting on each of the two chords and the triangle
bounds. The second pair belongs to one group \(J\).

Both endpoints of each pair in (2) are singletons.
For example take a maximal pin partner \(l\) of \(j\).
The crossing triangles on \(j,l,i\) have orders exactly
\(D_*\) in both orientations since \(P_{jl}\) is a unit.
The same holds with \(i'\), so \(x_l=x_j\). This would
give \(\nu P_{lj'}>D_*\) as well. But the reference
pair with \(j'\) must cancel the second term of (1)
at order \(D_*\), hence the pin order against \(j'\)
is \(p-D_*/2\), strictly below \(p\). At this order
the reference coefficients for \(l,j\) against \(j'\)
are identical, whereas \(\lambda_l\ne\lambda_j\).

The argument applies to any pair with such a spread,
and exchanging the two groups proves the assertion for
\(i,i'\). This uses the reference formula
\[
         P^0_{ij}=-\epsilon^{2p}\frac{s_i s_j}{(s_i-s_j)^2}.
\]

For any \(l\notin I\), the two triangle bounds through
\(i,i'\) read
\[
                -\nu B_{i'i}\le x_l\le \nu B_{ii'} .
\]
If \(2a+m_l\ne0\), one finite bound is attained, by
(1). In that event the spread already found puts
\(x_l\) at distance greater than \(D_*\) from at least
one of \(x_j,x_{j'}\), so \(l\) must be a singleton in
\(J\). This argument includes a zero entry on the
\(i,i'\) pair by dropping the corresponding infinite bound.

If \(a=0\), there is an active \(l\) with \(m_l\ne0\)
by the nonzero pin Laplacian on \(\lambda\). It is not
a singleton. Applying the last paragraph to \(I\) or,
if \(l\in I\), to \(J\), gives a contradiction.

Thus \(a\ne0\). All nonsingletons have \(m_l=-2a\) by
the same argument. All singletons lie in \(I\) or \(J\),
and those in \(J\) attain one of two finite endpoints.
The distance between the endpoints is greater than
\(D_*\), since \(j,j'\) already attain different ones.
Every singleton pair on opposite endpoints in \(J\)
must therefore cancel as in (2), so has pin order
\(p-D_*/2\). No two on the same endpoint can have
higher pin order than this. Otherwise their reference
coefficients against the same opposite endpoint would
coincide, contradicting distinctness as above. Exchanging
the groups gives the same restriction in \(I\). Thus
**every pair of singletons has order at least \(D_*\)**.
For any triangle on two singletons and a nonsingleton,
at most one pair can have order below \(D_*\), since
two such close pairs force the two singletons closer
than the threshold. Every pair in such a triangle has
strictly positive order. Hence the product of its two
orientations has order strictly above \(2D_*\). Their
sum is \(o(u)\) since \(a+a-2a=0\), so both are
\(o(u)\).

## 2. Repeated derivatives and the last singleton

Fix a singleton \(i\), and orient the pairs of other
singletons by \(j\to l\) if \(V_{ijl}/u\) has nonzero
residue. Exactly one orientation occurs, since their
sum after division has nonzero residue
\(3a\lambda_i\lambda_j\lambda_l\) and their product
has positive order. This tournament is transitive by
\[
          V_{ijl}V_{ilb}V_{ibj}=P_{ij}P_{il}P_{ib}V_{jlb}.
\]
A directed triangle would give order \(3D_*\) on the
left and at least \(4D_*\) on the right.

Choose the last singleton \(j\) in the order.
In pin displacement variables one has
\[
           \partial_i P_{ij}=(B_{jj}-B_{ii})P_{ij}
                                  +\sum_{l\ne i,j}V_{ijl}.
\]
The right side is \(o(u)\). Both diagonal residues vanish,
all other singletons have the reverse orientation, and
the nonsingleton terms were just estimated. An orientation
through the omitted slot is \(o(u)\) by (4) of the
[first velocity proof](A_STRICT_SECOND_LARGE.md).
But the derivative of the reference pair is \(o(u)\)
since its order is at least \(D_*\) and its pin order
is strictly below \(p\). Thus the mixed log jet gives
\(\partial_i P_{ij}/u\to-3a\lambda_i^2\lambda_j\ne0\).
This proves the cycle bound.

## 3. The omitted slot and pin units

Nonnegative costs of all active cycles permit an
integral diagonal gauge on the active submatrix. Indeed
take shortest path distances from an added source with
zero edges to all vertices, ignoring zero entries.
The distance inequalities give the required diagonal
orders by subtracting distances at the heads and
adding those at the tails. A common ramified extension
allows these powers.

In this gauge the active block of \(B[B,d]\) has order
at least \(p\) by the radial evaluation identity. Apply
that identity before conjugating, since logarithmic
differentiation does not lower any entry order.
For active \(i,j\), the summands
\(B_{il}B_{lj}(d_j-d_l)\) with \(l\) active have
strictly positive order. Because \(d_j-d_o\) is a unit,
**all** products \(B_{io}B_{oj}\) have strictly positive
order. Thus the gauge can be extended to \(o\), even
making the incident entries strictly positive in order.

Finally, as in §3 of the first velocity proof, the
exponential transporting one pin column to another
has integral matrix and inverse in this gauge. Indeed
the reduced matrix is nilpotent by the original scaled
eigenvalues, so integral-time exponentiation converges
coefficientwise. Hence gauge multipliers on a maximal
pin cluster differ only by units. The internal pin entries
in the original evaluation matrix have order zero,
since opposite pairs are units.

By (5) there, the tie \(\gamma=1<p,\ k\ne0\) consequently
has identical active radial velocities through order one.
This deduction alone supplies no estimate of the next
active difference. In particular no assertion of full
integrality of the character gradient at the pin scale
follows from nonnegative cycle costs alone.
