# E8 at independently chosen complex scales

## Conclusion

Use the [E8 classification](E8_ALL_CLASSIFICATION.md). Work
over \(\mathbb C\) and put
\[
             F_{\lambda,c}=D\chi_\lambda/c,\qquad c\in\mathbb C^\times.
\]
Write \(U_{\rm odd}\) for the group of all roots of unity
of odd order. The following is a project deduction.

**Theorem.** Every relation among the permutation signs of a
finite list of such maps uses an even number of entries in each
class
\[
                  (\lambda,\ c\bmod\{\pm1\}U_{\rm odd}).
\]
Consequently, for any finite list of **distinct highest weights**
and completely arbitrary nonzero complex normalizations, the
inverse group on the actual points over one common target is
\[
                            \prod_i S_{N_{\lambda_i}} .
\]
The product also holds with repeated weights if their scales
lie in distinct classes for that weight. This includes changes
of absolute value, and unit phases with ratios of infinite
order or of order divisible by four. Coincidences up to sign
identify the inverse sets by identity or inversion. The same
results hold on the ordered Cartan, on the common quotient and
on the Lie algebra. The extra Weyl marking is independent.

For two maps the result rules out equality even of their
quadratic sign fields unless both the weight and the indicated
class of the scale agree. The conclusion about remaining
classes is necessary. It does not assert the existence of
any new relation. For the [highest-root ray](E8_ALL_ROOT_SCALES.md)
alone one can already replace the class of \(c\) by \(c^2\).
The [fixed-axis comparisons](E8_ALL_PHASE_AXIS.md) and
[complex edge test](E8_ALL_PHASE_AXIS_REVIEW.md), §3,
extend the same stronger product to finite lists mixing
all multiples of \(\rho\), all multiples of \(\omega_8\),
all \(\omega_7+q\omega_8\) for \(q\ge0\), and all
\(\omega_1+q\omega_8\) for \(q>0\), with arbitrary repeats
at distinct squares of scales. The last test also applies
to other octagonal projections with no triple angular
zero on either edge.

## 1. Two real structures

Use the fixed real form of the Cartan from the root lattice.
For \(i=(\lambda,a)\), \(a>0\), let \(D_i\) be the sum modulo
two of the nonconical affine primes on which the inverse
permutation is odd. By the [positive-scale theorem](E8_ALL_SIGNS.md)
there is a real irreducible component \(B_i\) such that the
matrix
\[
                              ([B_i]D_j)_{i,j}
\]
is triangular with diagonal ones on every ordered finite set
of distinct positive pairs. Here brackets take a coefficient.
Indeed \(B_i\) is the nonconical image of the distinguished
Jacobian prime with its ordinary fold. In particular it is
unchanged by conjugation and by negation. The latter follows
from inversion on the torus and Weyl stability. The same
two symmetries preserve every \(D_i\).

We need that \(B_i\) contains unbounded smooth real points,
including on the highest-root ray where the earlier parity
test used a different real structure. Choose two leaves
avoiding one fixed active node. The remaining diagram is
connected with a nonzero label. Use the graph in
[the branch degree argument](E8_ALL_SIGN_DEGREE.md), §1.
At positive retained letters the top character and both
first layers are positive and the logarithmic covariance is
invertible. The graph solves for the second small letter
as a negative nonzero real multiple of the first plus higher
terms. These are real torus points by \(P=Q\). Equivalently
one can center using only positive real roots of the retained
letters. The graph belongs to the distinguished prime since
the normalized complementary product has nonzero constant
term and one chooses general retained letters. Its image has
radial pole \(a_i+a_j>0\) in the notation of that graph.
Its six angular ratios are independent at the limit by
the invertible covariance, and the departure ratio has
nonzero first derivative in the small letter. Thus it
gives real open patches of dimension seven with arbitrarily
large target norm. One may avoid any proper algebraic
subset on them.

**Imaginary exclusion.** For every \(i,j\), the prime
\(\mathrm i B_i\) has coefficient zero in \(D_j\).
At purely imaginary targets the involution on the split torus
\[
                            t\longmapsto\bar t^{-1}
\]
preserves the fiber, since the characters are real and
self-dual. Its fixed set is compact, so its image is bounded.
If \(\mathrm i B_i\) occurred in \(D_j\), take a general
smooth imaginary point on it of larger norm. The preceding
real patches allow this choice outside the exceptional loci.
All inverse points stay in the torus over the general point of
a nonconical divisor by [logarithmic residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The involution now pairs the ramified inverses, preserving
their ramification indices. The sum of \(e-1\) is even,
a contradiction.

## 2. Remembering phase in the parity matrix

Let \(P_0=S^1/\{\pm1\}\) act on divisors by scaling.
For precision, take as the basis for divisors the **orbits
of primes under negation**, counting a two-element orbit by
the common coefficient on its two primes. This realizes the
action of \(P_0\) even if a prime in \(D_j\) is not itself
stable under negation. Each row below uses only primes fixed
by negation.

The stabilizer \(C_i\) of \(B_i\) in \(P_0\) is finite because
\(B_i\) is nonconical. Indeed an infinite subgroup of the
complex multiplicative group is Zariski dense. It has odd
order, since its element of order two would give
\(\mathrm i B_i=B_i\), excluded by §1. Write \(T_0\subset P_0\)
for all odd-order torsion. The orbit of \(B_i\) admits a
well-defined equivariant map
\[
                 z B_i\longmapsto [z]\in P_0/T_0 .
\]
For a divisor take only the terms in this orbit, apply the
map, and sum the resulting basis vectors in the group ring
\[
                         R=\mathbb F_2[P_0/T_0].
\]
Denote this linear operation by \(r_i\). It commutes with
the phase actions by construction.

For the original real \(D_j\), the augmentation of \(r_i(D_j)\)
is exactly \([B_i]D_j\). The conjugation permutation pairs
all nonreal primes. Its fixed points on \(P_0/C_i\) solve
\(z^2=1\) in that quotient since \(B_i\) is real.
There are exactly two, represented by \(1\) and \(\mathrm i\)
since \(C_i\) has odd order. The second was excluded in §1.

For our list use the distinct positive pairs
\((\lambda,|c|)\) as both row and column indices. Hence
\(M=(r_i(D_j))\) has determinant of augmentation one. It is
injective on column vectors over \(R\). To see this, restrict
the matrix and any proposed kernel vector to the group ring
of the finitely generated subgroup supporting all their terms.
That group is a free abelian group times a finite cyclic
2-group, since quotienting the circle by its odd torsion
leaves only 2-primary finite subgroups. Its group ring is
a Laurent polynomial ring over \(\mathbb F_2\) with a possible
nilpotent variable \(z-1\) of truncation order \(2^b\)
for a generator of the finite group. An element of augmentation
one has nonzero reduction modulo this variable. It is a
non-zero-divisor by comparing the first nonzero coefficient
in the truncated variable. Use the adjugate to deduce
injectivity.

Each complex entry is a real pair followed by multiplication
of the target by the phase \(|c|/c\). A sign relation forces
the sum of the associated divisors to vanish, in particular
on the nonconical parts. Applying every row gives a vector
in the kernel of \(M\), with entries the sums of phase
basis vectors for each positive pair. Injectivity gives the
asserted even counts.

## 3. Scope

The individual group is unchanged by an invertible scalar.
Independent signs now give the product by the same Goursat
argument as in [the classification](E8_ALL_CLASSIFICATION.md),
§3, and the passage to actual group inverses is unchanged.
For any list still involving odd-order rotations one can
use the exact [divisor test](E8_ALL_RIGIDITY.md), §6.

The group-ring argument works for any family of sign divisors
with real, negation-stable triangular primes, unbounded smooth
real loci and the imaginary exclusion. It explains why the
odd-order qualification enters. For an odd prime \(p\),
\(1+z+\cdots+z^{p-1}\) in \(\mathbb F_2[C_p]\) has
augmentation one and is annihilated by \(1-z\).
Augmentation alone cannot dispose of this case.


## 4. Finiteness of the remaining label ambiguity

Use also the earlier [unrestricted vertex comparison](UNRESTRICTED_VERTEX_COMPARISON.md),
§§1–6, with its asymptotic single-fold input. That comparison
allows the competing scalar to vary in \(\mathbb C^\times\).
For all sufficiently large **non-root-parallel** selected
weights the chosen branch cannot occur in another entry,
except under the central and dual identifications. In E8
these are just equality up to sign of the scales on the
same weight. That branch has one ordinary fold at a general
point. Thus a reduced relation of signs, after identifying
duplicates up to sign, cannot use any such weight.

Only a fixed finite set of non-root-parallel weights now
remains. Their nonconical components have bounded degree,
unaffected by scaling. On \(m\omega_8\) the selected branches
have unbounded degree tending to infinity, by the
[two-letter lower bound](E8_ALL_SIGN_DEGREE.md), §2, or the
weighted-degree argument of the unrestricted comparison,
§6. They are distinct at all scales up to the stated sign
identification by [the root comparison](E8_ALL_ROOT_SCALES.md).
As the unique nonconical component on each such ray entry,
they rule out every sufficiently large root-parallel entry
in the reduced relation as well.

Consequently all possible residual relations are supported
on a **fixed finite set of highest weights**. This finiteness
claim uses the earlier asymptotic theorem and gives no
numerical cutoff. The all-weight result of §§1–3 requires
none of that asymptotic argument. Its odd-order qualification
can equivalently be stated by saying that, after allowing
a change of sign, only roots of unity of odd order can
relate two copies of one weight. For each fixed weight
the possible scalar symmetries of the sign divisor are
finite because it has a nonconical component.
