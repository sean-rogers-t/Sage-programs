# Linear stabilizers and the two root lengths in F4

This is an independent check of [affine rigidity](F4_AFFINE_RIGIDITY.md).
The main argument below for finite overgroups uses traces and
algebraic integers. It works without the classification of reflection
groups. Section 4 also checks the classification route. The last
section checks the changes of frame in the branch comparison.
The conclusions concern complex affine equivalences of the
**ordered** branch hypersurfaces of the actual torus maps.

Let \(V=\mathbb C^4\) with the usual Euclidean basis complexified,
\(q(y)=y^ty\), and \(W=W(F_4)\). The unit short and unit long
directions are respectively
\[
 \mathcal S=\{\pm e_i,\ (\pm1,\pm1,\pm1,\pm1)/2\},\qquad
 \mathcal L=\{(\pm e_i\pm e_j)/\sqrt2:i<j\}.
\]
Use \(R=\operatorname{diag}(R_2,R_2)\) with
\(R_2=2^{-1/2}\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
It interchanges \(\mathcal S,\mathcal L\), so normalizes \(W\).
Besides all signed permutation matrices, \(W\) contains the reflection
in \((-1,1,1,1)/2\), namely
\[
 U=\tfrac12
 \begin{pmatrix}
 1&1&1&1\\
 1&1&-1&-1\\
 1&-1&1&-1\\
 1&-1&-1&1
 \end{pmatrix}.
\]

## 1. Finiteness and the affine center

Take \(B=B_\lambda\) for any nonzero dominant integral highest
weight, with \(X^*(T)=P=Q\), \(F=D\chi_\lambda\) in log coordinates
and \(H=\{g\in GL(V):gB=B\}\).
We use the [individual theorem](F4_CLASSIFICATION_SESSION.md)
for the irreducible prime \(K\) with \(B=\overline{F(K=0)}\)
and the [complex-scale comparison](F4_JOINT_REVIEW.md) for the
scalar stabilizer \(\{\pm I\}\). The comparison applies because
the odd nonconical support consists of this single branch.
In particular the scale assertion needed here includes nonreal
complex scalars.

Any nonzero translation preserving \(B\) would give all translations
on its line by polynomiality, then all translations by conjugating
with \(W\), whose orbit spans \(V\). This is impossible for the
nonempty proper \(B\). Since \(-I\in W\), the unique center is
zero. Thus every affine equivalence between two such branches fixes zero.

Choose an irreducible polynomial \(f\) defining \(B\).
The condition \(f(gy)\in\mathbb C f(y)\) is polynomial in \(g\),
and describes \(H\) among invertible matrices.
For an infinitesimal symmetry \(M\), the derivation
\((My)\cdot\nabla\) preserves the line \(\mathbb C f\).
All matrices with this latter property form a Lie algebra stable
under \(W\). It contains no nonzero scalar matrix since the
Euler operator could then only have a homogeneous \(f\) as an
eigenvector.

Under \(W\), the three invariant subspaces of \(\operatorname{End}V\)
consisting of scalars, skew matrices and symmetric traceless matrices
are irreducible of dimensions \(1,6,9\). For the skew matrices,
coordinate signs separate the six pairs and permutations are
transitive. For the symmetric traceless matrices the same works
off the diagonal. The trace-free diagonal part is irreducible
under permutations because subtracting a vector from its image
under a transposition gives a coordinate difference when the
two entries differ. Conjugation by \(U\) carries
\(\operatorname{diag}(1,-1,0,0)\) to a nonzero off-diagonal
matrix. Complete reducibility gives the claimed decomposition.
The commutators of symmetric traceless matrices span the skew
matrices, using a diagonal difference and a symmetric pair.
Consequently a nonzero Lie algebra as above would contain
the entire skew part.

The skew matrices are spanned by brackets of skew matrices,
so they would then annihilate \(f\), since commutators vanish on
a preserved line. Real plane rotations would fix \(f\). On the
real coordinate axis \(f\) is even by those rotations, and on
each real sphere constant by transitivity. Polynomial identity
then gives \(f\in\mathbb C[q]\), hence by irreducibility
\(B=\{q=c\}\). This would force \(K\mid q(F)-c\).
For all supports except the end rays take the strictly positive
costs of [the Newton edge table](F4_TORUS_LIFTS.md), §1.
They expose at least two terms of \(K\) but just the vertex
\(\lambda\) of the character. On either end take active cost
one with all other costs zero. Again the character exposes only
the vertex, since every nonzero deficit meets the active node,
whereas \(K=J\) up to a unit has nonmonomial initial by
[the angular determinant](F4_RAY_REVIEW.md), §1.
In every case \(q(F)-c\) has initial \(q(\lambda)t^{2\lambda}\),
a monomial, an impossibility.

Thus the tangent space is zero. For a direct finiteness argument
choose sixteen defining equations with independent differentials
at \(I\). Write their vector of values as \(A(g)(g-I)\) in
sixteen coordinates by expanding the polynomials. Since \(A(I)\)
is invertible, \(I\) is a Zariski open singleton in \(H\).
Translation gives the same for every point. The algebraic set
\(H\) is quasi-compact and therefore finite.

## 2. An elementary finite overgroup lemma

**Lemma.** If \(H\le GL_4(\mathbb C)\) is finite, contains \(W\),
and does not contain \(iI\), then
\[
                 H\ \subset\ \mathbb C^\times W\langle R\rangle .
\]
Only the prohibition on \(iI\) is needed for this inclusion.

**Proof.** Averaging the Hermitian form over \(H\) gives a
positive form invariant under the signed permutations, hence
a scalar multiple of the standard one. Thus \(H\) is unitary.
Every trace in \(H\) is an algebraic integer, being a sum of
roots of unity. For \(g\in H\), the difference between the
traces of \(gP\) and \(gP D_j\), for a permutation matrix \(P\)
and sign change \(D_j\), is \(2(gP)_{jj}\). Thus every \(2g_{jk}\)
is an algebraic integer. Take a number field containing the entries
of the finite group. Under every embedding the group remains finite
and contains the same rational \(W\), hence is still unitary.

For a column with four nonzero entries this forces **all four
moduli to be \(1/2\)**. Indeed the mean of \(|2\sigma(g_{jk})|^2\)
over the embeddings \(\sigma\) is at least one by the integral
norm and arithmetic-geometric mean. Four such means add to four.
Equality forces each squared modulus to equal one at every embedding.

Now let \(s_v=I-2vv^*\in H\) be any involutive reflection, with
\(v^*v=1\). Suppose some coordinate \(v_j\) is zero.
For each \(k\ne j\) use \(a=(e_j+e_k)/\sqrt2\).
The trace identity in dimension four gives
\[
              \operatorname{tr}(s_v s_a)=4|v^*a|^2=2|v_k|^2 .
\]
Every nonzero such trace is a totally positive algebraic integer.
Indeed \(s_a\) is rational and every conjugate of \(s_v\) under
a field embedding is still a unitary involution of trace two,
so the same nonnegative trace identity applies. Each nonzero
trace has mean at least one, and their sum is two. Thus \(v\)
has at most two nonzero coordinates, with equal moduli if two.

In the latter case write \(v=(1,\zeta,0,0)/\sqrt2\) up to phase
and permutation, \(|\zeta|=1\). Multiplication of its reflection
by a signed transposition and inversion if necessary give
\(D=\operatorname{diag}(\zeta,\bar\zeta,1,1)\in H\).
If \(\zeta\) is nonreal, then
\[
 UDU e_1=\tfrac14
   (\zeta+\bar\zeta+2,\ \zeta+\bar\zeta-2,\
                    \zeta-\bar\zeta,\ \zeta-\bar\zeta)^t
\]
has no zero entry. The column test forces \(\Re\zeta=0\),
so \(\zeta=\pm i\). Coordinate signs would then give
\(\operatorname{diag}(i,i,1,1)\), and conjugating and multiplying
would give \(iI\). Thus every reflection with a zero coordinate
in its normal has a real root line as normal.

For any column \(v=g e_j\), the reflection \(s_v\) belongs to
\(H\). If the column has full support, some signed transform
\(U\operatorname{diag}(\epsilon_1,\ldots,\epsilon_4)v\) must have
a zero coordinate. Otherwise the column test on every transformed
first entry would give \(|\sum \epsilon_k v_k|=1\) for every
choice of signs. Squaring and averaging against each
\(\epsilon_k\epsilon_l\), \(k\ne l\), gives
\(\Re(v_k\bar v_l)=0\) for all pairs, impossible for four
nonzero vectors in a real plane. Apply the preceding test to
the transformed reflection and conjugate back. Every column
of \(g\) is therefore a phase times a vector of
\(\mathcal S\cup\mathcal L\).

Finally, for two columns \(v,w\), the line of \((v+w)/\sqrt2\)
is also the normal of an involutive reflection in \(H\).
There are three possibilities for their orthogonal real lines.

* Mixed lengths can be put by \(W\) on \(e_1\) and
  \((e_2+e_3)/\sqrt2\), using \(U\) and signed permutations.
  The sum has exactly three nonzero coordinates, impossible.
* Two short lines can be put on \(e_1,e_2\). The support-two
  test on the sum forces the phases to agree up to sign.
* Two long lines can be put on \((e_1\pm e_2)/\sqrt2\).
  Indeed either their supports agree or are disjoint. In the
  disjoint case apply \(U\) after putting them on the two pair
  sums. With phases \(\alpha,\beta\), the sum has first two
  entries proportional to \(\alpha+\beta,\alpha-\beta\).
  Their ratio, if both nonzero, is purely imaginary. This
  contradicts the real-line conclusion of the support-two test.
  Again the phases agree up to sign.

Thus a common scalar leaves a real orthonormal frame of a
single length type. Every short frame is a Weyl transform of the
coordinate frame, since after moving the first vector to \(e_1\)
the only perpendicular short vectors are the other signed axes.
For a long frame apply \(R\) first. This proves the lemma.

## 3. Comparing two stabilizers before knowing either one exactly

For the branch group the scalar subgroup is \(\{\pm I\}\).
Thus the only possibilities from the lemma are
\(W,\langle W,R\rangle,\langle W,iR\rangle\).
Indeed an element \(cwR\), with \(w\in W\), would give \(cR\)
by left multiplication, then \(c^2 I\) by squaring.
The two larger alternatives cannot occur together.

In each case **the subgroup generated by all reflections is exactly
\(W\)**. A complex reflection has trace \(3+\zeta\) for a nonidentity
root of unity \(\zeta\). This trace has positive real part and its
only possible real value is two. But
\(\operatorname{tr}(wR)\in\frac1{\sqrt2}\mathbb Q\) since
all Weyl matrices have rational entries, and
\(\operatorname{tr}(iwR)\) is purely imaginary. Hence no
reflection occurs outside \(W\). An equivalence of two branches
conjugates their stabilizers and therefore normalizes \(W\).

For completeness, if \(A\) normalizes \(W\), \(A^tA\) is invariant
under signed permutations and is scalar. Scale \(A\) to be complex
orthogonal. Conjugating coordinate reflections then sends each
axis to a root line. To see the root-line assertion directly,
any element of \(W\) is a real orthogonal matrix with a short
frame as columns, hence signed monomial or all entries \(\pm1/2\).
An involutive reflection of the first kind has a coordinate or
signed pair normal. In the second kind its real unit normal \(v\)
satisfies \(|2v_jv_k|=1/2\) for \(j\ne k\), so is a half root.
The orthogonal scaling of \(A\) now has real columns since each
has bilinear square one on a real unit line. The mixed-length
exclusion of §2 again applies, using the conjugate of a pair
reflection. Thus
\[
           N_{GL(V)}(W)=\mathbb C^\times W\langle R\rangle .
\]
Scalar equivalence is already settled by the complex-scale
comparison. The remaining question is \(B_\mu=cR B_\lambda\).

## 4. Check against the finite reflection group classification

As a separate check, a finite reflection subgroup containing \(W\)
is primitive. A system of two or four summands would give a
\(W\)-stable space of traceless block scalars of dimension one or
three, impossible by §1. Among the real rank-four possibilities
the orders of \(A_4,B_4,D_4,H_4\) fail divisibility by
\(|W|=1152\). See the
[finite Coxeter table, Table 7.1](https://www.maths.ed.ac.uk/~igordon/Spencerthesis.pdf#page=192).

For the genuinely complex primitive groups use
[Cohen, Theorem 5.12](https://www.numdam.org/article/ASENS_1976_4_9_3_379_0.pdf#page=58),
the [degrees in §4.16](https://www.numdam.org/article/ASENS_1976_4_9_3_379_0.pdf#page=35)
and the [order and center formulas in §1.4](https://www.numdam.org/article/ASENS_1976_4_9_3_379_0.pdf#page=4).
For \(G_{29}\) the order is \(7680\), failing divisibility.
For \(G_{31}\) and \(G_{32}\) the orders are \(46080,155520\)
and the centers have orders four and six respectively. The centers
are scalar by irreducibility, excluding both for branch stabilizers.
The classification and elementary arguments consequently give
the same reduction.

## 5. Checks on exchanging the lengths

Use the notation of [the affine proof](F4_AFFINE_RIGIDITY.md),
§§2–6 and the ambient specialization in
[the independent-sign argument](F4_JOINT_REVIEW.md), §1.

**Fixed loci.** Transporting the two short tail signs by \(R\)
gives signed permutations of the selected tails. They fix the
selected torus point, including its half-root coordinate, since
the change of any character is an integral combination of
\(e_3,e_4\). The candidate fixed torus for its own short signs
is connected. In the three-sign diagonal test there are two
components, both retained below. The Puiseux specialization
requires the invariant order to annihilate the limiting target.
For the nonconstant plane families, no fixed nonzero lattice
vector can annihilate the varying projective direction. For
the axial family, the invariant order line pairs nontrivially
with the target. These statements concern the ambient odd count
and do not require the restricted two-variable map to have odd
ramification.

**Nontrivial tails.** In the plane frame \(\beta,\gamma\) one
has \(R\beta=\gamma/\sqrt2,\ R\gamma=\sqrt2\beta\). This gives
the factor \(1+W_*\) in \(Y_*'\) and its reciprocal in \(\xi'\)
in the affine proof. Taking \(W_*=0\) on the extended graph
therefore sends \(\xi\) to \(\ell R_2\xi\). A corner can only
match an interior limiting direction, and the pole comparison
forces \(A=A'\). At the matched endpoints the substitution
\((h',k')=\theta(h+k,h-k)\) exchanges the two indicator tests
\[
 [a'=b'+h'+k']=[b=h],\qquad
 [b'=h'=k']=[a=b+h+k,\ k=0].
\]
The distance to the endpoint along the ray is of order \(e^{-s}\)
in each log frame. In both directions the positive top coefficient
is followed at gap one by lowering a coordinate with positive
entry along its B2 short root. Hence the rates compare directly.
Writing \(S=[a=b+h+k,\ k=0]\), \(T_0=[b=h]\) gives axis rate
\(h+u/2+v-uS-vT_0\) and transformed diagonal rate
\(\theta(2h+2v(1-T_0)+u(1-S))\).
For \(S=0\) these differ by the factor \(2\theta>1\).
For \(S=1\) the first is negative when \(T_0=1\), and otherwise
the two are \(a\) and \(4\theta a\). This verifies the obstruction.

**Trivial tails.** For \(x=u/v\), transforming the same normal
gives \(\beta(R\nu_0)=-u/\sqrt2\) and
\(\gamma(R\nu_0)=\sqrt2v\). Thus the four curvature constants are
\[
 20E/v=5x+8,\quad20D=5x-8/x,\quad
 20E'/v=\theta(10+8x),\quad
 20D'=\sqrt2\theta(4x-10/x).
\]
The transformed full-pole output and transformed normal pairing
both gain \(\ell\), which cancels. Multiplying
\(E(D')^2-E'D^2\) by \(20^3/(\theta v)\) gives
\[
  -2(x^2-2)(4x^2+9x+8)(5x^2+18x+10)/(x^2(x+2)).
\]
It cannot vanish for positive rational \(x\).

**Changed axial pin and end comparison.** At the pin the local
square-root convention implies \(\sqrt{w^{-1}}=-1/\sqrt w\)
near \(w=-1\). The sign change of \(e_2\) consequently negates
both \(r\) and \(u\), fixing \(r/u^3\). The balance
\(20C+B_{uu}r/u^3=0\) has simple root in this last variable.
The analytic critical arc is invariant, and its slope is an
odd local parameter because its first angular coefficient in the
scaled output is \((3/4)B_{uu}\ne0\).
For a selected node 1 fold the coefficient in the parenthesis
of equation (7) of the affine proof is \(-2/5\) at \(d=1\)
and \(8-4/A\) otherwise. Motion of the angular argument contributes
nothing there since \(D_t^2 P_*=0\). This distinguishes its
slope expansion from the even one and from the node 4 candidate.

For the axial B3 derivative obstruction put \(M=(m+2)(m+3)\),
so \(n^2=4M+1\). At a hypothetical stationary argument of
multiplicity at least two away from the pins, the differential
equation for \(U=1+2Mz/3+Tz^2\) in the affine proof gives
\[
 (5+(6-M)z)T=2M(M-2)/3 .
\]
In particular the denominator is nonzero. Substituting this
value and \(U'=2M/3+2Tz\) into
\((1+z)(U+2zU')^2-1-(4M+1)zU^2\) yields
\[
 \frac{4M(M-6)(M-2)z^3}{9(5+(6-M)z)^2}
       \big(4Mz^2+(4M+6)z+5\big).
\]
The quadratic has nonsquare discriminant \((4M-4)^2+20\)
and would force the trace of the algebraic integer
\(m(4z+2)\) to be \(-6m/M\in(-1,0)\), impossible.

**Minimal representation.** Here the branch would be its own
image under \(cR\), so \(c^2=\pm1\). There is also a comparison
using bilinear squares. On the selected short axis put
\(X=s+s^{-1}=-1+\sqrt3\). The potential is \(6+X^2+8X\),
the axial Hessian entry is \(X^2+2X-2\) with simple zero and
the other three entries are \(2+2X\). Hence
\(q(F)=(X^2-4)(X+4)^2=-36-24\sqrt3\).
On the candidate fixed locus use \(x=t^{e_1}=t^{e_2}\) as
the common vector value and take \(t^{e_3}=t^{e_4}=1\).
The all-positive half-root value is \(\delta x\), \(\delta=\pm1\).
Equivalently these letters describe the quotient lattice
\(\mathbb Z\oplus\mathbb Z/2\). The restricted character is
\(6+8\delta+(2+4\delta)(x+x^{-1})\).
A diagonal kernel forces \(x+x^{-1}=0\), giving
\(q(F)=-8(1+2\delta)^2\) on the two components. Neither equals
the transformed irrational square.

Together with the unchanged edge exclusions in the affine proof,
these checks exclude \(cR\). The linear group of each branch is
therefore \(W\), and every affine equivalence identifies the
weights. This is a deduction for the specified branch family.
It neither classifies arbitrary hypersurfaces with Weyl symmetry
nor asserts that the normalized length interchange lifts to the
original torus.
