# The smallest genus among all quotients of the exceptional Weyl marking curve

## Result

Use a general highest-coordinate line on the complex adjoint quotient
in E6, E7 or E8. Fix general values of all homogeneous basic invariants
except the one of highest degree \(h\), and write \(s=p_h\).
Let \(L/\mathbb C(s)\) be its Cartan marking field, Galois with
group \(W\) by the [invariant line theorem](INVARIANT_LINE_MONODROMY.md).
Take genera of smooth projective normalizations.

**The intermediate field of smallest genus, excluding the base,
is unique.** It is the sign quadratic subfield of the Weyl group.

| Type | \(h\) | Smallest genus |
|---|---:|---:|
| E6 | 12 | 2 |
| E7 | 18 | 3 |
| E8 | 30 | 3 |

Consequently **every nonconstant rational substitution in the line
parameter retains the whole Weyl marking group**, with no bound on
its degree. More generally this holds under any nonconstant base
change by a smooth curve of genus smaller than the displayed
minimum. Otherwise its function field would meet \(L\) in an
intermediate field other than the base, impossible by
Riemann–Hurwitz. Since \(L\) is Galois, trivial intersection
suffices. At the displayed genus the only possible loss is sign.

These are assertions about the marking. In the joint inverse problem
one must still check independence from the other fields. The proof
is a project deduction using standard finite root systems, elementary
representation theory and Riemann–Hurwitz. A useful published
comparison is [Lerche and Warner, §2](https://arxiv.org/abs/hep-th/9608183),
who use the E6 reflection cycles and Coxeter orbit lengths for the
27 in a spectral construction with a further degree-two substitution.
We include the corresponding check on the original invariant line.
We make no literature priority claim. See the
[exact root and genus tests](tools/check_weyl_line_genus.py).
The last section supplies an additional check on E6 cubic branch
counts along this line.

## 1. Branch cycles

Write \(r\) for rank. There are \(r\) finite simple reflection
branch points and the infinity inertia is generated, up to conjugacy
and inversion, by a Coxeter element \(c\). Here are details including
the behavior under choice of generators.

Take \(c=s_1\cdots s_r\) in Bourbaki order. Its rational characteristic
polynomial in the three cases is respectively
\[
                \Phi_{12}\Phi_3,\qquad
                \Phi_{18}\Phi_2,\qquad
                \Phi_{30},
\]
using cyclotomic polynomials. The primitive \(h\)-th eigenvectors
are regular. For a direct finite verification multiply the simple
reflection matrices \(I-e_i e_i^t C\) in simple-root coordinates
with Cartan matrix \(C\). The kernel of \(\Phi_h(c)\) is not
annihilated by a single root, as checked by generating all roots
from a simple one. A root killing one primitive eigenline would
kill all Galois conjugates. The checker also verifies the displayed
polynomials.

At a primitive eigenvector every smaller invariant vanishes by
homogeneity. The highest cannot vanish too since the quotient is
finite. Scale to make its value one. Now the squared Weyl denominator
is a polynomial of weight \(rh\) on the quotient, nonzero at that
point. Its degree in \(s\) is exactly \(r\). It is irreducible
downstairs since all root hyperplanes are conjugate and invariant
vanishing along a reflecting wall has even order. On the general
line there are therefore \(r\) simple zeros, transverse and off
the higher intersections. These give reflections.

At infinity put \(s=t^{-h}\). Lift the rescaled invariant values
to \(x(t)\) near the regular eigenvector \(x_0\) with
\(cx_0=\zeta x_0\) for a primitive \(h\)-th root \(\zeta\).
This is regular lifting in an étale chart. The values for \(x(t)\)
are \(1\) at highest degree and the chosen lower constants times
\(t^j\) at degree \(j\). The actual Cartan lift is \(x(t)/t\).
Uniqueness gives \(x(\zeta t)=\zeta c^{-1}x(t)\).
This proves the inertia assertion. No other branch points occur.
In particular the unique quadratic quotient, given by the reflection
sign, is branched at these finite points and at infinity exactly
in odd rank. Its genus is the table entry \(g_0\).

## 2. A genus bound using only the root lines

Let \(H<W\) be any proper subgroup of index \(d\). Let \(\Psi\)
be the set of roots whose reflections are in \(H\), with
\(m=|\Psi|\). This is a root subsystem by conjugation, and \(H\)
normalizes it. Let \(\kappa\) be the number of cycles of \(c\) on
\(W/H\). A reflection fixes \(d\,m/(rh)\) cosets by counting and
transitivity. Hence the genus \(g\) of \(L^H\) satisfies
\[
                2g-2=d\,\frac{r-2-m/h}{2}-\kappa .              \tag{1}
\]
If \(m=0,\ d\ge3\), use \(\kappa\le d\) to get
\(2g-2\ge d(r-4)/2>2g_0-2\).
Index two has already been handled, since the conjugate reflections
generate. From now on \(0<m<rh\).

Form the graph on root **lines**, with adjacency for distinct
nonperpendicular lines. On ordered pairs there are exactly three
Weyl orbits, given by equality, adjacency and distinct orthogonality.
The adjacency eigenvalues and multiplicities are as follows.

| Type | Spectrum (exponent gives multiplicity) | Lower bound \(d_0\) for \(d\) |
|---|---|---:|
| E6 | \(20^1,2^{20},(-4)^{15}\) | 16 |
| E7 | \(32^1,4^{27},(-4)^{35}\) | 28 |
| E8 | \(56^1,8^{35},(-4)^{84}\) | 36 |

These small graph facts can be checked directly as in the script.
Close the ordered pairs under the same simple reflections, then
form the zero-one matrix by the Cartan inner product. For example
in E6 the orbit sizes are \(36,720,540\) in the stated relation
order. Also one can choose a line \(a\) adjacent to \(ca\) in
each case, checked in the same coordinates.

Here is how to verify the last column without knowing any subgroup
list. The commuting algebra of the complex permutation representation
has dimension three by ordered pair orbits. Thus the three eigenspaces
are irreducible. The indicator of the lines in \(\Psi\) has nonzero
constant and nonconstant projections. Its orbit span is therefore
of dimension at least one plus the smaller nonconstant multiplicity.
This dimension bounds the number of translates from below and \(H\)
preserves the indicator. Thus \(d\ge d_0\).

Let \(k\) be graph degree, \(\theta\) the larger nonconstant eigenvalue
and \(p=m/(rh)\). For a uniform ordered edge the probability that
membership in \(\Psi\) differs between the two ends is at least
\[
                       2(1-\theta/k)p(1-p).
\]
Indeed the mean square of the centered indicator is \(p(1-p)\)
and its adjacent correlation is at most \(\theta/k\) times this
number, by the self-adjoint normalized adjacency. A coset \(wH\)
fixed by \(c\) requires \(w^{-1}a,w^{-1}ca\) to have the same
membership. For general uniform \(w\) they give a uniform ordered
edge. Moved cosets occur in cycles of length at least two, so (1)
gives
\[
    \frac{2g-2}{d}\ \ge\
        \frac{r-4-m/h}{2}+(1-\theta/k)p(1-p).                  \tag{2}
\]
For \(0<m\le24,56,126\), respectively, this exceeds
\((2g_0-2)/d_0\). Simply test both endpoints for this concave
quadratic, allowing zero. This proves strictness in that range.

## 3. Only large root subsystems remain

For clarity, the following is the entire enumeration needed.
List products of A, D and E systems up to the ambient rank and
retain only those above the root-count thresholds after (2).
The counts for an irreducible of rank \(b\) are \(b(b+1)\),
\(2b(b-1)\), and \(72,126,240\) in the corresponding exceptional
ranks. At full rank the determinant of the product lattice divided
by the ambient determinant must be an integer square, the square
of its index. The irreducible determinants are \(b+1,4\), and
\(3,2,1\), respectively. After this test and deleting the whole
ambient system one gets

| Ambient | Possible types before any embedding test |
|---|---|
| E6 | \(A_1 D_4,\ A_1 A_5,\ A_2 D_4,\ A_5,\ D_5\) |
| E7 | \(A_1 D_6,\ D_6,\ E_6\) |
| E8 | \(A_1 E_7\) |

In E6 delete \(A_2 D_4\) as well. Its index would be two in an
even integral lattice. An extra class must come from an order-two
element of its dual quotient, hence from \(D_4\) alone as \(A_2\)
has odd determinant. But in the even-sum lattice \(D_4\) each
nonzero class has a representative of squared length one (a unit
vector or a half sign vector), impossible by evenness.

In every case left, \(H\) preserves some real line. Take the
perpendicular of the subsystem or of its distinguished component
of rank \(r-1\). If \(\ell\) is such a line, \(wH\mapsto w\ell\)
has equal fibers. For any subspace of dimension \(b\) the fraction
of these lines it contains is at most \(b/r\). Indeed the average
of the orthogonal rank-one projections is \(I/r\) by irreducibility.
Pair with the projection to the subspace. We also use that a
coset cycle length is at least its line cycle length, and that
\(\kappa/d\) is the mean reciprocal cycle length on cosets.

* E8. Every real line has cycle length at least 15 by the
  characteristic polynomial. With \(m=128,\ d\ge36\), (1)
  is more than sufficient.
* E7. Outside the one-dimensional minus eigenspace every line has
  length at least nine. Hence \(\kappa/d\le1/7+(6/7)/9\).
  Insert \(m\le72,\ d\ge28\) into (1) to get \(g>3\).
* E6. Every line has length at least three. Outside the two-plane
  of primitive third roots it has length at least six. Thus
  \(\kappa/d\le(1/3)/3+(2/3)/6=2/9\). For \(m\le32,\ d\ge16\)
  this suffices. For \(D_5,\ m=40\), we have \(d\ge27\).
  Indeed the perpendicular line is a minuscule line. To check,
  move a nonzero vector on it to the dominant chamber. Its
  perpendicular roots give a standard parabolic of rank five
  containing \(D_5\), hence exactly \(D_5\) by the E6 diagram.
  The two possible omitted nodes are the minuscule ends. Neither
  minuscule vector is conjugate to its negative by its nonzero
  order-three central class. Its vector orbit, hence line orbit,
  has size 27. Equation (1) now gives \(2g-2\ge27/9>2\).
  As a separate exact check, on that 27-element action \(c\) has
  cycles of lengths \(12,12,3\) and a reflection has six
  transpositions. The genus over the original \(s\)-line is four.
  The genus 34 in the cited spectral construction uses a further
  rational substitution.

This completes the genus assertion. The argument bounds **all**
subgroups by their reflections, without assuming they are generated
by reflections. The checker additionally verifies (1) on every
standard maximal parabolic by explicit permutation cycles.

## 4. Exact degree of an E6 orbit product on the line

This is also an independent count for the cubic Kummer factors in
the inverse problem. Use an orbit of primitive normals \(\nu\)
with nonzero class modulo the coroot lattice, in the E6 metric of
root length squared two. Its size \(n\) is the number of hyperplanes
because negation cannot preserve the orbit. Take the product over
the orbit of the corresponding linear forms, using the common
orientations. As a polynomial in the moving \(s\) on the general
highest line its degree is exactly
\[
            \begin{cases}
            1 & \text{minuscule orbit},\\
            20 & \text{the remaining orbit directions meeting
                         the primitive-third plane},\\
            n/12 & \text{otherwise}.
            \end{cases}                                        \tag{3}
\]
Here the middle case allows different orbits of normals, all of
size 270. Every nonminuscule degree is at least 18.

To see this, use the lift \(x(t)/t\) of §1. By rationality the
normals annihilating \(x_0\) lie exactly in the primitive-third
real two-plane \(U\), since the entire primitive twelfth summand
is then annihilated. Write \(m_0\) for their number. For such a
normal the first nonzero pairing with \(x(t)\) has order five.
Indeed the coefficient of order \(j\) has \(c\)-eigenvalue
\(\zeta^{1-j}\), so none below order five contributes. The order
five coefficient is the inverse differential in degree five
times the chosen nonzero general degree-five value. There are no
lower-degree cross terms of total weight five. This coefficient
is a nonzero primitive-third eigenvector. No nonzero real vector
in \(U\) annihilates it. Consequently the degree is
\[
                               (n-5m_0)/12 .                     \tag{4}
\]
One can read the degree from the Laurent order at infinity
because the orbit product is a polynomial on the invariant side.

In simple-root coefficients an explicit basis of \(U\) for the
chosen \(c\) is
\[
             (1,0,0,0,1,0),\qquad (0,0,1,0,0,1).
\]
Among the 36 positive roots, 12 restrict to zero and eight each
restrict up to sign to
\((2,-1),(-1,2),(1,1)\). These statements are verified directly
from \(C,c\) in the script. Thus the three restricted walls give
six open sectors and six boundary rays. In a sector the perpendicular
root system is rank four with 24 roots, hence \(D_4\). It is
parabolic since it stabilizes the vector. On a ray it is rank
five with 40 roots, hence \(D_5\). So the two orbit sizes are
\(51840/192=270\) and \(51840/1920=27\), respectively. Each
sector lies in the closure of some full chamber by its fixed root
signs, hence contains at most one point of a given orbit. The same
holds for each boundary ray. The rays are minuscule lines by the
preceding argument, and include a point of each minuscule orbit by
negation. For \(m_0>0\) integrality of (4) and \(m_0\le6\) now
force the counts 6 and 3 respectively. This proves (3).

Finally at rank at most four a parabolic stabilizer has order at
most \(192\) from the E6 subdiagrams. At rank five deleting one
node gives vector orbit sizes \(27,72,216,720,216,27\) in order.
Size 72 uses the highest root direction and every integral
coweight on it has trivial central class. The lower bound 18
follows. These degree calculations concern potential hyperplane
orbits. They do not say every such orbit carries an actual nonzero
column.
