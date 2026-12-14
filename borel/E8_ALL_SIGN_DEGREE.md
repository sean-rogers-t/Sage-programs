# Minimum degree of the E8 sign branch

On the ordered Cartan take a nonempty finite list of
nontrivial E8 irreducible characters with the maps
\(D\chi_\lambda/c\), \(c>0\). Assume the pairs
\((\lambda,c)\) are distinct. Take the product of
the signs of their inverse permutations. Let \(D\)
be its reduced affine branch support after deleting
components homogeneous under all scalar dilations.
Use ordinary degree of the projective closure.

**Theorem (project deduction).** One has
\[
                   \boxed{\deg D\ \ge\ 2\,626\,560}.
\]
Equality holds precisely for one copy of the adjoint map,
at any one scale. This measures a quadratic field on the
target. Its degree as a field extension is two. The large
number measures the branching of that field.

The [joint sign theorem](E8_ALL_SIGNS.md) gives, for each
entry, an irreducible nonconical Weyl-stable branch
\(B_\lambda\), the image closure of its distinguished
critical prime \(K\). Its sign is odd there. Take the
first entry in the triangular order. Its branch survives
in \(D\), so it suffices to give the bound on each such
branch. For \(\omega_8\) use the [adjoint calculation](EXCEPTIONAL_GAUSS_WORK.md)
and for \(\omega_1\) use the [3875 proof](E8_ALL_3875.md),
which gives 81,454,080. The adjoint has no other nonconical
branch. Thus if the first entry is adjoint and equality
holds, removing it leaves no nonconical sign, which is
impossible for a nonempty remaining list by triangularity.

## 1. Two vanishing letters

We use [the projective comparison in E7](E7_ALL_SIGN_DEGREE.md),
§2. Here every height is integral. Write \(d\) for Dynkin
labels and \(a=C^{-1}d\). Choose two nodes \(i,j\) whose
deletion leaves a positive label in every component.
Each deleted vertex must itself be active or touch a
retained node. Put \(a=a_i,b=a_j,h=a+b\) temporarily.
In centered lowering letters \(x,y\) at those nodes and
retained angular letters \(Z\), the expansion is
\[
       x^{-a}y^{-b}(H+xX_i+yX_j+O((x,y)^2)).
\]
Use a monomial cover to center if necessary. The first
terms really occur by path lowering. At positive angles
\(H\) has invertible log covariance. The stripped Hessian
initially has a one-dimensional kernel in the plane
direction with evaluations \(b,-a\). Its determinant up
to a unit starts with \(b^2 x X_i+a^2 y X_j\), by
contraction with this kernel. The resulting graph belongs
to \(K\), since the complementary product normalized to
have constant term one in lowering letters is nonzero
at general angles. Use [the prime proof](E8_ALL_VERTEX.md),
[the simple-cone proof](WALL_FACE_SIEVE.md) or the two ray
proofs referenced in the classification.

Take the first plane output divided by \(a\) as radial
coordinate \(Y\), write the second divided by \(bY\) as
\(1+w\), and put \(T=1/Y\). The other ratios tend to
\(D\log H\). Direct substitution as in the E7 proof gives
\[
 w=\frac{h X_i}{a^2 H}x+O(x^2),\qquad
 T^2=\text{const}\cdot w^{2h}
       \big(\mathcal L^{-1}+O(w)\big),\qquad
 \mathcal L=H^{2-2h} X_i^{2a} X_j^{2b}.
\]
The constant is independent of \(Z\). The opposite graph
with \(-T\) occurs by inversion and Weyl stability of \(K\).
Over general angular output each different value of
\(\mathcal L\) at regular angular lifts therefore gives
two distinct graph germs of order \(h\). An equation of
the projective closure of \(B_\lambda\) contains their
linear factors in \(T\) in local analytic coordinates,
so its restriction at \(T=0\) has order at least \(2h\)
in \(w\) per value. The leading homogeneous polynomial is
nonzero. Its hyperplane in question has normal
\(b\omega_i^\vee-a\omega_j^\vee\).

It follows that for \(k\) distinct values over general
angular output the contribution is at least
\[
               2h k\,\#W[b\omega_i^\vee-a\omega_j^\vee].
                                                            \tag{1}
\]
The orbit counts **lines**. Contributions for distinct
orbits add, and \(k=1\) always works. No assumption on
how many critical points map to a general value of the
actual branch enters this comparison.

## 2. The uniform reduction

For a label supported at both 1 and 8 alone use deletion
25. The ratio \(a_2/a_5\) lies strictly between \(3/5\)
and \(5/8\). No extra root is perpendicular to the normal
in (1), since the coefficients at 2 and 5 are at most
three and five. Hence the orbit size is
\(696729600/(2\cdot24^2)=604800\), using A3 and A3.
This already suffices.

If there is any positive label among 2 through 7, take
deletion 18. Its ratio lies strictly between one and two,
so the perpendicular system is D6, since both highest-root
coefficients are two. The line orbit has size 15,120.
Thus \(a_1+a_8\ge87\) suffices. At most 39,739 label
vectors, including zero, have
\[
        a_1+a_8=(6,8,11,16,13,10,7,4)d\le86 .
\]
The [first test](tools/check_e8_all_sign_degree.py) tries
deletions 12, 28, 18, 25, 23, 38, 15, 27 whenever admissible.
It reflects the normal to the closed dominant chamber,
counts the stabilizer from the zero labels and divides
the orbit size by two since negation belongs to \(W\).
It deduplicates projective normals before addition. A
second short proof is in [the review](E8_ALL_SIGN_DEGREE_REVIEW.md).

The remaining rows, including the end rays, are below.
The fourth column is the bound before multiplying by \(k\).

| Weight | Deletion | Retained system | Bound for \(k=1\) | \(k\) used |
|---|---|---|---:|---:|
| \(m\omega_8,\ 2\le m\le30\) | 12 | A6 | \(86400m\) | 21 |
| \(2\omega_1\) | 28 | A6 | \(967680\cdot2\) | 21 |
| \(m\omega_7,\ 1\le m\le6\) | 12 | A6 | \(172800m\) | 21 |
| \(\omega_7+\omega_8\) | 12 | A6 | 259200 | 21 |
| \(\omega_6\) | 28 | A6 | 1797120 | 21 |
| \(m\omega_2,\ 1\le m\le10\) | 18 | D6 | \(241920m\) | 32 |

The bounds without multipliers already suffice on the
larger end multiples. The two single small end weights
were treated separately. Every improved number in the
table is strictly greater than the adjoint value.

## 3. Separating the angular values

In A6 take the coweight line cutting off two letters,
at node 7 for deletion 12 and node 6 for deletion 28.
In D6 take the spin coweight at 2. Use the simply
connected angular torus and a primitive integral multiple
of a line. For every table entry the [angular checker](tools/check_e8_all_sign_degree_angular.py)
exhibits a point on the line satisfying, with \(D_0\)
the axial derivative,
\[
 DH=0,\quad H X_i X_j\ne0,\quad
 \det D^2 H\ne0,\qquad
           a X_jD_0 X_i + b X_iD_0 X_j\ne0 .                 \tag{2}
\]
Here \(H=\chi_\mu\) for the retained highest weight.
For a deleted node \(l\) put \(\eta_l\) equal to the sum
of the fundamental weights at its retained neighbors. Then
\[
 X_l=H\chi_{\eta_l}-\mathbf1_{d_l=0}\chi_{\mu+\eta_l}.
\]
This follows from the first parabolic layer of the Weyl
formula as in [the corner calculation](WALL_E8_JOINT.md).
The unshifted characters are used with the centered letters.

The script evaluates each character as a quotient of Weyl
sums along the prescribed line. Group by the residual Levi
of the line, A1 plus A4 or A5. For each coset use its sign
and central power and evaluate the remaining alternating
quotient at identity by the signed dimension formula.
A second transverse derivative uses the same sum weighted
by the Casimir on that component, as in
[the angular audit](E8_ALL_SECOND_REVIEW.md). The denominator
is treated by the identical procedure at highest weight zero.
By symmetry the transverse first derivatives vanish.
The axial stationary numerator is \(D_0f\,r-f D_0r\)
for \(H=f/r\). Remove repeated roots and zeros of the
denominator or other required factors by gcd over the
rationals. At least one good root remains in each entry.
In particular for \(X_l=Y_l/r^2\) the final test clears
to
\[
    r(a Y_jD_0Y_i+bY_iD_0Y_j)-2hY_iY_jD_0r\ne0 .
\]

In angular **output** coordinates, the logarithmic
differential of \(\mathcal L\) is now a nonzero covector
parallel to the axis. Indeed \(D\log H=0\), the last
test gives nonvanishing and the log covariance is invertible
and preserves the axial line by symmetry. Weyl translates
give distinct differentials, and thus distinct germs of
values over zero. For A6 the vector orbit has
\(\binom72=21\) elements. For D6 the even sign changes
give 32. Here the opposite vectors are different, since
we are comparing actual nonzero differentials. Each germ
can be continued to general angles, so this proves the
multipliers in the table. Central changes of angular lift
do not affect the differential. The [second computation](E8_ALL_SIGN_DEGREE_REVIEW.md)
replaces both Weyl calculations by different determinants.

~~~sh
python -B tools/check_e8_all_sign_degree.py
sage -python tools/check_e8_all_sign_degree_angular.py
sage -python tools/check_e8_all_sign_degree_review.py
~~~

The result is a sharp minimum for reduced nonconical
sign divisors. It gives no exact general formula for
their degrees and no count of all local ramified points.
