# The first two sign degrees in E6

## 1. Statement

Work over the ordered complex Cartan with the conventions of the
[classification](E6_ALL_CLASSIFICATION.md). For a nonempty set of
distinct nonzero irreducible highest weights let \(D\) be the **reduced
nonconical** affine support of the product of their packet signs.
Use ordinary total degree in the six linear coordinates.

**Project theorem.** The two smallest degrees of \(D\) are
\[
 \begin{array}{r|l}
 6480 & \{\omega_1\},\ \{\omega_6\}\\
 8748 & \{\omega_2\}.
 \end{array}
\]
Every other set has larger degree. In particular, a general ordered
line meets these two smallest exceptional branch arrangements in
exactly the indicated numbers of points over the algebraic closure.
Conical factors are excluded throughout.

This is a second proof of the bound in the
[angular count](E6_ALL_SIGN_ORBITS_REVIEW.md) and a strengthening.
We use its analysis of angular coordinates and the identification of
the odd prime in [the orbit theorem](E6_ALL_SIGN_ORBITS.md). The new
count uses the whole diagram, the symmetry of a self-dual character,
a uniform argument on the long rays and five small tests by Demazure
operators. The special degrees themselves are inputs from the project
[minuscule](EXCEPTIONAL_MINIMAL_MONODROMY.md) and
[adjoint](E6_ARITHMETIC_MONODROMY.md) proofs.

## 2. Two multipliers in the count

Let \(K\) be the distinguished determinant prime and \(B_\lambda\)
the closure of its image. For each pair \(i,j\) of deleted nodes use it
if every connected component of the remaining diagram contains an
active node and each deleted node is active or touches the remaining
diagram. The first condition supplies the four independent angular
directions. The second supplies both first layers. Indeed lower first
at the deleted node if active, and otherwise along a path from an
active retained node. Put \(a_i=(\lambda,\omega_i)\). The two-node
calculation contributes the numerator \(u\) of
\(a_i+a_j=u/\ell\) to the multiplicity in the leading homogeneous
form of the reduced branch equation along the hyperplane of normal
\[
                           a_j\omega_i-a_i\omega_j.
\]
This uses the general-angle argument, in particular the unit test
on the complement of \(K\). We take the maximum over all pairs
giving the same projective Weyl orbit, multiply by its number of
lines, and **sum** over distinct orbits. Hyperplanes with different
normals up to scalar are different linear factors of the top form.

For self-dual \(\lambda\) this whole lower bound doubles. Indeed
\(\lambda\in Q\), \(\ell=1\), and inversion preserves \(K\).
For the last assertion, \(J\) is invariant under inversion, and
on the 45 mixed supports \(K\) has width at least five times the orbit width in a direction
where \(J\) has at most six times that width. A second inverted
prime of that width is impossible. This follows from the
[width proof](E6_ALL_CLASSIFICATION.md) on mixed supports.
For a [simple tangent support](WALL_FACE_SIEVE.md), inversion
followed by the longest element permutes the simple letters by
opposition and preserves the unique marked reciprocal-sum factor
in the vertex initial. It must preserve its unique prime as well.
On a ray the critical divisor is irreducible.

Consequently \(-B_\lambda=B_\lambda\). In a projective affine chart
at infinity write \(T=1/Y\), where \(Y\) is the chosen linear
output, and use ratios for all other coordinates. The local graphs
\(T=cw^u+\cdots\) at general angular output are accompanied by
\(T=-cw^u+\cdots\) since all ratios are unchanged and \(c\ne0\).
They are different graphs over the same directions. Both contribute
to the multiplicity along \(w=0\), as in §5 of the angular count.
When using several angular inverses, we therefore distinguish the
leading coefficients **up to sign** before doubling. The same
observation applies to the root-wall graphs in §3 of that note.

## 3. Uniform parts of the estimate

Arrange \(d_1\ge d_6\) by diagram symmetry. Apart from the
families \(d\omega_2\) and \(d(\omega_1+\omega_6)\), the pair
\(2,6\) gives 432 hyperplanes and
\[
             3(a_2+a_6)=5d_1+9d_2+10d_3+15d_4+11d_5+7d_6.
\]
The positive inequalities in §2 of the angular count give that
orbit size. A numerator of 21 suffices. For balanced ends the pair
\(2,3\) gives \(1080\cdot5d\) before doubling, already sufficient.

**Long-end rays \(d\omega_1,\ d\ge2\).** Retain the chain
\(1,3,4,5\) in that order. In five homogeneous letters put
\(H=h_d\), the complete symmetric function. The layer formulas
are
\[
        X_2=e_4h_{d-1}-e_5h_{d-2},\qquad X_6=e_5h_{d-1}.
\]
Indeed subtracting the highest summand from \(H e_j\) for
\(j=3,4\) gives respectively the hooks \((d,1,1,1)\) and
\((d,1,1,1,1)\) by Pieri. With \(b=\ell a_2=\ell d\) and
\(c=\ell a_6=2\ell d/3\), the quantity distinguishing graphs is
\[
       \mathcal L=X_2^b X_6^c H^{\ell-u} e_5^{-2c}.
\]
The angular map is \(G_i=t_i\partial_iH/H\).
Use the sixteen regular inverse germs at \((d,0,0,0,0)\) in
§4 of the angular count. They depend only on \(H\). Set
\(t_1=1\), put \(t_i=r\) on a subset of the last four
positions and zero on the others, using a stationary root
of \(h_d(1,r,\ldots,r)\) for each nonempty subset. Recall
that \(H,h_{d-1}\) are units there and at the empty subset.

Along \(G_i=0\) for a position outside the subset the order of
\(\mathcal L\) is \(-c\). Indeed \(G_i\) and \(t_i\) differ by
a unit and \(X_2\) does not vanish identically on \(t_i=0\).
Every other outside letter corresponds to its own independent
local coordinate. For a position inside the subset the order is
nonnegative. This distinguishes all sixteen meromorphic germs.
On nearby general output the values are finite, nonzero and
different. Thus the bound is at least \(16\cdot432u\), where
\(u\ge5\).

**Adjoint ray \(d\omega_2\).** For \(d\ge4\) the sixteen
graphs of §4 of the angular count are already distinct up to
sign, by their orders at \(G_i=0\). Root hyperplanes and
minuscule hyperplanes therefore give at least
\(2(36\cdot16+27)2d>8748\) after doubling.

For \(d=3\) use both stationary roots for each of the six
two-element subsets. Write \(h_j=\sum_{i=0}^j(i+1)r^i\).
The two roots satisfy \(12r^2+6r+2=0\). At such a germ the
angular coefficient on the root hyperplane, after division by
the common product of the outside \(G_i^3\), starts with
\[
       \frac{h_3^{11}r^6}{(h_2 Z)^6},\qquad
       Z=(2r+r^2)h_3-(1+2r)h_4+h_5.
\]
This follows by substituting \(t_i=G_i h_3/h_2+\cdots\)
on the two outside positions into the root coefficient
\(H^5(\prod t_i)^3/s_{(3,1,1)}^6\).
Modulo 17 the roots 12 and 13 are simple and the two units
are 16 and 14, different even up to sign. Thus there are
at least \(2(16+6)=44\) graphs per root hyperplane,
giving \(36\cdot44\cdot6>8748\).

For \(d=2\) the [full-volume result](E6_ALL_FULL_FOLDS.md)
already gives the exact degree. We also independently recover
the lower bound \(27\cdot4\cdot128=13824\) without any
single-fold assertion. In the quartic system of §8 of the
angular count use \(G=(5,17,23,42)\) over \(\mathbb F_{10007}\).
The algebra has length 256. Multiplication by the Jacobian
determinant, \(H\), and \(K_*\) is invertible in each case.
The Jacobian test gives reducedness. For the spin product use
\[
     4K_*=(V-1)^2\prod(x_i+2)-(V+1)^2\prod(x_i-2).
\]
In this reduced algebra the span of the first 129 powers,
starting at zero, of \(K_*^2/H^3\) has dimension 128.
Over the algebraic closure this is a Vandermonde rank. It gives
128 distinct values. All four \(G_i\) and \(H\) are units so
unsquaring gives regular angular inverses. This check uses a
different prime, target, spin evaluation and simple-point test.

## 4. The remaining small weights

For reproducibility we keep balanced ends with \(d=1\)
and the small adjoint and long-end rays in the initial count.
Enumerate \(d_1\ge d_6\), positive weighted sum in §3 at most
60, numerator at most 20, excluding balanced ends of size
greater than one. This gives 315 inputs. For each usable pair
move its primitive integral normal to the dominant chamber and
identify opposition. For a dominant normal with zero diagram
\(Z\), the orbit size of its line is \(51840/|W_Z|\), halved
if opposition fixes the normal. This is orbit-stabilizer and
the usual stabilizer of a point of the closed chamber.

After removing the adjoint ray and the minuscule and summing as
in §2, only long-end labels \(2,3,4,6,9,12\) and the next five
rows require improvement. The former are settled by §3. In the
table \(N\) is the summed orbit estimate with symmetry included.
Use the angular functions of §6 of the angular count for \(2,6\).
The calculation here constructs all Schur coefficients with a
longest Demazure word in five variables and uses just the prime 13.
It is independent of the earlier interlacing search.

| Dynkin labels | \(N\) | \(u\) | Common output up to permutation | Values | Final lower bound |
|---|---:|---:|---|---|---:|
| 000100 | 4536 | 5 | 5,6,6,6,6 | 4,7 | 8856 |
| 001010 | 6372 | 7 | 0,0,0,0,6 | 10,4 | 12420 |
| 010100 | 7236 | 8 | 1,1,1,2,11 | 8,12 | 14148 |
| 101000 | 3672 | 5 | 0,0,0,7,9 | 7,8,6,5 | 10152 |
| 202000 | 7344 | 10 | 3,3,3,3,7 | 7,8 | 11664 |

All chosen tuples have nonzero \(H,X_2,X_6\) and invertible
log Jacobian of the angular map. Reordering the letters only
permutes the outputs and preserves the other functions. Given the
common ordered residue coordinates, lift four to integers and set
the fifth by the sum. The regular solutions lift by Hensel to a
common characteristic-zero target. They are isolated, hence
algebraic, and their values remain distinct, up to sign in the
first three rows. For \(k\) values the additional contribution is
\(432u(k-1)\), doubled in the first three rows. This proves every
strict inequality for \(B_\lambda\) required in §1.

Finally the first sign in the triangular order contributes its
own distinguished branch to the product support. If this is an
adjoint or minuscule sign, it has only that one nonconical
branch by irreducibility, and all later signs are even there.
The product of the remaining entries, if nonempty, contributes
a **disjoint set of prime factors** of degree at least 6480
in total. This proves the two equality assertions.

## Reproduction and scope

From the package directory run

~~~sh
sage -python tools/check_e6_all_sharp.py
~~~

The [checker](tools/check_e6_all_sharp.py) includes the letter
tuples, the modular Jacobian and order tests and the D4
multiplication calculation. This argument counts distinct image
germs. A numerical lower bound for the branch degree does not
supply an upper bound of one for the number of critical preimages.
