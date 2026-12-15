# A full central lift from two asymmetric ends

## Result

Use the [one-letter](A_STRICT_LIFTS.md) conventions with \(N=m+1\ge5\).
Take ordinary labels
\[
         (1,\ldots,1,d),\qquad d>0\text{ even},\qquad C=d+1 .
\]
Here \(C\) denotes a shifted gap. Put
\[
         w=m(m-1)/2+md,\qquad H=w/N,\qquad
         g=\gcd(N,w),\qquad q=N/g.
\]
The central kernel is \(\mu_g\) and the representation is unpaired.
At the ordered target hyperplane \(h_N=0\) let \(E_+,E_-\) be the
oriented orders with the last letter small, respectively large, relative
to all others. The first orientation has effective primitive vector
\(q(-1,\ldots,-1,m)/N\). In the generator \(e^{2\pi i/g}\) its
contribution to translation is
\[
                              -(E_+-E_-)\pmod g.                   \tag{1}
\]

**Theorem.** For \(a+b=m\) with \(a,b\ge1\), let \(\mu_{a,b}\) be
the absolute linear coefficient in the chromatic polynomial of
\(K_{a,b}\). For a symmetric quantity \(f_{a,b}\), put
\[
          \mathcal S_m(f)=\tfrac12\sum_{a=1}^{m-1}\binom ma f_{a,m-a}.
\]
Define \(\delta_{a,b}\) by (3) below. Then
\[
 \begin{aligned}
 E_- &=\mathcal S_m\big(((a-1)(b-1)-1)\delta_{a,b}\big)
                                     &&\text{for every even }d,\\
 E_+ &=\mathcal S_m\big((ab-1)\mu_{a,b}\big)
                                     &&\text{if } C>H .
 \end{aligned}                                                     \tag{2}
\]
When \(C=H\) add the correction (9) to \(E_+\).
In particular for \(N=6\) and \(d\equiv4\bmod6\) the central kernel
is \(\mu_6\) and the end alone gives the **whole** translation group.
The orders are \(815,10\) for \(d=4\), and \(365,10\) for
\(d=10,16,\ldots\). Where the independent packet signs and alternating
lift hold, this gives the full individual wreath product. A single
end row supplies its simultaneous vector in a list, without asserting
that different translation coordinates are independent.

For \(N=2^k+2,\ k\ge2,\ d\equiv1-N/2\bmod N,\ C\ge H\), the central
kernel is \(\mu_N\) and the translation in (1) is odd. In particular
it surjects on the two-primary quotient. A one-variable proof appears
below. The [partition recurrence](A_STRICT_LIFT_POLAR.md) extends the
oddness result to every \(N\equiv2\bmod4\) and even \(d\) with
\(C\ge H\), and evaluates the polar degrees in (2) by finite sums.

These deductions use the Weyl character formula,
[the torus gradient](https://arxiv.org/abs/1701.01538), the project
[residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md),
[transfer](UNIFORM_MONODROMY_TRANSFER.md), and
[arrangement computation](RHO_ESCAPE_AND_DEGREE.md). No claim of
priority is made.

## The auxiliary polynomial

For variables \(u_1,\ldots,u_m\) in two sets \(P,Q\) of sizes \(a,b\)
put
\[
 R=\prod_{i\in P,j\in Q}(u_i-u_j),\qquad
 S_{a,b}=R\sum_{i\in P}\frac{1}{\prod_{j\ne i}(u_i-u_j)}.           \tag{3}
\]
Internal poles cancel by divided differences, and \(R\) clears the
others. The polynomial is nonzero since the rational sum has a pole
at a generic collision between the two sets. Switching sets changes
it at most by a sign, by interpolation of the constant polynomial.
It is invariant by translation and homogeneous of degree
\(e=(a-1)(b-1)\). Set one \(u_i=0\) to work on the translation
quotient. Define \(\delta_{a,b}\) as the degree of the projectivized
gradient, using zero for a constant or linear polynomial or a
nondominant gradient. This is a lower-dimensional recipe independent
of \(d\).

## Local counting rule

Use ratios so one of the \(m\) angular letters is one. Use \(s\)
or \(s^{-1}\) for the last letter, according as it is small or large.
In ratios the character is the Schur polynomial divided by the
\(H\)-th power of the product of all letters. Over an angular
neighborhood the effective coordinates are \(r=s^{1/q}\) and the
\(m-1\) independent angular ratios. Indeed the covering of the
ratio torus has degree \(q\) and the radial loop already has order
\(q\) in its deck group. Angular positions have no extra multiplicity.

Fix general tangential outputs and impose their logarithmic equations.
Count the solutions over general small nonzero \(r\) approaching
the specified angular limits with bounded radial output. This gives
the required sum of \(r\)-orders. Indeed the normalized curves over
general tangential outputs have nonconstant radial output on each
component by generic finiteness. The locus of positive-dimensional
fibers of the full map has image of dimension at most \(\dim T-2\),
by the dimension bound on the proper closed source locus of positive
fiber dimension. Logarithmic residue forces a bounded radial limit at
an escaping place to be zero. Each place counted over \(r\) contributes
its order on the normalization, already including the conjugate branches
when residue fields are split. This is precisely the source order
in transfer.

Suppose the potential at limiting angle \(z=0\) is
\[
             r^{-B}U(r,z)P(z)+R_0(r,z),\qquad B>0,                 \tag{4}
\]
where \(U\) is a unit, \(R_0\) regular, and \(P\ne0\) homogeneous
of degree \(e\). Angular coordinates may depend analytically on \(r\).
At a fixed limiting angle the contribution for \(e>1\) is
\((e-1)\deg(\mathbb P\nabla P)\). For \(e=0,1\) it is zero.

Indeed after the coordinate change and division by the unit, Euler's
identity absorbs \(P\,d_z\log U\) in a matrix which is the identity
at zero. Thus \(\nabla P=r^B L(r,z)\) with \(L(0,0)\) general. The
projective graph of \(\nabla P\) is proper and the part outside the
regular graph projects into a proper subset of the target. Hence all
limiting projective directions over this general point are ordinary
inverses, or there are none in the nondominant case. Rescale by
\(r^{B/(e-1)}\) to get \(e-1\) distinct simple lifts of each projective
inverse. The implicit function theorem applies and the projective
argument excludes any other scale. The radial output tends to zero
since Euler gives \(r^{-B}P\to0\) and the coordinate changes are
regular. For constant \(P\) the pole remains, and for linear \(P\)
a first derivative has a pole.

## Large singleton

The shifted alternant columns have exponents \(0,C,C+2,\ldots,C+2(m-1)\).
Apart from monomial factors the Schur polynomial is
\[
 \prod_{i<j}(x_i+x_j)
           \sum_i\frac{x_i^{-C}}{\prod_{j\ne i}(x_i^2-x_j^2)} .      \tag{5}
\]
Extract \(x_i^C\) from each row and expand the exceptional column
against the Vandermonde in the squares. Confluence is understood by
analytic continuation. With large letter \(s^{-1}\) the pole height
in \(s\) is \(\lambda_1=(N-1)/2+(d-1)/N>0\). After extracting this
pole and a unit, (5) on the \(m\) angular letters takes the form
\[
 \prod_{i<j\le m}(x_i+x_j)
 \left(\sum_{i\le m}
  \frac{x_i^{-C}}{(1-s^2x_i^2)\prod_{j\ne i,\ j\le m}(x_i^2-x_j^2)}
                     +R_1(s,x)\right),                            \tag{6}
\]
where \(R_1\) is analytic and divisible by \(s^{C+2m-2}\).

If there are no opposite letters at the limit, the leading expression
has no singular zero. Indeed the sum is the highest interpolation
coefficient of the local functions \(x_i^{-C}\) in variables
\(y_i=x_i^2\). At a zero their Hermite interpolant \(A(y)\) has
degree at most \(m-2\). If all first derivatives vanish, at each
node of multiplicity \(l\) the interpolation order is at least \(l+1\).
Differentiating a divided difference in one node duplicates that node,
and one may subtract \(A\) before taking this derivative.
All derivatives are tested since the missing common direction follows
by homogeneity. Then \(2yA'(y)+CA(y)\) vanishes at every node to its
full multiplicity. Its degree is at most \(m-2\), so it is identically
zero, impossible since \(C>0\) and all interpolated values are nonzero.
At finite gradient both leading value and angular derivatives must
vanish, by the nonzero radial pole height.

### Analytic reduction at several collisions

Group the letters by equal limiting square. Use one cluster \(I\) for
each group with **both** signs present, partitioned into \(P_I,Q_I\).
Write \(u_j=x_j^2-c_I\), \(c_I\) the varying square of one chosen
member of that cluster, so one offset is zero. Keep all centers and
all outside letters as remaining parameters, modulo the one overall
ratio. For \(t_I=|I|\) put
\[
 R_I=\prod_{i\in P_I,j\in Q_I}(u_i-u_j),\qquad
 L_I=\sum_{i\in P_I}\frac{1}{\prod_{j\in I,\ j\ne i}(u_i-u_j)} .
\]
The exterior factor in (6) is a unit times \(\prod R_I\). In the
parenthesis the cluster terms have one common analytic coefficient
function of the squared letter up to opposite signs, since \(C\) is
odd. Subtracting a full divided difference presents those terms as
a regular function plus
\[
             \sum_{i\in P_I}\frac{V_I(u_i)}
                        {\prod_{j\in I,\ j\ne i}(u_i-u_j)}
\]
for a unit \(V_I\) depending also on the parameters. Terms with a
single sign are regular divided differences. Absorb the combined
regular remainder \(B_0\) into one \(V_I(u)\) by adding
\(B_0 u^{|P_I|-1}\prod_{j\in Q_I}(u-u_j)\). This keeps its unit
value at the origin. Interpolation adds precisely \(B_0\).

We can now replace the \(V_I\) by one in analytic coordinates.
For one cluster put \(p=|P_I|\), \(t=t_I\), and seek
\(\varphi(u)=L u(1+\sum_{j=1}^{p-1}c_j u^j)\), \(L\ne0\).
Require the remainder of
\[
  V_I(u)\frac{\prod_{j\in I}
       ((\varphi(u)-\varphi(u_j))/(u-u_j))}{\varphi'(u)}-1
\]
modulo \(\prod_{i\in P_I}(u-u_i)\) to vanish. The remainder depends
analytically on the parameters by monic analytic division. At
\(u_i=0\) the constant equation is \(V_I(0)L^{t-1}=1\). In degree
\(j<p\), once earlier equations hold the coefficient of \(c_j\)
is \(t-1-j\ne0\), by expanding \((\varphi(u)/u)^t/\varphi'(u)\).
The implicit function theorem solves all equations. The substitutions
\(u_i\mapsto\varphi(u_i)\) are simultaneous analytic coordinates,
with nonsingular scalar linear part on each offset block. At distinct
nodes the equations give exactly the unweighted reciprocal products
in the new coordinates. Multiplying by cross factors establishes the
identity also at collisions. Thus after a unit the entire numerator
in (6) is
\[
                          \left(\prod_I R_I\right)\sum_I L_I .        \tag{7}
\]
This step includes the radial perturbation, even for singular leading
angular hypersurfaces.

Expression (7) is weighted homogeneous with offset weights
\(1/(t_I-1)\) and degree
\(\sum_I |P_I||Q_I|/(t_I-1)-1\). Degree zero occurs only for one
cluster with a singleton sign group. The result is then a nonzero
constant. At positive degree the weighted Euler identity and bounded
angular outputs imply that the potential tends to zero. The angular
Euler vector vanishes at the offset origin and its derivative of
the potential equals the potential times a nonzero limiting scalar.
Hence center derivatives at fixed transformed offsets tend to zero.
At the limit these directions span independent common scalings of
each cluster and each outside letter modulo common scaling, a fixed
subspace of logarithmic directions for each partition. A general
tangential target cannot kill any such nonzero subspace. Only a
single cluster of all \(m\) letters remains. Then (7) is \(S_{a,b}\).
The limits are the finitely many unordered sign partitions. Rule (4)
proves the first formula of (2).

## Small singleton

Expanding instead down the small letter \(s\), the leading term at
pole height \(H\) is, up to a unit, the product
\(\prod_{i<j\le m}(x_i+x_j)\). All other minors have radial order at
least \(C-H\) in the potential. For \(C>H\) these regular corrections
and their angular derivatives vanish at the limit. As before only a
single cluster of all letters can contribute, with polynomial \(R\)
in (3), of degree \(ab\). Its projective gradient has degree
\(\mu_{a,b}\) by the real arrangement argument in the
[arrangement proof](RHO_ESCAPE_AND_DEGREE.md). Indeed solving its
logarithmic gradient over a general covector fixes the scalar of a
polar inverse by Euler's identity. The central arrangement is that
of \(K_{a,b}\), whose constant characteristic coefficient is the linear
chromatic coefficient by inclusion-exclusion after removing the
translation line. This proves the second formula of (2).

### Boundary equality

At \(C=H\) the regular next minor can supply **nonzero** center outputs.
The contribution of clusters of all letters is unchanged, since their
limiting positions are fixed and the regular term merely shifts the
general angular right side in (4). For a proper cluster configuration
the regular term at \(s=0\) has the form (5) on the \(m\) letters
with \(C\) replaced by \(C+2\), multiplied by \(\prod_i x_i\) up to a
nonzero constant. Indeed the next minor uses columns
\(0,C+2,\ldots,C+2(m-1)\), while the removed Vandermonde factors
give \(1/\prod_i x_i\) and determinant normalization gives
\((\prod_i x_i)^{-H}\).

The regular term vanishes identically along each collision stratum
except one cluster with a singleton sign group. This follows from
(7), applied to this minor alone. Hence its center derivatives along
the other strata vanish too. The pole term still tends to zero by
the angular Euler argument, so no other proper configuration
contributes. A single opposite pair is excluded by its linear pole
numerator. Write the remaining cluster as \(a\) copies of \(1\)
and one copy of \(-1\), using ratios, with \(2\le a\le m-2\).
Let \(b=m-a-1>0\) and denote the outside letters by \(y_1,\ldots,y_b\).
The regular term there, up to a nonzero constant, is
\[
            R_a(y)=\prod_i y_i(1+y_i)^{a-1}
                               \prod_{i<j}(y_i+y_j).                 \tag{8}
\]
For example write \(u_i=x_i^2\) on this cluster \(I\), with negative
index \(k\). After the exterior factors in (5) are taken out, let
\(V(u)\) be the analytic coefficient on the positive branch,
including denominator factors from outside \(I\). The negative
coefficient is \(-V(u_k)\) since \(C+2\) is odd. The cluster sum is
\[
   \sum_{i\in I}\frac{V(u_i)}{\prod_{j\in I,\ j\ne i}(u_i-u_j)}
      -\frac{2V(u_k)}{\prod_{j\in I,\ j\ne k}(u_k-u_j)} .
\]
The first term is a regular full divided difference, so multiplication
by the vanishing cross product kills it along the stratum. The same
holds for regular external terms. In the second term the negative
letter cancels its own cross factors and divides by the differences
from all other letters, giving (8) up to a nonzero constant. This
extends by continuation at equal outside letters. The factor two
matters for an exact coefficient, as checked in the
[lift audit](A_STRICT_LIFT_REVIEW.md).

Let \(D_{a,b}\) be the degree of the logarithmic gradient of (8).
It is dominant by its positive coefficients and spanning exponents.
The general center target therefore gives precisely \(D_{a,b}\) simple
angle choices. Forbidden further collisions are avoided by genericity
since they form proper subvarieties. At each choice the pole numerator
in the \(a\) offsets is a product of \(a\) independent linear forms
times a unit, with projective polar degree one. To justify the
joint count, apply the angular Euler step of (4) first to the offsets
only. It gives \(\nabla P=r^{qH}L\). Substitute
\(r^{-qH}P=z\cdot L/a\) in the center equations, where \(z\) denotes
the offsets. They become regular, with the invertible center Jacobian
of (8) at zero. Solve them analytically and then apply the rescaling
step of (4). Each choice contributes \(a-1\). Choosing the cluster
and its exceptional sign gives the correction
\[
                 \sum_{a=2}^{m-2}
                  \binom m{a+1}(a+1)(a-1)D_{a,m-a-1}.               \tag{9}
\]

One can use (8) directly. Alternatively put
\(A_l=\mathcal S_l(\mu)\) for \(l\ge2,\ A_1=1\). Then
\[
           D_{a,b}=\sum_{j=1}^b\binom bj
             \left(j(a+b)-j(j+1)/2\right)A_j A_{b-j+1}.            \tag{10}
\]
Here only positive-height facets count. To verify, approach infinity
in a general output direction. A Puiseux inverse must expose a face.
If angular binomial factors vanish, the leading output direction lies
in their span. Indeed among the vanishing logarithms take those of
largest order. The leading reciprocal derivatives cannot cancel since
their pairing with the corresponding first nonzero displacement is
the positive count of factors. Their span is tangent to the face and
proper. Thus no factor vanishes. The face exponents must span the
whole target, forcing a facet of positive height. This is the
infinite-direction argument of the [arrangement theorem](RHO_ESCAPE_AND_DEGREE.md)
and uses no origin-interior hypothesis for this count. The facet
normals are signed indicators of nonempty subsets. The vector
configuration consists of all differences on \(b+1\) letters with
one pinned at zero, and the vectors perpendicular to a normal span
codimension one exactly at a two-level partition. Only positive
indicators have positive height, as in (10). On a \(j\)-subset
the angular factors split into the two complete graphs there and
on the complementary letters including the pin. In ratio coordinates
their chamber numbers are \(A_j,A_{b-j+1}\), since vertices are
the nontrivial sign partitions and the arrangement theorem sums
their bipartite coefficients. A single letter contributes one.
After dividing the leading angular output by the radial output the
angular equation is the logarithmic derivative of the face product
divided by that product, up to the height scalar. The same arrangement
argument gives precisely the chamber count of simple solutions.
Each lifts in as many ways as the height by the radial equation.
This proves (10).

## Checks and consequences

For \(m=5\) the two unordered types are \(1+4\) and \(2+3\).
Their graphical coefficients are \(1,7\) by counting proper colorings.
The first polynomial (3) is constant for the singleton type. For the
other type write the two letters as \(c\pm z\) and translate the
remaining three by \(-c\), giving \(p_1,p_2,p_3\). The polynomial
is up to sign
\(p_1p_2+p_2p_3+p_3p_1+z^2\), with invertible Hessian.
Hence \(E_-=10\) and \(E_+=5\cdot3+10\cdot5\cdot7=365\)
before the correction. At \(d=4\), \(C=H\) and (10) gives
\(D_{2,2}=11,\ D_{3,1}=3\). The correction is
\(30\cdot11+40\cdot3=450\), so \(E_+=815\).
Both \(355\) and \(805\) are units modulo six.

For the stated power-of-two family, \(m=2^k+1\) and \(g=N\) by
the label congruence. Pin the last letter and cyclically permute
\(m-1\) of the other letters. The detector \(x_N^N\) has order
\(\pm m\), odd in either orientation. By
[prime reduction](A_STRICT_LIFT_REDUCTION.md), it suffices modulo
two to impose angular ratios \(1^{[m-1]},x\).
At the small singleton the leading numerator is a unit times
\((x+1)^{m-1}\). Rule (4) in one variable gives \(m-2\), also for
\(C=H\). At the large singleton the leading alternant before
removing the denominator is
\[
 B(x)=\sum_{j\in J}\frac{x^j}{\prod_{\ell\in J\setminus\{j\}}(j-\ell)},
 \qquad J=\{0,C,C+2,\ldots,C+2(m-2)\}.
\]
This follows by confluence of the \(m-1\) identical rows.
The logarithmic derivative \(x B'(x)\) is a nonzero constant
times \(x^C(x^2-1)^{m-2}\), by the binomial theorem.
At \(1\) the zero of \(B\) is canceled exactly by the Vandermonde,
and \(B(-1)=2B(0)\ne0\) by parity and \(B(1)=0\).
There are no singular torus zeros and the reduced order is zero.
This proves oddness in (1) without computing the higher polar degrees.

The [exact checks](tools/check_a_strict_lift_ends.py) use independent
determinants, polynomial elimination and direct enumeration.
For \(C<H\) no general formula for \(E_+\) is claimed here.
Nor does this end calculation alone classify all other hyperplanes.
