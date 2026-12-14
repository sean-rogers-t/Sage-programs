# A half-spin branch of degree 342 and the E7 weight \(\omega_2\)

We show that the distinguished nonconical packet-sign hypersurface
of the E7 map with highest weight \(\omega_2\) has degree at least
**170856**. This is the missing comparison with the adjoint in
[the degree bound](E7_ALL_SIGN_DEGREE.md). A separate result in
the argument is an exact angular branch degree. Both are deductions
here. The angular map is a logarithmic derivative of the **logarithm**
of a character, so its branch is different from that of the ordinary
Springer–Cayley map in D6.

## 1. A projective model

Normalize roots to squared length two. At the facet exposed by
\(\alpha=\omega_1\) the orthogonal complement has type D6.
Use orthonormal vector coordinates \(e_1,\ldots,e_6\), chosen so
the spin weight of even parity occurs. The 126 roots consist
of \(\pm\alpha\), the 60 D6 roots and
\((\pm\alpha+\sum\epsilon_i e_i)/2\) for the 32 sign strings of
odd parity. Indeed the latter form the grade-one spin orbit and
its negative. One choice of omitted simple root is
\((\alpha-e_1-\cdots-e_5+e_6)/2\) with the usual D6 simples
\(e_i-e_{i+1}, e_5+e_6\). This attaches it to the other spin
node. The full highest weight is \(\alpha+\sum e_i/2\).

Write \(s_i=t^{e_i},\ x=t^{-\alpha/2}\) on a finite cover.
Let \(H\) be the D6 half-spin character of even parity, \(V\)
the vector representation. Then
\[
 \chi_{\omega_2}=x^{-2}(H+xX+O(x^2)),\qquad
 X=\chi_V+\chi_{\wedge^3 V}.
\]
Indeed in the first layer multiply by the other half-spin
character and subtract the highest summand. This follows by
grouping the Weyl formula at the omitted node, whose label is
zero. That summand is \(\wedge^5V\), and the tensor product is
the sum of the odd exterior powers through five, also checked
by multiplying their weight lists.

At \(x=0\) the projective direction of the gradient is
\(\alpha+D\log H\). As in the [degree proof](E7_ALL_MINIMUM.md),
put \(u_i=(s_i-1)/(s_i+1),\ v=\prod u_i\). Set
\[
 t_0=v^{-1/2},\qquad t_i=t_0u_i,\qquad
 c=(-4,1,1,1,1,1,1).
\]
Here the \(t_i\) are auxiliary variables. On the torus
\(S=\{\prod_{j=0}^6 t_j^{c_j}=1\}\) consider
\[
 y_j=t_j+t_j^{-1},\quad z_j=t_j-t_j^{-1},\quad
 \pi(t)=[y_0:\cdots:y_6].
\]
This represents the E7 direction \(2y_0\alpha+\sum y_i e_i\),
where the sum runs from 1 to 6. In fact \(2D_i\log H=y_i/y_0\)
by the parity formula for \(H\). The common sign of \(t\)
comes from the square root. Simultaneous inversion sends all
\(s_i\) to \(-s_i\), the other identification on the D6 root
torus. Away from the denominators these are exactly four lifts
of an angular point.

## 2. The critical equation and its image

On \(\prod z_j\ne0\) the critical equation is
\[
       R=\sum c_j r_j=0,\qquad r_j=y_j/z_j .
\]
Indeed the kernel in log coordinates must be proportional
to \(r\), and the differential constraint is \(c\cdot r=0\).
The conormal in projective coordinates is \(n_j=c_j/z_j\).

This equation is irreducible on this open set. Fix the first
five letters and put \(P=t_0^4/(t_1t_2t_3t_4)\),
\(C=4r_0-\sum_{j=1}^4r_j\). The last two have product \(P\) and
\[
 (t_5\pm t_6)^2=(P\pm1)^2-2(P^2-1)/C.
\]
The two radicands have independent square classes in the
rational function field of the first five letters. At \(P=1\)
the minus radicand has a simple zero and the plus radicand
equals four. At \(P=-1\) the roles reverse. The binomial
divisors are irreducible and \(C\) is generically finite and
nonzero on both, as one can see by the pole test below.
This proves generic degree four with one irreducible component.
A vertical component would require \(P^2=1,\ C=0\) together,
of codimension two since on either product locus \(C\) varies.
For example at general \(t_0,t_2,t_3\) let \(t_1\) tend to 1.
This proves the claim.

Section 4 gives a point where \(dR(r)\ne0\). Thus the general
critical point is a fold and its image closure \(D\) is an
irreducible hypersurface in \(\mathbb P^6\). Over a smooth
general image point the conormal recovers the four lifts.
Indeed for projective representatives \(Y,N\) of image and
conormal the actual coordinates must satisfy
\[
         y=aY,\qquad z_j=b c_j/N_j,\qquad
         a^2Y_j^2-b^2c_j^2/N_j^2=4 .
\]
The two squares are unique since the \(y_j^2\) are not all
equal. The two signs give precisely common negation and inversion.
No claim about other boundary images is needed.

## 3. Counting on the inverse of a general line

Let \(\ell\) be a general projective line. On the normalized
complete curves over \(\ell\) count poles and zeros of \(R\).
Only curves meeting the torus with defined \(\pi\) are used.
One can take the closure of the graph of \(\pi\) and its
normalization first. The locus of positive-dimensional fibers
has image of codimension at least two by dimension, so the
general line avoids it. All counts may be summed over components.
There is no component with \(R\) identically zero or infinite,
since these conditions map into proper closed sets.

**Poles.** At \(t_j=\pm1\), the other six coordinates \(y_i\)
vary as general affine functions of one parameter. Each \(t_i\)
is one of two reciprocal roots of its quadratic. On the resulting
cover of the parameter line the function \(\prod_{i\ne j}t_i^{c_i}\)
has all its poles at infinity, of total order
\[
 M_j=\tfrac12\sum_{\epsilon_i=\pm1,\ i\ne j}
                      \left|\sum_{i\ne j}c_i\epsilon_i\right|.
\]
At infinity all choices are independent and unramified.
At any finite nonzero specified product the count is the same,
with multiplicity, since a nonconstant function has equal
zero and pole degree. The quadratics have disjoint simple
branch pairs for general coefficients, so their composite curve
is connected and the function is nonconstant. A general line
avoids two simultaneous \(z\)-zeros. At one zero the differential
of \(\pi\) is invertible, since proportionality to \(y\) forces
scale derivative zero, and then the relation fixes the last
variation. Thus each intersection counts as a pole, giving
\[
              2\sum M_j=2(60+6\cdot130)=1680 .
\]

**Base of the projection.** There are 64 points with all
\(t_j=\pm\sqrt{-1}\) satisfying the product. In local logarithms
\(d_j\) the differential of \(y\) identifies the tangent space
\(c\cdot d=0\) with a hyperplane. The affine cone of a general
line cuts out a smooth curve with general tangent in that
hyperplane. Now \(R=\sum c_j\tanh d_j\) has order **three**,
since the linear term vanishes identically by the product and
\(\sum c_jd_j^3\) is not identically zero on this hyperplane.
This contributes 192 zeros.

**Toric boundary.** In local line coordinates write
\(y_j=L_j(w)/s\), for linear representatives \(L_j\) of \(\ell\).
At a torus escape necessarily \(s\to0\). If all \(L_j\) are
nonzero at the limit, choose independently which of \(t_j\)
and its reciprocal is large, with signs \(\epsilon_j\).
Then
\[
 t_j=(L_j/s)^{\epsilon_j}
       (1-\epsilon_j s^2/L_j^2+O(s^4)).
\]
The product requires \(\sum c_j\epsilon_j=0\), and then
\(\prod L_j^{c_j\epsilon_j}=1\). There are 12 sign strings,
each with five distinct solutions on a general line. Indeed
the homogeneous equation is a difference of relatively prime
monomials of degree five with primitive exponent difference,
smooth on the coordinate torus. At each solution the product
equation solves uniquely for \(w\) in \(s\). There
\(R=2s^2\sum c_j\epsilon_j/L_j^2+O(s^4)\) with nonzero
coefficient at general intersection. The reciprocal-square
sum is nonzero as a Laurent polynomial on the product subtorus,
since its characters remain distinct. This gives 120 zeros.

If one \(L_j\) vanishes, all other coordinates have the same
absolute growth order. Write \(a=\sum_{i\ne j}c_i\epsilon_i\).
If \(t_j\) also escapes, its absolute order is strictly smaller,
hence \(|a|<|c_j|\). The limit \(a\pm c_j\) of \(R\) is nonzero.
If \(t_j\) stays a unit, \(a=0\). Its limiting \(c_j\)-th power
is the reciprocal product of the other \(L_i^{c_i\epsilon_i}\)
at that intersection. This is general, so \(t_j\) avoids
\(\pm1,\pm\sqrt{-1}\) and \(R\) has a finite nonzero limit.
Two linear coordinates cannot vanish together. This exhausts
the boundary, including possible poles there.

All remaining zeros are transverse fold intersections at
general points of \(D\), four above each. The result is
\[
              \boxed{\deg D=(1680-192-120)/4=342.}
\]

## 4. Comparison of directions and motion of the fold

The hypersurface is invariant by \(W(D_6)\) and reflection
in \(\alpha\), by even spin symmetry and inversion. We verify
that the 63 root lines give **different** projective hypersurfaces.
It suffices to exclude one mixed-root reflection. Indeed all
mixed reflections are conjugate under the stated stabilizer.
A symmetry carrying the original root line to another one
would give reflection in that other root. If it is orthogonal
to \(\alpha\), the transported D6 also contains a mixed root
perpendicular to it, as is clear at \(e_1-e_2\). This would
again give a mixed reflection.

The [checker](tools/check_e7_all_d6.py) uses the point
\[
    t=(141,909,538,927,286,802,57)\pmod {1009}
\]
on \(S,\ R=0\). It avoids the denominators. Three nonvanishings
are checked there.

1. The derivative \(-4\sum c_j r_j/z_j^2=dR(r)\) equals 489,
   giving a simple lift to characteristic zero on \(S\).
2. The displacement of the critical direction has conormal
   component
   \[
             n_0 X/4+\sum_{i=1}^6 n_i D_iX=88 .
   \]
   Indeed the first perturbation of the unscaled leading
   gradient is \(\alpha X/2+DX\). The conormal in Euclidean
   coordinates is \(n_0\alpha/4+\sum n_i e_i\). The variation
   of the angular source contributes zero against it.
3. Reflect image and conormal in
   \((\alpha-e_1+e_2+\cdots+e_6)/2\), expressing both again
   in the projective and dual bases. For these transformed
   coordinates \(Y,N\) the determinant on rows \(0,1,2\)
   of the columns \(c_j^2,N_j^2,(Y_jN_j)^2\) equals 41.
   It would vanish by the recovery equations if the reflection
   preserved \(D\). That necessary polynomial identity on the
   conormal closure would hold at every allowed source point,
   even if the chosen image happened to be singular.

Thus the fold, its nonzero displacement and the orbit count
hold in characteristic zero. The count of zeros in §3 did
not assume an exact modular fiber length.

## 5. Returning to the full branch

Choose output ratios consisting of a coordinate \(w\) normal
to a smooth general point of \(D\) and five tangent parameters.
Write \(T\) for inverse radial height. On the full fold
\(w=w_1 x+O(x^2)\), \(T=T_2 x^2+O(x^3)\), both coefficients
nonzero, at fixed general tangent parameters. This follows
from the ordinary angular fold by the implicit function theorem.
More explicitly, in the full differential divide the radial
row of \(T\) by \(x\). It has nonzero first entry and angular
entries \(O(x)\), so the critical equation at zero is the
angular determinant with its simple kernel derivative.
Consequently the angular critical point deforms with the
claimed first displacement. By the
[end-ray theorem](WALL_DET_END_RAYS.md) the full determinant
has just one prime, so all these deformations belong to the
distinguished branch identified by [the sign argument](E7_ALL_SIGNS_REVIEW.md).

As functions of \(T\) the two values of \(w\) have first terms
\(\pm w_1\sqrt{T/T_2}\). Central negation of the target gives two
more with leading factors \(\pm\sqrt{-1}\), since ratios are
unchanged. Thus the leading homogeneous term of the branch
equation contains this hypersurface with multiplicity at least
four. This is Weierstrass preparation in **\(w\)** after
homogenization, at a general point of the indicated direction
hypersurface. The 63 factors have degree 342 each. The earlier
[hyperplane bound](E7_ALL_SIGN_DEGREE.md), §5, supplies at least
16 separate graphs in orbit \(17\), which add because these
factors are linear. The final estimate is
\[
          \deg B_{\omega_2}\ \ge\
           63\cdot4\cdot342+16\cdot5292=170856>140224 .
\]
It is a lower bound on a reduced branch equation and makes no
assertion about the total number of points ramifying over it.

~~~sh
python -B tools/check_e7_all_d6.py
~~~
