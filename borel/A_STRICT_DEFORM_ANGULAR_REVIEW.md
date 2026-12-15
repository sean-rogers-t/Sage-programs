# Independent audit of the positive angular rank comparison

I checked the interfaces from [the projected primary argument](A_STRICT_ALTERNATE.md)
and [the full velocity argument](A_STRICT_ALTERNATE_RADIAL.md)
to [the logarithmic projection](A_STRICT_ROUTE_LOG.md),
[the cycle dimension estimate](A_STRICT_SECOND_CYCLES.md) and
[the borderline quartic](A_STRICT_SECOND_BINARY.md).
These are internal deductions under the real marked-family
assumptions of those notes, including the actual conormal,
the strictly larger competing monomial height, \(n\ge5\)
and strict dominance. They exclude positive relative angular
rank \(j\). For the inputs on moving families see also
[the previous audit](A_STRICT_ALTERNATE_REVIEW.md).
I found a small arithmetic qualification in the rank-one
estimate, repaired in §4 below, without changing the result.

## 1. Which polynomial and which Euclidean metric

Use \(K=\lambda^\perp\) in the real sum-zero space,
\(\pi\) its orthogonal projection, and \(m=k+1\) with \(k\)
the fastest velocity multiplicity. The top-form obstruction of
the primary argument applies to the **angular** target after
projection. Over the algebraically closed coefficient field
\(L\) there is an irreducible hypersurface \(S\) of dimension
\(k\) in the effective variables, with degree \(\delta\).
The angular differential has relative rank \(j\), whereas
the full marked image of this varying family is dominant on
the reciprocal sheet over the original constants. These are
two separate ranks. In particular the dominance does not
require \(j=\dim M\).

In the projected case \(\lambda(w)\ne0\), put
\(E=T^\perp\) for \(T\) the span of the radial residue \(w\)
and slower normalized angular residues. Then
\(L_0=\pi E\) and both maps
\[
                    L_0\xrightarrow{\operatorname{pr}_E} E
                         \xrightarrow{\pi} L_0
\]
are real isomorphisms, since they are adjoints and
\(E\subset w^\perp\). They need not be isometries.
The polynomial on \(L_0\) is a fixed translation of a
gradient in \(E\), precomposed and postcomposed with these
maps. The Laplacian on \(E\) is the one inherited from the
**full** ambient space when the gradient is independent of
\(T\). It would be incorrect simply to apply the ordinary
\(L_0\)-Laplacian to a nonorthogonal change of source variables.

In the full case the polynomial is a translation of a gradient
on \(E=T^\perp\), with \(T\) the joint slower span. The
joint fast target columns have rank \(k\) by reduction of
the invertible column operations on
\([-A\lambda,\partial_zY]\). They pair to zero with the
normalized slower residues by symmetry and the order gap.
At the moved points the slow span stays fixed. The actual
conormal projects to a nonzero vector on \(E\) generically,
since otherwise the strict second fundamental form would
vanish on a nonzero fast angular motion. Thus the tangent
of the full output is \(E\cap(v')^\perp\). This contains
the radial line precisely when \(\lambda\in E\), so \(j=k-1\)
precisely in that case. The corner \(k=1,j=0\) is outside
the present argument.

In either case the polynomial \(P\) has generically invertible
\(m\times m\) Jacobian \(J\). Indeed a rank-\(k\) image would
be the image closure of the formal family by dimension.
A general affine \(j\)-plane keeping angular rank would then
give the prohibited moving rational parametrization. The
conormal places the family on a critical hypersurface of
this generically invertible map. The rank of \(P|_S\) is
\(k\), so at the general point \(\operatorname{rank}J=k\).
The dimension and dominance survive a generic hyperplane
cut when \(j=k-1\), by using hyperplanes transverse to the
radial fiber direction and including their parameters in
the coefficient field. Thus the earlier top-form theorem
gives \(\delta\ge k+2\) for \(j=k\) and
\(\delta\ge k+1\) for \(j=k-1>0\). In particular
\(d=\deg P\ge3\). For the second inequality in degree,
the \(k\)-column restriction of \(J\) to \(K_0=K\cap E\)
has full rank generically but its minors vanish on \(S\)
because the projected normal belongs to \(K_0\).

## 2. An inverse trace formula and the equality argument

Here is a second way to verify the numerator degrees of
[the projection proof](A_STRICT_ROUTE_LOG.md). Use \(h\)
ambient variables and a general coordinate projection.
Write the defining prime as \(S(x,T)=\sum_{j=0}^{\delta}s_j(x)T^j\)
with \(s_\delta=1,\ \deg s_j\le\delta-j\). Write \(t\)
for a root and \(\omega=f\,dx\) for one component of a
relative top form. Put \(p_i=\operatorname{Tr}(t^i f)\).
Logarithmic pole bound \(-1-be\) over the base infinity
with ramification index \(e\) gives
\(\deg p_i\le i+1+b-h\). Indeed the pulled-back \(dx\)
has order \(-eh+e-1\) there and \(t\) has order at least
\(-e\). At a finite base divisor the order of \(dx\) is
\(e-1\), so regularity gives base order strictly greater
than \(-1\) before tracing and at least zero for the trace.

For the numerator \(A\) with \(\deg_T A<\delta\) and
\(A(x,t)=S_T(x,t)f\), interpolation directly gives
\[
 A(x,T)=\sum_{\sigma}\sigma(f)
                \frac{S(x,T)}{T-\sigma(t)},\qquad
 [T^l]A=\sum_{i=0}^{\delta-1-l}s_{l+i+1}\,p_i .
\]
Here \(\sigma\) runs through all embeddings over the
rational field in \(x\). Each term in the last sum has
degree at most \(\delta-l+b-h\). This proves the stated
total bound without assuming normality of the original
hypersurface.

For the application let \(N=v/R\) be the normalized marked
normal and \(n\) its restriction to the effective output
space. The components of \(N\Omega\) have only logarithmic
poles, by the normal crossings of the \(r\) simple-root
hyperplanes on \(\mathbb P(K)\). At an affine centered
valuation, the reciprocal letters \(W_i\) have regular
differences from the polynomial target. Any pole would
be simultaneous with equal leading coefficients, contrary
to the fixed product. The product then also excludes
zeros. Thus the pullback is regular there. Extraction of
a relative form \(n\beta\) uses base differentials
independent in the residue field. It preserves these
bounds. The kernel of \(\beta\) in the rank-drop case
is the tangent line of the angular fiber. To see this,
choose a basis for the span of the pulled-back differentials
of the marked sheet beginning with \(j\) that are
relatively independent. Replace the others by linear
combinations lying in the base span before wedging with
the remaining base differentials. After removing the base
volume the form is a nonzero multiple of that relative
\(j\)-fold wedge.

At \(j=k\) use \(h=m,\ b=0\) for \(n\beta\).
The degree-\(\le\delta-m\) numerator is killed by
\(J^t\) on \(S\). If \(d\le m\), the product has degree
less than \(\delta\), hence vanishes identically,
contradicting generic invertibility. When \(j=k-1>0\)
the same proof after a general hyperplane cut gives
\(d\ge m\), keeping the entire \(J\) as polynomial
functions on the hyperplane. A general such hyperplane
does not make \(\det J\) identically zero.

Now let \(j=k-1>0,\ d=m\) and denote by \(U\) the matrix
of numerators for the \(n\beta\wedge dX_i\). Since
each \(X_i\) has pole order at most \(e\), its differential
is \(s^{-e}\) times a logarithmic differential in a
uniformizer \(s\). Thus \(b=1\), \(\deg U\le\delta-m+1\).
The columns on \(S\) are proportional to \(n\), and the
rows to the tangent direction of the angular fiber. Its
image under \(J\) is radial. By symmetry \(Jn=0\).
Consequently, with constant matrices \(C,C'\),
\[
  \lambda^t U=0,\quad JU=S C,\quad UJ|_{K_0}=S C',\quad
                CJ|_{K_0}=JC'.
\]
Here \(U\ne0\) so \(C\ne0\). At the general point of \(S\)
the last equation gives \(C'n\in\langle n\rangle\).
The directions of \(n\) fill \(\mathbb P(K_0)\) densely.
Indeed variation in those directions pairs with the angular
image by the strictly definite form modulo the radial line.
Its rank is \(m-2=\dim\mathbb P(K_0)\). Thus \(C'\) is
a scalar times inclusion. The images of \(J|_{K_0}\)
cannot together span \(E\), since that would make \(C\)
the same scalar times the identity, of full rank against
\(\lambda^t U=0\).

A nonzero vector \(u\) annihilating all these images may
be chosen **real**, since this is a linear system in the
real coefficients of \(J\) and \(\lambda\), even though
the numerator calculation was over the algebraic closure.
It satisfies \(u\cdot P=f(\lambda\cdot X)\). Harmonicity
of \(P_m\) forces \(u\cdot P_m=0\). Symmetry then gives
\(\partial_u P_m=0\), the claimed loss of dimension.
No symmetry of the Jacobian after an arbitrary nonsymmetric
projection is needed for this equality case.

## 3. The separate harmonicity tests

In the full comparison \(c\ge1\), and for \(p>0\) the
order-\(-2p\) contribution to the differentiated drift
paired with \(\lambda\) is a nonzero sum of negative
squares. Thus \(c-p\ge1/2\) by the differentiated Weyl
equation, also for \(p=0\). The coefficient orders in
\(\epsilon^{-1}\Delta_XG(\epsilon^c X)\) are bounded
below by \(2c-1,\ 2(c-p)-1,\ c-p\) for the scalar,
drift derivative and gradient derivative terms. At the
middle bound zero any positive-degree drift coefficient
gains \(c-p>0\) and the gradient reduces to \(\lambda\).
The Laplacian is therefore constant. In particular the
degree-\(d\) part for \(d\ge3\) has harmonic components.

In the projected comparison \(c\ge1/3\), and \(p>0\)
again gives \(c-p\ge1/2\) since the order-\(-2p\)
drift coefficient lies in \(w^\perp\) and projection is
injective there. For \(p=0\) the drift derivatives have
orders at least zero. In the projected differentiated
equation the term with the derivative of \(G\) vanishes
in residue by the transverse bound. The transverse
component of \(G\) in the drift derivative term may also
be discarded. Its remaining radial multiplier has residue
one. The constant part of \(\pi(Dd_0)\lambda\), with
\(d_0\) the drift, is bounded after multiplication by
\(\epsilon^{2c-1}\) by the equation itself. Positive
degree \(i\) has order at least \((2+i)c-1\) after this
scaling. Thus the projected Laplacian is at most linear,
constant except possibly at \(c=1/3\). Since projection
is injective on \(E\) this gives the desired harmonic
top potential for \(d\ge3\), with just \(d=3,\ c=1/3\)
requiring separate treatment. A trace cancellation at
that endpoint alone would not supply harmonicity.

## 4. The cycles, orientations and endpoint costs

The [pinned calculation](A_STRICT_PINNED_CYCLES.md)
uses \(t=c-\min(c,\nu g(0)),\ D=1+t\). In the full
comparison a generic translation is allowed when the
scalar order is at least \(c\). It gives order \(c\)
by the nonzero linear term, preserves all pins since
\(c>p\), and does not change the top homogeneous part.
In the projected comparison \(t=c\).

For \(t<1/2\) in the full test the estimate uses
\(B=R+J_0,\ R^2=0,\ \nu R=t,\ \nu J_0\ge1/2\).
At an omitted vertex, the sum and product of the two
opposite triangles have orders at least \(1+t,2+2t\)
respectively. This gives both triangles order at least
\(1+t\), sufficient for the simultaneous scaling of
that row and column using the active entries of order
\(t\). In a word containing \(RJ_0R\) the trace identity
gives order at least \(1+t\) for that subword. The
improvement over \(2t+1/2\) is **\(1/2-t\)**. A bound
of \(1/2\) for this improvement should be used only at
\(t=0\). For \(t>0\) degree at least five with two
\(J_0\)'s and at least three \(R\)'s already costs at
least \(1+3t>D\). At \(t=0\) the improvement of \(1/2\)
suffices. Without such a subword the necessary three
\(R\)'s would give consecutive \(RR\) or proportional
columns. This repairs the numerical estimate without
changing the claimed degree exclusions. For example,
with \(x=\epsilon^{1/4},R=xE_{12}\),
\(J_0=x^3E_{21}+x^2(E_{23}-E_{32})\), one has
\((R+J_0)^3=0\) and \(RJ_0R=x^4R\).
This is an algebraic control of the trace estimate only.

Next take \(\ell=d+1\ge5\), or \(\ell=4,\ t\ge1/2\),
outside that rank-one range. Then \(\ell t>D\).
In every degree \(l\ge\ell\) the scalar and its log
agree through order \(D\) after division by the scalar
constant. A product of at least two homogeneous parts
costs more by the bound \(\min(it,D)\) in degree \(i\).
For the projected test the unprojected degree-\((l-1)\)
gradient term has derivative in direction
\(-\dot{\log s}\) of order at least
\(c+\min(1,(l-2)c)>1\) by the radial chain rule.
This uses \(l\ge5\) at \(c=1/3\). Its order-one
coefficient belongs to \(w^\perp\) by symmetry, so
projection cannot lose a higher term.

At \(t\ge1/2\), put \(d_2=\min(2t,D)\). Threshold
\(d_2/2\le c\) in the symmetric denominator gauge makes
low pairs cliques. For individual oriented triangles,
the squarefree log derivative alone gives only their
sum. The repeated derivative reads
\[
 \partial_i(B_{ij}B_{ji})
    =(B_{jj}-B_{ii})B_{ij}B_{ji}
              +\sum_{k\ne i,j}B_{ij}B_{jk}B_{ki}.
\]
The cost comparisons \(t+1\ge D,\ d_2+1/2\ge D\)
suffice, including equality. On an all-low triangle
of reference cost below \(D\), the sum and product
determine the two orientations modulo order \(D\)
up to exchanging them, since subtracting twice the
largest edge cost from the triangle cost leaves at least
\(1/2\). If an exchange occurs, take a shortest edge
in real-letter index distance among all exchanged
triangles. Every third letter of such a triangle lies
outside this interval, so the leading discrepancies
have a common sign, impossible by the repeated identity.
Signs here use ratios tending to one inside a low clique.
For a higher cycle with a low chord of reference cost \(u\),
the two return paths each cost at least \(u+1/2\) in
the reference. Thus replacing the chord pair in the
division formula costs at least \(d_2+1>D\). Without
a low chord the low graph on a contributing cycle is
a matching. In a product of several cycles of total
length four, replacing a triangle costs at least
\(D+1/2\), a pair at least \(d_2+1\), and a loop at
least \(t+3/2\), all strictly greater than \(D\).
These are the degree-four bounds needed in addition to
the higher-degree assertions of the pinned argument.

In the neighboring-support comparison the two swapped
walks use at most \(\ell+1\) vertices. If \(t\ge1/2\)
and the shorter walk has length two, the longer walk
has length \(2\ell-2>\ell+1\), so it is not simple.
At \(t=1/2\), the longer walk costs strictly more than
two by length at least six and the bounds one on pairs,
\(3/2\) on longer simple cycles. This supplies strictness
at the potentially tied endpoint. For \(1/3\le t<1/2\)
in the projected test, when \(\ell\ge5\), the short
walk costing less than \(D\) would have length at most
three if simple. Then the longer walk exceeds the union
size. In the remaining partition bound at \(t=1/3\)
a tie would require one piece at cost \(D\) and two
pairs, leaving the long piece of length \(2\ell-4\).
That length exceeds \(\ell\), so its cost is strictly
larger than \(D\) if realized. This gives the same
placement consistency as the nonconsecutive-pair
argument, directly from the maximum contributing length.

The coefficient of the squarefree monomial missing
\(i\) in \(\partial_u Z_C\) is
\((-1)^{\ell-1}(u_i-u_{\operatorname{succ}_C(i)})\).
Indeed differentiating the squarefree term gives the
first contribution. Omitting the column at \(i\)
requires two steps to the successor column, whose
\(1/2!\) cancels the derivative factor two.
No other support of length \(\ell\) can contribute
except a one-vertex replacement. Placement consistency
fixes this successor across all replacements.
Restricting the resulting \(\ell\) covectors to the
original cycle positions gives a cyclic bidiagonal
matrix with nonzero diagonal. Its rank is at least
\(\ell-1=d\). This contradicts \(d\ge m+1\) in full
angular rank and the loss of a variable at \(d=m\)
in the rank-drop case.

## 5. Small degrees and a direct proof at one third

When \(d=3\) outside the cycle range the logarithmic
bounds leave only a binary map or the rank-drop case
\(m=3,\ j=1\). With harmonic top part, the binary
argument uses that every nonzero real combination of
the two top components has only real projective zeros,
whereas their Jacobian has none. The first follows by
writing a harmonic quartic as a real part of a complex
fourth power in orthonormal coordinates. For the second,
the determinant is a nonzero multiple of
\((x^2+y^2)^2\). Both properties persist under the
invertible real changes in §1. At a pole of a nonconstant
reciprocal difference, the fixed product and reciprocal
sum give two letters of equal maximum positive order.
Their difference tends to zero, but is nonconstant by
dominance of the marked family. Its highest part has
full degree three because the binary top image spans
the plane. Its projective direction there would be a
common zero of this part and the top Jacobian. In the
three-dimensional reduction, the real \(u\) of §2
gives a cylinder over a binary critical curve for the
angular map. If \(u\perp\lambda\), its determinant
factors into two factors of degrees at most two,
against \(\delta\ge3\). Otherwise projection from
\(u^\perp\) to \(K_0\) is invertible, giving the harmonic
binary argument.

At \(c=1/3,\ d=3\) of the projected test, use the
[unscaled logarithm](A_STRICT_SECOND_BINARY.md). Its
quadratic and cubic coefficients vanish in residue by
the radial derivative together with the projected
order estimates. The nonzero quartic \(F\) is supported
on \(E\). The two determinants give the identity
\[
       P_{ij}\partial_i\partial_j P_{ij}
        -\partial_i P_{ij}\partial_j P_{ij}=2P_{ij}^3,
       \qquad P_{ij}=B_{ij}B_{ji}.
\]
On tied pairs the reference products are units and
agree with the actual ones in residue through first
derivatives. This forces \(F_{,iijj}=0\). The first
drift equation \(D_*'\lambda=0\) excludes a two-letter
block, and the second gives \(Q=\operatorname{Hess}\Delta F\)
as a nonzero scalar times the Hessian of \(D_*\cdot\lambda\).
Each nonsingleton block has nonzero rows and trace zero
by \(\Delta D_*=-D_*'D_*\) applied internally. It
therefore contributes rank at least two, giving a unique
such block whose image is the plane.

There is a slightly stronger conclusion than the six-letter
bound, and a direct proof avoiding the matroid estimate
in this step. Write \(u_i=\operatorname{pr}_E e_i\)
on this block. The vectors are nonzero and there are
at most three projective directions. With four directions
each quadratic \(\partial_{u_i}^2 F\) would vanish on
three lines, killing all these quadratics and hence \(F\).
A repeated direction forces \(F_{,iiii}=0\) by the
mixed-pair test, so \(Q_{ii}=0\) and \(Q_{ij}=0\)
for its parallel companion. This requires opposite
leading letters by the drift formula, so no direction
occurs three times.

If there are three directions and one of them, \(v\),
is repeated, \(\partial_v^2 F\) now vanishes on all
three lines, including its own. It is identically zero.
Two repeated directions would make the quartic of
degree at most one separately in two independent basis
directions, impossible. With two directions there are
at most two slots each. Thus the block size is **at
most four**.

Here \(p=0\), so the nonzero real limiting letters are
distinct and the internal Vandermonde is a unit.
Fix all columns of the majority sign in the block
alternant. They are independent by the Descartes
root bound applied to any matching number of distinct
exponents. With at most one remaining column, some
jet through order three completes a basis, by the
Vandermonde in exponents at that letter. In the only
other case there are two letters of each sign. The
remaining columns together with their first jets
have rank at least three by the same Descartes bound
with multiplicities on that one sign. Choose one of
these two letters with a jet of order at most one
outside the first two-column span. At the last letter
some jet through order three extends the three columns
to a basis. In all cases the numerator has a nonzero
Taylor coefficient in independent log variables of
total degree at most four. The exposed face has the
same multiplicity since the remaining blocks and the
denominator are units. The unscaled logarithm gave
bounded scalar coefficients through degree four,
contradicting positive excess height.

## Checks

Run [the independent controls](tools/check_a_strict_deform_angular.py)
with Python and SymPy. The run verified 65 companion-matrix
trace inverses, 50 nonzero mixed determinant pairs by direct
bidegree-\((2,2)\) expansion, and 380 deletion coefficients
directly from selected exponential columns, in both cyclic
orientations. It also checks the rank-one control in §4
and a real three-letter example with
\(D_*'\lambda=0,\ \operatorname{rank}Q=2,\ \operatorname{tr}Q=0\).
One obtains this example on \(1,a^2,-a\) with \(a=2+\sqrt3\)
and weight \((1,-1,0)\). A quartic with the indicated
trace-free Laplacian need not satisfy the mixed-pair
identities. This is a control of the local algebra, not an
example of an actual competing lift.
