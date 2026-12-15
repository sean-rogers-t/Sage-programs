# Independent check of the adjusted early-variation bound

I checked [the early-variation proof](A_STRICT_SECOND_EARLY.md)
and its [transverse Schur lemma](A_STRICT_SECOND_SCHUR.md) in
the real strict type A comparison. This review concerns the
project deductions at \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\)
and \(\rho\le p<C<1+\rho\). I find the bound
\[
       C-p\le a\le\min(C-\rho,2(C-p))
\]
supported. Below is a second derivation of the key fourth-order
coefficient using only differentiation of the evaluation matrix,
along with the checks of the other steps. The argument does not
exclude equality at the lower bound.

## 1. Preliminary reductions

Use \(\delta=C-p,\ \alpha=C-\rho,\ \beta=\rho+q\)
and \(t=C-\min(C,\gamma)\) as in the proof. The upper
bounds follow from the nonzero adjusted radial Hessian
column and the pin drift differentiated once. At order
\(2\delta\) the latter has nonzero projection on
\(\lambda\) since the pin contributions there are nonzero
squares with the same sign. In the contrary range
\(0\le a<\delta\) the first potential \(H\) is harmonic
because the scaled drift has strictly higher order.

For \(q\le\alpha\), the scaled adjusted radial derivation
preserves orders and displaces the log source at order \(C\).
It adds a genuinely independent reduced column because the
adjusted vector is orthogonal to all the normalized angular
columns. The actual target with the original normalization
changes only at order at least \(\alpha\). The first gradient
would therefore vanish on a hypersurface, impossible by
harmonic squarefreeness. This gives \(\beta>C\).

For the fixed-radial family alone the Hessian of \(H\) also
vanishes, since \(\nu J\ge-p\) at the generic moved center.
With translations the family has rank \(n-2\) in the
hyperplane \(L=0\). Its closure \(S\) cannot fill that
hyperplane by the gradient condition, so has codimension
two. At its general point the lowest nonzero Taylor term
\(F\) of \(H\) depends only on the normal plane \(N\).
Indeed, all derivatives of lower orders vanish identically
on \(S\), so differentiating them tangentially kills the
leading tensor. The plane contains \(\lambda\) and kills
\(w\) since the moved angular span is the tangent space
modulo translations and contains \(w\).

When \(S\) is affine and \(m=\deg F=3\), this gives the
fixed plane required by the transverse Schur lemma at a
general point. The use of \(v\notin U\) there is justified
as follows. If \(v\in U\) throughout, the fixed vector in
\(K\cap U^\perp\) would be annihilated by all fastest
moving normals. It belongs to the orthogonal complement
of the slower residues in \(K\). In this space the first
targets have rank one less than its dimension by symmetry
of the actual Hessian on slower and faster angular columns.
The resulting fixed tangent direction contradicts strict
real curvature. The slow corrections keep the same space
by transporting the slower columns, as in the
[adjusted chart](A_STRICT_CONTACT_ADJUSTED.md).

For \(t<a\), the normalized denominator entries have orders
at least \(\delta/a>1\) and the marked gradient error
has order \(1/a>1\). Thus the rank-one and chord estimates
used in the [quartic test](A_STRICT_QUARTIC.md) apply,
including its \(t=0\) treatment by \(\partial_w H=0\).
A nonzero degree-three term with all earlier jets vanishing
along \(S\) makes \(S\) affine, since the Hessian map
of a nonzero binary harmonic cubic is injective on its
plane. At \(t=a=0\) the top numerator is a squarefree
common-nilpotent determinant since \(C>p\). The top of the
equation of \(S\) in \(L=0\) has positive degree. Its
zero set therefore supplies the codimension-two locus
of triple vanishing forbidden by the
[multiplicity calculation](A_STRICT_CONTACT_SINGULAR.md).
At \(t=a>0\) all reference entries cost strictly more
than \(a\), and the order-\(2a\) log quadratic term
at \(S\) is \(-L^2/(2\Gamma^2)\). The tie argument there
needs no assumption on nonaffinity through the step proving
that the normal plane is constant. It gives an affine
cubic, precisely the case covered by the new Schur lemma.

## 2. Strict crossings and the fourth derivative

For \(t>a\), \(D=t+a<2t\). Include equality \(2u_{ij}=D\)
among internal pairs. This choice is important to remove
the threshold correction in the mixed log equation for
crossing pairs. In the notation of the proof the leading
mixed derivative satisfies
\[
    H_{ij}(H_{ij})_{ij}=(H_{ij})_i(H_{ij})_j
\]
on a crossing pair, by the [two-column identity](A_STRICT_CHANGE_PAIR.md).
At a general point of \(S\) replace \(H_{ij}\) by its
lowest nonzero term \(F_{ij}\) for supported \(i,j\).
This is a nonzero binary harmonic form of degree \(m-2\).
The double poles in the log identity force every linear
factor to be annihilated by one of the two projected
directions. The factors are simple and real, so \(m\le4\).
At least one crossing on supported slots exists by the
[one-letter estimate](A_STRICT_ALTERNATE_BINARY.md).
Indeed after generic displacement the nonzero derivative
of order \(m-1\) in any supported slot forces that degree
or higher in the small-scale univariate initial character.
The order \(C+a-(m-1)(C-b)\) is negative at small \(b>0\)
since \(a<C\). The count of residue-coincident slots
includes the slot itself.

At \(S\), the vanishing Hessian makes every crossing pair
cost strictly more than \(D\), even though its cost at
a general independent displacement can equal \(D\).
Every internal pair costs \(2u_{ij}\in(0,D]\).
A crossing triangle has cost at least \(D\) and its
reverse cannot also have cost \(D\), by the pair product
and squarefree coefficient. If opposite arrows through
a crossing edge occurred in two cost-\(D\) triangles,
deleting their common pair would leave a quadrilateral
of cost strictly below \(D\). A low other diagonal would
split this into one crossing triangle and one triangle
of cost at least the cost of that internal pair.
With both diagonals crossing, any quadrilateral of cost
at most \(D\) is unique by pairing with its reverse or
splitting two nonreverse cycles into triangles and a pair.
It then cannot have cost below \(D\) by the squarefree
coefficient. Thus the cubic orientation hypotheses hold
at \(m=3\), giving the contradiction by the binary cubic
and the one-letter estimate, exactly as in the source.

When \(m=4\), all supported projections in one clique
are parallel and those in another are perpendicular,
since both distinct linear factors of \(F_{ij}\) must
be killed. Thus there are two cliques on the support and
\(F_{iijj}\ne0\) across them. The vanishing cubic implies
all crossing triangles cost **strictly** more than \(D\),
and consequently all crossing quadrilaterals with an
internal diagonal do too.

Here is a direct calculation giving the required opposite
slots in a quadrilateral. Put
\(l_i=B_{ii},\ P_{ij}=B_{ij}B_{ji},\
T_{ijk}=B_{ij}B_{jk}B_{ki}\), using the numerator evaluation
matrix of the early proof. Differentiate
\[
 \partial_i P_{ij}=(l_j-l_i)P_{ij}+\sum_{k\ne i,j}T_{ijk}.
\]
The exact derivative in the remaining slot is
\[
 \partial_j T_{ijk}
   =(l_i-l_j)T_{ijk}+P_{ik}P_{jk}-P_{ij}P_{jk}
     +\sum_{s\notin\{i,j,k\}} B_{is}B_{sj}B_{jk}B_{ki}.       \tag{1}
\]
Indeed use
\(\partial_j B_{vw}=\mathbf1_{w=j}(B^2)_{vj}-B_{vj}B_{jw}\)
and separate \(s=i,j,k\). All loop costs are positive
and their first derivatives are sums of pair products up
to sign. At least one of \(ik,jk\) crosses. Thus all
terms in \(\partial_j\partial_i P_{ij}\) cost strictly
more than \(D\) except possibly the quadrilaterals in
(1). The reference derivative likewise has higher order,
since its pair already has order strictly above \(D\)
at all independent displacements. But the actual discrepancy
at order \(D\) is \(-F_{iijj}/\Gamma\ne0\).
This proves directly the existence of a quadrilateral
with \(i,j\) opposite at cost \(D\), without using the
full expansion into closed walks.

Both diagonals must cross. Since the squarefree coefficient
of this unique minimal quadrilateral is nonzero, all
four slots are supported. Choose the start so the cycle
reads \(i,k,j,l\) with \(i,k\) parallel and \(j,l\)
parallel. The shortcut \(ij\) must cost strictly more
than the path \(ikj\), otherwise there is a crossing
triangle of cost at most \(D\). Each alternative path
\(isj\) costs at least as much as \(ikj\) by closing
with \(jli\). For \(s=l\) use instead the sum of the
two pair costs, strictly greater than \(D\), and for
\(s=i,j\) the shortcut and positive loops. The shifted
matrix is defined along \(S\) since its initial determinant
is a nonzero constant in the displacement variables
by \(\gamma<C,\ p<C\). Thus tangent differentiation
in the function field of \(S\) preserves order. The
identity
\[
          d B_{ij}=\sum_s B_{is}B_{sj}(dX_j-dX_s)
\]
at the order of \(ikj\) gives a normal whose \(i\)
coordinate is zero and \(k\) coordinate is nonzero,
impossible for parallel nonzero projections. This verifies
the quartic exclusion independently of the large-cycle
machinery.

## 3. Schur complement audit

Keep the notation of [the Schur lemma](A_STRICT_SECOND_SCHUR.md).
The corrected adjusted displacement has nonconstant reduction
since \(\bar e\ne0\). Its angular parameter velocity is
nonzero since a coefficient at the maximal loss \(q\)
is a unit, while all corrections have positive order.
Put \(\tau=\beta-h\in(0,q]\). At the original and moved
points the normalized angular columns and actual conormal
project to a basis of \(K\) by transversality. Symmetry
gives their \(x\)-components of order at least \(1-q\)
because \(1+\rho-C_i>1-q\). The graph of these vectors
is killed by \(M\) modulo orders strictly greater than
one. In a two-block decomposition, both block rows of
the graph identity give
\[
  \nu M_{xx}=\tau,\quad M_{Kx}/M_{xx}=O(\epsilon^{1-q}),
  \quad M_{KK}-M_{Kx}M_{xK}/M_{xx}=o(\epsilon).
\]
Division is valid since the leading matrix has only the
\(xx\) entry and has prescribed order \(\tau<1\).

Regrading makes the first nonlinear part of \(B\) the
gradient of its binary cubic at order
\(\eta=a+2(\beta-C)\). Higher nonlinear terms are strictly
later. If \(\eta\le\tau\), the Hessian change on the
motion at that order can have only an \(xx\) entry.
A trace-free real binary cubic Hessian has this property
only at the origin, contradicting the nonconstant displacement.
Thus \(\eta>\tau\), giving a constant nonzero reduced
linearization for the \(x\) lift at fixed \(t,y\).

In differentiating \(P\), varying the denominator of
\(M_{Kx}/M_{xx}\) enters later by \(1-q\), and varying
the Schur correction starts strictly above \(\eta\).
This gives exactly the two terms at orders
\(\ell=q+\eta-\tau\) and \(\eta\) in that proof. In
particular \(P_y=o(\epsilon)\) is required only on the
motion. When \(\tau=q\) a putative \(\eta<1\) kills both
independent Hessian entries. At \(\eta=1\) the remaining
equation \(F_{yy}=0\) must have nonzero \(y\) coefficient,
as otherwise \(x_*=t_*/m_0\) could not vary. Thus the
order-one target derivative is affine in \(t_*\).
For \(\tau<q\) the reduced \(x\) is zero. If
\(F_{yy}(0,y)\ne0\), then \(\eta>1\). Otherwise
\(F_{xy}(0,y)\) is a nonzero multiple of \(y\), so
\(\ell\ge1\). In all cases \(\ell>1\) gives constant
target derivative. These integrations are legitimate
in the formal flow parameter since differentiation in
that parameter preserves order. Finally at
\(\tau<q,\ \ell=1\), every lower coefficient of \(P\)
is independent of \(t\) and vanishes by the varying
\(y_*\). The remaining order-one equation for \(P_y\)
makes \(t_*\) polynomial in \(y_*\). These polynomial
outputs contradict the [moving top differential](A_STRICT_ALTERNATE.md)
since the adjusted angular output is nonconstant through
the original generic marked point.

The [independent algebra checks](tools/check_a_strict_deform_early.py)
verify (1), the complete repeated fourth derivative and
the binary Hessian and block formulas. They are separate
from the geometric rank and valuation arguments.
