# Audit of the E7 moving-zero pencils and terminal A1 test

This checks [the pencil proof](E7_ALL_PENCILS.md) and
[the final-position argument](E7_ALL_TAILS.md). It assumes the
[vertex factor table](E7_ALL_VERTEX.md) and the [path coefficients](E7_ALL_PATH.md),
including their corrected signs. Those inputs have their own reviews.
The alternate arguments below are project deductions.

## 1. Orders without a shear

In the first exterior coefficient, the \(b+1\) face rows exhaust
the face span together with the radial direction. The other \(k-1\)
rows contribute only through their classes modulo that span. This
gives the constrained determinant in (1) of the pencil proof.
At fixed exterior multidegree its coefficient separates because
each first layer has just one retained multiplier. A nonzero
restriction of a normalized factor divides every such coefficient,
so its two kinds of factors separate too. At the retained zero
the only angular divisions in monic preparation can therefore
come from its exterior-constant part with all active letters zero.
These are bounded by the vertex table. This step is necessary
for using poles away from the identity.

Use the flat edge and the fixed-\(w\) tangents, before any shear.
Write \(B=\mathcal B,\ \delta=1-a_i w/B\) with \(v,g\) as in the
pencil proof. For one transverse log coordinate \(t\) the local
graph is \(s=X(w,t)\) in edge log coordinate \(s\). In the original
flat coordinates differentiate
\[
  \exp(-a_i s-c t)\{w+B(t)(s-X(w,t))+O((s-X(w,t))^2)\}.
\]
After removing the exponential and using the graph tangent we
obtain mixed entry \(-B(\delta v-g)\), tangent entry
\(-B X''+w v^2\), with \(v=c+a_i X'\). Polarize. Choose a remaining
unit mass direction \(e\) of nonzero height and adjust the other
columns along it to obtain columns \(R\) killed by the mixed row.
Their form and coupling to the mass are exactly
\[
 R^t(-B X''+w gg^t/\delta^2)R,\qquad
 R^t(-B X'' e+w v_e g/\delta).
\]
The pivot in edge and \(e\) is invertible. The Schur correction
is a bounded scalar times the outer square of this coupling.
Since \(X_w=1/B\), the first expression before restriction is
\[
        -B X_0''+ w(\log B)''|_{w=0}+O(w^2).
\]
The remainder gains one mass order at an exterior index.
At \(w=\epsilon^{s-1} Z\) the coupling has order at least \(s\)
against exterior columns and at least \(s-1\) against retained
ones. Thus the correction has orders \(2s,2s-1,2s-2\) or higher
on exterior, mixed and retained pairs respectively.

The earlier exterior blocks and retained tangents have invertible
leading diagonal blocks at their individual costs, retained cost
zero. Dividing each row by its cost power gives a block lower
triangular limit, since an off-block entry has order at least
the maximum of the two costs. In particular the earlier inverse
has order at worst \(1-s\). The order-\(s\) pencil is unchanged.
For the single last leaf with odd \(m\ge3\), the coefficient of
the earlier inverse at \(1-s\) is independent of the final letters.
The mixed entries at \(s\) have final degree at least \(m\), since
the log term multiplies \(R_0\) of degree \(m-1\) by a final letter.
The adjusted earlier columns at order zero use only earlier data.
Hence the Schur term in the next coefficient has degree at least
\(2m>m+1\), also for consecutive costs. The other two possible
errors have order at least \(2s-1>s+1\), using \(s\ge m\).
This checks the degree extraction in §2 of the final-position
argument.

## 2. Selections and the constrained trace

At a nonfinal cost, minimizing the later positive form under
the height gives a correction \(\tau B_0\) after common scaling.
A selection constant in \(\tau\) by boundedness gives a limiting
eigenvector in a single block. On that block only, one scalar
makes the pencil real symmetric at its limiting eigenvalue.
Thus the conjugate transpose of the limiting vector kills the
unperturbed equation on the left. Testing the perturbed equation
against this row gives \(v^* B_0 v=0\). This verifies the kernel
argument even with different complex phases and repeated roots.

At a final cost with at least three positions, the first-order
crossing matrix in two normalized directions is
\(\operatorname{diag}(Z-d,Z)-y(u,v)^t(u,v)\) after translating
the spectral coordinate and scaling the small mass \(y\).
Both height pairings \(u,v\) are nonzero. Its discriminant
as a quadratic in \(Z\) has discriminant \(-16u^2v^2y^2\)
in \(d\), so its quadratic initial is not square. Other
eigenvalues are separated from this local pair. The leading
coefficient is a unit there, which permits monic factorization
over the local ring if the rational factors existed.
For two positions the reciprocal-mass Eisenstein test is valid
over an algebraic closure of the other parameters since the
angular minor has simple roots disjoint from the full block.

For an independent trace test compress one angular block and
one scalar in the basis \((1,0,-a),(0,1,0)\). Fix effective
masses \(1,-1/a^2\). The first form on this plane has rank one
on the pole. Its adjugate is a nonzero multiple of the square
of the null direction. The coefficient linear in \(Z\) from
the raw determinant tests exactly the second form on that
direction. The same null-direction argument in any dimension
uses \(D^{-1}a_{\rm height}\), so every other fixed block gives a
constant in the normalized test. The second-order variation is
\((e^2/2-2e+1)q_2+e^3p_2/2\) as claimed. For ordinary \(e=2,3\)
we verified \((1+d)q_2=e(e+d)p_2\) directly by interlacing the
rectangles \((e^k)\) at \((d,k)=(2,1),(3,1),(4,1),(5,2)\).
Duality leaves this test unchanged. Thus no cancellation with
a fixed contribution can occur.

## 3. Angular poles and terminal coefficients

The checker recomputes the [angular moment gaps and radial poles](E7_ALL_ANGLES.md)
by generating series using the classical branching rule
\(\mathrm{GL}_d\downarrow\mathrm{GL}_{d-1}\). For a hook \((n,1)\)
the lower shapes are \((b),(b,1)\), \(1\le b\le n\).
With \(n=a+b\) their distinguished-letter powers are \(a+1,a\).
The first angular log weights are therefore
\((d-1)a-b+d-1,(d-1)a-b-1\). The second hook term with the
hook frozen uses \(a+b=n+1\). For these positive moments its
extra coefficient at \(a=b=0\) vanishes. All the lower
dimensions are polynomials by the dimension formula, so summing
uses just \((t\partial_t)^j/(1-t)\), meaning the operator
applied to the geometric series. Equality of rational functions
checks all labels, independently of the primary recurrences.
The poles on \(T_d=0\) in the other eigenvalue persist because
the monomials of highest \(e_2\)-degree in even and odd complete
functions survive the specialization. In odd degree they use
one \(e_3\).

Counting grade-one roots and reading the actual vertex table
gives 118 possible terminal \(T_2\)'s with no allowed inversion
of that character. There are 20 attachments at the center, 40
elsewhere on the retained component, 34 behind an adjacent active
parent and 24 through an inactive component. No last leaf behind
a free blue neighbor can use the chosen minimizing center.
For the 24 shared cases the attachments \(r,b\) coincide or are
adjacent. In fact the tail comparison has \(E/C\to1\) in all of
them after highest monomials are stripped. The following table
gives the leading contribution of the incoming correction at
\(b\) after the sign in (1) of the tail proof is extracted.

| Attachments | Ordinary parent | Parent corrected at \(r\) |
|---|---|---|
| \(r=b\) | \(x_b\) from product only | \(x_b\) from the single common reflection |
| \(r\sim b\) | \(x_b x_r\) from the overlap bracket | \(x_b x_r\) from product only |

Indeed if \(r=b\) an ordinary parent forbids a preceding use
of \(b\). A corrected parent permits that one reflection
to feed both positions and its product term costs \(x_b^2\).
If \(r\sim b\), the raised weight after correction at \(b\)
has label one at \(r\), giving overlap coefficient one
at \(x_r\) against an ordinary parent. Simultaneous adjacent
corrections are forbidden. Corrections in other components
always add a letter. The leading terms of \(C,C'\) match the
same row by the path argument. This gives the stronger limit
without using any positivity of higher coefficients.

Finally the two-letter generating series
\(1/((1-ut)(1-vt))\) differentiated at \((1,-1)\) gives the
three alternating sums and hence the regularity condition
(2) of the tail proof. At order three the bound
\(a>(m-1)/3\) already suffices for the negative sign. At order
four the two inverse Cartan entries in each orientation give
strictly larger heights than \(4(m+2)\). For larger orders
the left modulus bound uses the triangle inequality and the
shortest chord of the regular polygon.

```sh
python -B tools/check_e7_all_pencils_review.py
```

The checks concern the obstruction to a polynomial selection.
The outer and spin terminal pencils use their separate proofs.
This audit does not independently derive the full path expansion
or the global monodromy conclusion.
