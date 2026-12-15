# The five-letter sextic and its first exchanged minor

These are local project deductions for the six-letter comparison.
Use the real moving critical family and higher scaling of
[the rank calculation](A_WALL_RANK_TWO.md). The marked highest
weight \(\lambda\) is strict or has an interval of four positive
Dynkin labels. Thus its centered six entries have at most one
zero and no three are equal. Its limiting conormal \(v\) is
projectively general in \(\ker\lambda\).

Suppose there is one exterior letter, of strictly different growth,
and a tied block of five letters. The five consecutive Weyl
exponents of that block all have the same parity, with the
exterior exponent of opposite parity. At leading order the five
letters are proportional to \(1,1,1,-1,-1\), after ordering and
common rescaling. This note treats that pattern. It does not
by itself reduce every competing face to that pattern.

## 1. Two initial polynomials

Use log increments \(x_1,x_2,x_3,y_1,y_2\) modulo translation.
Subtract the mean of the last two from every increment, so the
last two now have the form \(t,-t\). Put
\[
 a_i=x_i^2-t^2,\qquad S=x_1+x_2+x_3,\qquad
 F=\prod_{i=1}^3 a_i,\qquad G=e_2(x_1,x_2,x_3)+t^2 .
\]
The unexchanged block has initial \(F\) and **every** minor
replacing one active exponent by the exterior one has initial
\(G\), up to separate nonzero scalars. These are forms in
four variables, pulled back to the six-letter Cartan by forgetting
the exterior slot and projecting the active slots modulo translation.

For the first assertion divide out a common monomial to make
the five exponents even. The alternant divided by the Vandermonde
is a product of all pair sums times a Schur function of the
squares, up to a monomial. The latter has nonzero value at the
positive leading squares. Exactly six pair sums vanish, each a
unit times one of \(x_i-t,x_i+t\) on this logarithmic chart.
This proves the assertion and the exact local factorization by
these linear forms times a unit.

For the second assertion make the four retained exponents even
and the incoming one odd, allowing a monomial shift. Expand along
the odd row. Each cofactor is a four-row even alternant with
lowest degree six in the four corresponding log increments.
Its leading term is the ordinary Vandermonde of those increments
times a common nonzero scalar. In fact expand the four
exponentials into powers of the increments. The lowest distinct
orders are \(0,1,2,3\) and their coefficient determinant is the
Vandermonde of the four retained exponents divided by
\(0!1!2!3!\). The odd row has initial entries
\((1,1,1,-1,-1)\). Subtract the all-ones vector from this
initial row, since its contribution is zero against those leading
cofactors. Only the last two entries remain. Dividing the resulting
sum by the initial Vandermonde of the three positive and two
negative clusters, i.e. a nonzero multiple of
\(\prod_{i<j\le3}(x_j-x_i)(y_2-y_1)\), gives up to scalar
\[
 \frac{\prod_{i=1}^3(y_2-x_i)-\prod_{i=1}^3(y_1-x_i)}{y_2-y_1}.
\]
The cross-cluster denominator factors are units. Setting
\(y_1=t,y_2=-t\) gives exactly \(G\). This derivation is a
polynomial identity on increments and therefore allows ties.
The Hessian \(M=D^2G\) has diagonal blocks
\(\mathbf1\mathbf1^t-I_3\) and \(2\), with eigenvalues
\(2,-1,-1,2\). In particular \(M\) is invertible.

For a vector \(Z=(x_1,x_2,x_3,t)\), the pullback of \(dG(Z)\)
to the six slots has entries, in the indicated order,
\[
          (S-x_1,S-x_2,S-x_3,-S+t,-S-t,0).                   \tag{1}
\]
This follows by undoing the subtraction of the mean.

## 2. Nonzero critical points of \(F+cG\)

Let \(c\ne0\) and put \(P=x_1x_2x_3+t^2S\). Then
\(F=P^2-t^2G^2\). Write \(d=c-2t^2G\). The full critical
equations in the four variables are
\[
 2P(x_jx_k+t^2)+d(x_j+x_k)=0
       \quad(\{i,j,k\}=\{1,2,3\}),\qquad
             t(2PS+d-G^2)=0 .
\]

If \(P=0\) and \(x\ne0\), then \(d=0\). This forces \(t\ne0\)
and \(G\ne0\), contradicting the final equation. For \(x=0\)
a nonzero critical point has \(t\ne0,\ c=3t^4\).

If \(P\ne0\), subtraction gives
\((x_j-x_i)(2Px_k+d)=0\) for each pair. Thus at least two
entries agree. If the entries are \(u,u,w\) with \(w\ne u\),
then \(d=-2Pu\) and the equation indexed by the third entry
forces \(t^2=u^2\). But then \(P=uG\), so \(c=0\), impossible.
At \(x_1=x_2=x_3=u\ne0\) the equations reduce to
\[
        (u^2-t^2)^2+c=0,\qquad
                    t\big(c-3(u^2-t^2)^2\big)=0.
\]
Thus \(t=0,\ c=-u^4\).

Both families have invertible Hessian. In these coordinates the
eigenvalues at \(x=0,\ c=3t^4\) are
\(t^4(8,-1,-1,-24)\), and at \(x=(u,u,u),\ t=0,\ c=-u^4\)
they are \(u^4(8,-1,-1,-8)\). In particular omitting the
\(x=0\) family would give an incorrect uniqueness statement.

## 3. Rank one over the reals

At a nonzero real point, rank at most one for \(D^2(F+cG)\)
requires \(x_1=x_2=x_3\). To see this put \(H_*=D^2(F+cG)\).
For distinct \(i,j,k\) in the first three slots its entries are
\[
\begin{aligned}
 (H_*)_{ii}&=2a_j a_k,&
 (H_*)_{ij}&=4x_i x_j a_k+c,&
 (H_*)_{it}&=-4tx_i(a_j+a_k),\\
 (H_*)_{tt}&=-2\sum_{i<j}a_i a_j+8t^2\sum_i a_i+2c.
\end{aligned}
\]
If \(a_i=0\), the \(j,k\) principal block has both diagonal
entries zero but off-diagonal \(c\), impossible. Otherwise the
first three diagonal entries have a common sign and positive
product, so all three are positive. The \(a_i\) have a common
sign \(s\).

If \(t=0\), the mixed entries vanish, so the last diagonal
entry must vanish and \(c=\sum a_i a_j>0\), summing over
unordered pairs. On a pair of same-sign \(x_i,x_j\) the
entry \((H_*)_{ij}\) is strictly larger than the geometric
mean of its two diagonal entries, impossible.

Suppose \(t\ne0\). If one \(x_i=0\), the corresponding
mixed entry is zero and all mixed entries must vanish
by rank one. Thus \(x=0\). Rank one in the first three
entries then requires \(c=2t^4\), but the last entry is
\(-26t^4\), again impossible.

Now all mixed entries are nonzero. Rank one gives the sign of
\((H_*)_{ij}\) as \(\operatorname{sgn}(x_i x_j)\) by the mixed
entries. Its magnitude is the geometric mean above. Set
\(z_i=|x_i|/\sqrt{|a_i|}\). Thus
\[
 \frac{c}{2\sqrt{|a_1 a_2 a_3|}}=
   \operatorname{sgn}(x_i x_j)\sqrt{|a_k|}
                   (1-2s z_i z_j).
\]
For \(s=1\) all \(z_i>1\), and for \(s=-1\) all \(z_i>0\).
The final factor has a common strict sign in either case, so
all pairwise signs are the same and all \(x_i\) have one sign.
Also \(z_i^2=t^2/|a_i|+s\). If \(|a_i|>|a_j|\), then
\(z_i<z_j\), so
\[
 \sqrt{|a_j|}\,|1-2s z_i z_k|
 <
 \sqrt{|a_i|}\,|1-2s z_j z_k| .
\]
This contradicts the equality of the expressions for pairs
\(i,k\) and \(j,k\). Hence all \(x_i\) coincide, as claimed.

In particular, under the additional hypothesis that this
nonzero point has \(d(F+cG)\) either zero or on the marked
line, rank at most one is impossible. In the stationary case
use §2. Otherwise symmetry gives three equal slots in the
gradient, impossible for the prescribed marking.

## 4. The tie when two or more factors have deeper contact

Let \(\ell_e\) range over the six linear forms \(x_i\pm t\).
On inserting the actual centered log increments, let their
orders be \(p_e>0\), listed as \(p_{(1)}\ge\cdots\ge p_{(6)}=b\).
Allow infinite orders and suppose \(b\) finite. Write \(Z\ne0\) for the
leading vector of increments at order \(b\). The least order
of the increments is indeed \(b\) since these forms span the
dual. Use
\[
      T=p_{(3)}+p_{(4)}+p_{(5)}+p_{(6)} .
\]
Let \(D\) be the first exterior exchange cost. With one exterior
slot, the Weyl numerator expands along it. The cheapest changed
minor is unique since the exponents are distinct. The change
in order of each term is the exterior growth gap times the
absolute change in the exponent assigned to that slot.
The exterior Vandermonde after removing its leading monomial is
a unit, common to all terms, with integral spatial jets.
This gives exactly the original and changed contributions
of §1 with nonzero factors and the indicated order shifts.

Suppose \(D=T\) and \(p_{(2)}>b\). The original term has
gradient order at least \(T+p_{(2)}>D+b\). By §1, the first
exchange contributes at \(D+b\) a nonzero multiple of \(MZ\),
because \(M\) is invertible. Every later exchange has at
least the same quadratic vanishing before inserting the
displacement, so comes strictly later. Thus
\(\lambda\parallel MZ\) in the pulled-back coordinates (1).
In particular the exterior entry of \(\lambda\) is zero.

The original Hessian coefficient at \(T\) has image in
\[
       B=\operatorname{span}\{\ell_e:p_e>b\}.
\]
Indeed only pairs of derivatives removing two factors and
leaving a product of order \(T\) can contribute, so both
removed factors must have order above \(b\). If a factor is
identically zero it must be removed. Since \(T=D<\infty\)
there are at most two such factors. This only gives containment
and does not need independence of the surviving pair terms.

The leading Hessian of the first exchange is a nonzero
multiple of \(M\). There are no earlier terms in the full
Hessian. Write \(v_{\rm act}\) for the projection of \(v\)
to the four active coordinates. The actual kernel equation
at order \(D\) forces
\[
                         Mv_{\rm act}\in B .
\]
Here \(v_{\rm act}\) is general in a three-dimensional
hyperplane. Indeed active projection is surjective and the
marked relation factors through it since the exterior entry
is zero. The matrix \(M\) is constant and invertible, and
\(B\) comes from a finite list of fixed spans. Thus
\(\dim B\ge3\).

Evaluate the deep forms on \(Z=(x_1,x_2,x_3,t)\). They
are precisely those vanishing there. At \(t=0\), dimension
at least three requires at least two zero \(x_i\). Then
the remaining index \(k\) has \(S-x_k=0\), a second zero
entry of the marking by (1). At \(t\ne0\), at most one
form vanishes for each \(i\), so all \(x_i=\pm t\).
Mixed signs give \(S=\pm t\), another zero entry.
Equal signs give three equal entries. All cases contradict
the mark. This excludes the stated deeper tie.

These arguments concern the indicated leading polynomials,
rank test and tie only. In particular disappearance of an
early Hessian direction alone is not an argument that an
actual complex branch has just one critical packet.
