# A three-derivative exclusion for the isolated letter

These are project deductions under exactly the hypotheses of
[the two radial moments](A_STRICT_SECOND_MOMENTS.md), with
\(n\ge7\) and the marked angular data, so that \(Y_o\) is
nonconstant. We also require at least two limiting groups
of active letters, as follows automatically in the real
comparison with monomial height strictly greater than the
marked height. Indeed with only one group the exposed
weights differ by active-root sums, so their terms of
greatest height all have the same phase, contradicting
the bounded scalar. The comparison is local to the
three-jet and the marked family.

**Theorem.** There is no such family. In particular no
auxiliary fourth derivative bound, comparison of \(C\)
with a numerical height, or acyclicity of a graph on
the whole active set is required for \(0<\gamma<p\).

## 1. The fixed-ratio derivative

The two radial moments give
\[
 \gamma=1<p,\qquad
   \Delta Y_o=(1-A)\Gamma,\qquad
   \lambda\cdot d=o(\epsilon),
 \qquad d_i-d_j=O(\epsilon)\quad(i,j\ne o).
\]
Choose a fixed angular derivative \(\partial\) moving
\(Y_o\), fix any active \(j\), and write
\[
   V=\partial-\zeta\dot{\ },\qquad
   \zeta=\frac{\partial\log(s_o/s_j)}{d_o-d_j}.
\]
This preserves orders and fixes the displayed ratio.

For clarity, all active ratios have constant leading
coefficient in the angular parameters. Apply the
[weighted identity](A_STRICT_DEFORM_PIN.md) to the
velocity \(V\log s\) and its square. The matrix
commutator is
\(\epsilon^p(VB-p(V\log\epsilon)B)\), so both
weighted errors vanish on division by \(u\) since
\(p>p-1=\nu u\). The weights in residue are constant
on the maximal pin clusters. Subtract their means
with weights \(\lambda_i^2\), as in the radial proof.
The same sign and variance argument implies constant
velocity in residue on active slots. The correction
\(\zeta d\) is itself constant there in residue. This
proves the assertion for every angular derivative.

Write \(v_*=\operatorname{res}\partial\log(s_o/s_j)\).
By symmetry of the Hessian,
\(A\partial g(0)=\dot G\cdot\partial\log s-
 \partial G\cdot d\). At order one this gives
\(A\partial\Gamma=Y_o v_*-\Delta\partial Y_o\).
Since \((1-A)\partial\Gamma=\Delta\partial Y_o\),
we obtain \(Y_o v_*=\partial\Gamma\ne0\).
In particular \(\zeta\) is a unit.

For \(k\ne0\) the [singleton exclusion](A_STRICT_SECOND_SINGLETON.md)
gives \(V\log s=O(\epsilon^p)\) on all letters, using the
fixed ratio and sum-zero convention. This is impossible
by §4 of the [pin transfer](A_STRICT_SECOND_FINAL_PIN.md).
In brief the differentiated gradient forces a nonzero
pairing of \(\lambda\) with the velocity divided by
\(\epsilon^p\) in residue. Differentiating the second
derivative then gives \(b\parallel\lambda\). This would
give zero mean on every maximal pin cluster, and the
interpolation transfer between distinct groups rules it out.

If \(k=0\), having all active differences of order
at least \(p\) would again give \(V\log s=O(\epsilon^p)\).
Then
\[
       VG-A(V\log\epsilon)G=\epsilon^{-p} J(V\log s)
\]
would have nonzero residue on the left and zero residue
on the right. It remains to exclude the case with first
active difference of order \(r<p\).

## 2. The threshold partition when \(k=0\)

Apply the [velocity moments](A_STRICT_CHANGE_MEANS.md)
to \(V\) with normalized, centered velocity residues \(f_i\).
Here \(D_*=p-1\). Use **weak** cliques for this argument,
given by
\[
             2d_{ij}\le D_*,
             \qquad d_{ij}=p-\max(0,\nu(s_i/s_j-1)).
\]
This is an equivalence relation by ultrametricity.
Each weak clique is a union of the cliques in the
velocity moments, so on each of them
\[
               \sum_i\lambda_i=\sum_i\lambda_i f_i
                     =\sum_i b_i=\sum_i b_i f_i=0.               \tag{1}
\]
At least two weak cliques occur by the group hypothesis.

Since \(k=0\), \(P_{ij}=P^0_{ij}+o(u)\) on the active
slots. Thus pairs within a weak clique have cost exactly
\(2d_{ij}\le D_*\), including at equality, and pairs
across weak cliques cost strictly more than \(D_*\).
On crossing pairs the reference displacement derivatives
are \(o(u)\) as well, since the logarithmic derivatives
of the reference factors in the spatial pin coordinates
are bounded. Triangles meeting two or more weak cliques
have both orientations of order at least \(D_*\), with
at most one attaining that order, by their sum and product.
Put \(W_{ihl}=\operatorname{res}(V_{ihl}/u)\) there.
Then
\[
      W_{ihl}+W_{ilh}=\lambda_i\lambda_h\lambda_l(m_i+m_h+m_l).
                                                               \tag{2}
\]
Inside a weak clique each oriented triangle costs at
least \(2d_{il}\) for any edge \(i,l\) on it. Indeed
its reverse product together with it costs at least
\(4d_{il}\) and their sum costs at least \(D_*\).

Fix \(i,h\) in distinct weak cliques \(I,J\). The
repeated derivative in \(i\) and the \(h,i\) entry of
\(B[B,F]\) times \(B_{ih}\) give
\[
   \sum_l W_{ihl}=-\lambda_i^2\lambda_h(2m_i+m_h),
                  \qquad \sum_l(f_i-f_l)W_{ihl}=0.
                                                               \tag{3}
\]
The sums omit \(i,h,o\). Use the proofs of (3) in
[the alternative source argument](A_STRICT_ROUTE_ZERO.md)
with the crossing bounds just proved. In particular
\(F\) is bounded on all letters and the triangle
through \(o\) is \(o(u)\).

## 3. Coherence and the two moments

In each weak clique \(K\) of third vertices, the nonzero
terms in (2) all have the same orientation. In fact
opposite choices at \(l,l'\in K\) would give
\[
          V_{ihl} V_{il'h} P_{ll'}
                             =P_{ih} V_{hl l'} V_{il'l}.
\]
The left side costs \(2D_*+2d_{ll'}\).
The right costs strictly more, since one of its triangles
costs at least \(D_*\), the other at least \(2d_{ll'}\),
and the pair costs strictly more than \(D_*\). The
argument includes \(K=I\) and \(K=J\).
Equivalently, draw \(x\to y\) inside \(I\) when
\(W_{hxy}\ne0\). No vertex can both send and receive
an arrow. Adjacency is exactly \(t_x+t_y\ne0\) for
\(t_x=m_x+m_h/2\).

Now use the [sink proof](A_STRICT_DEFORM_SINK.md),
§§2–4, with weak cliques in place of its groups.
For explicitness let \(e_K\) indicate the contribution
of \(K\) to \(W_{ih\,\cdot}\). Write \(v_i=(1,f_i)\).
Equation (3) computes the sum of \(W_{ihl}v_l\) as
\(-\lambda_i^2\lambda_h(2m_i+m_h)v_i\). By (1)–(2)
each complete clique cancels, and the omitted \(i,h\)
give exactly
\[
       (1-e_I)\lambda_i(2m_i+m_h)v_i
                      = e_J\lambda_h(2m_h+m_i)v_h .             \tag{4}
\]

Thus \(f_i\ne f_h,\ t_i\ne0\) forces \(i\) to be a sink.
The combinatorial proof in §3 there uses only (1), (4),
the adjacency rule and the fact that a weak clique is a
union of maximal pin clusters. In particular the
\(\lambda\)-weighted \(t\) sum on any zero-sum union
of those clusters is zero by the pin Laplacian formula.
To recall the argument, a zero \(t\) would put all
nonzero \(t\)'s on one side of the orientation, at most
two with opposite values, impossible by the weighted
sum and distinctness. With all \(t\) nonzero there
are at most four vertices. The same weighted argument
applied to the sinks with \(f_i\ne f_h\) shows a
disagreement requires at least three velocities within
\(I\). All singletons would give a complete graph, so
the only possible partition into pins is \(2+1+1\).
The singletons have equal nonzero \(t\), hence sit on
opposite sides. The two paired entries then have equal
\(t\), opposite to the singleton value. The pin
Laplacian forces their coefficient sum to vanish.
The two singletons thus have opposite coefficients and
equal velocities by (1), again impossible.

Consequently a disagreement across weak cliques forces
all \(m\)'s on both weak cliques to vanish, by applying
the zero-\(t\) conclusion in both directions. But
\(\lambda\cdot b>0\), so the weak clique containing
a nonzero \(m\) must agree in every velocity with
every other weak clique. There is at least one other
weak clique, forcing constancy everywhere. This
contradicts \(r<p\) and finishes the proof.

The threshold equality in this argument works precisely
because \(k=0\). With \(k\ne0\), a pair of reference
order \(D_*\) may cancel to a higher order. The nonzero
case in §1 uses the strict partition of the velocity
moments throughout.
