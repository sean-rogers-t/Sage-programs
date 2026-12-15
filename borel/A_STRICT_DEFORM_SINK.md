# Vanishing of the pin quadratic is impossible at the isolated tie

Use the hypotheses of the
[anchored comparison](A_STRICT_DEFORM_ANCHOR.md) with
\(k=0,\ \gamma=1<p,\ L_*=0\) and (1) there.
The marked rank is \(n\ge7\). This is a project deduction
using the [two velocity moments](A_STRICT_CHANGE_MEANS.md).
We prove that this configuration does not occur.

Write \(I,J,K\) for groups of equal limiting residue
on the active slots after common rescaling.
There are at least two such groups. Otherwise the
exposed weights would have a common phase since
differences of face weights are integral active-root
combinations. Their nonzero sum would contradict the
order-one scalar and order-zero gradient.

## 1. Choice of velocity

By (1) of the [acyclicity proof](A_STRICT_DEFORM_BLOCK.md),
\((1-A)\Gamma=\Delta Y_o\). Choose a fixed angular
derivative \(\partial\) with \(\partial Y_o\ne0\).
The mixed identity and (4) there, valid independently
of the exchange bound, give
\[
 f_*=\operatorname{res}\partial\log(s_o/s_j)\ne0
\]
for any active \(j\). In detail, the active angular
residues are common, and
\(A\partial\Gamma=Y_o f_*-\Delta\partial Y_o\), while
\((1-A)\partial\Gamma=\Delta\partial Y_o\).
Use
\[
    V=\partial-\frac{\partial\log(s_o/s_j)}
                      {\dot{\log}(s_o/s_j)}\,\dot{\ } .
\]
This derivation preserves orders, has \(V\log\epsilon\)
a unit, and fixes that isolated ratio.
Its active log velocity has a first difference of order
\(r<p\). Indeed if all differences have order at least
\(p\), after common subtraction \(V\log s=O(\epsilon^p)\)
on all slots. But
\[
          V G(0)-A(V\log\epsilon)G(0)
                        =\epsilon^{-p}J(V\log s)
\]
would then have zero residue on the right and a nonzero
one on the left, by \(k=0\).

Let \(F\) be this velocity divided by \(\epsilon^r\)
after common subtraction, centered so
\(\sum \lambda_i^2 f_i=0\) on its residues \(f_i\).
They are nonconstant among active slots and constant
on each maximal pin cluster. The two velocity
moments in §3 of the linked proof give on every group
\[
                  \sum_{i\in I}\lambda_i=0,\qquad
                  \sum_{i\in I}\lambda_i f_i=0 .             \tag{1}
\]
In fact these group equalities suffice, since each
group is a union of the cliques in that argument.
This uses only §§1–3 of the anchored comparison with
the original radial velocity. No higher bound on \(r\)
or rank condition on a later nonzero Hessian is needed.
We retain
\(m_i=a_0-2(D\lambda)_i/(S\lambda_i)\)
on active slots and \(a_0<0\).
The vector
\[
                  v_i=(1,f_i)
\]
is constant on each maximal pin cluster. Thus, for
every union \(U\) of such clusters,
\[
       \sum_{i\in U}\lambda_i m_i v_i
                     = a_0\sum_{i\in U}\lambda_i v_i ,       \tag{2}
\]
by the zero column sums of \(D\) there.

## 2. The directed comparison across groups

Take \(i\in I,\ h\in J,\ I\ne J\).
All arrow statements below use
\(W_{ihl}=\operatorname{res}(V_{ihl}/u)\).
For \(l\ne i,h\) active one has
\[
    W_{ihl}+W_{ilh}
        =\lambda_i\lambda_h\lambda_l(m_i+m_h+m_l),\qquad
                      W_{ihl}W_{ilh}=0 .
\]
For a fixed group of \(l\), all nonzero terms in the sum
occur in a common orientation as proved in §3 of the
anchored comparison. In particular in the graph on \(I\)
with arrows \(a\to b\) for \(W_{hab}\ne0\), every
vertex has only incoming or only outgoing arrows,
allowing isolated vertices.

The repeated derivative and velocity equations give,
with the sums over active \(l\ne i,h\),
\[
 \sum_l W_{ihl}=-\lambda_i^2\lambda_h(2m_i+m_h),
        \qquad \sum_l(f_i-f_l)W_{ihl}=0 .
\]
Indeed \(\partial_iP_{ih}\) gives the first,
and the \(h,i\) entry of \(B[B,F]\) times \(B_{ih}\)
gives the second, as in §2 of the anchored comparison.
The pair and its reference derivative are \(o(u)\)
and \(p-r>0\), enough here regardless of \(r_0\).
The triangle through the isolated slot is \(o(u)\)
and \(F\) is bounded there.

Therefore \(\sum_l W_{ihl}v_l\) is the first displayed
sum times \(v_i\). Let \(e_K\in\{0,1\}\) record whether
the forward orientation contributes in group \(K\).
Equations (1)–(2) cancel each complete group. In \(I\)
the omitted slot \(i\) leaves
\(-e_I\lambda_i^2\lambda_h(2m_i+m_h)v_i\).
The corresponding correction in \(J\) uses \(h\).
After division we get
\[
     (1-e_I)\lambda_i(2m_i+m_h)v_i
                =e_J\lambda_h(2m_h+m_i)v_h.                 \tag{3}
\]
If both orientations vanish throughout a group, its
indicator may be zero. Since \(W_{ihl}=W_{hli}\),
\(e_I=1\) requires that \(i\) receive an arrow in
the graph anchored at \(h\).

## 3. The small groups

Fix \(h\notin I\) and set \(t_i=m_i+m_h/2\) on \(I\).
By (1)–(2), \(\sum_{i\in I}\lambda_i t_i=0\).
Two distinct vertices of \(I\) are adjacent precisely
when \(t_i+t_l\ne0\).

If one \(t_i=0\) and some other value is nonzero,
all nonzero vertices must lie on the same side of the
orientation, since all are adjacent to \(i\).
In particular they are pairwise nonadjacent. There can
be at most two and two must have opposite values.
This contradicts \(\sum_{i\in I}\lambda_i t_i=0\)
because the \(\lambda_i\) are nonzero and distinct.

Suppose then that all \(t_i\ne0\). Each side of the
orientation has at most two vertices, since again two
on the same side have opposite values. Isolated vertices
can be assigned to either side. Hence \(|I|\le4\).
Every slot with \(f_i\ne f_h\) is a sink, by (3)
since \(v_i,v_h\) are independent and \(2m_i+m_h\ne0\).
If \(f_h\) does not occur in \(I\), or at most two
different velocities occur in \(I\), the subset
\[
                       U=\{i\in I:f_i\ne f_h\}
\]
has \(\sum_{i\in U}\lambda_i=0\) by (1).
As a union of maximal pin clusters it therefore has
\(\sum_{i\in U}\lambda_i t_i=0\) by (2).
Yet the sinks in \(U\) are pairwise nonadjacent,
so the same argument forces \(U\) empty.

The only possibility for nonempty \(U\) requires at
least three velocities on at most four slots.
There must be at least three maximal pin clusters.
If all are singletons, all \(m_i=a_0\), so the graph
is complete on at least three vertices, impossible.
Otherwise the partition is \(2+1+1\). The singleton
slots have the same nonzero \(t_i\) and therefore lie
on opposite sides. Each of the paired slots must have
the opposite of this common value, so those two slots
have equal \(m_i\). On that pair \(D\lambda\) is
proportional to \(\lambda\) with nonzero coefficient
by distinctness of the weights, forcing their coefficient
sum to be zero. The remaining two singleton slots have
opposite coefficients and equal velocities by (1),
contrary to the requirement of three velocities.

We have proved that if \(i\in I\) and \(h\notin I\)
have different velocities, then every slot in \(I\)
has \(m_i=-m_h/2\). Reversing the pair forces both
values to be zero, hence both groups have identically
zero \(m\).

## 4. Conclusion

Some \(m_i\ne0\) since
\(\sum_i\lambda_i^2 m_i=\lambda\cdot b>0\).
Every slot outside its group must have the same velocity
as \(i\). There is at least one outside slot. Comparing
that slot with any slot of the original group shows all
velocities agree there as well, since any disagreement
would make the whole original group have \(m=0\).
This contradicts the choice of \(r\) and proves the theorem.

## Independent finite controls

Run [the exact checker](tools/check_a_strict_deform_anchor.py)
with

    python -B tools/check_a_strict_deform_anchor.py

It tests the directed product identities in the anchored
comparison by multiplicities of matrix entries, and the
two order calculations on finite grids. For the last
implication it enumerates bipartite orientations of the
possible graphs on two to five vertices with integral
\(t_i\) in \([-2,2]\), then imposes the two moments and
the sink condition with bounded integral velocities and
distinct nonzero coefficients. Every retained case with
a different velocity has all \(t_i=0\), independently
of the proof by small groups.
