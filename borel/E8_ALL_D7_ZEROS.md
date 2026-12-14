# Singular zeros of the orthogonal one-row character

## The result and its use in E8

Take \(D_n\), \(n\ge4\), on the complex vector torus with
letters \(t_i\), \(x_i=t_i+t_i^{-1}\), and
\(D_i=t_i\partial_{t_i}\). Let \(f_m\) be the character of
the traceless symmetric tensors of degree \(m\ge1\), of highest
weight \(m e_1\). As in the [full-volume test](E78_FULL_VOLUME.md)
the usual trace decomposition gives
\[
             f_m=[z^m]\frac{1-z^2}{\prod_i(1-x_i z+z^2)} .
\]
One can pull this to the simply connected torus. We identify
log tangent spaces by translation throughout.

**Theorem (project deduction).** At every torus point satisfying
\(f_m=0,\ Df_m=0\), the logarithmic Hessian \(D^2 f_m\)
is block diagonal by equal values of \(x_i\). Each block
is zero or invertible and at least **two distinct blocks**
are invertible. In particular
\[
       \bigcup_{\{t:f_m(t)=0,\ Df_m(t)=0\}}\ker D^2 f_m(t)
           \ \subset\ \bigcup_{i<j}\{v_i=v_j=0\}.
\]
The bound needs neither a reduced singular scheme nor a
dimension estimate on the critical points. It holds for the
whole family of exponents simultaneously.

For the \(D_7\) facet of the E8 weight \(m\omega_8\), this
is the face character up to a monomial and passage through a
finite torus cover. Both operations preserve the conclusion,
since at a singular zero multiplication by a unit multiplies
the Hessian by that same unit and the cover has invertible
log differential. In the eight-dimensional space the Hessian
kills the radial line and is given by the seven-dimensional
angular Hessian on the projection. The inverse image of each
displayed coordinate subspace under this projection has
codimension two. Consequently a general vector, even subject
to one specified ambient E8 root vanishing on it, cannot
annihilate any of these Hessians. This holds simultaneously
on all conjugate facets by finiteness. More generally a
linear constraint space is allowed if its projection is
contained in none of those coordinate subspaces.

In an inverse comparison this excludes a larger-growth
competitor whenever its leading equations require an actual
singular face point and the projected moving normal to lie
in the corresponding Hessian kernel with the genericity
just described. Indeed cancellation of the leading gradient
on the facet forces the character itself to vanish by the
nonzero radial height, and the other components force the
angular gradient to vanish. Taking the leading term of the
kernel equation then gives exactly that Hessian condition.
The argument does not treat a prescribed special normal
forced to have two zero vector components. Other faces and
equal-growth competitors require their own analysis.

## 1. Proof by polynomial division

Put \(B(X)=\prod_i(X-x_i)\), \(N=m+n-1\), and define the
monic Chebyshev polynomial \(T_N\), \(N>0\), by
\(T_N(t+t^{-1})=t^N+t^{-N}\). Divide
\[
                 T_N= BQ+R,\qquad \deg R<n.
\]
Then \(f_m=[X^{n-1}]R=[X^{-1}]T_N/B\), the latter expanded
at infinity. For instance, the generating function of \(T_N\)
including \(T_0=2\) is \(1+(1-z^2)/(1-Xz+z^2)\). Write
\(Y=z+z^{-1}\). The remainder of the reciprocal of
\(1-Xz+z^2\) modulo \(B\) is
\[
                    \frac{B(Y)-B(X)}{z B(Y)(Y-X)} .
\]
Its leading coefficient is \(1/(zB(Y))\), giving the claim.
These identities hold on the discriminant as well.

Use \(f_i,f_{ij}\) temporarily for derivatives of \(f_m\)
in the independent traces \(x_i\). Differentiating at
infinity gives
\[
 \begin{split}
 f_i&=Q(x_i),\qquad f_{ii}=2Q'(x_i),\\
 f_{ij}&=
 \begin{cases}
   (Q(x_i)-Q(x_j))/(x_i-x_j)&x_i\ne x_j,\\
   Q'(x_i)&x_i=x_j,\ i\ne j .
 \end{cases}
 \end{split}
\]
Indeed the polynomial part of \(T_N/(B(X)(X-x_i))\) is
\((Q(X)-Q(x_i))/(X-x_i)\). Let \(b_i=t_i-t_i^{-1}\).
The log Hessian has entries
\[
                  b_i b_j f_{ij}+\delta_{ij}x_i f_i .
\]
A trace \(u=\pm2\) is called pinned. All free traces
satisfy \(Q(u)=0\) by criticality. Distinct groups therefore
decouple. With multiplicity \(s\) the respective blocks are
\[
 \begin{array}{ll}
 \text{free }u:&Q'(u)\operatorname{diag}(b_i)
             (I_s+\mathbf1\mathbf1^t)\operatorname{diag}(b_i),\\
 \text{pinned }u:&u Q(u) I_s .
 \end{array}                                                     \tag{1}
\]
They have the asserted all-or-zero rank.

At a zero of the character, \(\deg R\le n-2\). Apply
\[
              \mathcal L=(X^2-4)\partial_X^2+X\partial_X-N^2.
\]
The chain rule gives \(\mathcal L T_N=0\), hence
\(\mathcal L R=-\mathcal L(BQ)\). At a free group of
multiplicity \(s\), the product \(BQ\) vanishes to order
at least \(s+1\), and at least \(s+2\) if the block is zero.
The operator loses at most two orders. At a pinned group
\(BQ\) vanishes to order at least \(s\), and at least
\(s+1\) if the block is zero. The operator now loses
at most **one** order. Thus at every group \(\mathcal L R\)
vanishes to order at least \(s\) except for a possible
loss of one at each invertible block.

If at most one block were invertible, \(\mathcal L R\)
would have at least \(n-1\) zeros counted with multiplicity.
Its degree is at most \(n-2\), so \(\mathcal L R=0\).
As each leading multiplier \(j^2-N^2\) for \(0\le j<n\)
is nonzero, \(R=0\). But \(T_N\) has only simple zeros
and none at the pins, immediately from its defining formula.
Thus \(B\mid T_N\) would force all letters free, while
\(Q(u)=0\) would make every such zero multiple. This
contradiction proves the theorem.

## 2. Independent proof from the generating series

Here no cosine determinant or second-order differential
equation is needed. Write \(d_i(z)=1-x_i z+z^2\),
\(H=\prod_i d_i(z)^{-1}=\sum h_j z^j,\ F=(1-z^2)H\).
All coefficients of negative index are zero. Put
\(g_i=\partial_i f_m,\ M_{ij}=\partial_i\partial_j f_m\)
in the trace variables. From \(\partial_i F=z F/d_i\)
we get
\[
         (x_i-x_j)M_{ij}=g_i-g_j\quad(i\ne j),
 \qquad
         M_{ii}=2M_{ij}\quad(x_i=x_j,\ i\ne j).
\]
These give the same block description, replacing \(Q(u)\)
by \(g_i\) and \(Q'(u)\) by \(M_{ii}/2\) in (1).

With \(N=m+n-1,\ S_0=\sum_i g_i,\ S_1=\sum_i x_i g_i\),
\[
                S_0=N h_{m-1},\qquad
                S_1=m f_m+2N h_{m-2}.                         \tag{2}
\]
Indeed \(\sum_i\partial_i F=z(z\partial_z+n)H\) by
log differentiation, and
\(\sum_i x_i\partial_i F=(1+z^2)\sum_i\partial_i F/z-nF\).
Also
\[
 2\partial_i f_{m-1}
   =(4-x_i^2)\partial_i h_{m-1}
               +x_i(g_i-h_{m-1})-2h_{m-2}.                    \tag{3}
\]
For this subtract consecutive terms two apart in
\(d_i(z)\partial_i H=zH\), using
\(g_i=\partial_i h_m-\partial_i h_{m-2}\).

Summing (3), using (2) at two consecutive indices and
\(\sum_j M_{ij}=N\partial_i h_{m-1}\), gives
\[
 m(m+2n-2)f_m
   = \sum_{i,j}(x_i^2-4)M_{ij}
       +(n-1)S_1+\left(\sum_i x_i\right)S_0 .
\]
At a singular zero the right side simplifies to
\[
  \sum_{\mathrm{free}\ u}
       s(s+1)(u^2-4)\frac{M_{ii}}2
       +\sum_{\mathrm{pinned}\ u}s(2s-1)u g_i =0,             \tag{4}
\]
where \(i\) represents the group and \(s\) is its size.
To check the pinned coefficient, each free row \(x_j\)
paired with a pinned column \(u\) contributes
\(-(x_j+u)g_i\) to the double sum. Opposite pins
give \(x_j+u=0\). These contributions cancel the
corresponding terms in the two final sums, leaving exactly
the stated coefficient. Each invertible block contributes
a nonzero number in (4). Thus there cannot be just one.

If every block were zero, all \(g_i\) would vanish even
at the pins. Equations (2) and \(f_m=0\) give
\(h_{m-1}=h_{m-2}=0\). In a free row all \(M_{ij}\)
now vanish, by the distinct-trace relation and the zero
block at its own trace. Therefore \(\partial_i h_{m-1}=0\)
on free rows. At pins its coefficient in (3) is zero.
Equation (3) gives \(\nabla f_{m-1}=0\).

Two consecutive vanishing trace gradients at indices \(k,k-1\)
with \(k\ge2\) force \(h_{k-1}=0\) by (2) at \(k\), and
\((k+2n-3)h_{k-3}=0\) by (2) at \(k-1\).
So \(f_{k-1}=0\). The recurrence from
\(d_i\partial_i F=zF\) now gives
\(\nabla f_{k-2}=0\). Descent contradicts
\(\nabla f_1=\mathbf1\). The case \(m=1\) has this same
contradiction directly. This proves the two-block bound again.

## 3. Controls and limitations

~~~sh
sage -python tools/check_e8_all_d7_zeros.py
~~~

The [checker](tools/check_e8_all_d7_zeros.py) builds \(f_m\)
from the vector generating series, independently divides
\(T_N\), compares trace derivatives and checks the recurrence
and trace equations as polynomial identities for
\(n=4,6,7,\ 1\le m\le8\). Direct log Hessians at the
[singular witnesses](E78_FULL_VOLUME.md) have the following
ranks. At \(D_7,\ m=6\) the traces are those of all twelfth
roots up to inversion.

| Type | Label | Rank |
|---|---:|---:|
| D7 | 2 | 7 |
| D7 | 4 | 6 |
| D7 | 6 | 7 |
| D6 | 1 | 6 |
| D6 | 4 | 6 |

In particular the D7 witness at label four has a **zero**
pinned block. Replacing the two-block bound by nonsingularity
would be false. The all-rank conclusions come from the two
proofs, independently of these finite tests.
