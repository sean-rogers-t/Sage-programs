# Fixed-ratio velocity at the cancellation threshold

We sharpen the [fixed-ratio bound](A_STRICT_CHANGE_VELOCITY.md)
to
\[
                            r>(p+1)/2 .
\]
Use the same moving family, coefficients and notation,
including \(D_*=p-1>0,\ k\ne0\). This is a project
deduction. It handles the case in which a pin denominator
pair and a quadratic correction can cancel even on
slots with different leading velocities.

Suppose \(r=(p+1)/2\).
Equations (2)–(3) of the fixed-ratio proof still hold.
Indeed the estimate with \(2d_{ij}<D_*\) in §1 there
is strict unless \(d_{ij}=0\). On a maximal pin
cluster, the order-zero logarithmic derivatives
\(\overline{V\log(B_{ij}/B^0_{ij})}\) are differences
of vertex potentials by the pair and triangle products.
For the triangles even agreement up to a constant sign
suffices. Their weighted divergence with the reference
pair residues vanishes, since \({\cal E}_i(F)\) is integral
and its scale factor \(\epsilon^{p-r}/u\) has negative
order \(1-r\). No nonpin term contributes at this order.
The strict sign of the internal pair residues forces all
potential differences zero. Thus in the equality case
of the estimate for \(\overline{\mathcal E}_i(F^2)-
2f_i\overline{\mathcal E}_i(F)\), subtracting the
reference gives the necessary strict gain. This argument
precedes all use of (3).

In particular the \(m_i\) are constant at each given
\(f_i\), and if \(\kappa_i=-(D\lambda)_i/\lambda_i\),
then \(m_i=a+2\kappa_i/S\).
For a given \(\kappa_i>0\) there are at most two possible
values of \(f_i\), by (3). For \(\kappa_i=0\) the same
conclusion holds unless \(\eta=\xi=0\). But both
constants cannot vanish by (3) on any nonsingleton pin.

## 1. Orders measured from one maximal pin cluster

Fix a nonsingleton maximal pin cluster \(C_0\) in a
limiting residue group \(I\) of the active slots and
a spectator \(h\) in another residue group. Here we
partition by limiting ratios, not by \(f_i\).
Use the [integral gauge proof](A_STRICT_CHANGE_GAUGE.md),
conjugating to \(B_{hi}=1\) on \(I\).
All internal entries in \(I\) are integral. Write
\(M=m_i\) on \(C_0\), since \(f_i\) there is constant.
We have \(2M+m_h\ne0\), as in §2 of the fixed-ratio
proof by the two opposite signs on \(C_0\).

For \(x\in I\setminus C_0\), set
\[
 d_x=\min(d_{vx},D_*/2),\quad
 R_x=\min_{v\in C_0}\nu B_{vx},\quad
 L_x=\min_{v\in C_0}\nu B_{xv},
\]
where \(d_{vx}\) is the same for every such \(v\).
On \(C_0\) set all three numbers to zero.
Then \(R_x+L_x=2d_x\). For the lower bound, all
triangles through \(x\) on two vertices of \(C_0\)
cost at least \(2d_x\) by their sum and product, and
entries within \(C_0\) between distinct slots are units.
For the upper bound use a pair \(v,x\) of order exactly
\(2d_x\). Only **one** \(v\) at most can have larger
pair order, since cancellation can occur only at
\(d_{vx}=D_*/2\), and the reference leading coefficients
against \(x\) are identical there while the \(\lambda_v\)
are distinct. Thus every \(v\) except possibly one
attains both minima.

We claim for distinct \(x,y\in I\setminus C_0\) that
\[
       \nu B_{xy}+R_x+L_y
                     \ge \min(D_*,d_x+d_y+d_{xy}).             \tag{1}
\]
If one vertex \(v\) realizes \(R_x,L_y\) together,
apply the triangle bound on \(v,x,y\). Here the three
pair orders give at least twice the right side on the
product, by the ultrametric rule in case \(d_{xy}>D_*/2\).
Thus a failure requires \(C_0=\{a,b\}\), after relabeling,
and complementary cancellations
\[
 d_x=d_y=D_*/2,\quad \nu B_{ax}>R_x,\quad
                   \nu B_{yb}>L_y,\quad
                 \nu B_{xy}<R_y-R_x .                       \tag{2}
\]
In particular \(L_x>0,\ R_y>0\). Neither direction of
the \(a,x\) pair or of the \(b,y\) pair can be a unit.
The spectator triangles force
\[
           m_x=m_y=N=-M-m_h,\qquad N\ne M
\]
by \(2M+m_h\ne0\).

## 2. Eliminating complementary cancellations

Assume (2) for some \(x,y\). Use the two numbers
\(H=2M+N,\ J=M+2N\).
Consider the terms \(V_{axl}=B_{ax} B_{xl} B_{la}\)
with \(l\ne a,x\). All cost at least \(D_*\).
For \(l\in I\) this follows since a triangle involving
an edge at the threshold must have another edge at or
above it. Here the comparison is by the \(d_{ij}\).
For \(l\notin I\), the active crossing or omitted-slot
estimate applies. We show that a term with nonzero
residue after division by \(u\) must have
\[
 \begin{split}
        &l\in I\setminus C_0,\qquad d_l=D_*/2,\quad
            \nu P_{bl}>D_*,\quad m_l=N,\\
        & \operatorname{res}(V_{axl}/u)
                   =\lambda_a\lambda_x\lambda_l J .         \tag{3}
 \end{split}
\]
Indeed for every other active spectator \(l\notin I\)
the same argument gives \(m_l=m_h\). To see this,
the spectator gauges differ on \(C_0\) by factors
of equal order, since internal entries are units.
Hence (2) persists: \(R_x,R_y\) shift just by the
respective column order changes relative to \(C_0\),
and \(\nu B_{xy}\) changes by their difference.
So the triangle sum at \(a,x,l\) is \(o(u)\), and
the product costs more than \(2D_*\) by (2), proving
the required vanishing. At \(l=o\) use the estimate
of the first velocity proof. At \(l=b\) use
\(\nu B_{ax}>R_x,\ R_x+L_x=D_*\).

For a remaining \(l\) with \(V_{axl}\) of order \(D_*\),
\(\nu B_{xl}+R_x+L_l<D_*\).
The right side of (1) on \(x,l\) is \(D_*\) by
\(d_x=D_*/2\) and the ultrametric rule. Thus \(x,l\)
likewise violate (1) and (2) holds with \(l\) replacing
\(y\). The reverse product \(V_{alx}\) costs strictly
more than \(D_*\), since \(R_l>R_x\) and
\(R_x+L_x=D_*\). This proves (3).
Conversely the original \(y\) has this same reverse
estimate, so if \(J\ne0\) its forward term survives.

If \(J=0\), all terms in (3) must vanish. But
the repeated derivative
\[
       \partial_a P_{ax}=(B_{xx}-B_{aa})P_{ax}
                            +\sum_{l\ne a,x} V_{axl}
\]
divided by \(u\) has residue \(-\lambda_a^2\lambda_x H\)
by the mixed jet, since the reference derivative costs
more than \(D_*\). This is nonzero since \(M\ne N\),
whereas \(P_{ax}=o(u)\). Thus \(J\ne0\).

Let \(S_0\) be the nonempty set of surviving \(l\)
in (3). Multiply the \(x,a\) entry of \(B[B,F]\)
by \(B_{ax}\) and divide by \(u\). Its derivative
expression has zero residue by \(p>r\) and the
canceled pair. The diagonal terms similarly vanish.
Using (3) gives
\[
                        \sum_{l\in S_0}\lambda_l(f_a-f_l)=0. \tag{4}
\]
For every such \(l\), put
\(z_l=\operatorname{res}\epsilon^{-r}\log(s_b/s_l)\).
By the threshold cancellation against \(b\),
\[
             -1/z_l^2=k\lambda_b\lambda_l,\qquad
    f_a-f_l=f_b-f_l=
       \left(r\overline{V\log\epsilon}-\frac{\bar V k}{2k}\right)z_l .
\]
Here \(\bar V\) is the induced derivation on residues,
and the second equation follows by differentiating
both the log difference and the cancellation relation.
No difference on the left is zero since \(m_l=N\ne M\).
Hence \(\lambda_l(f_a-f_l)^2\) is one common nonzero
number. At most two values of \(f_l\) are possible
since \(m_l=N\) is fixed. Each occurs at most once
by distinctness of the \(\lambda_l\). A single term
cannot sum to zero in (4), and two terms summing to
zero with the common square relation would have equal
\(\lambda_l\), also impossible. This proves (1).

## 3. The cycle bound and the derivative error

For \(x,y\in I\) set \(e_{xy}=\nu B_{xy}+R_x-R_y\).
Equation (1) gives
\[
 e_{xy}\ge\min(D_*-2d_y,\ d_x-d_y+d_{xy})
                      \ge\max(0,2d_x-2d_y).
\]
The last bound also holds for edges meeting \(C_0\),
directly from \(R,L\).

Therefore any closed walk through \(C_0\) meeting
\(d_x=D_*/2\) costs at least \(D_*\), by following
the return from \(x\) to \(C_0\). Walks crossing
residue groups already have this bound. With the
isolated slot present, if a walk also meets either
of the preceding crossing conditions, replace its
two-step passages through \(o\) by the radial identity
of §2 of the fixed-ratio proof. Every resulting walk
still contains the relevant active slots and the cost
bound follows.

Otherwise all active slots of the walk belong to the
single clique \(d_x<D_*/2\) about \(C_0\).
For a subpath \(o,i,\ldots,j,o\), the active path
from \(i\) to \(j\), \(i\ne j\), costs at least
\(\nu B_{ij}\). In fact every direct edge in this
clique is nonzero, and the triangle cost is at least
each pair cost there. Thus each two-step path costs
at least the direct edge order, by multiplying by
the reverse edge. Loops can be deleted. This proves
the bound by shortening paths, and the triangle
through \(o\) now suffices. For \(i=j\) use the
pair through \(o\).

All remaining comparisons in §§3–5 of the fixed-ratio
proof apply. More explicitly, complete the comparison
inside the clique by the low triangle sign proof and
chord splitting. Every closed walk meeting \(C_0\)
agrees with reference modulo order \(D_*\), so the
pin transport gives (4) there for every maximal pin.
For the derivative-error argument \(b_*=D_*/2\), so
\(D_*-3U>b'-2U\) for \(b'\le b_*,\,2U\le b'\).
The children used in that proof are contained in one
velocity class since all their pairs have
\(d_{ij}\le D_*/4<D_*/2\). Hence their sums still
vanish on the positive classes. The same variance
contradiction excludes equality.
