# Audit of the isolated-letter moments and a stronger radial statement

These are local checks and deductions under the hypotheses of
[the two radial moments](A_STRICT_SECOND_MOMENTS.md).
Use its symbols \(k,a,b,u,d,\Delta,D,\lambda,m\) and set
\(D_*=p-\gamma>0\). Active slots are those other than
\(o\), the unique slot with \(\lambda_o=0\).
All vector products in the formulas below, except explicit
pairings and matrix products, are coordinatewise.

## 1. Signs and the missing diagonal

For \(t\le\min(\gamma,1)\), choose an active translation
so that \(d_i=\epsilon^t F_i\) for active \(i\), where
\(f_i=\bar F_i\) has mean zero for the masses \(\lambda_i^2\).
Assume \(F\) integral there, and extend the diagonal weight by
zero at \(o\), **without** changing the actual velocity there.
Then \(d_o\to\Delta\ne0\). Set
\[
    \sigma^2=\sum_i \lambda_i^2 f_i^2/S,\qquad
      S=\sum_i\lambda_i^2,\qquad L=\sum_i\lambda_i f_i .
\]
Constancy on each maximal pin cluster gives
\(b\cdot f=aL\) since each column sum of \(D\) on that
cluster vanishes.

The contractions
\(Jd=\epsilon^p(\dot{\ }-A)G\) and
\(T[d,\cdot,\cdot]=\epsilon^p(\dot{\ }-A-p)J\)
give
\[
     J_{io}/\epsilon^t\to-kL\lambda_i/\Delta,\qquad
     T_{ijo}/\epsilon^t\to
          -L\lambda_i\lambda_j(m_i+m_j+a)/\Delta .
\]
For \(i=j\) the same formula holds. With two or more
\(o\)'s the limits are zero. These statements use
\(t<p\) and the order-zero jets only. In the mixed
products (3) of [the velocity calculation](A_STRICT_SECOND_LARGE.md),
\(uG_o=o(\epsilon^t)\), so
\[
\begin{split}
     P_{oi}/(u\epsilon^t)&\longrightarrow kL\lambda_i/\Delta,\\
     Q_{ij}&=\operatorname{res}(V_{oij}/(u\epsilon^t)),\\
     Q_{ij}+Q_{ji}&=-L\lambda_i\lambda_j(m_i+m_j+a)/\Delta
                                                  \quad(i\ne j).
\end{split}                                                     \tag{1}
\]
The opposite products give integrality of both orientations.
With \(kL\ne0\) the diagonal term
\(Q_{ii}=\operatorname{res}(P_{oi} B_{ii}/(u\epsilon^t))\)
may survive.

The two contractions of \(Q\) follow independently
from the following formulas, with \(j\) ranging over
the active set:
\[
\begin{split}
 \sum_j V_{oij}
       &=\partial_o P_{oi}+B_{oo}P_{oi},\\
 \sum_j(d_i-d_j)V_{oji}
       &=\epsilon^p(\dot B_{oi}-pB_{oi}) B_{io}
                       -(d_i-d_o)B_{oo}P_{oi}.
\end{split}
\]
For the first use
\(\partial_o B_{ij}=(B^2)_{io}\delta_{oj}-B_{io}B_{oj}\)
in the pin displacement. Direct differentiation of the
mixed pair formula gives \(\partial_o P_{oi}=o(u\epsilon^t)\),
since the only undivided third term after normalizing by \(u\)
is \(-T_{ioo}\), and the remaining terms use \(uG_o\),
\(uJ_{oo}\), or \(uG_o J_{oi}\), all \(o(\epsilon^t)\).
The reference term has order above \(2p\). The second
displayed contraction is the \(o,i\) commutator identity
times the reverse entry, before any gauge. Its differentiated
term costs at least \(p+D_*+t>D_*+2t\). In both formulas
\(B_{oo}=O(\epsilon^p)+O(u\epsilon)=o(\epsilon^t)\),
including when \(t=1<\gamma\).
Thus \(Q\mathbf1=0\) and \(Q^t f=f(Q^t\mathbf1)\).

## 2. The skew reduction rederived

On the active block \(M\) one has exactly
\[
 (M[M,F])_{ji}
      =\epsilon^{p-t}(\dot B_{ji}-p B_{ji})
                   +\epsilon^{-t}(d_o-d_i)B_{jo}B_{oi}.
\]
Multiply by \(B_{ij}\), subtract the reference, divide by
\(u\), and take residues to get \(E=E^\circ+\Delta Q\).
Here \(E^\circ\) is the contribution from the first term.
Its skewness follows by adding the two orientations, since
\((\dot{\ }-2p)(P_{ij}-P^0_{ij})=O(u)\).
The same proof on squared diagonal entries gives zero
diagonal. The factor \(\epsilon^{p-t}/u\) has order
\(\gamma-t\ge0\), so \(E^\circ\) is integral before
reduction, supported after reduction inside maximal pin
clusters, and zero for \(t<\gamma\).

The weighted trace-gradient calculations through degree
three give
\[
\begin{split}
 \mathcal E^{[1]}&=2 f D\lambda+2\xi\lambda,\\
 \mathcal E^{[2]}&=2(f^2-\sigma^2)D\lambda+2\eta\lambda .
\end{split}
\]
All terms through \(o\) are negligible for the two bounded
weights, by (1) and \(t>0\). On the active block we get
\[
 \mathcal E^{[1]}=E\mathbf1,\qquad
 \mathcal E^{[2]}_i=\sum_j
         \big((f_i+f_j)E_{ij}+(f_i-f_j)E_{ji}\big).
\]
These formulas use the diagonal of the three terms of the
squared weight identity, without any skew assumption on \(E\).
In particular the part from \(E^\circ\) in the second
formula is \(2E^\circ f\). The part from \(\Delta Q\)
is \(\Delta Q f\), by the two contractions just proved,
and equals
\[
   \Delta\sum_j(f_j-f_i)(Q_{ij}+Q_{ji})
      =-L^2\lambda_i(m_i+2a)
\]
on slot \(i\) by (1). We obtain the useful equivalent
form
\[
\begin{split}
 E^\circ\mathbf1 &=2fD\lambda+2\xi\lambda,\\
 E^\circ f &=(f^2-\sigma^2-L^2/S)D\lambda
                           +(\eta+3aL^2/2)\lambda .            \tag{2}
\end{split}
\]
In particular the sign of the correction to the squared
mass is negative. Subtract \(f E^\circ\mathbf1\)
from the second formula. The left side is zero since
\(f\) is constant within each maximal cluster. If
\(L\ne0\), some maximal cluster has nonzero sum of
\(\lambda_i\). Summing each formula on this cluster
forces \(\xi=\eta+3aL^2/2=0\), which makes
\((f^2+\sigma^2+L^2/S)D\lambda=0\) impossible.

If \(L=0,\ t<\min(1,\gamma)\) both errors vanish.
The two-weight variance calculation forces constant
active velocity at this order, contradicting the
choice of a first difference. For \(t=\min(1,\gamma)\)
the scalar radial identity with \(L=0\) gives
\[
        (\gamma-A)\Gamma\mathbf1_{\gamma\le1}
                        =\Delta Y_o\mathbf1_{\gamma\ge1}.
\]
The hypotheses \(A>1,\ \Delta Y_o\Gamma\ne0\)
are essential here. This proves exactly the stated tie.

## 3. Optional strengthening to the first radial difference below \(p\)

After the tie, take \(t\) to be **any** positive order
below \(p\) at which the active differences of the
original radial velocity are \(O(\epsilon^t)\). Then
\[
        \sum_{i\ne o}\lambda_i f_i=0
\]
still holds. The conclusion concerns the order-\(t\)
coefficient when all earlier active coefficients are
common. It is not a statement about arbitrary later
coefficients after a nonconstant one.

Here is why (2) still applies. Now \(D_*=p-1\),
so \(uG_o=O(\epsilon^p)=o(\epsilon^t)\).
All calculations of §1 remain valid, with
\(B_{oo}=O(\epsilon^p)\). For \(t>1\) the possible
loss is the factor of order \(1-t\) in \(E^\circ\).
Nevertheless \(E\) is integral before reduction. Indeed
each of its active entries expands into a bounded
weighted sum of differences of loop-pair and triangle
products divided by \(u\). Each such discrepancy is
\(O(u)\) by the sign comparison in §1 of
[the velocity moments](A_STRICT_CHANGE_MEANS.md).
This comparison depends on the mixed jets and the
repeated derivative, independently of the choice of
velocity. Therefore \(E^\circ\) is also integral, and
skew as before because \(p-t>0\).

In the notation \(d_{ij}=p-\max(0,\nu(s_i/s_j-1))\),
\(E^\circ\) is now supported at \(2d_{ij}\le t-1<D_*\).
Its entries between two distinct maximal pin clusters
are constant as one varies either slot inside its
cluster. For explicitness, put \(e=t-1>0\) and
\(c_{ij}=\dot{\log}(B_{ij}/B^0_{ij})\) on these pairs.
Integrality gives
\[
   E^\circ_{ij}=\operatorname{res}
           (\epsilon^{p-t}P^0_{ij}c_{ji}/u),
                \qquad \nu c_{ji}\ge e-2d_{ij}.
\]
For \(i,i'\) in the same maximal cluster and \(j\)
in another, compare the triangle on \(i,i',j\) with
reference. Its reference order is \(2d_{ij}\);
the relative discrepancy is \(O(\epsilon^{D_*-2d_{ij}})\).
Differentiating logarithmically and using the corresponding
pair discrepancy gives
\[
    c_{ji}-c_{ji'}=O(\epsilon^{D_*-2d_{ij}})+O(\epsilon^e),
\]
where the second error is the internal edge.
Both orders exceed \(e-2d_{ij}\) since \(d_{ij}>0\).
The reference pairs have equal leading coefficients,
proving the assertion.

Consequently \(E^\circ f-f_C E^\circ\mathbf1\)
is constant within each maximal cluster \(C\), where
\(f_C\) is its velocity. If \(L\ne0\), skewness in (2)
against \(\mathbf1,f\) gives
\[
                 \xi L=(\eta+3a L^2/2)L=0,
\]
since every power of \(f\) pairs trivially with \(D\lambda\).
Thus \(-(f_C^2+\sigma^2+L^2/S)D\lambda\) is constant
on \(C\). Its sum is zero there, so every \(D\lambda\)
entry vanishes, a contradiction. This proves the
strengthening. It does not use the closure argument.

## 4. Check of the closure after the tie

In [the three-derivative exclusion](A_STRICT_SECOND_CLOSE.md)
the fixed-ratio angular derivative requires a moving
\(Y_o\). For \(\partial Y_o\ne0\) the mixed identity
\(A\partial g=\dot G\cdot\partial\log s-
\partial G\cdot d\) uses the symmetry of the Hessian
and the derivative of the scalar normalization.
Taking its order-one term and using
\((1-A)\partial\Gamma=\Delta\partial Y_o\) gives
\(Y_o v_*=\partial\Gamma\ne0\). Hence the radial
correction factor in this derivative is a unit.
Constancy of active angular velocities in residue follows
from the unscaled weighted proof with the order gain
\(p-D_*=1\). In particular if all active differences
of the corrected velocity are \(O(\epsilon^p)\),
the vanishing pin quadratic contradicts the
differentiated gradient immediately. With nonzero
quadratic it is exactly the hypothesis in §4 of
[the final pin transfer](A_STRICT_SECOND_FINAL_PIN.md),
after the [singleton argument](A_STRICT_SECOND_SINGLETON.md).
The conclusion there uses the \(n\ge7\) hypothesis.

I checked the \(k=0,\ r<p\) alternative separately using
the weak cliques \(2d_{ij}\le D_*\) of the closure note.
This equality is permitted since the pair error in this
case is \(o(u)\). In particular a pair internal to a weak
clique has cost exactly \(2d_{ij}\), throughout.
The two moments of the strict cliques add on any such
union. For \(l,l'\) in the same weak clique the identity
\[
          V_{ihl}V_{il'h}P_{ll'}=P_{ih}V_{hll'}V_{il'l}
\]
compares orders \(2D_*+2d_{ll'}\) and strictly above
that order if opposite directions survive. One triangle
on the right crosses weak cliques and the other costs
at least \(2d_{ll'}\), including when this equals \(D_*\).
This verifies coherence even when one of \(i,h\)
is in the weak clique of the third slots. Thus the two
crossing sums leave precisely the two omitted vector terms
of (4) in the closure note.

The [small-group proof](A_STRICT_DEFORM_SINK.md),
§3, now applies unchanged. In the subcase with at least
one nonzero \(t_i=m_i+m_h/2\), a zero \(t\) would put
all nonzero vertices on one side, at most two with
opposite values, excluded by their weighted \(t\) sum.
Otherwise each side has at most two slots. The disagreement
sinks have zero coefficient sum if the exterior velocity
is absent or only two velocities occur. The remaining
three-velocity case requires the \(2+1+1\) partition
unless all clusters are singletons, which would give a
complete graph. In \(2+1+1\), the opposite paired
coefficients and the two moments force equal singleton
velocities. Thus disagreement implies all \(t_i=0\)
on this weak clique. Reversal forces all \(m_i\)
on both weak cliques to vanish. This contradicts
\(\lambda\cdot b=-2\lambda^tD\lambda/(3S)>0\)
by comparison with the clique containing a nonzero \(m_i\).

This verifies the new \(k=0\) passage without any use
of the prior fourth-derivative and six-letter cycle
arguments. For \(k\ne0\), an equality-threshold pair
may cancel, so this passage does not replace the
strict-clique proof in that case.

The [matrix tests](tools/check_a_strict_deform_moments.py)
check the entry orientations, the diagonal contribution,
the skew contraction and the signs of both corrections
in (2) by exact arithmetic.
