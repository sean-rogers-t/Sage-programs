# A strict bound for the first radial shift when the pin quadratic vanishes

Use the hypotheses of [the acyclicity proof](A_STRICT_DEFORM_BLOCK.md),
with \(k=0,\ \gamma=1<p,\ L_*=0\). Thus \(D_*=p-1\),
and there is a number \(0<\eta<D_*\) for which
\[
 \nu J\ge\eta,\qquad
 \nu(\epsilon^{3p}D^4g(0))\ge-\delta,\qquad D_*>\delta-4\eta .
 \tag{1}
\]
The mixed jets, matrix entries and oriented products have
the same meaning as there. In particular
\(u=\epsilon^p/g(0)\), \(m_i=b_i/\lambda_i\),
\(a_0=4\lambda^tD\lambda/(3S^2)<0\), \(b=a_0\lambda-2D\lambda/S\).
These are project deductions.

**Claim.** Put
\[
                 r_0=p-\tfrac12(D_*+\eta)
                        =\tfrac12(p+1-\eta)>1 .
\]
Every active difference of the original radial velocity
\(d=\dot{\log s}\) has order **strictly greater** than \(r_0\).
Consequently in each group of active letters with common limiting
residue after rescaling, every pair has contact above \(r_0\).
The same strict order bound holds for any valuation-preserving
log velocity obtained by a derivation with integral logarithmic
derivative of \(\epsilon\) which fixes the ratio of \(o\) to
one active letter.

The proof uses the case of equality in the crossing estimate.
It does not assume that the leading coefficient of \(J\) has
rank one.

## 1. Moving the moment to the first radial difference

Suppose the first active radial difference occurs at order
\(r\le r_0\). Thus \(r\ge1\) by the
[first velocity proof](A_STRICT_SECOND_LARGE.md).
Subtract a common active value and write
\(d_i=\epsilon^r(f_i+o(1))\) on active slots.
Put \(L=\sum_{i\ne o}\lambda_i f_i\).
Then \(f_i\) is constant on every maximal pin cluster and
\(\sum_i b_i f_i=a_0 L\).
Since \(p-r\ge(D_*+\eta)/2>\eta\), the radial identities
\[
 Jd=\epsilon^p(\dot{\ }-A)G,\qquad
 T[d,\cdot,\cdot]=\epsilon^p(\dot{\ }-A-p)J
\]
give \(J_{io}=O(\epsilon^{r+\eta})\) and, for active
\(i,j\), including \(i=j\),
\[
       T_{ijo}/\epsilon^r\ \longrightarrow\
         -L\lambda_i\lambda_j(m_i+m_j+a_0)/\Delta,
         \qquad T_{ioo}=o(\epsilon^r).
\]
Using \(G_o=O(\epsilon)\), the pair and triangle identities
of the first velocity proof now give
\[
 \nu P_{oi}\ge D_*+r+\eta,\quad
 Q_{ij}:=\operatorname{res}\frac{V_{oij}}{u\epsilon^r},
 \qquad Q_{ij}+Q_{ji}=-L\lambda_i\lambda_j(m_i+m_j+a_0)/\Delta
 \quad(i\ne j).
 \tag{2}
\]
In fact the quadratic term \(u^2G_oG_i\) of the pair costs
at least \(2D_*+1=D_*+p\), and the denominator pair
costs more than \(2p\). In the triangle sum the extra
terms beyond \(uT_{ijo}\) are \(o(u\epsilon^r)\) by
the same inequalities. Both orientations are bounded
after the indicated division and at most one is nonzero in
residue, by their product. In particular if \(L=0\) then
both orientations are \(o(u\epsilon^r)\).

Suppose \(L\ne0\). In the graph with arrows \(Q_{ij}\ne0\),
row sums of \(Q\) are zero by the repeated derivative
\(\partial_o P_{oi}\) as before, using \(T_{ioo}=o(\epsilon^r)\).
All terms beyond \(-u T_{ioo}\) in this derivative are
\(o(u\epsilon^r)\) by the bounds on \(J_{io},J_{oo}\)
and \(G_o\). For \(J_{oo}\) use the same radial identity.

In the [incoming moment](A_STRICT_ROUTE_MOMENT.md)
calculation, divide the \(o,j\) radial equation after
multiplying by \(B_{jo}\) by \(u\epsilon^{2r}\).
The right side has order at least \(p+D_*+r+\eta\)
before division. The same is true of the diagonal term
by \(B_{oo}=O(\epsilon^p)\). Hence
\[
            \sum_{i\ne j,o} Q_{ij}(f_i-f_j)=0 .
\]
The identical proof there with \(L,f\) in place of
\(L_*,z\) forces a directed cycle: otherwise the last
two vertices would both be sinks with
\(m_i+a_0/2=-3a_0/2\), yet (2) requires an edge between
them. The graph is acyclic by §§2–3 of
[the block proof](A_STRICT_DEFORM_BLOCK.md), with \(p\)
there as the order of an arrow product replaced by
\(D_*+r\). Indeed the gain \(\eta\) in (2) excludes
triangles, a four-cycle would have active cost at most
\(-4\eta\) contrary to (1) and (8) there, and a longer
minimal cycle cannot have all its chord sums zero.
This contradiction proves \(L=0\).

## 2. Anchoring at each active slot

Let \(h\) be any active slot. Define
\(I_h=\{i\ne o:f_i\ne f_h\}\), nonempty by hypothesis.
For any pair of active slots with different \(f\)
the pin order is at most \(r\). Thus its reference
pair product has order at least \(2(p-r)\ge D_*+\eta\),
and so does the actual product by (1).
For \(i,j\in I_h\), \(i\ne j\), put
\[
                H^h_{ij}=\operatorname{res}(V_{hij}/u).
\]
The triangle sum and product give integral orientations
after division, with
\[
 H^h_{ij} H^h_{ji}=0,\qquad
 H^h_{ij}+H^h_{ji}
               =\lambda_h\lambda_i\lambda_j(m_h+m_i+m_j).
 \tag{3}
\]
The same graph argument with anchor \(h\) and
arrow product order \(D_*\) proves acyclicity on \(I_h\).
Here the chord weights are \(m_i+m_h/2\).

Choose a source \(i\) in this graph. Thus
\(V_{ihl}=V_{hli}=o(u)\) for \(l\in I_h\setminus\{i\}\).
On every other active slot \(l\ne h\),
\(V_{ihl}=O(u)\) by the two crossing pairs \(ih,il\).
Multiply the \(h,i\) entry of \(B[B,d]\) by \(B_{ih}\)
and divide by \(u\epsilon^r\). Its derivative expression
has zero residue since \(\nu P_{ih}\ge D_*+\eta\)
and \(p>r\). The diagonal terms also give zero.
The contribution through \(o\) vanishes by §1 and
\(L=0\). All remaining terms have velocity difference
\(f_i-f_h\ne0\), so
\[
                 \sum_{l\ne i,h,o}
                        \operatorname{res}(V_{ihl}/u)=0.
\]
But in the pin displacement variables
\[
 \partial_i P_{ih}=(B_{hh}-B_{ii})P_{ih}+\sum_{l\ne i,h}V_{ihl}.
\]
Thus this derivative is \(o(u)\). Directly from the
mixed jet,
\(\partial_iP_{ih}/u\to-\lambda_i^2\lambda_h(2m_i+m_h)\),
since the reference derivative costs more than \(D_*\).
We conclude \(m_i=-m_h/2\).

Since \(h\) was arbitrary, the finite set of values
\(\{m_i\}\) is closed under multiplication by \(-1/2\).
Thus every value is zero. This contradicts
\(\lambda\cdot b>0\) as in §1 of the block proof.
This proves the claimed radial bound. If active slots
have the same limiting residue, the order of their log
difference equals that of its radial derivative whenever
the difference is nonzero, giving the contact assertion.

For a derivation \(V\) fixing the specified ratio, subtract
a common value from \(V\log s\) to make the \(o\) entry zero.
One can apply §2 directly if some first active difference
has order at most \(r_0\), including order zero. Use
\[
  B[B,\operatorname{diag}(V\log s)]
          =\epsilon^p(VB-p(V\log\epsilon)B).
\]
The \(o\) term of the commutator now uses a velocity
difference \(O(\epsilon^r)\), so its triangle estimate
\(o(u)\) suffices. This proves the fixed-ratio version too.

## 3. No two-step path inside a residue group

Fix any active \(h\) outside an active residue group
\(I\). In (3) restrict the same anchored graph to \(I\).
The crossing pair estimates hold since \(h\) is exterior.
For \(i,j\in I\) distinct let \(d_{ij}=p-\nu\log(s_i/s_j)\).
Then \(0\le2d_{ij}<D_*+\eta\), so that
\(\nu P_{ij}=2d_{ij}\), by the strict contact conclusion
and the pair identity. A path \(i\to j\to l\) in \(I\)
would imply
\[
        V_{ijl}=\frac{V_{hij}V_{hjl}}{P_{hj}V_{hil}} P_{il} .
\]
If any dividing entry is zero use the reverse formula
\(V_{ilj}=P_{hj}V_{hil}P_{ij}P_{jl}/(V_{hij}V_{hjl})\).
In fact in the present setting the internal pair products
are nonzero and the two arrows imply that \(P_{hj}\)
and \(V_{hil}\) are nonzero. Thus
\(\nu V_{ijl}\le2d_{il}-\eta<D_*\).
But \(\nu(V_{ijl}V_{ilj})=2(d_{ij}+d_{jl}+d_{il})\)
and the sum has order at least \(D_*\).
Since \(d_{ij}+d_{jl}\ge d_{il}\), this is impossible.

In particular all nonzero arrows incident to \(i\)
in this group have the same direction. With
\(\Lambda_I=\sum_{l\in I}\lambda_l\), their sum divided
by \(\lambda_h\lambda_i\) is
\[
            (m_i+m_h+a_0)\Lambda_I-\lambda_i(2m_i+m_h).
\]
Indeed \(\sum_{l\in I}\lambda_l m_l=a_0\Lambda_I\)
by the pin Laplacian formula. This last assertion uses
only that \(I\) is a union of maximal pin clusters.

The same coherence holds for the contribution of any third
group \(K\) through a fixed directed pair \(i,h\) in distinct
groups \(I,J\). Indeed for \(l,k\) distinct in \(K\)
\[
               V_{ihl} V_{ikh} P_{kl}= P_{ih} V_{ikl} V_{hlk}.
\]
The right side has order at least \(3D_*+\eta\), whereas
two nonzero indicated orientations after division by \(u\)
would give order \(2D_*+2d_{kl}<3D_*+\eta\) on the left.
Thus each group contributes coherently in the repeated
derivative formula. If \(E\) denotes the set of contributing
groups for \(V_{ih\,\cdot}\), that formula says
\[
 \begin{split}
 -\lambda_i(2m_i+m_h)
    &= (m_i+m_h+a_0)\sum_{K\in E}\Lambda_K\\
    &\quad -\mathbf1_{I\in E}\lambda_i(2m_i+m_h)
           -\mathbf1_{J\in E}\lambda_h(2m_h+m_i).
 \end{split}                                                    \tag{4}
\]
A group with no contributing arrow in either orientation
may equally be included or omitted, since its correction
is zero by (3).

## 4. A second bound, by cancellation of the derivative error

In both applications of (1) one can sharpen the two velocity
bounds to
\[
                              r\ge(2p+1)/3 .                   \tag{5}
\]
Here \(r\) is the first order of a difference of active
velocities, for either the original radial or the fixed-ratio
derivation. The proof allows \(\nu J>\eta\).
Only \(r_0<(2p+1)/3\) needs consideration.

Suppose \(r_0<r<(2p+1)/3\), and use
\[
                   t=p-r>D_*/3,\qquad
                   e=r-1=D_*-t<2t .
\]
The radial proof of §1 still gives \(L=0\) and
\(V_{oij}=o(u\epsilon^r)\). Indeed in (2) replace the
gain \(\eta\) by \(\eta'=\min(\eta,t)>0\). Both the
moment estimate and the pair bound are unchanged with this
replacement. For the four-cycle argument we still have
\(D_*+4\eta'>\delta\). To see this when \(t<\eta\), in the
augmented comparison \(D_*\ge1-\delta\) and
\(D_*>\eta\ge 2\delta-1\), so \(2D_*\ge\delta\).
In the tangent comparison \(2\delta<1\), which gives the
same bound. A radial pin eigenvector case in the augmented
comparison with \(a=\alpha\) has \(2\delta<1\) as well.
When \(\eta\) is chosen smaller, only these lower bounds
on \(D_*\) are needed in addition to (1).

For either derivation write \(F=\operatorname{diag} F_i\)
for the corresponding log velocity divided by \(\epsilon^r\)
after subtracting a common active series, on the active slots.
Write \(f_i=\bar F_i\), translated to
\(\sum_i\lambda_i^2 f_i=0\), and
\(\sigma^2=\sum_i f_i^2\lambda_i^2/S>0\).
Extend \(F\) by zero at \(o\) when taking weighted
derivatives. We claim
\[
       (f_i^2+\sigma^2)(D\lambda)_i
                     =(\zeta-2 f_i\xi)\lambda_i               \tag{6}
\]
with constants \(\zeta,\xi\), as in
[the fixed-ratio argument](A_STRICT_ROUTE_SHIFT.md).
We justify the extension beyond \((p+1)/2\).

Let \(V\) denote the derivation, with
\(\ell=V\log\epsilon\) integral. Work first in the active
block and use \(\mathcal B\) for that block
of \(B\). Define
\[
 {\cal R}=\mathcal B[\mathcal B,F],\qquad
 {\cal E}_i(F)=u^{-1}
       [\,\operatorname{diag}(\mathcal B{\cal R}
                      -\mathcal B^0{\cal R}^0)\,]_i .
\]
The reference term is built from \(B^0\) in the same
way. First,
\[
     {\cal R}_{ij}=\epsilon^t(VB_{ij}-p\ell B_{ij})
                     +\epsilon^{-r}(d_o-d_j)B_{io}B_{oj}
\]
where \(d\) now denotes the actual log velocity for \(V\).
Whenever the last term is multiplied by the reverse entry,
it is \(o(u)\) by the improved radial estimate or by
\(d_o-d_j=O(\epsilon^r)\) in the fixed-ratio case.
This includes \(i=j\), using the pair through \(o\).
The same holds for the reference. Also the diagonal
expressions for \({\cal E}_i(F)\) and \({\cal E}_i(F^2)\)
differ from the full matrix formulas only by \(o(1)\),
because all extra terms use a pair or triangle through \(o\).
Thus they are integral and satisfy (2) of the
[weighted error calculation](A_STRICT_CHANGE_VELOCITY.md).

We need a comparison on active near pairs. As in §3 write
\(d_{ij}\) for \(p\) minus the pin order (pin order zero
for distinct limiting residues). Pairs with \(2d_{ij}<D_*\)
agree with the reference modulo order \(D_*\).
So do oriented triangles with all three pairs in this
range. The argument of §3 of the weighted error calculation
uses only the pair comparison, the triangle sums, the
repeated derivative comparison, and the real shortest
interval argument. These are valid also for \(k=0\):
every triangle not wholly in this range has two pairs
of order at least \(D_*\) and sum of the orientations
of order at least \(D_*\), hence each orientation has
this bound. Internal triangles have reference cost
\(s=\sum d_{ij}\ge\max 2d_{ij}\). For \(s<D_*\)
the actual orientations agree with their references
or their negatives modulo \(D_*\) by the product
and sum, and a shortest edge with a reversal cannot
have the required repeated derivative since all its
reversed third vertices are exterior to its interval.

For \(2d_{ij}\le e\), put
\(c_{ij}=V\log(B_{ij}/B^0_{ij})\), an integral
logarithmic derivative. We claim
\[
                         2d_{ij}+\nu c_{ij}\ge e .
                         \tag{7}
\]
Indeed the integrality of \({\cal E}_i(F)\), after removing
the factor \(\epsilon^t/u\) of order \(-e\), gives
\[
                   \nu\sum_{2d_{ij}\le e}P^0_{ij}c_{ji}\ge e.
\]
The pair replacement and the diagonal cost at least
\(D_*>e\). Suppose the smallest summand order over all
slots is \(e'<e\). Take the largest \(U=d_{ij}\)
at which it is attained, so \(2U\le e'<e<2t\).
On the clique of this pair given by \(d_{ab}\le U\),
the coefficients of \(c_{ab}\) at order \(e'-2U\)
are differences of potentials. Indeed the pair comparison
gives antisymmetry to this precision, and the triangle
comparison gives the cocycle equation since
\(D_*-3U>e'-2U\). Logarithmic differentiation preserves
each error bound. The potentials are constant on the
children given by \(d_{ab}<U\), singletons if \(U=0\).
Sum the order-\(e'\) equation over each child. Edges
internal to a child cancel by antisymmetry to this order,
and those outside the clique do not contribute by
maximality of \(U\). Between children the leading
coefficients of \(P^0_{ij}\) are strictly negative.
Thus the potentials have zero weighted divergence with
one strict sign of weights, so all agree. This contradicts
attainment at \(U\), proving (7).

Finally the difference
\({\cal E}_i(F^2)-2F_i{\cal E}_i(F)\)
has zero residue. The formula (3) of the
[weighted calculation](A_STRICT_DEFORM_PIN.md)
gives, apart from already negligible terms, the
numerator summands
\[
         (F_j-F_i)(B_{ij}{\cal R}_{ji}
                         -{\cal R}_{ij}B_{ji})
\]
minus their references. For \(2d_{ij}>e\) the pair
cost alone exceeds \(e\), which suffices after the
factor of order \(t-D_*=-e\). For \(2d_{ij}\le e\)
subtract the reference and use (7), with
\(\nu(F_i-F_j)\ge t-d_{ij}>0\) since \(d_{ij}<t\).
Thus the strict gain holds in all cases. Substitution
of the two weighted residues proves (6).

It remains to use the
[complete cluster cancellation](A_STRICT_ROUTE_SHIFT.md),
§3. Here are the precise inputs to that calculation.
Each maximal pin cluster is contained in a class of common
\(f_i\). Equation (6) gives \(D\lambda=-\kappa\lambda\)
and \(m_i\) constant on each such class. On each
nonsingleton cluster \(\kappa>0\) and the coefficient
sum is zero. All singletons, if present, have one
common velocity, different from that of every
nonsingleton cluster. In fact \(\kappa=0\) there and
(6) then forces \(\xi\ne0\). For \(i,j\) in different
residue groups the identities (7) of the cited cancellation
hold: the repeated derivative gives the first and the
commutator gives the second. The radial version uses
\(V_{oij}=o(u\epsilon^r)\) as above, while for the
fixed-ratio version \(o(u)\) suffices. We need no exact
leading Hessian for these identities, since the cross
pair has order strictly above \(D_*\). The graph
used in that proof is acyclic by §2, and no path of
length two has both endpoints in the same maximal
pin cluster, even allowing the middle vertex in
another residue group. This follows from the same
identity as in §3, or from
\[
  V_{hij} V_{hjl}P_{il}=P_{hj} V_{hil} V_{ijl}
\]
with \(P_{il}\) a unit and \(V_{ijl}\) integral.
These are all the inputs of the cancellation proof,
which concludes that \(f_i\) is constant on all active
slots, a contradiction. This proves (5).
