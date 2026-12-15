# Eliminating singleton pins in the strict type A comparison

The hypotheses are those of the
[velocity moments](A_STRICT_CHANGE_MEANS.md), with nonzero pin
quadratic \(k\). We use \(a\) for the constant term in
\(m_i=b_i/\lambda_i=a-2(D\lambda)_i/(S\lambda_i)\), and
\(\eta,\xi\) for the constants in the two skew identities there.
Thus \(a\) in this note is the number called \(a_0\) in the
[first active velocity calculation](A_STRICT_SECOND_LARGE.md).
These are project deductions.

**Theorem.** For any valuation-preserving derivation as there,
fixing the ratio between the isolated letter and one active
letter, all active log velocity differences are
\(O(\epsilon^p)\). In particular the surviving \(k\ne0\)
case is excluded by §4 of the
[pin transfer](A_STRICT_SECOND_FINAL_PIN.md).

Assume the contrary. Thus \(r<p\), the velocity residues are
nonconstant, and the moment conclusions apply. The following
three partitions of the active slots are nested, from finest
to coarsest.

* The maximal pin clusters are given by \(d_{ij}=0\),
  with \(d_{ij}=p-\max(0,\nu(s_i/s_j-1))\).
  We include singleton clusters, which we call singletons.
* The cliques are given by \(2d_{ij}<D_*=p-1\).
  Each has zero coefficient sum and zero velocity-weighted
  coefficient sum.
* The groups are given by equal limiting residues of active
  letters after common rescaling. There are at least two groups
  by the exposed-face argument in the pin transfer.

## 1. Comparing triangles from an exterior letter

For \(i,x\) in distinct maximal pin clusters in one group and
\(h\) in another group, write \(W_{hix}=\operatorname{res}(V_{hix}/u)\),
where \(u=\epsilon^p/g(0)\) has order \(D_*\). By the
pair and triangle formulas of the first active velocity calculation,
\[
 \begin{split}
  P_{ih}/u&\longrightarrow-k\lambda_i\lambda_h,\qquad
  P_{xh}/u\longrightarrow-k\lambda_x\lambda_h,\\
  W_{hix}+W_{hxi}&=\lambda_h\lambda_i\lambda_x(m_h+m_i+m_x),
                  \qquad W_{hix}W_{hxi}=0 .
 \end{split}                                                     \tag{1}
\]
Indeed \(P_{ix}=o(1)\), so the product of the two
orientations has order strictly greater than \(2D_*\).
The sum has order at least \(D_*\), proving integrality after
division and (1). A nonzero \(W_{hix}\) will be an arrow
\(i\to x\) seen from \(h\). In a diagonal gauge with \(B_{hi}=1\)
for all \(i\) of the group, an arrow says precisely that
\(B_{ix}\) is a unit, since \(V_{hix}=B_{ix}P_{xh}\).

There is **no path of two arrows on three distinct pin
clusters in a single clique**. Indeed if \(i\to x\to j\)
were such a path, the cost of \(V_{ixj}\) would be at
most \(2d_{ij}<D_*\), since the reverse entry to \(B_{ji}\)
is integral. The reverse triangle costs at least
\(2d_{ix}+2d_{xj}>2d_{ij}\) by the ultrametric rule and
strict positivity of both distances. This contradicts
the triangle sum bound. In particular, three vertices in
three such clusters cannot all be pairwise joined.

We will also use a second consequence of (1). Suppose
\(h,h'\) belong to the same nonsingleton pin cluster and
\(m_h=m_{h'}\). Then
\[
         m_i+m_x+m_h\ne0\qquad\Longrightarrow\qquad m_i=m_x .
                                                               \tag{2}
\]
To see this, work in a common gauge on the cluster of \(h,h'\)
where the two internal entries are units. For any \(i\) here,
the two orientations on \(i,h,h'\) both have order exactly
\(D_*\) by product and sum, so \(B_{h'i}/B_{hi}\) is a unit.
Thus the direction of the arrow on \(i,x\) is the same for
the two spectators. For direction \(i\to x\),
\[
       V_{hix}/P_{xh}= B_{hi}B_{ix}/B_{hx}
                         \longrightarrow-\lambda_i(m_i+m_x+m_h)/k .
\]
The nonzero limit agrees for \(h,h'\), and likewise on
exchanging \(i,x\) for the other direction. Therefore
\(B_{h'i}/B_{hi}\) and \(B_{h'x}/B_{hx}\) have the same residue.
Now
\[
       V_{ihh'}/(u\lambda_i)
                =\frac{P_{ih}}{u\lambda_i}\,B_{hh'}\,\frac{B_{h'i}}{B_{hi}}
\]
also has the same residue on replacing \(i\) by \(x\),
as does the reverse triangle. Summing the two proves (2).

## 2. No nonsingleton cluster has nonzero mean

Suppose a nonsingleton cluster \(N\) with mean \(v_N\ne0\)
exists. By §4 of the velocity moments, its clique contains
two singletons \(x,y\), and on \(N\)
\[
     M_N=-2a,\qquad a<0,\qquad m_i=-2a+3a v_N/\lambda_i .
\]
Take any exterior \(h\), in a different group. If
\(2a+m_h\ne0\), choose \(i\in N\) with \(m_i+a+m_h\ne0\),
possible since \(m_i\) varies there. Then \(x,y,i\)
are all pairwise joined from \(h\), contrary to §1.
Thus every such \(h\) has \(m_h=-2a\).

An exterior \(h\) consequently belongs to a nonsingleton
cluster, since the singleton value is \(a\). Its entire
cluster has the same value \(-2a\). Apply (2) to \(x\)
and each \(i\) of \(N\). The premise is \(m_i-a\ne0\)
and the conclusion is \(m_i=a\). This contradicts
variation on \(N\).

## 3. All nonsingleton pins must lie in one group if there is a singleton

By §2 every nonsingleton \(C\) now has mean zero. Thus
\(D\lambda=-\kappa_C\lambda\) with \(\kappa_C>0\) there,
and \(m_C=a+2\kappa_C/S>a\), where \(S=\|\lambda\|^2\).
Use the [centered transfer](A_STRICT_CHANGE_CENTERED.md).
For every such \(C\) and every exterior letter \(j\),
it gives a pair \(C\) with
\[
       (2m_C+m_j)\lambda_i=-2k d_i^0 \quad(i\in C),
         \qquad \kappa_C=2(d_i^0)^2 .                         \tag{3}
\]
In particular all slots exterior to \(C\) have a common \(m_j\).

If all clusters are nonsingletons, the same transfer
already gives a contradiction by distinctness and
\(n-1\ge6\). Suppose a singleton exists. There is at
least one nonsingleton, since the pin order is positive
and the isolated slot cannot take part in a pin. Some
nonsingleton \(C\) must see an exterior singleton. Indeed,
otherwise all nonsingletons and all singletons would
have to lie in the group of any fixed singleton, yet at
least two groups occur. Now (3) implies every exterior
slot is a singleton. All nonsingletons are in one group
and all see exterior singletons.

Write \(S_C=\sum_{i\in C}\lambda_i^2\) and
\(E_*=-\lambda^t D\lambda=\sum_C\kappa_C S_C\), with
sums over nonsingletons. From (2) of the first active
velocity calculation,
\[
            -2d^0\cdot\lambda=kS,\qquad
                       3a=k^2-4E_*/S^2.
\]
Multiplying (3) by \(\lambda_i\) and summing gives
\[
       k^2 S=\sum_C (2m_C+a)S_C
                          =3a\sum_C S_C+4E_*/S.
\]
Here \(d_i^0=0\) on singletons. Consequently
\(3a(S-\sum_C S_C)=0\), forcing \(a=0\) since the
singletons have positive squared coefficients. In particular
each nonsingleton has \(m_C>0\).

## 4. Vanishing of the skew error on an exterior clique

Take a clique in a group containing only singletons,
and view it from a nonsingleton cluster \(C\) in the
other group. Every two vertices of the clique are
joined by (1), since \(m_C+2a=m_C>0\).
Section 1 implies that the clique has at most two
slots, and the zero coefficient sum requires exactly
two. Call them \(x,y\). Thus \(\lambda_x=-\lambda_y\),
and \(f_x=f_y\) by the velocity moment.

We show \(E_{xy}=0\) for the skew matrix of the
velocity moments. Its commutator expansion gives
\[
  E_{xy}=\sum_l(f_x-f_l)
                 \operatorname{res}\frac{V_{xyl}-V^0_{xyl}}u .
\]
Here the repeated indices denote the corresponding
products with loops, also agreeing modulo \(u\) by
the jet. Both terms with repeated indices disappear.
The isolated slot contributes zero by the first
active velocity calculation.

For any other singleton \(l\), the two pairs to \(l\)
have cost at least \(D_*\) and \(P_{xy}=o(1)\).
The sum of the two triangle orientations is \(o(u)\)
since \(a=0\), so both orientations are \(o(u)\).
The reference also has this strict bound, by its
pair costs and zero triangle sum. For \(l\) on any
nonsingleton cluster the reference contribution is
again zero. In (1) the surviving direction is the
same for every \(l\) in that cluster, as in the
proof of (2). Thus the actual sum for that cluster
is zero, since \(f_l\) and \(m_l\) are constant
and the coefficients \(\lambda_l\) sum to zero.
This proves \(E_{xy}=0\).

By skewness and support in the cliques the whole row
at \(x\) vanishes. Since \((D\lambda)_x=0\), the two
skew identities now give \(\xi=\eta=0\), impossible
by the strict energy on a nonsingleton cluster. This
exhausts the cases and proves the theorem.

An [independent route](A_STRICT_ROUTE_SINGLETON.md)
uses the crossing equations at the singletons.
The [exact controls](tools/check_a_strict_second_singleton.py)
check the orientation products, the two-spectator comparison
and the summation in (3). They are tests of the algebra.
The unbounded-rank proof is the argument above.
