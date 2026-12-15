# Fixed chord distances suffice for a dense linear factor test

This is a project deduction for the
[type A cycle calculation](A_STRICT_CYCLES.md). It weakens
the gap hypothesis of the [cycle factor lemma](A_STRICT_CONTACT_CYCLE_FACTOR.md)
when **all** coefficients of the proposed linear factor are
nonzero. It then applies to the earlier angular variation at
a moving pin without assuming a sign for the first pair correction.

## 1. The polynomial lemma

Let \(F\ne0\) be a sum of degree \(d\ge4\) cycle polynomials
\(Z_B\) with nonzero coefficients, at most one per support.
Suppose that whenever \(i,k\) are nonconsecutive on one of
the cycles, every cycle containing both has the **same directed
distance** from \(i\) to \(k\). Adjacent pairs can reverse
orientation. Then \(F\) has no linear factor
\(\sum\lambda_i X_i\) with all \(\lambda_i\ne0\).

Choose any contributing cycle and set all variables outside it
to zero. Use \(z_i=\lambda_i X_i\) on the cycle, so the proposed
linear form is just \(\sum z_i\). The squarefree coefficient
on these \(d\) variables is nonzero by support uniqueness.
On each chord the only possible mixed monomial has the two
prescribed gaps as exponents. On an adjacent pair either or
both orientations with exponents \(d-1,1\) are allowed.
On a subset of at least three vertices the only possible
exact-support exponent vector is the gap vector on the chosen
cycle. For \(d\ge5\) such a subset contains a chord. Fixing
the ends of this chord fixes the placement of any further
vertex by its directed distance to at least one end, unless
it is adjacent to both, when it is the unique common neighbor.
When \(d=4\), a triple containing a chord can occur in either
orientation, but the vertex adjacent to both endpoints never
has exponent two.

For \(d=4\) write the restriction as \((\sum z_i)Q\) and
use subscripts on \(Q\) for ordinary monomial coefficients.
On an adjacent pair \(i,j\) we have
\(Q_{i^2j}+Q_{ij^2}=0\), by absence of \(z_i^2z_j^2\).
On three consecutive vertices \(i,j,k\) we have
\[
                      Q_{ijk}=-Q_{j^2i}-Q_{j^2k}
\]
by absence of \(z_i z_j^2 z_k\). Sum these four triple
identities around the cycle. The left side is the squarefree
quartic coefficient, while the right side is zero, impossible.

For \(d\ge5\) average the restriction in the \(z\) variables
over cyclic rotations of the chosen support. This preserves
the allowed monomials, the proposed factor and the nonzero
squarefree coefficient. The pure powers now all have
coefficient \(A\). For \(d\ge6\) take three cyclically
ordered vertices \(i,j,k\) with all gaps at least two,
writing \(a,b,c\) for the three successive gaps. In their
three-variable restriction substitute
\(z_i=1,\ z_j=-1-z,\ z_k=z\). The constant and linear
terms come solely from
\[
             A+(-1)^d A(1+z)^d+B(-1)^a (1+z)^a .
\]
Indeed every mixed term involving \(k\) has \(k\)-exponent
at least two. Choose \(a=2\). Vanishing of both coefficients
forces \(A=0\) since \(d\ge6\). The pair tests now kill
all chord coefficients. Take an adjacent pair \(i,j\) and
a vertex \(k\) adjacent to neither. In the same substitution
the constant and linear terms come just from the two possible
\(i,j\) mixed terms with powers \(1,d-1\) of \(1+z\);
thus these coefficients vanish too.

For \(d=5\) the chord coefficients are zero by the binary
test \(1,-1\), and both orientations of each adjacent pair
have the same coefficient \(B\) by that test. Choose the
triple with gaps \(1,2,2\). The substitution gives
\[
  A(1-(1+z)^5+z^5)+B(-1-z+(1+z)^4)-D(1+z)z^2=0.
\]
Comparing powers one, two and three yields \(A=B=D=0\).
In every degree at least five a minimal remaining nonzero
support would now have size at least three, with just one
monomial on restriction. Such a monomial cannot be divisible
by the sum on its support. This proves the polynomial lemma.

## 2. Allowing a lower quadratic discrepancy

Use the notation of the
[pinned evaluation matrix proof](A_STRICT_PINNED_CYCLES.md)
at a displacement scale \(C\), with actual and reference
matrices \(B,B^0\). Give their entries the ordinary orders
in \(\epsilon\), and write \(u_{ij}\) for the reference
off-diagonal orders in the gauge there. Suppose
\[
    \delta=C-p>0,\qquad
    \delta\le t<C,\quad \delta\le a<m\le2\delta,\qquad
    D=t+m,\quad d_2=t+\min(t,a).
\]
Thus \(d_2<D,\ d_2+\delta\ge D,\ d_2\ge2\delta\).
Suppose the difference of the two log determinants of
exponential columns has orders at least \(t,d_2,D\) in
degrees one, two and all higher degrees respectively.
The result of §§4–5 there extends as follows.

* Every oriented triangle product agrees with its reference
  modulo order \(D\).
* Every simple cycle of length at least four agrees with its
  reference modulo order \(D\), and modulo strictly higher
  order if some chord is low, meaning \(2u_{ij}<d_2\).
  On any support of a length-at-least-four discrepancy at
  order \(D\), a unique cycle has cost \(D\). All reference
  cycles on this support have cost strictly above \(D\).
* The coefficient at order \(D\), in degrees at least four
  of the difference of log determinants, is a sum of the
  corresponding cycle polynomials. The cycles of **maximum**
  occurring length have fixed chord distances as in §1.

Here are details to justify the changed bounds. Low edges
form disjoint cliques since \(d_2/2<C\). Loops cost at
least \(\delta\); pair products agree modulo \(d_2\);
opposite triangle products have sum of order at least \(D\).
In any triangle with a nonlow edge at least two edges are
nonlow, and the three pair orders sum to at least
\(2d_2+2\delta\ge2D\). Thus both orientations cost at
least \(D\). In an all-low triangle of reference cost
\(v<D\), comparing the products of opposite orientations
to the reference costs at least
\(2v+d_2-2\max u_{ij}\ge v+D\), using
\(v-2\max u_{ij}\ge\delta\). Thus each oriented product
agrees with the corresponding reference up to sign modulo
\(D\). For \(v\ge D\) the pair orders already suffice.
The repeated derivative identity (3) there compares the
sums of oriented products through a directed edge modulo
\(D\), since the other errors have orders at least
\(t+2\delta,\ d_2+\delta\), both at least \(D\).
The shortest-interval real sign argument there now applies
unchanged. Namely a shortest edge among reversed triangles
in a low cluster has all such third vertices outside its
interval. Their signed reference products have like signs
and cannot sum to order \(D\).

For a cycle with a low chord of reference edge order \(u\),
split along the chord. Each shorter cycle has reference
cost strictly greater than \(2u\) by strict triangle
inequalities, and actual cost likewise by induction.
The product of the two shorter products thus agrees with
its reference to order strictly greater than \(D+2u\).
After division by the chord pair the correction from the
denominator costs at least \(d_2+2\delta>D\), since each
of the two reference paths between chord endpoints has
an edge of order at least \(u\) and another of order at
least \(\delta\). This proves strict comparison.

Without a low chord the low graph on the support is a
matching. Every reference cycle on a subset of size at
least four costs at least \(d_2+2\delta>D\); triangles
cost at least \(d_2+\delta\ge D\). Thus every shorter
actual cycle of length at least three costs at least \(D\)
on this support. The minimal Hamiltonian cycle of cost
at most \(D\), if any, is unique even among cycles of
cost at most \(D\). Indeed its reverse costs too much by
the sum of the pair orders, at least \(2d_2+4\delta>2D\).
For any other cycle remove a differing chord and the return
path on the minimal cycle, costing at least \(D\). The
balanced remainder has more edges than the support size.
If it contains a Hamiltonian, it costs strictly more than
the minimum. Otherwise, if it contains a cycle of length
at least three it costs strictly more than \(D\). It cannot
consist entirely of pairs, since then every arrow of the
remaining path on the first cycle would need its reverse
in the second. No unused arrows of the second could pair
among themselves, and the reversed path with the removed
chord is strictly too short. The squarefree coefficient
therefore forces the minimum cost to be at least \(D\),
proving the inductive assertion.

Closed walks and products comprising at least two simple
cycles and having total length at least four agree with
reference modulo strictly higher order than \(D\).
Indeed replacing a triangle or longer cycle gives cost
at least \(D\) before the other factors. Replacing a pair
costs at least \(d_2+2\delta\) with the remaining factors,
and a loop costs at least \(t+\min(3\delta,D)>D\).
Thus only the individual cycles just found contribute
to these degrees of the log discrepancy, giving \(Z_B\)
by the direct path calculation.

Finally let \(i,k\) be chord endpoints on a contributing
cycle of maximal length \(d\). Each directed path on the
cycle between these vertices has length at least two.
They belong to distinct low cliques. Any simple cycle of
length at least three through them has reference cost at
least \(d_2+\delta\ge D\), strictly above \(D\) in
length at least four, and actual cost at least \(D\).
Any nonsimple closed walk without loops through both
costs strictly more than \(D\). Indeed in its decomposition
at least one simple cycle has a nonlow edge. If such a
cycle has length at least three it costs at least \(D\)
by the same clique bound. Otherwise it is a pair of cost
at least \(d_2\), and another cycle costs at least \(2\delta\).
Swap the directed \(i\)-to-\(k\) paths with another
length-\(d\) contributing cycle through this pair. Each
resulting walk has length at least three, and their total
cost is \(2D\). Both must be simple and cost \(D\).
Neither can have length greater than \(d\), since such a
cycle would contribute in a higher degree by strict
reference cost and support uniqueness. Hence both have
length \(d\), proving the fixed chord distance.

## 3. The earlier angular reaction for \(0<q_0\le p\)

Take the hypotheses and notation of the
[earlier pin test](A_STRICT_ALTERNATE_PINS.md) except that
now \(0<q_0\le p\), retaining all \(\lambda_i\ne0\).
Assume \(a<C\), put \(\eta=1-C,\ \delta=C-p\), and define
\[
       d_*=C-a,\qquad
       \theta=\min(\eta,d_*,q_0),\qquad
       m=a+\theta .
\]
We prove the following necessary alternatives.
\[
  \boxed{\quad
     m>2\delta\qquad\text{or}\qquad
     q_0=d_*<\eta,\quad
     \tau (A-q_0)\Gamma=A\|\lambda\|^2 .
         \quad}                                           \tag{1}
\]
In the equality case \(\Gamma=\operatorname{res}
\epsilon^{-q_0}g(0)\) and \(\tau x^2/2\) is the potential
at order \(a\) with \(x=e\cdot X\).

Indeed assume \(m\le2\delta\). By §1 there we still have
\(0<\delta\le a\le2\delta\), by the same leading harmonic,
trace and drift arguments. Its augmented family now gives
\(\nabla V|_K=O(\epsilon^m)\), because the normal displacement
has order at least \(\min(\eta,q_0)\). The potential
coefficients below \(m\) are pure multiples of \(x^2\)
as before. Moreover the coefficient at \(m\) **vanishes
on \(K\)**. In fact on that augmented family
\(\operatorname{pr}_K\nabla V=O(\epsilon)\) since any
change of normalization at the leading order is radial.
Restricting back to \(K\) leaves its coefficients through
order \(m<1\) unchanged, since every earlier coefficient
of this projected gradient vanishes identically.

The potential at order \(m\) has degree at most three.
To see this put \(t=C-q_0\ge\delta\) and apply §2.
The scalar ratio \(g(\epsilon^C X)/g(0)\) has linear part
of order \(t\), quadratic part of order at least \(t+a\),
and higher terms of order at least \(D=t+m\). Its log
has the required bounds, since \(3t\ge D\) and
\(t+d_2\ge D\). Products of terms in exponentiating this
log contribute to degrees four and higher only above
order \(D\), by \(4t>D,\ 2d_2>D\) and the same bounds.
If the top degree were at least four, it would give a
cycle sum as in §1 with factor \(\lambda X\), impossible.

We can now use §4 of the earlier pin test. Here the
correction to the \(y\) derivative in its (7) matters
already at order \(m\). Write
\[
            \rho=(A-q_0)\Gamma/\|\lambda\|,\qquad
            e\cdot w_\epsilon=\epsilon^{q_0}(\rho+o(1)).
\]
Thus (8) in that note holds with the updated slope
\[
                   v=\rho\,\mathbf1_{\theta=q_0}
                         -(\kappa/\tau)\mathbf1_{\theta=d_*},
              \qquad \kappa=A\|\lambda\|.
\]
Indeed the \(x\)-derivative of the correction
\(-(e\cdot w_\epsilon)V_x\) at order \(a+q_0\) is
\(-\rho\tau\). On the actual lift solving \(V_x=0\)
this correction vanishes, so (9) and (10) of that proof
are unchanged. Its two bounded chamber arguments exclude
\(C+\theta=1\) for either slope, and \(C+\theta<1\)
for nonzero slope. In the remaining case
\(\theta<\eta,\ v=0\), both terms of the slope must
occur and cancel, precisely (1). This proves the assertion.

### One omitted normal entry

In fact (1) also holds for one zero entry. In §2 the
cycle-cost proof did not use the linear factor or any
individual nonzero normal entry. For \(d\ge5\) the prescribed
chord distances imply at most one possible gap vector on
each exact support of size at least three within the chosen
cycle, as checked in §1.

For \(d=4\) the same uniqueness follows here from the costs.
Two cycles containing the triple in opposite order, with
outer chord endpoints \(r,t\), would be
\((r,s,t,u)\) and \((t,s,r,v)\). Their edges comprise the
two pairs \(r,s\) and \(s,t\) and the walk
\((r,v,t,u)\). At least one of the two pairs is nonlow
since \(r,t\) are in distinct low cliques. Thus the two
pairs cost at least \(d_2+2\delta>D\), and the walk
costs at least \(D\) by the last paragraph of §2, impossible.

Now apply the omitted-letter argument of the
[pinned cycle factor lemma](A_STRICT_CONTACT_CYCLE_FACTOR.md)
to any cycle of maximal length containing the omitted letter
\(h\). Its restriction has only the gap monomials of that
cycle together with possible reverse terms on adjacent
pairs. This is exactly what the proof under “Removing the
omitted letter” needs. In more detail, for
\(C=(h,i_1,\ldots,i_s)\) all coefficients of powers of
\(X_h\) at least two vanish by absence of at least one
active variable. In the coefficient of \(X_h\) the reverse
pure term in the first active variable vanishes on setting
the last variable to zero. For \(s\ge4\) the argument with
the last three active variables and unique exact supports
then contradicts divisibility. For \(s=3\), the middle
vertex has distance two from \(h\), hence cannot be a first
or last vertex in any other contributing cycle through \(h\).
The pure-cube and pair comparisons in (3) of that lemma
therefore apply unchanged, again giving a contradiction.
This removes all cycles through \(h\); the remaining
polynomial is covered by §1.

Finally the linear coefficients of the log discrepancy in
§3 still have order **at least** \(t\) when one entry is
zero. The proofs of the pure quadratic bound and of the two
Schur complements in the earlier pin test use no nonzero
individual letters. Thus this extension gives (1) with
one omitted normal entry as well.

## 4. Iteration through the scalar equality case

In fact both alternatives of (1) can be subjected to a
**single pin-scale test**. Under the hypotheses of §3,
allowing a zero normal entry, one must have
\[
  a+\eta>2\delta,\qquad
  V_{<2\delta}\in\langle x^2\rangle,\qquad
                         x^2\mid V_{2\delta}.                 \tag{2}
\]
Here \(V_j=[\epsilon^j]V\) and the middle statement applies
separately at each order below \(2\delta\). Consequently
the scalar through degree three on returning to scale \(p\)
has the form
\[
 \epsilon^{-p}\big(g(\epsilon^p X)-g(0)\big)
          = \lambda X+\tfrac12 h(\lambda X)^2+
                       \tfrac12(\lambda X)^2 L_1(X)+o(1)
                    \quad\text{through degree three}.       \tag{3}
\]
In particular \(h=0\) if \(a>\delta\). The scalar comparison
further requires one of the two possibilities
\[
  \begin{array}{ll}
       C>2\delta & a+q_0>2\delta ,\\
       C\le2\delta & a+q_0=C,\quad
                 \tau(A-q_0)\Gamma=A\|\lambda\|^2 .
  \end{array}                                               \tag{4}
\]
For the second line \(a<2\delta\), so \(\tau\) is defined
as in §3.

### Proof

If \(a=2\delta\), the repeated factor and (2) follow
directly at the first order as in §1 of the
[earlier pin test](A_STRICT_ALTERNATE_PINS.md). Suppose
\(a<2\delta\). Choose
\[
      M=\min\{\,2\delta,\ a+\eta,\
                    \text{first order of }V
                              \text{ not a multiple of }x^2\,\}.
\]
Then \(a<M<1\). Write \(\theta'=M-a\). The definition uses
the complete spatial polynomial including constant and linear
terms, the latter having order at least one.

Up to order \(M\), the radial equation (7) in the earlier
test takes the especially simple form
\[
      \partial_{f_\epsilon} V
         =\epsilon^C\kappa x
                     -(e\cdot w_\epsilon)\partial_e V
                         \pmod{\text{orders greater than }M}.
                                                         \tag{5}
\]
Indeed \(C+a>2\delta\) since \(C>\delta\) and \(a\ge\delta\).
The right hand side in these orders consists just of scalar
multiples of \(x\). Every term of \(V\) below \(M\) is a
multiple of \(x^2\) by definition, while \(e\cdot w_\epsilon\)
has strictly positive order. It follows that
\(\partial_w V_M\) is proportional to \(x\) and
\(V_M|_K=0\). For the last assertion use all the angular
flows of §1 of the earlier test, without the radial one.
Their scaled displacements have \(x=O(\epsilon^\eta)\)
and fill \(K\) after reduction and addition of the direction
\(w\). On the angular family \(\nabla V=O(\epsilon)\).
Since all earlier terms are pure multiples of \(x^2\),
the \(K\)-gradient of \(V_M\) vanishes on this reduced family,
and is invariant along \(w\) by (5). The constant term is zero.

The degree of \(V_M\) is at most three by the argument of
§3 above, using \(M\) instead of \(m\) in the log bounds
and §§1–2. Indeed that argument only needs the pure
quadratic coefficients below the threshold, vanishing on
\(K\) at the threshold, and \(a<M\le2\delta\).
Thus the lift \(V_x=0\) in the earlier test now has leading
coefficient \(\xi=\epsilon^{\theta'}(u(Z)+v y+o(1))\)
with \(u\) at most quadratic and \(v\) constant by (5).
Formulae (9) and (10) of that proof still hold with
\(\theta'\) replacing \(\theta\). To check the error in (9),
the coefficients below \(M\) are pure multiples of \(x^2\),
so the dot derivative at fixed \(X\) as well as \(V\)
and the Euler derivative on the lift all have order
strictly greater than \(\theta'\). The proof of (10)
requires only the nonzero quadratic at order \(a\)
and the strictly larger order of all third derivatives.

As before, \(\theta'=\eta\) is impossible, and
\(\theta'<\eta\) is impossible for \(v\ne0\).
If \(\theta'<\eta,\ v=0\), then
\(\partial_w\partial_e V_M=0\) by the definition of
the lift slope. Also \(\partial_e V_M\) vanishes on the
reduced family of **all** angular flows used above.
Indeed \(x=O(\epsilon^\eta)\) there and
\(a+\eta>M\), so every earlier normal derivative contributes
strictly above \(M\). Invariance under \(w\)-translation
then gives \(x^2\mid V_M\). If \(M<2\delta\), equation (1)
of the earlier pin test gives constant Laplacian, so
\(V_M\) is a multiple of \(x^2\) by harmonic squarefreeness.
This contradicts the minimal definition of \(M\).
We have proved (2).

The same bounds give (3) by regrading the second and
third derivatives from \(C\) to \(p\). If \(a=2\delta\)
the first gradient variation already has order \(a\).
Otherwise (5) through \(2\delta\) has zero left hand
side because the lower terms are pure squares and
\(V_{2\delta}\) is divisible by \(x^2\) with
\(\partial_w V_{2\delta}\) proportional to \(x\).
Thus its right hand side requires (4) by comparing first
orders and coefficients. This proves the pin-scale test.
