# A necessary condition at a higher exposed face

Use the [moving fold](E7_ALL_LOCAL.md) at a mixed E7 support.
The equal-height proof ends before this question. Write the
competing height as \(H'=H+\delta\) with \(\delta>0\) and
suppose for this note that **all** weights below the exposed
face have height at most \(H-1\). Write \(p_i\ge0\) for the
simple costs in the competitor's dominant frame, \(C\) for
the zero-cost set, \(S\) for the positive Dynkin labels,
\(a_i\) for the simple-root coefficients of \(\lambda\),
and \(\eta\in W\lambda\) for the transformed target direction.

The following are necessary conditions, established here.

* Every positive cost is exactly \(1+\delta\), and
  \(S\subseteq C\). In particular all the positive-cost
  nodes are inactive. If \(A=\sum_{i\notin C}a_i\), then
  \((A-1)\delta=H-A\).
* The top face is singular at the leading unit. The vector
  \(\eta\) lies in the root span of the vanishing components
  of that face. In particular \(\eta(p)=0\).
* Each positive-cost node must meet every component at
  which the character has a singular zero. With two smooth vanishing components and no
  others every positive-cost node is adjacent to both, so
  there is at most one such node.
* At least one vanishing component must itself have a
  singular character zero. Sections 3–4 first reduce an
  all-smooth configuration to two possible contributing
  chains. Section 5 excludes both.

These tests do not dispose of all competitors, even with
the height gap in this note.

## 1. A cost equality from the normal

As in §1 of the local comparison,
\(P=t^{-\lambda}D_{v_\epsilon}\chi\) now has order
\(1+\delta\) since \(t^\lambda\) has order \(-H'\).
The normal is a power series with bounded coefficients.
The equation \(x_i\partial_i P=a_iP\) therefore forces
each lowering letter to occur by cost \(1+\delta\).
Here \(x_i=t^{-\alpha_i}\) and the normal is held fixed
under lowering derivatives. A first nonzero-cost lowering
uses a direct node. Indeed in a lowering word the first
letter outside \(C\) must itself have a positive Dynkin
label or neighbor a component of \(C\) with positive label.
In either case there is a weight obtained with that single
positive cost. For the second case lower along the simple
path from a nearest active node through the component,
using the positive pairing at each step. Thus each direct
node has cost at least \(1+\delta\) by the assumed gap.
Any indirect node would require a further positive cost,
contrary to its normal equation. This proves the cost equality.
Summing with weights \(a_i\) gives the stated identity.

Let \(\psi\) denote the top character on the unit torus and
\(u_\epsilon\to u\) the unit part of the competitor. From
the target and normal equations,
\[
 D\psi(u_\epsilon)=\epsilon^\delta(\eta+O(\epsilon)),\qquad
 D^2\psi(u_\epsilon)v_\epsilon=O(\epsilon^{\delta+1}).
 \tag{1}
\]
So \(D\psi(u)=0\) and \(\psi(u)=0\) by homogeneity.
In fact \(\psi(u_\epsilon)=O(\epsilon^{\delta+1})\).
Its logarithmic parameter derivative is \(o(\epsilon^\delta)\)
by (1) and the positive order of the varying part of the
unit. But \(H'\psi=p\cdot D\psi\), forcing
\(\eta(p)=0\) and the claimed stronger estimate.

For each outside node \(i\), the term of precisely cost
\(1+\delta\) using it must have nonzero derivative along
\(v\), by the same normal equation. At an active outside
node the first layer is divisible by the full top character,
as only the Weyl denominator changes in this degree. Its
derivative vanishes, impossible. Hence \(S\subseteq C\).

## 2. Factor restrictions

Up to a unit, \(\psi\) is a product of irreducible **module
characters** on the connected active components of \(C\).
No polynomial irreducibility is assumed. These factors
depend on disjoint sets of angular letters. The gradient
of the product is, modulo terms divisible by the product,
in the span of the root spaces of the components whose
characters vanish at \(u\). Here root space means the
linear span of those simple roots in the weight space.
Equation (1) and the extra order of \(\psi\) put \(\eta\)
in that span.

An outside layer keeps every unadjacent component factor.
In the product difference for the first layer **all** the
met components may change in the same summand.
Even one missed singular factor, or two missed zero factors,
would make the layer and its derivative zero. Hence every
outside node must meet every singular factor. Two such
factors would therefore require a single outside node
between them by the tree property. In that case the first
layer, despite its changed summand, must still be tested
as a whole.

For exactly two smooth vanishing factors \(f,g\) the
leading Hessian is a nonzero multiple of
\(df\otimes dg+dg\otimes df\). Its kernel contains \(v\)
by (1). Both differentials then kill \(v\) by independence,
so every outside node must meet both factors, again leaving
at most a single outside node.

## 3. If all zeros are smooth

Write \(\psi=g\prod r_j\) locally with \(g\) a unit and
the vanishing factors \(r_j\) as part of analytic coordinates,
possible by their independent blocks. If one of them vanishes
identically on the arc, no other can do so by (1), and the
leading gradient is supported on that one factor.

Otherwise let \(m_j>0\) be their orders, \(b=\max m_j\)
and \(L=\sum m_j\). The nonzero leading differentials on
disjoint blocks show \(\delta=L-b\) and \(b\ge1\) by the
order of \(\psi\). The contributing factors are those with
\(m_j=b\). Set
\[
      M=\frac{D_{v_\epsilon}\psi}{\psi}
        =\frac{D_{v_\epsilon}g}{g}
                  +\sum_j\frac{D_{v_\epsilon}r_j}{r_j}.
\]
It has order at least \(1-b\), since
\(\eta(v)=0\) and \(v_\epsilon=v+O(\epsilon)\).
For a contributing \(i\) take \(w_i=\partial/\partial r_i\)
with the other new coordinates held fixed. The normal is
still held fixed in the original log coordinates, so
\(w_i(D_{v_\epsilon}\psi)=O(\epsilon^{\delta+1})\) by (1).
Differentiating the quotient gives \(r_i^2 w_i(M)=o(1)\),
since the derivative of \(\log\psi\) along \(w_i\) is
\(1/r_i+O(1)\). Differentiating the displayed sum instead
gives limit \(-D_v r_i(u)\). All numerator derivatives
are bounded and \(2b-m_j>0\). Thus each contributing
component of \(\eta\) annihilates \(v\). Those components
are **fixed** vectors, being the projections of \(\eta\)
to the disjoint root spans. Generality of \([v]\) in
\(\mathbb P(\eta^\perp)\) forces every nonzero one to be
proportional to \(\eta\). There is exactly one. For every
other zero factor \(L-m_j\ge\delta+1\) by projecting (1)
to its block, so \(m_j\le b-1\). Every outside node must
meet the unique contributing component, since its vanishing
factor and its derivative along \(v\) would otherwise kill
the whole arrival. This also holds if the contributing factor
is identically zero along the arc, by \(\eta(v)=0\).
In particular three smooth zeros allow at most two outside
nodes, since each must meet the contributing component and
at least one of the other two, with no repeated connection
in the tree.

## 4. The smooth case leaves two possible contributing chains

Let \(l\) count the smooth vanishing factors, assuming no
singular one. We have \(l\ge2\). Write \(T\) for the
contributing component of §3 and \(m\) for the number of
outside nodes. It cannot be a singleton, since a mixed
highest weight is not root-parallel. Every outside node
meets \(T\) and at least \(l-2\) other vanishing components.
No two outside nodes can meet the same second component by
the tree property. Hence \(m(l-2)\le l-1\).

Suppose \(l\ge3\). If \(m=1\), the outside node must be
4, the only trivalent node, and \(T\) has at most three
nodes. If \(m\ge2\), then \(l=3,m=2\), and again \(T\)
has at most three nodes since two others are occupied.
In either case \(T\) is a connected A2 or A3. The roots
perpendicular to it number 30 or 14 and span rank 5 or 4,
respectively. Since \(\eta\) lies in its span, all those
roots move under the inverse Weyl transformation into the
roots perpendicular to \(\lambda\), the standard subsystem
on \(I-S\), where \(I\) is the full diagram. Thus
\(|S|\le |T|\). This forces \(|S|=|T|=3\). The spans of
the indicated perpendicular subsystems now coincide after
transport. Consequently \(I-S\) supports at least 14 roots
and the roots perpendicular to it include a conjugate of
the 12 roots of \(T\). The only three-element \(S\) passing
both counts are \(134,136\). But both contain the adjacent
nodes \(1,3\), whereas the three labels would have to
occupy three different components of \(C\).

Thus \(l=2\), and §2 forces \(m=1\). Neither smooth zero
can be on a singleton since its differential would be a
nonzero multiple of a root annihilating the general normal
in \(\eta^\perp\). The only single deletions leaving two
components of size at least two are 4 and 5. The contributing
component cannot be A2. Its perpendicular rank would force
\(|S|=2\), so the same span comparison would require at
least 30 roots on \(I-S\) and at least six perpendicular
to it. The only passing support is \(13\), again adjacent.
This gives exactly the necessary alternatives in §1.

Here is a reproduction of the small root counts using the
simple-root coordinates alone. A root row is generated by
subtracting its simple coroot pairing at each reflection.
The two sets in the last test use support on the inactive
diagram and orthogonality to its span, respectively.

```python
from itertools import combinations
I = set(range(1, 8))
edges = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4)]
adj = {i: {a+b-i for a, b in edges if i in (a,b)} for i in I}
def pair(x, i):
    return 2*x[i-1] - sum(x[j-1] for j in adj[i])
roots = [(1,0,0,0,0,0,0)]
for x in roots:
    for i in I:
        y = list(x)
        y[i-1] -= pair(x,i)
        if tuple(y) not in roots:
            roots.append(tuple(y))
assert len(roots) == 126
def perp(J):
    return [x for x in roots if all(pair(x,i)==0 for i in J)]
for k, size, need, expected in [(2,30,6,[(1,3)]),
                                (3,14,12,[(1,3,4),(1,3,6)])]:
    for T in combinations(sorted(I), k):
        if sum(a in T and b in T for a,b in edges)==k-1:
            assert len(perp(T)) == size
            # A nonzero minor modulo 101 gives the lower rank.
            basis = {}
            for x in perp(T):
                v = list(x)
                for j in range(7):
                    c = v[j] % 101
                    if not c:
                        continue
                    if j not in basis:
                        basis[j] = [(z*pow(c,-1,101))%101 for z in v]
                        break
                    v = [(a-c*b)%101 for a,b in zip(v,basis[j])]
            assert len(basis) == 7-k
    assert [S for S in combinations(sorted(I),k)
            if sum(all(x[i-1]==0 for i in S) for x in roots)>=size
            and len(perp(I-set(S)))>=need] == expected
```

## 5. The last two smooth cases are impossible

For two smooth factors the top Hessian has rank two. By (6)
of the [contact argument](E7_ALL_LOCAL.md), §8, a nontangent
competitor would have top Hessian of rank at most one. Thus
\(v\in T_u\), the log tangent to the image of the leading
unit. Let \(c=3\) or 4 be the rank of the contributing
component \(T\) from §4. Project the leading unit to these
\(c\) angular letters. On that image its character vanishes
and has nonzero gradient proportional to the fixed \(\eta\)
by §3, since this component alone contributes. Take a
multiple of \(\eta\) in the component root lattice. Its
monomial is constant there since its log differential vanishes
by differentiation of the zero character value. We may take
the primitive exponent on the same line on the irreducible
image in characteristic zero.

The angular image therefore lies in the singular locus of
the character restricted to this monomial level. If its
dimension is at most \(c-3\), the union of its log tangents
has dimension at most \(2(c-3)<c-1\). But projection of
\(\eta^\perp\) to those angular slots is the full hyperplane
of dimension \(c-1\) since \(\eta\) belongs to their root
span. The projected general direction of \(v\) must lie in
the tangent union by the chain rule. This is impossible.

Otherwise the restricted character must have a repeated
factor supporting the angular image, since the level has
dimension \(c-1\). The root-plane proof in §9 of the contact
argument applies here verbatim to the component polynomial:
its edge strings are simple, \(\eta\) is not root-parallel,
and at most one plane spanned by ambient roots contains
\(\eta\). Hence projected vertices lift uniquely, the
restriction is nonzero, and a repeated factor must be
binomial. For clarity, an edge in the projection lifts
to an exposed face of dimension at most two. A lift of
dimension one is a simple string even when its projected
lattice step grows, since taking a power is étale on the
torus in characteristic zero. A lift of dimension two has
direction plane containing \(\eta\), giving at
most one exceptional projected edge direction. All edges
of a repeated factor must have that direction. The binomial
forces a second constant monomial independent of \(\eta\).
Its differential annihilates the same general \(v\), again
impossible. Thus even the two candidate smooth cases fail.

The unresolved step is to exclude the remaining singular
leading systems, in particular when there are intervening
weights of heights strictly between \(H-1\) and \(H'\).
Neither the nonzero-face division nor the all-smooth factor
argument applies in general.
