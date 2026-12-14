# Independent fixed-axis review and an unrestricted two-node family

## 1. Removing the cross-label restriction

**Additional project deduction.** For **every** finite list
of \(q\ge0,\ c\in\mathbb C^\times\), take
\[
            \lambda_q=\omega_7+q\omega_8,\qquad
            F_{q,c}=D\chi_{\lambda_q}/c .
\]
Then the simultaneous geometric inverse group on actual
points is the product of the symmetric groups indexed
by distinct \((q,c^2)\). This removes the common-prime
hypothesis of the [axis argument](E8_ALL_PHASE_AXIS.md)
for this family. No density restriction is needed. The
argument uses the two-dimensional D6 fixed plane instead
of a fixed axis. Its key point is that a larger-growth
competitor would need a **triple** angular zero.

### The two edges of the projected octagon

Use the coordinate conventions of [the ends note](E8_ALL_ENDS.md),
§1. In the plane fixed by even sign changes on the first six
coordinates, the simple letters are \(\beta=(e_8-e_7)/2\)
and \(\gamma=e_7\). For this family the heights are
\[
                 a=4+2q,\quad b=3+2q,\quad A=a+b.
\]
Both simple edges occur. On each edge take the leading
character in its one angular torus coordinate, disregarding
any monomial. We claim that neither has a zero of order
three or more anywhere on its complex torus.

The E7 edge is the minuscule character
\(32+12(t+t^{-1})\) by the root count in the axis proof.
Its two zeros are simple. On the D7 edge the highest weight
is \((k,1,0,\ldots,0)\) in vector coordinates with
\(k=q+1\). Indeed the vector end of nodes \(2,\ldots,8\)
is node 8 and the next node is 7. The only nontrivial
vector letter on the D6 fixed plane is \(t=\tau^\gamma\)
for a plane point \(\tau\), using the **projected**
lattice. Put \(v=t+t^{-1}\) and
\[
 P_j(v)=[z^j]\frac{1-z^2}{(1-z)^{12}(1-vz+z^2)} .
\]
These are the symmetric traceless characters on this
angular line. By tensoring the degree \(k\) representation
with the vector representation the required character is
\[
 Q_k(v)=(v+12)P_k(v)-P_{k+1}(v)-P_{k-1}(v)
       =12P_k(v)-[z^{k+1}]\frac{1+z}{(1-z)^{11}}.
\]
For the tensor rule multiply the Weyl alternant by the
orbit sum of the vector weights. The only regular shifted
weights arise by adding or subtracting the first coordinate
or adding the second, as is immediate on \((k+6,5,4,3,2,1,0)\).
The second equality follows from the generating series.

At \(v=2\) the character is positive by dimension. At
\(v=-2\) one has
\[
 P_k(-2)=[z^k]\,(1+z)^{-1}(1-z)^{-11}
        \ge\tfrac12\binom{k+10}{10}.
\]
Indeed subtract half the coefficient of \((1-z)^{-11}\).
The remaining generating series is
\(1/[2(1-z^2)(1-z)^9]\). The subtracted term in \(Q_k\)
is \((2+10/(k+1))\binom{k+10}{10}\), so \(Q_k(-2)>0\)
for \(k\ge2\). For \(k=1\) it is \(120-77=43\).

Write \(N=k+6\), and define \(T_N(v)=t^N+t^{-N}\).
Let \(a_j\) be its Taylor coefficients at 2. Then
\[
 \frac{(v-2)^6 Q_k(v)}{12}=T_N(v)-R(v),\qquad
 R(v)=\sum_{j=0}^5a_j(v-2)^j+\frac{a_5}{12}(v-2)^6.
\]
Indeed the generating series
\(1+(1-z^2)/(1-vz+z^2)\) of \(T_N\) gives this by
expanding around \(v=2\) and summing the tail from
degree six. Its coefficient of \((v-2)^5\) gives exactly
the subtracted term in \(Q_k\).

Apply \(\mathcal L=(v^2-4)\partial_v^2+v\partial_v-N^2\).
The Chebyshev identity \(\mathcal L T_N=0\) and
\[
 \mathcal L(v-2)^j=(j^2-N^2)(v-2)^j+
                              2j(2j-1)(v-2)^{j-1}
\]
give
\[
           \mathcal L R=\frac{(36-N^2)a_5}{12}
                              (v-2)^5(v+10).
\]
Thus a triple zero away from the two pins would require
\(v=-10\). But at \(-10\) the last two terms of \(R\)
cancel. Using
\(a_j=2\prod_{i=0}^{j-1}(N^2-i^2)/(2j)!\), one obtains
\[
 |R(-10)|\le\sum_{j=0}^4 12^j a_j
            <(19/2)^N < |T_N(-10)|.
\]
Indeed at \(N=7\) the sum is \(4\,891\,406\). Its growth
factor at each increment is at most
\(\prod_{i=0}^3((N+1)^2-i^2)/(N^2-i^2)\le22/7\).
The larger absolute root of \(t+t^{-1}=-10\) is
\(5+2\sqrt6>19/2\). This proves the claim for all edges,
since the projected action includes all signed permutations.

## 2. Complex competitors at the plane corner

Order the pairs by decreasing \(q\), breaking ties
arbitrarily. Take the fold at the given corner of
[the sign proof](E8_ALL_SIGNS.md), §1. The source of
the marked entry does not change on multiplying the
target by \(1/c\). Its target has order \(-A\), leading
line \(\zeta=a\beta+b\gamma\), and nonconstant projective
direction. Its normal is \(v_\epsilon=v_0+\epsilon v_1\)
where \(\beta(v_0)=b,\ \gamma(v_0)=-a,\ \zeta(v_1)=1\).
The target paired with this normal has order \(1-A\).

Use [weighted specialization](WEYL_PARITY_AUDIT.md) with
the sign changes alone, **without conjugation**. Any odd
competition at a later entry, or odd residual contribution
on the marked entry after subtracting its ordinary section,
supplies a complex fixed-plane point with that target and
Hessian killing \(v_\epsilon\). The whole fixed torus is
connected by the half-root difference calculation. A fixed
boundary limit would give a nonzero rational order in this
plane annihilating the moving target, impossible because
its projective direction varies. One can work over the
algebraic closure of \(\mathbb C((\epsilon))\) throughout.
The ordinary section cannot occur in the residual cycle by
the local isomorphism of the critical locus onto its germ.

Move the competitor into a projected exposing chamber,
with lowering orders \(u,w\ge0\) and corresponding labels
\(a',b'\). Its growth \(h=a'u+b'w\) satisfies \(h\ge A\)
and \(A'=a'+b'\le A\). If \(h>A\), the stripped leading
gradient vanishes. A vertex is impossible. At an edge the
face character has form \(t^\xi f(t^\delta)\) with
\(\xi,\delta\) independent in the plane. Vanishing of
its gradient forces \(f=D f=0\) at the angular unit. The
leading plane Hessian is therefore the monomial times
\(D^2 f\,\delta\otimes\delta\). As \(\delta(v_0)\ne0\)
for every edge direction, its annihilation of \(v_0\)
forces \(D^2f=0\). This contradicts §1. This exclusion
works for complex coefficients of the leading unit.

At \(h=A\) strip the top monomial from the competitor's
gradient paired with \(v_\epsilon\) to obtain a polynomial
\(P(x',y')\) of valuation one. Its kernel equations give
\(x'P_{x'}=a'P,\ y'P_{y'}=b'P\). Boundedness of the
polynomial derivatives gives \(u,w\le1\). Thus \(A=A'\),
\(q=q'\) and \(u=w=1\). The leading line identifies the
same vertex or its opposite. The opposition can be
transported by inversion, negating the scale. At the
same vertex the kernel equation has the unique small
solution of the ends note, by the invertible linear
part there. Equality of target values then gives the
same scale. These are precisely the already identified
entries and the excluded marked section.

This proves the triangular sign test for the entire
family. The individual symmetric groups and passage to
the quotient, marking and Lie algebra are those of the
[classification](E8_ALL_CLASSIFICATION.md).

## 3. Joint extension and an edge criterion

There is a broader sufficient criterion. Take **any**
weights whose D6-plane polygon is an octagon and whose
two projected edge characters have no torus zero of order
at least three, counting orders in angular letters. The
same product holds simultaneously for these weights, with
arbitrary complex scales. The test is a univariate gcd
test on each edge, after removing monomial factors.

The following observation also checks the phase comparison
in [§6 of the axis proof](E8_ALL_PHASE_AXIS.md). For two
different positive pairs \((\lambda,|c|)\) the selected
real distinguished image primes \(B_i,B_j\) cannot coincide
even after arbitrary rotation by a phase. Indeed they
are distinct by the [positive-scale sign theorem](E8_ALL_SIGNS.md)
and are fixed by negation. If \(zB_i=B_j\) for \(|z|=1\),
reality implies \(z^2 B_i=B_i\). The phase stabilizer
modulo signs is finite of odd order by the
[imaginary exclusion](E8_ALL_COMPLEX.md), §1. Squaring on
this stabilizer is an automorphism. Thus \(z\), modulo
the stabilizer and signs, is \(1\) or \(\mathrm i\).
The first possibility contradicts distinctness and the
second contradicts the imaginary exclusion again. This
deduction only uses two primes at a time.

Now order the octagonal entries by decreasing \(A=a+b\).
All inner corners are ordinary by [the sign proof](E8_ALL_SIGNS.md),
§1. For end combinations \(p\omega_1+q\omega_8\) with
\(p,q>0\) use [the ends proof](E8_ALL_ENDS.md), §§1–2.
Every corner belongs to its distinguished prime by the
final sections of those proofs. The higher-growth exclusion
in §2 applies as written. At equal growth the same argument
gives \(u=w=1\) and identifies the vertex or its opposite
by the leading line and \(A\). The competitor is therefore
its own ordinary corner fold. For a contribution to the
marked germ its image germ must agree, forcing coincidence
of the two scaled distinguished primes. By the preceding
paragraph the weight and absolute scale are identical.
The unique small solution now gives equality of scales
up to sign, as before.

In particular one can include all \(\omega_1+q\omega_8\)
with \(q>0\) alongside all \(\omega_7+q\omega_8\) with
\(q\ge0\). For the additional family the E7 angular
character is the adjoint \(v^2+32v+65\) by the E7 root
count. It is nonzero at the pins and has simple roots.
The D7 angular character is \(P_q(v)\) alone. Its pin
values are positive as above. In the Chebyshev calculation
drop the last term of \(R\) and use \(N=q+6\). The operator
now gives \((25-N^2)a_5(v-2)^5\), excluding every free
triple zero. No test on \(q\) remains.

Finally one may append the one-prime families of the axis
proof §6, in particular **all** \((m-1)\rho_{E_8}\)
for \(m\ge2\) and all \(d\omega_8\) for \(d\ge1\), at
arbitrary complex scales. Append only weights not already
included. For each appended map there is only one
nonconical sign prime, by the cited determinant results
and oddness. The preceding two-prime comparison excludes
this prime from every selected row of a different weight,
including all the preceding octagonal rows. For copies
of the same appended weight the single-weight complex
comparison in §6 or the [root-ray result](E8_ALL_ROOT_SCALES.md)
separates the primes up to opposite scales. This proves
triangular independence on the union. It also explains
why just knowing that two full sign fields differ would
have been insufficient without the one-prime property.

The octagon criterion is only sufficient. For instance
the Weyl ray has repeated geometric-sum factors, which
is why a separate argument is useful there.

## 4. Checks independent of the plane proof

I find no failure in the original fixed-axis argument
for its stated finite lists, including §6.

* Half-root differences under double sign changes give
  \(e_i\pm e_j\) in the first six slots. Projecting to the
  last two gives both basis vectors \(\eta,\beta\), using
  half-roots. Thus the extra reflection really leaves two
  components. For \(\omega_7\) differentiate
  \((P^2-P(t^2))/2\) to get \((56-2)12\) before adding
  36 at the positive pin. The negative pin has value
  \(4+5=9\). At \(p=3\) the leading \(\beta\) moment
  has valuation one. Its next coefficient still gains
  \(2e\) after evaluation relative to the initial coefficient
  before multiplying by \(N\), enough for strict comparison.
* At \(p=7\) the competing positive pin satisfies
  \(v(s)\le\max(2e-1,e+1/2)\) since the second stationary
  coefficient has valuation two. No small-root uniqueness
  on that competing pin is needed. In §5 the relative error
  \(O(p^{2e})\) improves to \(O(p^{3e})\) in the \(N\)-th
  power, and the second output term after normalization
  already carries \(p^e\). The secondary order is on a
  finitely generated multiplicative group, so complex
  scalings cause no real-order assumption.
* At an ordinary fold the local critical section can
  specialize over the chosen germ only if image germs
  agree. This continues to hold at intersections of
  different analytic branches by retaining the closure
  of the generic cycle over the specified smooth germ.
  The transverse second derivatives of the radial graph
  are \(DT_a/T_a^2\), by eliminating the transverse
  source coordinates. Multiplication by the axial value
  removes every common output scaling.

### Alternative elimination for the Weyl ray

For §6 of the axis proof put \(u=(1+s)/(1-s)\),
\(T=u^2,\ x=m^2\). Then
\(s\partial_s=(u^2-1)\partial_u/2\) and
\(V_0=29m-(Au+B/u)/2\), with \((A,B)=(57,1)\)
at the positive pin and \((33,25)\) at the negative pin.
Clearing unit denominators and multiplying the stationary
equation by its image under \(u\mapsto-u\) gives
\[
 J=\big[A(A+1)T^2+(3364x+2AB-58)T+B(B+1)\big]^2
      -116^2xT(AT+B)^2 .
\]
The three transverse obstructions become
\[
 H_+=2T+x-3,\quad H_D=12T^2+(17x-35)T+6,\quad
 H_\beta=(25x-43)T+18 .
\]
An independent polynomial-remainder check gives
\(\operatorname{Res}_T(H,J)=c(x-1)(a x^3-b x^2+d x-e)\)
with the following integers.

| pin | \(c\) | \(a\) | \(b\) | \(d\) | \(e\) |
|---|---:|---:|---:|---:|---:|
| \(+\) |4|24786793|173884435|374062971|226472401|
| \(-,D\) |432|7501164220285451|23199613288970537|23938229850335969|8240228392584387|
| \(-,\beta\) |4|897994875625|3548513680275|4611064431099|1956621856849|

To reproduce this without Sylvester determinants use
\(a_0^4J(-b_0/a_0)\) for \(H=a_0T+b_0\).
For \(H=a_0 T^2+b_0T+c_0\) reduce \(J\) to \(UT+V\)
modulo \(H\), and use
\(a_0^3(a_0V^2-b_0UV+c_0U^2)\).
These computations give the same contradiction at
\(m\ge840\) since \(T\) is a 29-adic unit, the resultants
are nonzero and bounded by \(10^{24}m^8<29^{2m}\).
In the high-cancellation case the leading derivative ratio
at the negative pin is \(-1/3\), a nonsquare modulo 29.

### Direct D7 alternant control

As a check independent of the tensor rule, I evaluated
the following exact polynomials for \(1\le k\le29\).
For a list \(L\) of seven shifted coordinates put
\[
 \mathcal A(L)=\sum_{i=1}^7(-1)^{i-1} T_{L_i}(v)
     \prod_{\substack{j<h\\j,h\ne i}}(L_j^2-L_h^2).
\]
This is the Weyl cosine alternant expanded in the first
row after canceling the six confluent rows at 1. Their
even powers give the displayed Vandermonde products.
The quotient for lists
\((k+6,6,4,3,2,1,0)\) and \((6,5,4,3,2,1,0)\)
agreed identically with
\[
 12\sum_{j=0}^k
 \left[\binom{k-j+11}{11}-\binom{k-j+9}{11}\right]U_j(v/2)
 -\binom{k+11}{10}-\binom{k+10}{10},
\]
where \(U_j\) is the Chebyshev polynomial of the second
kind. In each case the value at \(-2\) was positive and
the gcd with its first and second derivatives had degree
zero. Integer contents need not be one. This finite check
does not replace the all-\(k\) argument in §1.
