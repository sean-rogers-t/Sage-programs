# Independent review of the E6 edge substitutions

## Scope and conclusion

I checked the [curvature and lower-string argument](E6_ALL_EDGES.md)
on the 45 mixed supports, and the passage from the full character
at an outer active pair to the [angular pencils](E6_ALL_OUTER.md).
The deductions below concern factors regular in the lowering letters
with constant term one, after stripping monomials. At the one-mass
edges I use the angular-factor restriction of the
[vertex argument](E6_ALL_VERTEX.md). The initial review found a collision missed in the one-mass
argument. Section 4 gives the exact collisions and a proof that
handles them. With this repair the edge exclusions hold under
the stated inputs.

I kept the sign root \(-1\) separate throughout. The lower-string
proof uses \(1+\zeta\ne0\), and so does the outer-pair argument.
No exclusion of \(-1\) follows from these tests. The global
assignment of factors to the main prime, the other upper edges
and the passage to packet permutations are separate obligations.

Write \(d=d_i,\ x=t^{-\alpha_i},\ S=1+\cdots+x^d,\ T=S-1\).
Keep the notation \(I,J',R\) of the edge argument for the
inactive neighbors, other active nodes, and remaining angular
nodes. All differentiations take place before any substitutions
on the letters. Use the complex root Laurent ring after removing
the highest monomial, and center the other letters off \(R\)
on a finite torus cover as needed.

## 1. An independent angular-character check

The [review checker](tools/check_e6_all_outer_review.py) enumerates
the E6 roots as the reflection orbit of a single simple root.
It selects the mixed supports of size at least two by counting the
roots of active grade one. These are the tangent edge directions,
since for each active simple root the grade-one roots there form
its inactive Levi orbit, equivalently verified here by the usual
minuscule strings. More generally the extremal rays are the
inactive translates of active simple roots, obtained from the
chambers through the highest vertex. In E6 with two or more active
nodes the individual attachments are minuscule on every inactive
component. Indeed the components are chains or D4, with only
outer-node attachments in D4. This justifies the grade-one count.

For each pointed support \((S_{\rm active},i)\) it projects the
**negative** roots to the angular Dynkin labels by pairing against
the retained simple coroots. The characters for comparison are
obtained by type A interlacing. On a chain with Dynkin labels
\(\nu\) take the partition of their suffix sums followed by zero.
Choose every interlacing row, recording the successive differences
of row sizes as the vector-letter multiplicities. Consecutive
differences of these multiplicities give the weight in Dynkin
labels. Tensor the components. This enumerates every weight with
multiplicity and applies here because \(R\) has only chain components.

Write \(P_l\) for the attachment character of a mass \(l\)
and \(Q_b\) for the character of twice that highest weight when
\(b\in I\). Omitting mass monomials the reconstructed lowering-root
sums are as follows.

* A single mass \(l\) gives \(P_l\), multiplied by \(1+x\)
  if and only if \(l\) is adjacent to \(i\).
* Two copies of \(b\in I\) give \(x(\operatorname{Sym}^2P_b-Q_b)\).
  Also \(\bigwedge^2P_b\) is the sum of characters obtained by
  subtracting one simple root at each attachment from the doubled
  highest weight.
* Distinct \(b,l\in I\) together give \(xP_bP_l\).

This independently checks the precise truncation of the root
identities for shortened arms. In the Weyl numerator grouped over
the Levi \(i\sqcup R\), the single inactive reflection subtracts
\(S_{d+1}P_b\) from \(S(1+x)P_b\), leaving \(TP_b\). For a
nonreal \(\zeta^d=1\), at second order the pure \(b\) term is
\[
 \begin{aligned}
 &(1+\zeta+\zeta^2)\operatorname{Sym}^2P_b+
   \zeta\bigwedge^2 P_b+\zeta(\operatorname{Sym}^2 P_b-Q_b)\\
 &\quad -(1+\zeta)^2P_b^2+
         (1+\zeta+\zeta^2)\bigwedge^2 P_b
   =-\zeta Q_b.
 \end{aligned}
\]
The last summand is the contribution from a word \(s_b s_k\)
at an angular neighbor. In the mixed row the scalar is
\((1+\zeta)^2+\zeta-2(1+\zeta)^2+(1+\zeta+\zeta^2)=0\).
For these truncations, the positive roots in the prefix inversion
set of a minimal left Levi representative are all outside the
Levi. The deficit is their sum weighted by the shifted labels
in the word. Thus length at least three cannot occur here,
nor a reflection at \(i\) whose shifted label is at least four.

## 2. Edge restriction and curvature

At cost zero on \(i\) and distinct generic positive costs elsewhere,
the [greedy rule](WALL_DET_NEWTON.md) uses four transverse paths
and two positions of the free edge. More explicitly, in each
nonzero determinant term the four transverse deficit positions
spend the minimum costs already. The remaining two weights must
be supported on the edge itself. Summing their squared index
differences gives \(W=S\partial^2S-(\partial S)^2\) for
\(\partial=x\,d/dx\). A path from another active node cannot
continue through an inactive neighbor of \(i\) since it would
cost strictly more there. Therefore the only other candidate
factors are \(T,S,1+x\).

With the angular variables free, give each mass cost one.
The degree-four determinant term uses the two edge positions
as before. Projecting the other four columns modulo those
positions gives the restriction of the mass Hessian to
\(\ker h\), where \(h\) is the vector of transverse heights.
At every fixed mass degree each selected term uses the same
product of edge polynomials. Since the zeroth mass coefficient
of a normalized factor divides this entire initial, it divides
each of its mass coefficients. In particular it divides one
nonzero product of a polynomial in \(x\) and a Laurent polynomial
in the angles. The angular factor can be taken nonzero at the
identity, by positivity of the full mass moment with positive
coefficients. Unique factorization gives separation. In the
original variables specialization to zero angular letters does
not lose the edge polynomial because the factor was normalized
with constant term one. Thus the edge multiplicity persists both
generically and at the angular identity.

At a curvature root put \(p=\partial\log S\). To check the form
of the shear, write the first ratios in \(f/S\) as
\(L_l=T/S,1+x,1\), as appropriate. At the angular identity the
first-order mass block of the Hessian of \(\log f\) is the
diagonal of the masses after including these ratios and the
dimensions. The angular rows decouple there. Subtracting
\(\partial\log L_l\) times each mass row and column kills the
first-order mixed entries. In the residual rank-one addition
the edge coordinate is now
\[
 \Delta=p-a+\sum_l a_l\partial\log L_l.
\]
With mass scale \(\epsilon\) and logarithmic edge displacement
\(\epsilon h_1\), the edge diagonal of the sheared log Hessian
is
\(\epsilon((\partial^2p)h_1+\sum m_l\partial^2\log L_l)\)
to first order. The rank-one determinant formula adds exactly
\(\Delta^2/(\sum a_l^2/m_l)\) to the expression in parentheses
upon division by the leading mass cofactor. For two or more
masses this has a pole on the mass torus if \(\Delta\ne0\),
while the first Taylor displacement of a simple edge root of a
polynomial factor is linear. For just one mass the contraction
on varying the angular torus is \(P-(DP)^t(D^2P)^{-1}DP\).
At the radial poles of the outer argument, \(DP\) is radial and
nonzero. The defining factors at 24 are in the specified
orientation and are nonzero there. No angular factor is needed
at 13 or 56.

Finally with \(n=d+1,\ v=S/n\) the expression for \(\Delta\)
is exactly
\[
 \frac{-v(v-1)}{(v+1)(v^2-2nv+1)}
 \big[(a-n)(v+v^{-1})+2a-(n+1)c_0+n^2+1\big].
\]
Here \(a=a_i,\ c_0=\sum_{b\in I}a_b\).
The remaining rationality argument uses
[the curvature root calculation](WALL_EFFECTIVE.md), §3.
The only rational possibilities are \(4,7\) for \(v+v^{-1}\)
at \(n=3,5\), respectively. Both require \(3a-2c_0=d-1\).
Writing \(b_0=2a-d-c_0\) gives \(3a-2c_0=2d-a+2b_0\).
If \(b_0=0\) this is below \(d-1\) by \(a>n\).
If a neighboring active node \(k\) occurs then
\(2b_0\ge2a_k>a\) by its own Cartan equation, excluding equality.

## 3. The two orders in the shorter-string argument

Take a nonreal root of \(T\), and use the two scales
\(\epsilon p_b,\epsilon^2q_j\) of the edge proof. Write \(E\)
for the vector space of \(p\)-mass and incident angular
directions. Let \(e=\dim E\) and \(K=\ker h\), of dimension four.
The projection \(K\to E\) is onto since there is at least one
other active node whose mass can absorb a prescribed value
of the height. Put \(K'= \ker(K\to E)\).

Before moving the edge, work near \(\zeta\) with \(x\) free.
In \(D^2\chi/\chi\) use the edge direction and a transverse
direction of height one as a pivot. Its determinant at
\(\epsilon=0\) is \(\partial^2\log S\), a unit.
On \(K\) the degree-one Schur term is the pullback of
\((T/S)D^2U\) from \(E\). It vanishes on \(K'\). Restricted
to \(K'\) the degree-two term comes solely from the active
masses \(q_jP_j\) with their ratios \(L_j\). Pure \(p\)-terms
vanish there, and the coupling to the pivot on \(K'\) is
already of order two. Choose the \(p\) and the scaled \(q\)
positive and angular values positive. The two moment forms
are positive definite on \(E,K'\) respectively by spanning.
These observations certify that the original leading order
is \(e+2(4-e)=8-e\) and its coefficient vanishes to order
**exactly \(e\)** in \(x-\zeta\).

On moving \(x\) as in the edge argument all Schur entries
on \(K\) have order at least two. At the limit the inverse
pivot has first entry \(1/(\partial^2\log S)\). The degree-one
pivot coupling is only in the edge direction and equals
\((\partial T)DU\). Thus the correction on dividing by
\(\zeta\epsilon^2\) is
\[
             -\frac{(\partial T)^2}
                          {\zeta\,\partial^2\log S}DU(DU)^t
                     =\frac d{d+2}DU(DU)^t .
\]
The direct Schur terms give exactly the displayed pencil (3)
of the edge proof by §1 above. Its degree in the displacement
\(z\) is \(e\) by the two nonsingular forms. Thus the new
order is eight, attaining the maximum possible increase \(e\).

This order argument works factor by factor. Namely after
stripping each original leading power of \(\epsilon\), if the
remaining constant coefficient has order \(l\) at \(x=\zeta\),
then substituting \(x=\zeta\exp(\mathrm{const}\cdot\epsilon z)\)
produces order at most \(l\) by the term of degree \(l\) in \(z\).
The increases add and the upper bounds add. Since equality holds
in the product, each factor attains its bound. For a normalized
factor the original power is zero, and the leading coefficient
in \(z\) is independent of both families of masses by §2.
Each power of a \(q_j\) costs two units of the order. Hence the
coefficient at \(l-k\) in the resulting monic polynomial has
degree at most \(\lfloor k/2\rfloor\) in a common scaling of
the \(q\)'s.

## 4. Constant roots and the height check

Here is a second way to perform the spectral step. Absorb the
nonzero complex edge multipliers into \(q\), choose all resulting
masses and angular letters positive, and multiply the resulting
active form by \(\tau>0\). The form is positive definite on
\(K'\). Eliminating \(K'\) gives its positive semidefinite Schur
form \(B\) on \(E\). By minimization the kernel on \(E\) consists
exactly of the \(p\)-mass and private angular directions satisfying
the \(p\)-height equation. Indeed all \(q\) directions and all
angles incident with \(q\) must vanish to give zero. Nothing
else enters that sum of positive squares.

By congruence using \(D^2U>0\) the eigenvalue problem reduces
to that of a real symmetric \(H-\tau B_1\), \(B_1\ge0\).
Each ordered eigenvalue differs from that of \(-\tau B_1\)
by at most \(\|H\|\), by the Rayleigh quotient. On the other
hand all roots of the monic factor are \(O(\sqrt{\tau})\)
by rescaling its variable by \(\sqrt{\tau}\). They must thus
stay bounded as \(\tau\to+\infty\). Its polynomial coefficients
are bounded and therefore constant. For a constant eigenvalue
\(z\), the determinant equation holds also at \(\tau=i\).
Taking the imaginary part of the Hermitian pairing of a kernel
vector with its equation gives \(v^*B_1 v=0\), hence \(B_1v=0\).
This avoids choosing differentiable eigenvectors when there
are coincidences. Transforming back gives precisely the
common-kernel condition of §4 of the edge argument.

One may specialize the shared angular letters to the identity.
Indeed the common-kernel condition is closed on the positive
locus. One can normalize the vector to norm one and take a limit,
with the possible eigenvalue bounded since \(D^2U\) stays positive
definite. At these angular values all shared angular directions
are orthogonal to the others in the pencil by Weyl invariance.
They are already excluded from the common kernel.

The checker finds 100 edges with inactive neighbors and 36
private angular components, among 136 active edges in the 45
supports. The maxima of the two left sides of (4) in the edge
proof are \(5/6\) and \(1\). They can also be bounded directly.
Writing \(p=|I|\), at most \(4-p\) angular nodes remain.

* For three arms there is at most one A1. The worst list of mass
  coefficients \(k_j\) is \(4,4,3\), giving angular coefficient
  \(r=2\) on the last arm.
* For two arms the extremal lists to check are \(3,3\),
  \(4,8/3\) and \(4,9/4\). These come from two separate A1
  attachments, one defining A2, or two A1 attachments on one
  arm. The second left side is at most \(11/12\).
* For a single arm \(k\ge2\). With three angular nodes the
  possibilities using all three on that arm are the defining
  A3, exterior-square A3 or a tensor of defining A1 and A2,
  giving \(5/2,20/9,2\). An arm has at most two attachments.

For a defining component of size \(N\), its factor in \(k/4\)
is \((N+1)/(2N)\) before multiplication by other components.
The exterior-square factor is \(20/36\). The private components
are all defining of size two or three, and two private components
on an arm have distinct sizes, verified by the same finite
diagram test.

At the identity the center roots are simple for generic masses
by the irreducible center determinant of the edge proof. Its
primitivity follows since no \(t_j\) divides the coefficient
of \(z\), while the constant is a nonzero multiple of their
product. Every eigenvector has nonzero height pairing, since
a generic failure would extend by conjugacy to a basis. The
private angular roots on distinct arms are distinct for general
masses. On the same arm the two sizes give different \(r\)'s.
For two or more arms they miss the center roots by irreducibility.


**One-mass correction.** The assertion that (4) alone separates
the private roots from the center root for one mass would be
false. The unique center root is \((k-c)m\) with \(c=d/(d+2)\).
Collision means \(c=k-r\). In the following table add also each
diagram mate.

| Support | Edge | Private size \(N\) | \(k\) | \(r\) | Colliding edge label \(d\) |
|---|---:|---:|---:|---:|---:|
| 13 | 3 | 2 | 2 | \(4/3\) | 4 |
| 13 | 3 | 3 | 2 | \(5/4\) | 6 |
| 12 | 2 | 3 | 2 | \(5/4\) | 6 |
| 136 | 3 | 2 | \(9/4\) | \(3/2\) | 6 |

Here is the repair and a verification of the perturbation in
both cases. Perturb **all** private components with a common
small parameter and respective traceless log directions
\(\delta\) with distinct coordinates. The compressed diagonal
perturbation at a private root has simple eigendirections.
Indeed the defining and symmetric-square second and third
moments are in ratios \(N+2,N+4\), by summing the weights
\(e_i+e_j\) with \(i\le j\) on the traceless space. Thus the
first angular variation relative to its mass form at the
root \(r m_s\) is
\[
              -\frac{2r m_s}{N+2}\,
                    \operatorname{diag}(\delta)\big|_{\sum v_i=0}.
\]
For size two the space already has dimension one. For size
three a traceless vector with distinct real entries gives two
distinct eigenvalues. Every limiting eigendirection \(v\)
satisfies \(\delta^tv\ne0\). Otherwise the uncompressed diagonal
would have a traceless coordinate eigenvector. These claims can
equivalently be read from the first Schur term on the repeated
eigenspace after eliminating its invertible complement. The
simple roots of that term lift analytically by the implicit
function theorem. Perturbations on other components do not enter
that first term since each defining character has vanishing
linear variation at the identity.

With one mass the height equation forces its coordinate to be
**exactly zero**. Normalize \(m_s=1\). Delete the mass row and
column and solve only the private angular equations first.
The simple splitting just proved applies there even in the
collisions of the table. The missing mass equation now has
first variation
\[
                          (c-r)\,\delta^t v/N ,
\]
because the mixed derivatives from \(zU\) and \(-V\) give
\(r-2r=-r\) in these units, while the outer product gives \(c\).
All unperturbed angular-to-mass entries are zero, so variation of
the angular eigenvector contributes nothing in this equation.
By (4) \(r\ge1>c\), a contradiction. This treatment needs no
inverse at a possibly singular center block.

For at least two masses the inverse is legitimate generically.
Normalize \(m_s=1\) and divide the first-order mass correction
\(w\) by \(\delta^t v/N\) as in the edge proof. For
\(t_j=r-k_jm_j\), \(D=\sum m_j/t_j\), the mass equations give
\[
 w_j=\frac{r[ j=s]}{t_s}-\frac{c(1+m^tw)}{t_j},\qquad
 1+m^tw=\frac{2r-k_s}{t_s(1+cD)} .
\]
Consequently the numerator of the height pairing after clearing
\(t_s(1+cD)\) is
\[
         a_s r(1+cD)-c(2r-k_s)\sum_j a_j/t_j .
\]
Sending the other masses to infinity gives
\[
                 a_s r\left(1-c/r-c\sum_{j\ne s}1/k_j\right)>0
\]
by (4). Thus the pairing is generically nonzero. The center
eigenvectors themselves have nonzero pairing already at order
zero. This rules out the required common kernel in all cases.

## 5. Nonreal upper roots at the three pointed outer edges

At \(13,i=1\), \(56,i=6\) and \(24,i=2\) let \(j\) be the other
active node. For this section use \(n=d_j+1\) and \(m=d_i+1\).
Write \(y\) for the centered \(j\)-letter and \(P,Q_{\rm red},
Q_{\rm blue}\) for the characters of the
[outer pencil proof](E6_ALL_OUTER.md). Take \(\zeta^m=1\)
with \(\zeta\ne1,-1\). Group the shifted Weyl numerator over
the Levi obtained by deleting \(j\).

A minimal left coset representative \(w=s_{l_1}\cdots s_{l_k}\)
has every prefix inversion root
\(s_{l_1}\cdots s_{l_{a-1}}\alpha_{l_a}\) outside this Levi.
Indeed they are positive roots made negative by \(w^{-1}\),
which preserves positivity of the Levi roots. The shifted deficit
is the sum of these roots with coefficients \(d_{l_a}+1\).
Every nonidentity word therefore begins with \(s_j\), of cost
\(n\) in the \(j\)-letter. Each further step costs at least one.
A second reflection must be adjacent to \(j\), otherwise it
commutes to the left. Its cost is \(m\ge3\) at \(i\), or one
at an angular neighbor \(b\). Hence through grade \(n+1\) the
only additional words are \(s_j s_b\), of deficit
\((n+1)\alpha_j+\alpha_b\).

The three resulting terms of the Levi numerator after division
by its denominator are precisely
\[
 S_{d_i}(x)-y^n S_{d_i+n}(x)Q_{\rm red}
          +y^{n+1} S_{d_i+n+1}(x) Q_{\rm blue}
              +O(y^{n+2}).
\]
The remaining reciprocal denominator starts with \(1+y(1+x)P\).
Thus at \(\zeta\) the first surviving term is
\(\gamma y^s Q\), with
\[
 (s,\gamma,Q)=
 \begin{cases}
 (n,-(1-\zeta^n)/(1-\zeta),Q_{\rm red})&\zeta^n\ne1,\\
 (n+1,1,Q_{\rm blue})&\zeta^n=1 .
 \end{cases}
\]
These are the actual irreducible-character layers. In particular
the blue row has equal nonzero coefficients on both tensor terms.

Use \(x=\zeta\exp(y^{s-1}w)\) and put
\(\beta=\partial S_{d_i}(\zeta)\ne0\). This time use the
Hessian divided by the **highest monomial**, since the normalized
character itself vanishes on the edge. In directions \(x,y\)
the limiting pivot has lower-right entry zero and mixed entry
\(-a_j\beta\), a unit. Its inverse first entry is \(O(y^{s-1})\)
since the bottom diagonal of the pivot is of that order.
The two angular couplings have orders at least \(1,s\)
respectively. The Schur correction therefore starts only in
order \(s+1\). The direct angular block at order \(s\) is
\[
           \beta w(1+\zeta)D^2P+\gamma D^2Q .
\]
At \(s=2\) any additional order-two Taylor term in the edge
string is independent of the angles and has zero angular Hessian.

Before moving the edge the order in \(y\) is four, with leading
coefficient proportional to
\(W(x) S_{d_i}(x)^4(1+x)^4\det D^2P\).
This coefficient has order four at \(\zeta\). The moved order
is \(4s\) by the displayed block. As in §3 the bound on each
factor is attained, now with a cost \(s-1\) per edge displacement.
Thus any normalized factor with the edge root gives a monic
factor of positive degree of the angular pencil after inverting
the leading angular coefficient. At 13 or 56 it is a Laurent unit.
At 24 it may involve the defining characters at the first nodes
\(3,5\) by the vertex proof. The localized version of the outer
proposition applies in all three cases.

## Reproduction and limits

From the borel directory run

~~~sh
python -B tools/check_e6_all_outer_review.py
python -B tools/check_e6_all_outer.py
~~~

The diagram checks are finite and independent of the labels.
The dependence on the unbounded parameter in the last step
is checked by the recurrence in the outer proof. The geometric
and spectral arguments above are deductions on paper. The linked
antecedent project results remain inputs to this internal audit.
