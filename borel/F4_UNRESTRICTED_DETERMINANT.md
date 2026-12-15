# The regular F4 determinant without label conditions

See the [independent audit](F4_UNRESTRICTED_AUDIT.md) and the [signed plane proof](F4_JOINT_BRANCH.md) of oddness and joint independence.

## Theorem

For every strictly dominant highest weight of \(F_4\), the determinant
of the log-coordinate Hessian of its irreducible character is
\(\Theta^2 K\) up to a Laurent unit. Here \(K\) is reduced irreducible
even on every connected torus cover. With the numbering \(1,2,3,4\)
from the long end and shifted labels \(P_i=\lambda_i+1\ge2\), set
\[
 m_L=\gcd(P_1,P_2,P_3,P_4),\qquad
 m_S=\gcd(2P_1,2P_2,P_3,P_4).
\]
Use \(m_\alpha\) according to length. Then up to units the removed
string factor is
\[
       \Theta=\prod_{\alpha>0}
               (1+t^{-\alpha}+\cdots+t^{-(m_\alpha-1)\alpha}).
\]
Its components map into root lines under the character log gradient.

Consequently the Springer–Cayley inverse permutation group in this
range is **symmetric**, by the [alternating theorem](REGULAR_ALTERNATING_THEOREM.md)
and the [F4 odd meridian](F4_WEYL_PARITY.md). The center and
effective deck group are trivial. As in those arguments this holds
over all three bases. This is a project deduction, with Weyl's
character formula as the classical input. It does not assert that
the number of folds over the branch equals one or treat arbitrary
weights on chamber walls.

We use the reduction in the [three-node proof](F4_THREE_NODE_DETERMINANT.md),
its [double-bond predecessor](BC_EDGE_GCD_DETERMINANT.md), and the
[two-row calculation for B and C](BC_SPECIAL_END.md). The new
argument concerns a possible factor visible on one length whose
shifted labels, together with the adjacent label of the other
length, are all compatible at a root of unity. The incompatibility
only appears at the opposite endpoint. We use the **other three-node
face**, on which the chosen center becomes the special end of a
classical diagram, and keep one of its vector letters free.

## 1. Reduce the possibilities

Write \(f=t^{-\lambda}\chi_\lambda\) in the inverse simple-root
coordinates. As in the preceding proofs, the vertex, winding and
string arguments reduce to excluding every edge degree of a
putative extra normalized product \(\mathcal A\). This is a
polynomial with constant one, dividing the residual determinant
after monomial normalization. We use the [face rule](ADE_REGULAR_DETERMINANT.md)
including the orbit-hull description. In particular, on retaining
a set \(I\) of nodes and setting the others to zero, the face
of \(f\) is the normalized subsystem character \(g\), and
\(\mathcal A_I\) divides, up to monomials, each of
\[
       \frac{g^4}{\Theta_I^2}\det D_I^2\log g
                        \prod_{j\notin I,\ j\ne s} L_j^I ,
                         \qquad s\notin I.                     \tag{1}
\]
Here \(D\) uses log variables and \(g L_j^I\) is the first
coefficient in coordinate \(j\). These layers are given by the
denominator roots since a positive numerator deficit cannot be one.
The face polytope up to translation is the orbit hull with labels
the relevant edge degrees.

Choose a center \(x\) (node 2 or 3). Write \(y\) for the same-length
endpoint, \(z\) for the other center and \(u\) for its endpoint.
Use \(P,p,q,h\) respectively for the corresponding shifted labels
and \(b_x,b_y,b_z,b_u\) for the positive simple-root coefficients
of \(\lambda\). Also
\[
   m=-\langle\alpha_z,\alpha_x^\vee\rangle
    =\begin{cases}1&x\ \text{long},\\2&x\ \text{short}.\end{cases}
\]
Here the letters double as the inward simple coordinates.
From the cited edge proofs we have the following facts without
any gcd assumption.

* All possible roots are genuine, meaning roots of the shifted
  edge string beyond the removed string. In particular this
  uses the separate nongenuine shared-layer exclusion.
* A nonreal root at an endpoint is impossible if the adjacent
  label is incompatible. Otherwise it propagates with the same
  multiplicity to the center. For a nonreal candidate \(\zeta\)
  at a center the double-bond proof excludes \(\zeta^{mq}\ne1\)
  and the three-node proof excludes
  \(\zeta^{mq}=1,\ \zeta^p\ne1\). These are exactly their **local**
  hypotheses. Thus any remaining nonreal root has
  \[
            \zeta^P=\zeta^p=\zeta^{mq}=1,\qquad
                          \zeta^{mh}\ne1.                      \tag{2}
  \]
  It persists as an exact binomial to full multiplicity on the
  same-length face \(x,y\), with its Weyl translates, by the
  same propagation argument.

For clarity, whenever copies of an exact edge binomial persist
on a two-node face, divide also by its full family under that
face Weyl group, taking reciprocal roots with their multiplicities.
This is polynomial after normalizing at the vertex. For one length
the product takes the relevant edge polynomial along every positive
root of that length. Its centered polytope is the orbit hull
with precisely the degrees being removed on that length. Indeed
the highest vertex is obtained by maximizing each segment in
the same chamber, and simple reflection changes only the
corresponding segment orientation. Thus by adding support functions
of products one subtracts exactly those degrees from the face
polygon, retaining Weyl symmetry up to monomials. This also
explains why one may use triangle and reversal tests on a residual
face polynomial even when unrelated exact binomials occur.

## 2. Persistence across the double bond

Let \(\zeta\) be any remaining nonreal center candidate. We
also include a genuine sign candidate at the long center when
\(q\) is even. We need only the compatibility
\(\zeta^{mq}=1\) in this section. We show that every copy persists
as the exact binomial \(x-\zeta\) on the central face \(x,z\).

This face is \(C_2\) with \(x\) the special end for long \(x\),
or \(B_2\) with \(x\) special for short \(x\). Use the notation
of [the special-end proof](BC_SPECIAL_END.md) here with
\(\delta=2\) or \(1\) respectively. Thus
\[
       x=t_0^{-\delta},\qquad z=t_0/T,\qquad
       a^{-\delta}=\zeta,\qquad E_0=\delta P/2,\qquad E_1=E_0+q .
\]
Choose \(t_0=a\) at the candidate. We have \(a\ne\pm1\),
\(a^{2E_0}=a^{2q}=1\). In the two sine columns of the numerator
the \(a\)-row vanishes identically, so the face character has
the exact factor \(x-\zeta\). Locally
\[
                      g=(x-\zeta)V,\qquad V\ \text{a unit}.
\]
The first \(z\)-layer of \(V\) relative to its edge is
\(L_z(x)=1+x\) for long \(x\), \(1+x+x^2\) for short \(x\).

Apply (1), omitting \(y\). The remaining layer \(L_u^I\)
is one at \(z=0\). The string factor is a unit near this edge
point by genuineness. Write \(H=D^2\log g\) on the face. Here
\[
 H_{xx}=-x\zeta/(x-\zeta)^2+O(1),\quad H_{xz}=O(z),\quad
   \mathcal C=\frac{H_{zz}-H_{xz}^2/H_{xx}}{z}=L_z(x)+O(z).
\]
Thus after removing the inessential factor \(z\), the tested
expression is \((x-\zeta)^2\mathcal C\) times a unit.
If \(L_z(\zeta)\ne0\), persistence follows.

Otherwise the only further possibility is a simple root \(x_1(z)\)
of \(\mathcal C\). It is distinct from \(\zeta\) for generic
small \(z\). Indeed \(V(\zeta,z)\) after dividing by its value
at zero begins \(1+c z^j+\cdots\) with \(c\ne0\). This is the
pure-layer calculation in §3 of the special-end proof. For
long \(x,\zeta=-1\) it gives \(j=2\) when \(q=2\), with
\(c=-1-2/P\), and \(j=4\) otherwise. For short \(x\)
at a primitive cube root it gives \(j=3\).
Thus \(x_1-\zeta\sim-j^2 c z^{j-1}/L_z'(\zeta)\).
We exclude this moving root by a transverse test.

At \(x=x_1(z)\) put
\[
 k=D_z-(H_{xz}/H_{xx})D_x,\qquad
      d=(b_{xz}-D\log g)(k)=b_z+O(z).
\]
Indeed \(k\) spans the face log-curvature kernel and its \(D_x\)
coefficient is \(O(z(x_1-\zeta)^2)\). Suppress the face index
on \(L_y,L_u\). Set \(y=\epsilon Y,\ u=\epsilon U\), with
\(z\) fixed general and small. Divide the full Hessian by the
character, giving
\[
                  D^2\log f+(b-D\log f)(b-D\log f)^t .
\]
At the indicated point its constant matrix has rank two, with
null directions
\[
           n=b_u D_y-b_y D_u,\qquad k'=k-(d/b_u)D_u.
\]
The first entry in direction \(nn\) is
\(R=b_u^2 L_yY+b_y^2 L_u U\).
The squared term contributes nothing to the first-order matrix
on these directions. Thus on the line \(R=0\) the first mixed
entry from the log Hessian is
\[
    b_uY\left(k L_y+
               \frac{b_u}{b_y}\frac{L_y}{L_u} kL_u
                   -\frac d{b_y}L_y\right).                    \tag{3}
\]
For short \(x\) this is nonzero since \(L_y(\zeta,0)=1+\zeta\ne0\),
\(L_u(\zeta,0)=1\) and both \(k\)-derivatives tend to zero.

For long \(x,\zeta=-1\) the root list gives
\[
      L_y=1+x+xz+(x+x^2)z^2,\qquad
      L_u=1+z+xz+xz^2.
\]
These are the two normalized fundamental characters on this
\(C_2\) face, also read by expanding their vector letters.
Write \(c_1=4(1+2/P)\) if \(q=2\), zero otherwise. Since
\(x_1=-1+c_1 z+O(z^2)\), we have \(kL_y=-z+O(z^2)\) and
\(L_y=(c_1-1)z+O(z^2)\).
Also \(b_z/b_y>1\), by comparing rows
\((4,8,6,3)\) and \((2,3,2,1)\) in the ordinary labels.
Thus \(-1-(b_z/b_y)(c_1-1)\ne0\), proving nonvanishing in (3).

Consequently at \(x=x_1\) and \(R=0\) the order-two determinant
coefficient is nonzero. It uses the invertible complementary
minor times minus the square in (3). But for variable \(x\)
the order-one coefficient is a unit times
\((\det H)R\), by using \(n\) and eliminating the extra
\(D_u\)-direction from the rank-one term. Its derivative at
the simple curvature root therefore vanishes on \(R=0\).
If \(\mathcal A\) selected this root on the face, its implicit
continuation in \(y,u\) at fixed general \(z\) would be analytic,
hence would have a linear first coefficient in \(Y,U\). It could
not make the order-two coefficient zero on that line. This is
the desired exclusion. We have proved persistence, also for the
compatible long sign candidate.

## 3. Deal with any incompatible sign and factor the central face

Remove the already persistent nonreal factors on each same-length
two-node face. Apply the sign checks of the [three-node proof](F4_THREE_NODE_DETERMINANT.md)
to these residual face polynomials. We give the dependencies
explicitly.

* At an endpoint or at the short center all selected sign slopes
  vanish by the single-zero-layer calculation there. This edge
  calculation uses genuineness and has no gcd hypothesis.
  Dividing out the other factors leaves these local slopes unchanged.
  A positive residual edge degree next to zero on its same-length
  pair would instead need nonzero slopes along that neighboring axis,
  with product one by the triangle test. Thus neither short
  position can have a sign degree. Indeed if both had one then
  both their labels would be even and the sign would not be genuine.
* On the long pair a sign degree must likewise occur at both
  positions or neither. Positivity at just the endpoint is excluded
  as above. Positivity at just the long center is excluded by the
  same triangle/pure slope test from the three-node proof, including
  its only exceptional triangle with \(P=8,p=2\).
  For that case the residual triangle itself must divide (1),
  since it divides the original face. The test at
  \(x=-1/3,\ y=2\), omitting \(z\), is unchanged.
* With both long degrees positive, \(P,p\) are even. If \(q\)
  were odd, remove the nonreal central-face factors by §2.
  The central polygon then has degree only at the long center,
  all at its sign root. The final F4 sign check in the
  [double-bond proof](BC_EDGE_GCD_DETERMINANT.md) applies.
  Indeed (1) gives the same nonvanishing on \(x=-1\) since
  \(q\) is odd, and it passes to the residual face. Reversal
  then needs every slope on the \(z\)-axis to be nonzero.
  The removed factors are units at that edge point, so the
  same shared-layer quadratic, including its \(p=q=3\) check
  if needed, excludes this. Thus only even \(q\) need be kept.
  Genuineness now implies odd \(h\).

In particular **every** remaining center root, including a sign,
satisfies (2). Any remaining endpoint degree implies some center
degree. On the central face every center multiplicity persists
as an exact binomial by §2. Hence this face is exactly the
product along positive roots of the two respective edge
polynomials. Indeed division leaves a point polygon.

Fix one surviving center root at \(x=\zeta\) of multiplicity \(l>0\).
For the vector letters of §2, consider the coefficient of
\((\log(t_0/a))^l\) in this central face at \(t_0=a\), as a
function of \(T\). Its zeroes on the torus are all in
\(\mu_{M_0}\), where \(M_0=2E_0=\delta P\).
Here is the reason. The \(x\)-length directions use
\(t_0^{-\delta},T^{-\delta}\) and their roots have orders
dividing \(P\). The other length uses \(t_0/T,1/(t_0 T)\).
At that center (2) in its own numbering requires each root
order to divide \(\delta P\), since the reverse Cartan
multiplier is \(\delta\). This proves the assertion by
\(a^{M_0}=1\).

## 4. Two possible motions, one selected at most

Keep \(T\) general. The three-node subsystem obtained by dropping
\(y\) is \(C_3\) for long \(x\) and \(B_3\) for short \(x\),
with vector variables \(t_0,T,t_2\) and the further coordinate
\(u=T/t_2\). Put
\[
         s=\log(t_0/a),\qquad w=1/t_2,\qquad
                          y=\epsilon Y,\quad w=\epsilon W.
\]
Apply §§4–5 of the [special-end proof](BC_SPECIAL_END.md)
with \(T\) free and two small variables \(y,w\).
Here are the expansions and the check of its hypotheses in
this different ambient diagram.

Use the functions there at \(u\) of that note replaced by
\(a\), \(P_1=q\). In full notation,
\[
 \begin{gathered}
 p_j(t)=t^{E_j}-t^{-E_j},\quad
 E_0=\delta P/2,\quad E_1=E_0+q,\quad E_2=E_1+h,\\
 A(T)=\frac{p_0(T)}{b(T)(T+T^{-1}-a-a^{-1})},\qquad
 B(T)=\frac{p_1(T)-(E_1/E_0)a^q p_0(T)}
                      {b(T)(T+T^{-1}-a-a^{-1})},\qquad
 b(T)=T^{\delta/2}-T^{-\delta/2}.
 \end{gathered}
\]
Write \(H_A,H_B\) for their second log derivatives of the
log, e.g. \(H_A=(T\partial_T)^2\log A\).
By (2), \(p_2(a)\ne0\). The zero \(s_0\) of the normalized
character satisfies
\[
            s_0=\epsilon^h S_0+O(\epsilon^{h+1}),
               \qquad S_0=C W^h A(T)/B(T),\quad C\ne0 .         \tag{4}
\]
Indeed at \(x=\zeta\) all zero-\(u\)-degree numerator terms
sum to zero even with \(y,z\) free. In the subsystem \(y,x,z\)
the shifted weight pairs with every coroot of the center's length
in multiples of the order of \(\zeta\), by (2). For a short center
this uses that coefficients on long positions in those coroot
expansions are even. Thus pairing numerator terms by reflection
at the center proves the vanishing. Positive \(u\)-exponents
are at least \(h\) by ordinary reduced-word deficits.
Consequently **\(s_0\) is divisible by \(w^h\)** and its first
coefficient in (4) can be computed with \(y=0\). This is
exactly the first surviving minor of the three-node signed
alternant, as in (8) of the special-end proof with its first
incompatibility in position two.

Normalize the full character as \(y^{-b_y}w^{-b_u}\) times
an analytic function of \(s,T,y,w\) near the face, allowing
local units in \(t_0,T\). Its \(s\)-derivative at the zero
is, up to nonzero constants and a monomial in \(T\),
\[
          B(T)\big[1+\epsilon(D_y Y+D_w W)+O(\epsilon^2)\big],
\quad
 D_y=L_y^I(\zeta,a/T),\qquad D_w=T L_u^I(\zeta,a/T) .          \tag{5}
\]
Indeed the leading derivative is from the same two columns
as in (5) of that proof, and \(h\ge2\). The relative first
layers at the zero are the usual face layers since
differentiating the unit there contributes nothing at these
orders. Both are nonzero for general \(T\). For \(L_y^I\)
this uses \(1+\zeta\ne0\) or the explicit long sign expression
in §2. In particular (4)–(5) have precisely the needed leading
angular derivatives. The change to \(\log T,\log y,\log w\)
and \(s\) is linear in logs, up to translation.

We explain exactly the reduction to the two-motion test.
The small-variable height vector is \((b_y,b_u)\), with both
entries positive. The competing monomial exponent vector
\((0,h)\) is never proportional to it. In (2)–(3) of the
special-end proof take \(v=s-s_0\). The mixed column has limiting
last two entries \((-b_y,-b_u)\), selecting a one-dimensional
subspace \(K\) perpendicular to these in the small variables.
The regular angular Hessian has leading first entry \(H_B\)
and first small block
\(\epsilon\mathcal D\), \(\mathcal D=\operatorname{diag}(D_y Y,D_w W)\).
For the implicit displacement the leading Hessian after division
by \(\epsilon^h S_0\) is
\[
       \ell\ell^t+(H_A-H_B)e_Te_T^t,\qquad
       \ell=(T\partial_T\log(A/B),0,h)^t .
\]
Thus the two forms on the constrained plane are independent.
The possible errors of order \(h+1\) in (4) are harmless here.
There is **no** common kernel of these forms that would need a
further order. The optional monomial in (5) may change the
first entry of the mixed column but affects neither the independence
nor the test.

By the pivot calculation there, exactly two small roots occur,
counted with multiplicities. Equivalently the general-\(v\)
determinant after division by its common small-variable order
has order two at \(v=0\) in the limit, with leading factors
\(H_B\) and \(\mathcal D|_K\) both generically nonzero.
The fast root at order \(h-1\) has coefficient
\[
             S_0\frac{h^2 b_y^2}{b_u^2 D_y Y+b_y^2 D_w W}.
\]
It cannot be selected by \(\mathcal A\), since its uncanceled
pole in the directions would appear in the first coefficient
of the sum of the selected roots at that fixed \(T\).
The remaining root has coefficient at order \(h\) in \(s\)
\[
                            S_0 H_A/H_B .                     \tag{6}
\]
Indeed on the constrained plane the determinant at
\(v=\epsilon^h V\) is tested by
\((VH_B-S_0(H_A-H_B))e_T e_T^t-S_0\ell\ell^t\)
and then one adds (4). We conclude that \(l=1\) and (6) must
be selected.

If \(A(T)\) is nonconstant this is impossible. The elementary
curvature count in §5 of the special-end proof shows that (6)
has a pole away from \(\mu_{M_0}\) with both \(A,B\) units
there. Its only hypotheses on the exponents are exactly those
in (2) and the displayed two-row formulas. But this coefficient
is given by the implicit equation of \(\mathcal A\) over the
central face with its simple root. Its possible denominators
on the \(T\)-torus are supported among the zeroes of the first
\(s\)-coefficient of that face. These all lie in \(\mu_{M_0}\)
by §3. This contradiction settles all nonconstant cases.

## 5. The constant cases

There remain just two possibilities, by the root set of \(A\).

* For long \(x\), \(P=2\) and \(\zeta=-1\). Here \(q\) is even
  and \(h\) odd.
* For short \(x\), \(P=3\) and \(\zeta\) a primitive cube root.
  Here \(3\mid q\) and \(3\nmid h\).

In either case the opposite center \(z\) has degree zero.
Indeed every root order there must divide both \(\delta P\)
and \(h\), by the reversed (2). These numbers are coprime.
Consequently the endpoint \(u\) has degree zero as well.
Also \(\delta\deg\mathcal A(x,0,0,0)=2\), since only the sign
or the two reciprocal cubes can occur, each just once.

We need one further divisibility in these cases.
In §4 take instead \(w=\epsilon^M W\), arbitrarily large
\(M>1\), keeping \(y=\epsilon Y\) and \(T\) general. Now
\(s_0\) and its angular derivatives have order at least
\(Mh\) by the exact divisibility there. The one selected
implicit displacement \(s\) has order at least \(Mh-1\).
To see this, if \(0<\operatorname{ord} v<Mh-1\), the
leading test in the same restricted block is nonsingular.
The first entry has leading term \(v H_B\), and on \(K\)
the leading term uses \(v\epsilon D_y Y\) times the square
of its nonzero \(y\)-component. Indeed the cross entry
between the two directions is \(O(v\epsilon)\).
The pivot correction from (3) of the special-end proof uses
a vector of respective orders at least those of \(v,v\epsilon\),
so cannot enter this test. All these bounds also follow directly
by counting the single \(y\) layer in (5) and using a moving
basis with the small-coordinate column having zero \(T\) component.
This proves the asserted order.

The selected root is an ordinary analytic series in \(y,w\)
for general \(T\), since it is simple on the face of
\(\mathcal A\). Letting \(M\) grow shows that every monomial
of its series is divisible by \(w^h\). Thus in the three-node
face \(I=x,z,u\)
\[
                     u^h\mid\mathcal A_I(\zeta,z,u),
\]
by putting \(s=0,y=0\), when \(z=a/T,\ u=T w\).
But the face now has only the special degree. The exponent
range in \(u\) is \([0,2]\) and it reverses under inversion
of the last vector letter, also at fixed \(x,z\), by the signed
orbit polygon argument. Hence a nonzero specialization has
order at most one, contradicting \(h\ge2\).

The specialization really is nonzero. Use (1) omitting \(y\).
The retained character is exactly the \(C_3\) or \(B_3\) of
the constant case in §6 of the special-end proof, with its first
incompatibility at the second position away from the special
end (the label \(h\) in our notation). That proof verifies
nonvanishing of both the character and the determinant of its
log Hessian on the indicated root, by expanding in the last
vector letter. In this dimension it is the proper-face test
with one free neighboring letter, including the nonzero
order-one correction there. The proof uses only the retained
labels, so applies to exactly the expression in (1). The
string factor is a unit generically as before.

This excludes the last possible positive edge degree and
proves the theorem.

## Verification

Run [the F4 checks](tools/check_f4_unrestricted.py), together
with [the classical special-end checks](tools/check_bc_special_end.py).
The new checks use the full F4 root and Weyl data to test the
face layers and the two distinct scales in §4, including the
compatible long sign and the short cube. These arithmetic tests
are independent of the moving frame used for the proof. The
uniform nonvanishing and exclusion arguments are given above.
