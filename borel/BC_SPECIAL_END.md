# The unrestricted special end in types B and C

See the [independent audit](BC_SPECIAL_END_AUDIT.md) and the [joint permutation consequence](SIGNED_JOINT_BRANCH.md).

## The result and dependency order

For **every strictly dominant highest weight of \(B_r,C_r\), \(r\ge4\)**,
the determinant theorem of [the double-bond note](BC_EDGE_GCD_DETERMINANT.md)
holds without either gcd hypothesis. Namely write \(P_i\) for shifted
Dynkin labels in the usual order for the moment. Set
\[
 m_L=\gcd_i P_i,\qquad
 m_S=\gcd\big(\{P_i:\alpha_i\ {\rm short}\}
                  \cup\{2P_i:\alpha_i\ {\rm long}\}\big).
\]
With \(m_\alpha\) selected by length, let
\[
 \Theta=t^{\rho'-\rho}\prod_{\alpha>0}
   (1+t^{-\alpha}+\cdots+t^{-(m_\alpha-1)\alpha}),\qquad
 \rho'=\tfrac12\sum_{\alpha>0} m_\alpha\alpha.
\]
Then up to Laurent units the log Hessian determinant of
\(\Phi=\chi_\lambda\) is \(\Theta^{r-2}K\), where \(K\) is reduced
irreducible also on every connected torus cover of the effective
torus. The removed components have image in root lines under \(D\Phi\).
Rank three is already covered in [the separate argument](BC3_REGULAR_DETERMINANT.md).

This is a project deduction using Weyl's character formula. By the
existing [double transitivity](DOUBLE_TRANSITIVITY_THEOREM.md) and
[alternating bound](REGULAR_ALTERNATING_THEOREM.md), it removes
the corresponding lower-bound restriction in the monodromy problem.
With [integer signs](INTEGER_MIXED_PLANE.md) and
[even](SPIN_QUARTER_TURNS.md) and [odd](SPIN_ODD_SINGLETON.md) spin
signs, this gives the symmetric group on effective deck orbits
throughout these strict B and C ranks.

Here is the order of proof, since the main-chain and special-end
steps use one another's conclusions at different stages.

1. We use the existing reduction to edge roots, including the exclusion
   on the special edge when its first neighbor is incompatible.
2. We prove **persistence**, meaning exact binomial factors on the
   final two-node face, with full edge multiplicity for every surviving
   special-end candidate. This step uses no main-chain conclusions.
3. The [unrestricted main-chain argument](BC_MAIN_CHAIN_UNRESTRICTED.md)
   now removes all main degrees. In particular the two-node face of
   a hypothetical extra factor is a product in the two vector letters.
4. We vary the next-to-last letter freely. The first possible motion
   of any special root is governed by just two one-variable functions
   and their log curvatures. Pole counts exclude the candidate unless
   one function is constant. In that case a stronger consequence of
   persistence and a higher-face degree bound finish the proof.

No all-rank separability or genericity assumption on the character
coefficients is used.

## 1. Edge setup

Use the reduction to a putative extra normalized factor
\(\mathcal A\) from [the double-bond note](BC_EDGE_GCD_DETERMINANT.md),
with the [vertex, face and winding arguments](ADE_REGULAR_DETERMINANT.md).
The string divisibility, root-line assertion, distinguished simple
factor and winding step are unchanged. In brief, after removing
the strings, the initial vertex determinant has a single distinguished
factor from the irreducible degree \(r-1\) initial form. It is shared
across the Weyl chambers. The normalized product \(\mathcal A\) of
any remaining factors is a polynomial in the inverse simple roots
with nonzero vertex constants. Its polytope, up to translation, is
a Weyl orbit hull, with dominant Dynkin labels given by its edge
degrees. Thus one positive edge degree is necessary. Here we test
only the special end, the unique simple root of its length.

**Reverse numbering from here on.** Set \(N=r-1\) and take vector
letters \(t_0,t_1,\ldots,t_N\) starting at the special end.
Let \(\delta=1\) in B and \(2\) in C. Put
\[
 x=t_0^{-\delta},\qquad y_j=t_{j-1}/t_j,\quad 1\le j\le N.
\]
Write the strictly increasing positive vector coordinates as
\(\lambda^{(j)}\) and put
\[
 E_j=\lambda^{(j)}+j+\delta/2,\qquad
 P_0=2E_0/\delta,\qquad P_j=E_j-E_{j-1}\ (j\ge1),\qquad
 b_j=\sum_{i=j}^N\lambda^{(i)}.
\]
Thus all the reversed labels \(P_j\) are at least two.

The only possible roots of \(\mathcal A(x,0)\) are genuine string
roots \(\zeta\), so \(\zeta^{P_0}=1\) and
\(\zeta^{m_{\rm special}}\ne1\). Indeed the off-unit test is as
before and the terminal edge has only one possibly vanishing layer.
Choose \(u\) with \(u^{-\delta}=\zeta\). Thus
\[
               u^{2E_0}=1,\qquad u\ne\pm1.
\]
In B a terminal sign root at \(-1\) would not be genuine, since
then \(P_0\) and all doubled labels are even. Let \(h\ge1\) be
the first \(j\) with \(u^{2P_j}\ne1\). Such a \(j\) exists by
genuineness. For \(h=1\) the existing special-edge argument applies
verbatim. Indeed its only use of the gcd assumption was to ensure
this very incompatibility at **the root being tested**. Its ordinary
single arrivals on the unique arm begin at the first neighbor and
remove that candidate even for a vanishing first layer. Hence
assume \(2\le h\le N\). Denote the positive multiplicity of the
candidate in \(\mathcal A(x,0)\) by \(l\).

Use log derivatives throughout, including for half powers in local
branches. Write
\[
        p_j(t)=t^{E_j}-t^{-E_j},\quad
        b(t)=t^{\delta/2}-t^{-\delta/2},\quad Y(t)=t+t^{-1}.
\]
Up to a nonzero constant Weyl's formula is the determinant of the
\(p_j\) evaluations divided by the product of the \(b\)'s and
the Vandermonde of the \(Y\)'s. In particular
\(p_j(u)=0\) for \(j<h\), \(p_h(u)\ne0\). Put \(s=\log(t_0/u)\).

Normalize \(\Phi\) temporarily as
\[
       \Phi=\prod_{j\ge1}y_j^{-b_j}\, f(s,y).
\]
Then \(f\) is analytic at the edge point, with a simple zero in
\(s\) at \(y=0\). The analytic root \(s_0(y)\) of \(f=0\)
satisfies the exact monomial statement
\[
 s_0=y_1^{\alpha_1}\cdots y_h^{\alpha_h}\ \text{unit},\qquad
              \alpha_j= E_h-E_{j-1}\quad(1\le j\le h).          \tag{1}
\]
Set \(\alpha_j=0\) for \(j>h\). To see (1), evaluate the numerator
at \(t_0=u\) and expand on that row. In each minor the increasing
frequencies assigned in order to \(t_1,\ldots,t_N\) give the unique
highest monomial in the exponent order of the chamber. Every other
term has nonnegative integral deficits in the \(y_j\)'s and some
positive deficit, by maximizing each suffix sum. Relative to omitting
frequency zero (index \(0\)), the first surviving minor, omitting
\(h\), thus has leading ratio
\(\prod_{j=1}^h t_j^{-P_j}\), giving precisely the exponents
in (1). All later omissions have larger deficits. The normalized
denominator is a unit. Finally the coefficient of \(s-s_0\)
in \(f\) is a unit too.

## 2. A frame for measuring determinant roots

This computation will be used in two different limits.
Use angular variables \(z\), at first just \(y\), in a normalization
\(\Phi=z^{-b_*} f(s,z)\), where \(b_*\) is a constant vector.
In the general notation put
\[
 v=s-s_0(z),\qquad f(s_0+v,z)=vG(v,z),\qquad \widehat B=G+vG_v.
\]
The functions \(G,\widehat B\) are units where we apply the formula.
Use \(\nabla\) and primes in matrix formulas for angular log derivatives
at fixed \(v\). In the frame of the \(s\)-direction and angular
directions following the graph \(s=s_0+v\), the log Hessian of
\(\Phi\) divided by \(\Phi_s\) becomes
\[
 \begin{pmatrix}
    d&C^t\\ C&M
 \end{pmatrix},\qquad
 C=\nabla\log\widehat B-b_*,\qquad
 M=-s_0''+ v(G/\widehat B)\big((\log G)''+gg^t\big),\qquad
 g=\nabla\log G-b_*.                                           \tag{2}
\]
Here \(d\) is regular. For the angular block differentiate the
composite scalar twice and subtract \(\Phi_s s_0''\) for the
frame variation.

Take any angular coordinate direction \(e\) with \(C^te\) a unit.
Use the two-by-two pivot on it and the \(s\)-direction when \(M\)
is small. If \(V\) gives columns for \(C^\perp\), the remaining
determinant test is on
\[
               V^t M V+\text{a regular scalar times }
                     (V^t M e)(V^t M e)^t .                    \tag{3}
\]
This is the ordinary Schur complement. In particular the \(gg^t\)
term on \(C^\perp\) uses only \(g-C\).

## 3. Persistence and a stronger divisibility statement

We will prove that on substituting the special root the polynomial
satisfies
\[
              y_h^{\,lP_h}\mid\mathcal A(\zeta,y).              \tag{4}
\]
In addition **all \(l\) copies persist exactly as \(x-\zeta\)
on setting \(y_h=0\)**. Thus in particular they persist on the
last two-node face. These statements allow zeros or identically
zero specializations.

### The possibly missing layer

In the original coordinates, \(B_*(y)=G(0,y)=f_s(s_0(y),y)\)
has relative first layers \(L y_1,\ y_j\ (j\ge2)\), where
\(L=1+\zeta\) in C and \(1+\zeta+\zeta^2\) in B.
This follows as in the ordinary edge proof, since \(s_0\) has
order at least six by (1) and no nonzero Weyl numerator deficit
can be one. If \(L=0\) we need its first **pure** term in
\(y_1\). We record the general calculation, useful again below.

Keep \(T=t_1\) free and set all more distant inverse simple
coordinates to zero after normalization. Up to constants and a
monomial in the pure \(y_1\) comparison the derivative on the
terminal root is
\[
 B(T)=\frac{p_1(T)-c p_0(T)}
                   {b(T)(Y(T)-Y(u))},\quad
 c=p_1'(u)/p_0'(u)= (E_1/E_0)u^{P_1}.
 \qquad
 A(T)=\frac{p_0(T)}{b(T)(Y(T)-Y(u))}.                          \tag{5}
\]
Indeed differentiate the leading two-row determinant on \(u,T\).
Both entries vanish in the first row, so derivatives of units
do not matter. The second function in (5) is included for later.
Both functions are Laurent polynomials up to half powers. Common
division removes simple factors at the zeroes of \(b\) and at
\(u,u^{-1}\), all distinct.

In the missing-layer case either
\[
 \begin{array}{c|c|c}
    &\zeta& b(T)(Y(T)-Y(u))\\ \hline
  C &-1 & T^2-T^{-2}\\
  B &\text{primitive cube} & T^{3/2}-T^{-3/2}.
 \end{array}
\]
Write \(j_*=4,3\), respectively. Put \(M_0=2E_0\).
We have \(j_*\mid M_0\). From (5), on removing its highest
monomial, \(B(T)\) starts with one and has first lower term
at degree
\[
                         m=\min(j_*,P_1)
\]
in \(1/T\). In case of equality its coefficient is \(1-c\ne0\).
Taking \(1/T=y_1/u\) gives the needed claim. For \(L\ne0\)
put \(m=1\). In all cases \(m\le4\).

### Two scalings

First use \(y_j=\epsilon Y_j\) with all \(Y_j\) general.
Write \(S=\sum\alpha_j\ge6\). All small determinant roots in
\(v\) have order at least \(S-1\). Here and below the assertions
about orders can be read over the rational direction field with
algebraic extensions. Indeed at a smaller positive order the
leading angular test in (3) is
\[
    v\epsilon\, \operatorname{diag}(L Y_1,Y_2,\ldots,Y_N)
                                      \big|_{b^\perp}.
\]
For the estimates, \(s_0''=O(\epsilon^S)\), \(C=-b+O(\epsilon)\)
and \(g-C=O(v\epsilon)\). Thus the rank-one term and the pivot
correction do not affect this test. The displayed restriction
is invertible even for \(L=0\), by \(b_1\ne0\).
Consequently the degree \(l\) Weierstrass polynomial of
\(\mathcal A\) in \(v\) has coefficient at \(v^{l-i}\)
of ordinary \(y\)-order at least \(5i\). Indeed all its roots
must pass the determinant test, and general directions detect
ordinary order of analytic coefficients.

Next choose an arbitrarily large integer \(M>m\) and put
\[
 y_1=\epsilon Y_1,\qquad y_h=\epsilon^M Y_h,\qquad
         y_j=\epsilon^mY_j\quad(j\ne1,h).
\]
Every selected root of the prepared factor still has order at
least five. Now
\[
   S_M=\alpha_1+m\sum_{j\ge2}\alpha_j+(M-m)P_h,\qquad
   s_0''=O(\epsilon^{S_M}),\qquad
   (\log B_*)''=\epsilon^m D+O(\epsilon^{m+1}),
\]
where \(D\) is diagonal with first entry \(a_* Y_1^m\) for
\(a_*\ne0\), zero at \(h\), and \(Y_j\) elsewhere. The leading
diagonal follows from the pure calculation and the first layers.
Every mixed term costs more. For \(v\) of order at least five,
the change in the last Hessian on using \(G(v,y)\) is
\(O(v\epsilon)\), and \(g-C=O(v\epsilon)\).

For \(5\le\operatorname{ord} v<S_M-m\) the leading test
in (3) is therefore
\[
                        v\epsilon^m D\big|_{b^\perp}.           \tag{6}
\]
Indeed the pivot correction is of higher order as well. This is
invertible since \(b_h\ne0\), excluding a root in this interval.
Thus all selected \(s=v+s_0\) have order at least \(S_M-m\).

For every \(M\) it follows that each monomial \(y^\nu\) in the
coefficient of \(s^{l-i}\) of the prepared polynomial in \(s\)
has weight at least \(i(S_M-m)\), since the \(Y_j\) are independent.
Divide by \(M\) and let \(M\) grow. This gives
\(\nu_h\ge iP_h\).
Applied to the constant coefficient, and including the analytic
unit in preparation, this gives (4). The remaining divisibilities
show persistence on \(y_h=0\), first locally and hence polynomially.

## 4. Use the main chain, then keep the neighboring letter free

This is where we use [the main-chain theorem](BC_MAIN_CHAIN_UNRESTRICTED.md).
Its persistence hypothesis now holds for every candidate. It follows
that **all edge degrees except the special one are zero**.

Let \(R_0(x)=\mathcal A(x,0)\), normalizing the vertex constant
to one. On the two-node face we now have
\[
             \mathcal A_I= R_0(t_0^{-\delta})R_0(T^{-\delta}),
                               \qquad T=t_1 .                  \tag{7}
\]
Indeed every binomial on the right persists to full multiplicity,
also in the neighboring letter by the two-node Weyl symmetry.
In independent inverse vector letters the width in each variable
of the face polynomial is \(\delta\deg R_0\) by the orbit hull
with just the special degree. This accounts for its full widths.
The vertex normalization fixes the remaining unit.

Now use \(T\) general and switch the angular coordinates in (2) to
\[
        T,\quad z_2=1/t_2,\quad z_j=t_{j-1}/t_j\ (j>2).
\]
The normalizing exponent vector is \(b_*=(0,b_2,\ldots,b_N)\).
Take \(z_j=\epsilon Z_j\) for \(j\ge2\), with independent directions.
Write \(\alpha'=(\alpha_2,\ldots,\alpha_N)\),
\(b'=(b_2,\ldots,b_N)\) and \(d=\sum_{j\ge2}\alpha_j\ge2\).

For a general \(T\) the following expansions hold, with nonzero
constants \(C_0,C_1\), and the functions in (5):
\[
 \begin{split}
 s_0 &= \epsilon^d S_0(T,Z)+O(\epsilon^{d+2}),\qquad
          S_0=C_0 Z^{\alpha'} A(T)/B(T),\\
 B_* = G(0,z)&=C_1 B(T)
       \left[1+\epsilon\left(D(T) Z_2+\sum_{j>2} Z_j\right)
               +O(\epsilon^2)\right],\\
 D(T)&=Y(T)+Y(u)+\mathbf1_{\rm B}.                              \tag{8}
 \end{split}
\]
For the numerator use the first two rows on \(u,T\). The
derivative of their leading determinant is proportional to
\(p_1(T)-c p_0(T)\). At \(u\) the first surviving determinant
instead uses \(p_h(u)\) and \(p_0(T)\), with relative monomial
\(\prod_{j=2}^h t_j^{-P_j}=z^{\alpha'}\). All further terms
in these numerator expansions cost at least two more in
\(\epsilon\). Indeed for every large-letter suffix, losing its
largest eligible weight sum costs at least the minimum frequency
gap or twice the smallest frequency, both at least two.
For the value at \(u\) apply this separately to each omission
on the first row, starting at \(h\). Thus solving for the zero
cancels the common denominator and gives the first line, including
the error since \(d\ge2\). For its derivative the denominator
does matter. Its expansion from the two Vandermonde links to
\(t_2\), also \(b(t_2)\) in B, gives \(D(T)\).
The other first layers are one. All orders in (8) persist under
angular log derivatives.

Write \(\partial=T d/dT\),
\[
 H_A=\partial^2\log A,\quad H_B=\partial^2\log B,\quad
 R=A/B,\quad L=\partial\log R.
\]
Use \(e\) for the first angular coordinate direction and put
\[
 \mathcal D=\operatorname{diag}(D(T)Z_2,Z_3,\ldots,Z_N).
\]
The function \(H_B\) is nonzero generically. Indeed at \(T=u\)
the numerator in \(B\) has an exact triple zero, by comparing
the first three derivatives of the two sines, while the denominator
has a simple one. Thus \(B\) has order two and \(A\) order zero.

### The motion test

If \(\alpha'\) is not proportional to \(b'\), every selected
root \(s\) has order at least \(d\) in \(\epsilon\). Its
leading **coefficient at this order** is
\[
              S_0,\qquad
       \text{or at most once}\quad S_0 H_A/H_B.                 \tag{9}
\]
The second coefficient may vanish. If \(\alpha'=c' b'\), the
same assertion holds with the second choice replaced by
\[
          S_0\left[H_A+(L+c'\partial\log B)^2\right]/H_B.       \tag{10}
\]

Here are the matrix and selection details. At \(v\to0\) the mixed
column \(C\) of (2) tends to \((\partial\log B,-b')\), and
\[
       s_0''=\epsilon^d S_0
          \left[(L,\alpha')^t(L,\alpha')+(H_A-H_B)ee^t\right]
                                      + O(\epsilon^{d+2}).
\]
Use an angular pivot among the last \(N-1\) coordinates.
For the restriction in (3) take a lift of the \(T\)-direction
into \(C^\perp\), and a basis with first component zero for
the remaining directions. These latter vectors tend to a basis
of \(K=(b')^\perp\) in the last \(N-1\) coordinates.
From (8) the perturbation multiplying \(v\) in (2), restricted
this way, has

* first entry \(H_B+O(v,\epsilon)\),
* mixed entries \(O(\epsilon)\),
* block \(\epsilon(\mathcal D|_K+O(v,\epsilon))\) in the last
  directions.

Indeed the last variables enter every unit first in order
\(\epsilon\), and \(g-C\) is \(O(v)\) in the first coordinate,
\(O(v\epsilon)\) in the others. In (3) the vector in the
correction has first entry \(O(\epsilon^d+v)\), other entries
\(O(\epsilon^d+v\epsilon)\). These estimates justify the tests
below. The restriction \(\mathcal D|_K\) is generically invertible.

There are \(N-1\) small roots counting multiplicities. In fact
the restricted determinant divided by \(\epsilon^{N-2}\)
is regular with \(v\) free. At \(\epsilon=0\) it has order
exactly \(N-1\) in \(v\), since the initial coefficient is
\(H_B\det(\mathcal D|_K)\). The frame and pivot only remove units
apart from angular normalizing monomials independent of \(s\).
The \(l\) roots from (7) are included by preparation.

For \(\alpha'\not\parallel b'\), first put \(v=\epsilon^{d-1}V_0\).
The leading determinant after the first angular pivot
\(V_0 H_B\) tests
\[
                  (V_0\mathcal D-S_0\alpha'(\alpha')^t)|_K .
\]
Indeed the first entry has scale \(\epsilon^{d-1}\), the
remaining block and mixed entries \(O(\epsilon^d)\). This gives
one simple nonzero root at this scale, with coefficient
\[
     S_0\left[(\alpha')^t\mathcal D^{-1}\alpha'
        -\frac{\big((\alpha')^t\mathcal D^{-1}b'\big)^2}
                    {(b')^t\mathcal D^{-1} b'}\right].         \tag{11}
\]
The coefficient has a genuine pole at nonzero \(Z_j\)'s.
In reciprocal direction variables the vanishing denominator
is a linear form independent of the numerator's linear form,
and \(S_0\) is a Laurent monomial times a generically nonzero
function of \(T\). This root cannot be selected. It is the
unique one at that earliest order as also follows from the
following count. Thus if selected its coefficient would be
the first term of the sum of selected roots, which must be
polynomial in the \(Z_j\)'s by preparation of (7) at general \(T\).

At \(v=\epsilon^d V_0\) the matrix at order \(d\) on the limiting
restriction has form
\[
 [V_0 H_B-S_0(H_A-H_B)]ee^t - S_0(L,\alpha')^t(L,\alpha').
\]
In the nonproportional case the two linear forms here are
independent on that restriction. On their common kernel the
next term is \(\epsilon^{d+1} V_0\mathcal D\) restricted to
\(K\cap\ker((\alpha')^t)\), generically nondegenerate for
\(V_0\ne0\). Indeed variation of the second linear form
on this kernel in the actual moving basis is \(O(\epsilon)\),
so its square there costs two further orders. Mixed entries
with the kernel are \(O(\epsilon^{d+1})\), and \(2d>d+1\).
Thus the leading determinant polynomial here is proportional to
\[
                   V_0^{N-3}[V_0 H_B-S_0(H_A-H_B)] .
\]
In the proportional case on the limiting restriction
\((L,\alpha')=(L+c'\partial\log B)e\) as forms. The same
calculation gives instead
\[
      V_0^{N-2}
        [V_0 H_B-S_0(H_A-H_B+(L+c'\partial\log B)^2)] .
\]
For each such scaling the degree of the leading polynomial
counts the bounded roots with multiplicity, by preparation
at its finite roots. These degrees exhaust the \(N-1\) small
roots, including (11) when present. Since \(s=v+s_0\),
this proves (9)–(10).

## 5. Poles in the two-row comparison

Every coefficient of \(\mathcal A\) after the present substitution
is Laurent in \(T\). In its local factorization as a unit times
the product of the \(l\) selected \(s\)-factors, the unit at
\(s=\epsilon=0\) is a nonzero constant times
\(R_0(T^{-\delta})\), up to any harmless monomial, by (7).
This has order exactly \(l\) at \(T=u\). In particular **not
all \(l\) selected coefficients at order \(d\) can have double
poles there**. Otherwise put \(s=0\). The coefficient at
\(\epsilon^{ld}\) is their product times the leading unit up
to sign, giving an impossible pole of order \(l\).

This already excludes (10). In the proportional case \(h=N\)
and \(c'=P_N/b_N<1\) since \(\lambda^{(N-1)}>1\). At \(u\)
the factor in (10) multiplying \(S_0\) has finite nonzero limit
\(-2(c'-1)^2\) since \(B\) has order two and \(A\) is a unit.
Thus all the coefficients have double poles.
In the nonproportional case we must by the same argument select
the exceptional choice in (9).

### Why its curvature ratio is impossible for nonconstant A

Use the functions in (5), with \(A\) nonconstant. We claim
\(H_A/H_B\) has a pole **off** the set \(\mu_{M_0}\) of
\(M_0\)-th roots of unity, where \(A,B\) are both units.
Then the coefficient of \(\epsilon^d s^{l-1}\) of \(\mathcal A\)
would have that pole. Indeed it is minus the leading unit times
the sum of the order-\(d\) motion coefficients, with exactly
one exceptional term and all others regular there. All zeroes
of \(R_0(T^{-\delta})\) belong to \(\mu_{M_0}\).
This gives the desired contradiction.

Here is the count proving the claim. Put \(t=P_1\),
\(p=E_0,\ q=E_1=p+t\). Let \(S\) consist of \(u,u^{-1}\)
and the zeros of \(b\). These are distinct members of \(\mu_{M_0}\).
The zeroes of \(A\) are simple, at \(\mu_{M_0}\setminus S\).
Before division by \(b(T)(Y(T)-Y(u))\), the numerator of \(B\)
has \(M_0+2t\) zeroes with multiplicity. Its only multiple
zeroes are triple, precisely at
\[
             Q=\{T\in\mu_{M_0}: T^t=u^t\},
                \qquad |Q|=\gcd(M_0,t).
\]
Indeed a multiple zero requires equality of the two cosines
(up to sign), by the derivative equation. The squares of the
two sines then agree. But their ratio is prescribed by \(c\)
of magnitude \(q/p>1\), so both vanish. The derivative fixes
the indicated sign, and the third derivative is nonzero.
Every point of \(S\) is a zero of this numerator.
Consequently the difference of the numbers of **distinct**
zeroes of \(B,A\) is
\[
      M_0+2t-2|Q|-|S\setminus Q|-(M_0-|S|)
                   =2(t-|Q|)+|S\cap Q|\ge2 .
\]

For either function its log curvature has a double pole at
each distinct zero in the torus. Its orders of vanishing at
zero and infinity are equal, by inversion. The order there
for \(H_B\) is no larger than that for \(H_A\).
In fact the order for \(H_B\) is the integer \(m\) of §3.
For \(m>1\) use the missing-layer formulas there. The normalized
\(A\) after its highest monomial is
\((1-T^{-M_0})/(1-T^{-j_*})\), so for nonconstant \(A\)
its curvature has order \(j_*\ge m\). These counts show that
\(H_B\) has strictly more zeros in the torus with multiplicity
than \(H_A\).

No zero of \(H_B\) belongs to \(\mu_{M_0}\).
At a zero of \(B\) this is clear. At any remaining point of
\(\mu_{M_0}\) outside \(S\), write \(T=e^{i\theta}\) locally.
The numerator curvature there is
\[
 q^2+
 \frac{(q\cos(q\theta)-cp\cos(p\theta))^2}
      {\sin^2(q\theta)}
 \ \ge q^2 .
\]
Here \(\sin(p\theta)=0\), so the denominator in this formula
is nonzero and \(c\) is real. The curvature of
\(b(T)(Y(T)-Y(u))\) is a sum over the roots in \(S\) of
\(1/(4\sin^2((\theta-\theta_j)/2))\). Even for all the other
roots of unity together this sum is just \((M_0^2-1)/12\).
For that identity expand the log curvature of \(T^{M_0}-1\)
in log displacement at the given root and remove the single
root factor.

Finally a point \(T_*\in S\) with \(B(T_*)\ne0\) has
\(T_*^t=-u^t\). In the log displacement \(\xi\), the numerator
is proportional to
\(\sinh(q\xi)+(q/p)\sinh(p\xi)\).
After division by \(\xi\) it has log curvature \((q^2+p^2)/6\).
For the denominator also divided by \(\xi\), the analogous
value is bounded above by \(M_0^2/12=p^2/3\), adding \(1/12\)
for the removed simple zero. Thus again \(H_B\ne0\).

This proves the claim by counting multiplicities, including
a possible excess multiplicity at a common curvature zero.
At the resulting pole, \(B\) is a unit since a zero of \(B\)
would be a curvature pole, and \(A\) is a unit by its root set.
This excludes every nonconstant case.

## 6. Constant A and the first incompatible face

The only remaining possibility is that all \(M_0\) zeroes
of \(p_0\) are accounted for by \(S\). Thus either

* B has \(M_0=P_0=3\), with two possible special roots, the
  primitive cube roots, of equal multiplicity by symmetry, or
* C has \(M_0=4,\ P_0=2\), with just the sign root.

In both cases \(\delta\deg R_0=2l\).
Retain the face \(I\) consisting of the special end through
position \(h\), setting any more distant \(y\)'s to zero.
We claim
\[
                        \mathcal A_I(\zeta,y)\not\equiv0 .      \tag{12}
\]
This gives the contradiction at once. In \(1/t_h\), or
equivalently \(y_h\) with the preceding variables fixed, the
exponent interval on this face is \([0,2l]\) by the orbit
description. It is reversed by inversion of \(t_h\) up to
the corresponding monomial and scalar, which holds even
after fixing \(t_0=u\). Thus a nonzero specialization has order
at most \(l\), whereas (4) requires at least \(lP_h>l\).

### Checking the nonvanishing on the face

Write \(\phi\) for the character of the end subsystem on \(I\).
Here the shifted vector coordinates \(E_0,\ldots,E_h\) are
unchanged. If \(h<N\), apply face divisibility (2) in the
[regular determinant proof](ADE_REGULAR_DETERMINANT.md),
omitting the only further attached position. The remaining
layers are one. It suffices that both \(\phi\) and
\(\det D^2\log\phi\) be nonzero generically at \(t_0=u\).
Any monomial normalization is immaterial and the string factor
is a unit generically there by genuineness. If \(h=N\), we
instead need nonvanishing of the **ordinary log-coordinate
Hessian determinant \(\det D^2\phi\)**.

Let \(t_h=Z\) tend to infinity with
\(T'=(t_1,\ldots,t_{h-1})\) free. Put
\[
          a=\lambda^{(h)},\qquad
          b_1^*=a-P_h=\lambda^{(h-1)}-1>0 .
\]
For this last calculation abbreviate \(b_1^*\) to \(b'\).
Use \(D_0\) for the log derivative in the first letter \(t_0\)
before fixing it. At \(t_0=u\) we have
\[
 \begin{split}
 \phi&=c_1 Z^{b'}A_*(T')
       \left(1+ Z^{-1}\sum_{i=1}^{h-1}Y(t_i)+O(Z^{-2})\right),\\
 D_0\phi&=c_2 Z^a B_*(T')(1+O(Z^{-1})),\qquad
 D_0^2\phi=O(Z^a),                                              \tag{13}
 \end{split}
\]
where the constants are nonzero. The new functions \(A_*,B_*\)
here are both nonzero, real up to constants. For the first
identity expand the Weyl numerator at \(u\). Only \(p_h(u)\)
contributes. The \(Y-Y(u)\) divisions and the \(b\)'s leave,
up to constants, the polynomials
\[
                  Q_j(Y(t))=p_j(t)/p_0(t),\quad 0\le j<h .
\]
Indeed in C all \(E_j\) here are multiples of two, and in B
they are odd multiples of \(3/2\). These quotients are monic
of degrees \(E_j-E_0\), with constant \(Q_0=1\) and no
next-to-leading term. This follows by dividing the sines and
also directly by expansion in \(1/t\), since \(M_0\ge3\).
The numerator on \(t_1,\ldots,t_h\) is thus their evaluation
determinant, with denominator the Vandermonde of the \(Y\)'s.
Its leading coefficient after expanding at \(Z\) is
\(A_*\), the corresponding alternant quotient with the last
column and last letter removed. The first correction comes
only from the Vandermonde. The exponent is
\(E_{h-1}-E_0-(h-1)=b'\) using the present small \(E_0\).
This proves the first line of (13).
For the second line, the leading power in \(Z\) before
differentiation uses \(p_h(Z)\). Differentiation on the
vanishing \(u\)-row of its cofactor replaces that row by
nonzero real derivatives, since \(u^{E_j}=\pm1\) there.
The resulting alternant is nonzero by independence of the
remaining one-variable functions. This proves the claims.

If \(h\ge3\), the matrix \(J=D^2\log A_*\) is positive definite
at suitable real arguments with \(B_*\ne0\). To verify this,
keep \(t_1>0\) fixed and take \(v_2=1/t_2,\ v_j=t_{j-1}/t_j\)
for \(3\le j<h\) all equally small and positive. Up to a leading
monomial independent of \(t_1\), the alternant quotient starts
with
\[
                    1+v_2Y(t_1)+\sum_{3\le j<h}v_j+O(v^2).
\]
Again this is the Vandermonde expansion by the gaps and the
absence of next-to-leading terms. The first two log Hessian
directions give \(v_2\) times the matrix with diagonal \(Y(t_1)\)
and off-diagonal \(t_1-t_1^{-1}\), positive definite. The other
leading entries are diagonal \(v_j\). This proves the assertion,
allowing a small perturbation off any zeroes of \(B_*\).

Put \(p_*=D\log A_*,\ r_*=D\log B_*\) in the \(T'\) variables.
In the relevant Hessian scale the \(t_0\) row and column by
\(\phi/D_0\phi\). For the proper face, (13) gives limiting log
Hessian
\[
 \begin{pmatrix}
      -1 & (r_*-p_*)^t & P_h\\
      r_*-p_* & J & 0\\
      P_h & 0 & 0
 \end{pmatrix}.
\]
This has nonzero determinant for \(h\ge3\). If \(h=2\),
\(A_*=1\) and \(J=0\). The coefficient at \(Z^{-1}\)
of the determinant is
\[
 -\left[P_h^2 Y(t_1)+2r_*P_h(t_1-t_1^{-1})+r_*^2Y(t_1)\right]
\]
from the first line of (13). It is nonzero for generic
positive \(t_1\) since \(r_*\) is real and
\(|t_1-t_1^{-1}|<Y(t_1)\).

Finally if \(h=N\), then \(h\ge3\). The corresponding limiting
matrix for \(D^2\phi/\phi\) with the stated scaling is
\[
 \begin{pmatrix}
     0&r_*^t&a\\
     r_* & J+p_*p_*^t & b' p_*\\
     a & b'p_*^t & (b')^2
 \end{pmatrix}.
\]
Its determinant is nonzero since on eliminating the two outer
positions the restriction is
\(J+(p_*-(b'/a)r_*)(p_*-(b'/a)r_*)^t\),
positive definite at the chosen real arguments.
This proves (12) in every case.

There is therefore no special-end degree either. The edge
reduction proves the stated theorem.

## Checks and scope

Run [the special-end checks](tools/check_bc_special_end.py).
They independently test the character and determinant
expansions, the one-variable pole comparisons including removable
zeroes, and the two versions of face nonvanishing. Compare also
the checks in the main-chain and earlier determinant notes.
The uniform exclusion is by the arguments above. It does not
assume separability of every small determinant root or extend
the assertion to arbitrary singular highest weights.

The new ingredient at a delayed terminal root is keeping the
neighbor as a free torus variable. If all its directions are
scaled down together with the other variables, the many later
motions of the determinant roots can obscure their common leading
displacement in \(s\). Formula (9) uses that common displacement
and only one possible exception. The log-curvature pole count
treats the exception without a classification of delayed ties.
