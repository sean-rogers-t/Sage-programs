# D5 edge multiplicities and a second check of parallel escape in E6

This note supplies the real edge lemma for the [E6 monodromy proof](E6_SIGNED_SESSION.md). The one-variable character needed here is a **D5** character restricted to its vector axis. This differs from the earlier [D5-fixed axis in E6](E6_AXIS_RAYS.md), where the full E6 character is restricted to a one-dimensional torus and the challenge is separating complex critical values. Here the fixed torus is a plane. We only need to control real zeros at its boundary.

The Weyl character formula, Descartes' rule, divided differences and Weierstrass preparation are classical. For divided differences see [de Boor](https://arxiv.org/abs/math/0502036). We include the deductions below and make no priority claim.

## The real edge theorem

Let \(\psi\) be any irreducible character of \(\operatorname{Spin}(10)\), restricted to vector torus coordinates \((y,1,1,1,1)\) over \(\mathbb C\). For half powers use any local lift. Either lift gives the same orders. At a real nonzero \(y\), **every zero has order at most two**, except for the following exact alternative. If every shifted Dynkin label is even, \(y=-1\) has order eight. In the half-integral case \(y=-1\) always has order one.

We first give a short proof with bound three. This is enough for the monodromy application. A further argument improves three to two. Both apply without strict dominance of the original weight.

### Confluent alternant

Take the shifted weight (highest weight plus \(\rho_{D_5}\)). Let \(d_i\) be its absolute vector coordinates in **increasing** order. They are distinct, since the shifted weight is regular, and are all integers or all half-integers outside \(\mathbb Z\). Allow \(d_1=0\) for integers. Put
\[
          x_i=d_i^2,\qquad c_i=\prod_{j\ne i}(x_i-x_j)^{-1}.
\]
Up to a nonzero constant the restricted character is
\[
        \psi(y)=
       \frac{\sum_i c_i(y^{d_i}+y^{-d_i})}{(y+y^{-1}-2)^4}.
\]
Indeed the even-sign Weyl numerator is half the sum of two determinants built from the cosine and sine rows. The sine determinant vanishes to higher order at the four identity coordinates. The first four Taylor rows in the cosine determinant have entries proportional to \(1,x_i,x_i^2,x_i^3\). Expansion along the remaining row gives the displayed weights by Vandermonde determinants. For clarity, in logarithms of those four coordinates the cosine rows first contribute in total degree \(0+2+4+6=12\). The sine rows start in degree \(1+3+5+7=16\). The same computation for \(\rho_{D_5}\) uses degrees \(0,1,2,3,4\) in \(y+y^{-1}\) and gives the stated denominator. Both leading determinants have the same dependence on the four generic displacements.

A positive \(y\) cannot give a zero by positivity of weight multiplicities using the positive lift. At \(y=-e^s\), up to common constants the numerator becomes
\[
  \sum_i c_i\epsilon_i h_s(x_i),\qquad
  \begin{array}{c|cc}
    &\epsilon_i & h_s(x)\\ \hline
    \text{integer}&(-1)^{d_i}&\cosh(s\sqrt x)\\
    \text{half-integer}&(-1)^{d_i-1/2}&\sinh(s\sqrt x).
  \end{array}
\]

### The point \(-1\)

For integer coordinates, order at least three means
\(\sum c_i x_i^j\epsilon_i=0\) for \(j=0,1\). Equivalently the five signs interpolate by a polynomial \(p(x)\) of degree at most two. Indeed the two independent relations kill the three columns \(1,x,x^2\) by the leading coefficient formula in Lagrange interpolation. Then \(p^2-1\) vanishes at five points, so all signs coincide. This is precisely evenness of all shifted Dynkin labels. Conversely equal signs give exact order eight since \(\sum c_i x_i^j\) vanishes through \(j=3\) and equals one at \(j=4\).

In the half-integral case order one always holds. Set \(b_i=2\epsilon_i d_i\), all congruent to 1 modulo 4. The derivative at zero is proportional to \(\sum b_i/\prod_{j\ne i}(b_i^2-b_j^2)\). Its vanishing would give a zero determinant of powers \(0,1,2,4,6\) of the \(b_i\). Divide by the nonzero Vandermonde. The quotient equals
\[
      e_1 e_2-e_3=\frac{(\sum b_i)^3-\sum b_i^3}{3},
\]
where \(e_j\) are elementary symmetric functions of the \(b_i\). For example reduce the row of degree six by the monic quintic with these roots. The coefficient at degree three is \(e_3-e_1 e_2\), with a sign from the row order. But writing \(b_i=1+4t_i\), the numerator is 8 modulo 16. Thus the derivative is nonzero.

### Away from \(-1\), the short bound

Take \(s>0\) by inversion, and let \(r\) be the number of changes in the list of the five \(\epsilon_i\). Apply Descartes' rule in \(e^s\), after clearing the lowest monomial. The coefficients on the positive exponents have \(4-r\) sign changes because the \(c_i\) alternate. The reversed list on negative exponents doubles this count. For integers the middle adds nothing, also when there is one combined constant from \(d_1=0\). For half-integers there is one additional central change but also one root at \(s=0\). The pair \(s,-s\) thus has multiplicity at most \(4-r\) **each**.

For order four this forces \(r=0\). In the integer case the numerator then agrees up to sign with evaluation at positive \(y\), impossible. For half-integers the vanishing of the numerator and its second derivative would imply as above that \(h_s(x_i)\) interpolate by a quadratic. But \(h_s'''(x)>0\) for \(x>0\). Indeed its sign is that of
\[
             (z^2+3)\cosh z-3z\sinh z>0,\qquad z=s\sqrt x>0 .
\]
Rolle's theorem gives a contradiction. This proves the bound three without needing the next argument.

### The stronger bound two

Suppose the order is at least three away from \(-1\). The same argument already excludes \(r=0\), so \(r=1\). Choose the common sign so the first \(k\) entries are positive and the rest negative. Vanishing of the numerator and its second derivative gives, for every linear or constant \(L\),
\[
             \sum_{i\le k} c_i L(x_i)h_s(x_i)
                 =\tfrac12\sum_i c_i L(x_i)h_s(x_i).
\]
With \(L(x)=x-x_j\) these weights are exactly those on the four remaining nodes.

For integers, \(h_s\) has positive derivatives of every order on \([0,\infty)\) by its series. The right sides for \(L=1\) and \(L=x-x_5\) are both positive, being half the divided differences of orders four and three. But the left side for \(L=1\) has sign \((-1)^{5-k}\). It is that sign times the order \(k-1\) divided difference on the low nodes of
\[
                      \frac{h_s(x)}{\prod_{j>k}(x_j-x)}.
\]
All its derivatives are positive on the relevant interval. The sign for \(L=x-x_5\) is the opposite, by deleting the last node. This is impossible.

For half-integers, use \(h_s'''>0\). The cases \(k=1,4\) are excluded by deleting the unique node of its sign, leaving a nonzero divided difference. For \(k=2\) delete the first node. On the four remaining nodes the first partial sum has negative sign, incompatible with half the positive total. Only \(k=3\) remains.

In this case define
\[
             A(v)=\sum_i c_i\epsilon_i x_i^v.
\]
We have \(A(3/2)>0\). The part on the first three nodes is positive by the second divided difference as above, since \(x^{3/2}\) has positive derivatives through order two there. The last two nodes contribute positively since
\(x^{3/2}/\prod_{i\le3}(x-x_i)\) strictly decreases for \(x>x_3\), and the two signs \(\epsilon_4,\epsilon_5\) are negative.

Moreover \(A(v)/x_5^v\) strictly decreases for \(v\ge2\). The last two terms plainly do. For the first three, after multiplication by \(x_5^v\) the negative derivative is the second divided difference of
\[
   \frac{x^v\log(x_5/x)}{(x_4-x)(x_5-x)}
       =\frac1{x_4-x}\int_0^\infty
                 \frac{x^v\,dt}{(x+t)(x_5+t)} .
\]
Each integrand with the prefactor is strictly convex on the low interval. Indeed \(x^v/(x+t)\) is positive, increasing and convex for \(v\ge2\) by two differentiations, and \(1/(x_4-x)\) is positive, increasing and strictly convex.

Divide the original numerator by \(s\). Its entire series in \(s^2\) has coefficients \(A(j+1/2)/(2j+1)!\), so there are at most two sign changes. For completeness, the Descartes bound applies here by induction on sign changes. Divide the series by the power corresponding to the last nonzero term of the first sign block. Differentiating flips all earlier signs, removes this term and preserves the later signs. Now use Rolle's theorem with multiplicities on the positive line. The initial case of constant sign is immediate, allowing a finite Laurent part. Hence a triple positive zero is impossible. This concludes the sharper theorem.

## How the D5 theorem enters E6

Use Bourbaki labels \(l_i>0\), \(P_i=l_i+1\), shifted highest weight \(X=\lambda+\rho\), and \(a=(\lambda,\omega_1)\) with root squared length two. Work on the torus plane perpendicular to the D4 on \(2,3,4,5\). Use the edge where \(t=t_{\rm tor}^{-\alpha_1}\to0\) and \(y=t_{\rm tor}^{\alpha_6}\) stays nonzero. The other edge type follows by diagram relabeling (including the labels). Put \(u=\log(y/y_0)\) at a nonzero real limiting value \(y_0\). We analyze
\[
             \chi_\lambda=t^{-a}p(t,u).
\]
The local analytic function \(p\) uses chosen fractional powers of \(y\). Its powers of \(t\) are integers.

Group the Weyl numerator by left cosets of the D5 omitting node 1. Divide out its denominator before restricting to the plane. Each term is now a D5 character for the shifted weight obtained by projecting \(wX\) into D5 and making it dominant there. Signs, nonzero factors and powers of \(y\) have no bearing on its order. Indeed the D5 simple roots along the chain \(6,5,4\) may be identified with \(e_1-e_2,e_2-e_3,e_3-e_4\) followed by \(e_4\pm e_5\) at the two spin nodes. On the plane only the first vector letter varies, exactly as in the lemma. The remaining Weyl denominator after monomial removal is a unit, since each root outside D5 has positive \(t\)-order in its negative monomial. This gives angular coefficients times
\[
                  t^{(\omega_1-w^{-1}\omega_1,X)}.
\]
The top term has defect zero. The next, uniquely represented up to the left coset by \(s_1\), has defect \(h=P_1\). All others have larger defect since each orbit element is reachable by simple lowerings from \(\omega_1\), starting with node 1, and \(X\) is strictly dominant.

Consequently at a real edge zero of order \(m\) we have
\[
                      p=V(t,u)u^m+O(t^2),\qquad V(0,0)\ne0.
\]
All such remainder statements mean analytic divisibility, preserved by angular differentiation. The order is at most two, with the sole possible exception \(m=8\) when \(y_0=-1\) and every retained \(P_i\) is even.

* For that exception with even \(h\), \(p=u^8 V\) holds exactly. Indeed factor the Weyl quotient into the product of \(1+t_{\rm tor}^{-\gamma}\) over positive roots \(\gamma\), times a monomial and the character for shifted weight \(X/2\) evaluated on the squared torus. The normalized last factor is a unit at the pin by positivity at the identity on the edge. Exactly eight positive D5 roots have first vector coefficient one.
* For the exception with odd \(h\), in the next D5 term the shifted spin label at node 3 increases by \(h\). Thus the vector coordinates are half-integral and the lemma gives an exact simple zero. In this particular coset one can check simplicity independently without the congruence argument. Choose signed shifted coordinates with \(e_4-e_5\) at node 2. Their differences are all even. Hence the derivative at the pin is proportional to the fourth divided difference of the positive square root on the squared coordinates, with at most the smallest value replaced by its negative. This divided difference is strictly negative since the fourth derivative is negative. Negating the smallest value can only lower the sum since its coefficient is positive.

In fact in the odd case one has
\[
                    p=u^8 V+t^h u W+O(t^{2h}),
                         \qquad V(0,0)W(0,0)\ne0.             \tag{1}
\]
To see the stronger remainder, \(X\equiv\omega_1\bmod 2P\) with \(P\) the E6 weight lattice. Each nonleading coset with defect \(<2h\) has coefficient exactly one on node 1 in \(\omega_1-w^{-1}\omega_1\). By the equal lengths of \(w^{-1}\omega_1,w\omega_1\) and invariance, the coefficient is the same for \(\omega_1-w\omega_1\). Thus \(w\omega_1\) restricts to D5 in the same weight coset modulo D5 roots as \(-\alpha_1\) projected there. This is a spin weight by adjacency to node 3. Projecting \(2P\) contributes integral D5 vector coordinates, so \(wX\) projects to half-integer coordinates. Every such coefficient vanishes at the pin. Absorb their angular factors into \(W\). Only the first one contributes to \(W(0,0)\).

## Second derivation of the parallel exclusion

The [parallel proof](E6_PARALLEL_EDGE.md) uses a weaker remainder estimate. Here we give another check, retaining the possibility of a triple zero so that the elementary short bound is sufficient. We use (1) to see the only possible order-eight resonance directly.

Write \(a=b=L\) in the notation of the main proof, with \(b=(\lambda,\omega_6)\). These are equal integers. Put \(r=\log t,\ P=\chi_\lambda=t^{-L}p\), and let \(H\) be its Hessian in \((r,u)\). Take orders in \(t\) on a putative competing Puiseux arc. The leading target is angular. The known departure of the target direction and kernel from their limits, both of order one in the original vertex parameter \(\epsilon\), forces
\[
 \begin{aligned}
     \delta&=\operatorname{ord}\epsilon,\qquad 0<\delta<1/2,\\
     \operatorname{ord}P_u&=-2L\delta,\qquad
     \operatorname{ord}P_r=R=-(2L-1)\delta<0,\qquad
     H(1,\kappa)^t=0,\quad\operatorname{ord}\kappa=\delta .
 \end{aligned}
\]
Here the strict upper bound follows because a competing height higher than \(2L\) requires \(\operatorname{ord}_\epsilon t>2\). A face competitor has order \(m\ge2\) as both its top coefficient and angular derivative vanish.

Write \(q=\operatorname{ord}u>0\), allowing infinity. If \(p\) is dominated by \(A u^m\) also after derivatives up to order two in the sense that other terms have strictly higher orders than \(mq-jq\) after \(j\) angular derivatives, the determinant of \(H\) starts with \(-m L^2 A^2 t^{-2L}u^{2m-2}\) for finite \(q\), impossible. Logarithmic radial differentiation does not decrease the order of each series monomial.

**Small multiplicity.** If \(m=2,3\), necessarily \(q\ge2/m>\delta\) by this test. Along the arc the \(r\)-derivative gives
\[
     \dot P=P_r+\dot u P_u,\qquad \dot P_u=(\dot u-\kappa)P_{uu}.
\]
The orders are \(R\) and \(R-\delta\) respectively by the displayed hypotheses. Since \(R<0\), \(P\) itself has order \(R\). Consequently \(p,p_u,p_{uu}\) have orders \(L+R,L+R-\delta,L+R-2\delta\). Removing any analytic unit leaves these orders unchanged. By Weierstrass preparation remove such a unit and keep a monic polynomial in \(u\), with lower coefficients \(O(t^2)\) by uniqueness of the preparation modulo \(t^2\) (or compare terms through first order). Remove its term of degree \(m-1\) by \(v=u+O(t^2)\), a translation depending only on \(t\). Then \(Q=\operatorname{ord}v>\delta\).

For \(m=2\) the last order is zero, hence \(2v\) must have order \(\delta\), impossible. For \(m=3\) write the polynomial \(v^3+B(t)v+C(t)\). Its second derivative gives \(Q=L+R-2\delta\), finite. Its first derivative forces \(B\) of order \(Q+\delta<2Q\). The polynomial itself then forces \(C\) of order \(Q+2\delta\). The two integer orders cannot differ by \(\delta\).

**Eightfold pin.** If \(h\) is even, only the pure factor occurs, excluded by the same determinant (or zero target at \(u=0\)). Otherwise \(h\ge3\) is odd. We use (1).

1. If \(7q<h\) the pure monomial determinant again suffices.
2. If \(7q>h\), \(P_u\) has order \(h-L\), so \(h<L\). Then \(H_{ru}\) has the same order. Thus \(t^L H_{uu}\) must have order \(h-\delta\), forcing \(6q=h-\delta\) by (1). In particular \(q>\delta\). But \(t^L H_{rr}\) has order at least \(\min(8q,h+q,2h)>h+\delta\), contradicting the kernel relation.
3. If \(7q=h\), write \(u\sim c t^q\), and \(B=W(0,0)/(c^7V(0,0))\). Growth of \(P_r\) implies \(L>8q\). The scaled entry \(t^L H_{uu}\) has order \(6q\). For \(t^L H_{ru}, t^L H_{rr}\) the coefficients at the first possible orders \(7q,8q\) are proportional respectively to
   \[
                  -8L-(L-h)B,\qquad L^2+(L-h)^2 B.
   \]
   They cannot vanish together, as that requires \(L=8q\). Thus the kernel relation forces \(\delta=q\). Similarly the corresponding terms for the scaled gradient are proportional to \(8+B,-L-(L-h)B\) and cannot both vanish. The prescribed gradient orders therefore force \(q=L/(2L+7)\).

The last equation gives \(h=3\) and \(L=21\). But \(L\) is even since
\(3L=4l_1+3l_2+5l_3+6l_4+4l_5+2l_6\)
with \(l_2,\ldots,l_6\) all odd. This excludes the final resonance.

## Reproduction and limits

Run [the exact verifier](tools/check_e6_axis_session.py) from this folder.

~~~sh
python tools/check_e6_axis_session.py
~~~

It checks the polynomial determinant identity by an independent signed expansion, all residues needed modulo 16 and all central Descartes sign conventions. For 64 D5 controls it sums all 1920 signed permutations before taking the confluent coefficient and compares every surviving Laurent coefficient and the pin order. In E6 it reconstructs the 27-weight orbit for both omitted ends, checking the spin parity of **every** coset in the first defect layer. It verifies the inverse Cartan parity excluding the resonance. These finite checks control signs and structure. The analytic arguments, including the unbounded-label real multiplicity estimates and the passage through Puiseux arcs, are proofs on paper.

Nothing here bounds arbitrary complex D5 zeros in the same way. The application to the [Springer map](https://arxiv.org/abs/1701.01538) uses real conjugation in the specialization argument of the main note. Excluding all real plane competitors suffices there for oddness. It leaves room for other complex critical inverses.
