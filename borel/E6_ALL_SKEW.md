# Orthogonal walls and a Hessian commutator for E6

## 1. The statement

Use [the general Lie paths](E6_ALL_SPECTRAL_REVIEW.md), §1.
The group is split simply connected E6 over a number field.
All representations are irreducible of nonzero highest weight.
In a finite list use the actual trace-normalized Springer maps,
with the Weyl marking allowed. In that notation, if a coset
subgroup is intransitive on any packet entry, there is a nonzero
map
\[
                     f^*\omega_Y(21A)\longrightarrow\omega_X .
\]
Consequently the corresponding coset curve has only finitely
many points of degree \(d<20\deg A\) with unchanged residue field
over \(Y\). This is a project deduction. It also applies over
any fixed extension of the field of constants. It does not on
its own bound all failures of full monodromy.

Write \(h=F(t)\) for the normalized character gradient in one
such entry on its effective torus, \(B=D_{\log}F\) and
\(J=\det B\). Use the Weyl metric, the 27 minuscule power sums
\(I_j(h)=\sum_{\nu\in W\omega_1}(\nu,h)^j\) and the positive
root product \(\Phi\). With one fixed volume on the Cartan put
\[
 \begin{split}
 T(h,B)&=\operatorname{vol}\big(
    \nabla I_2\wedge\nabla I_5\wedge\nabla I_6\wedge\nabla I_8
                   \wedge [\nabla^2 I_5,B]\big),\\
 L(t)&=T(h,B)/(J\Phi(h)).
 \end{split}
\]
Identify the skew commutator with a bivector by the metric.
The numerator transforms by the Weyl sign, is linear in \(B\),
and has degree \(1+4+5+7+3=20\) in \(h\). Thus the proof of
[the five-form estimate](E6_ALL_SPECTRAL_REVIEW.md), §2, applies
verbatim with \(5+36-20=21\) at infinity. That argument treats
both escaping places and the extra ramification at the Lie
discriminant. In particular it does not require finiteness of
the gradient on the torus.

We prove below that \(T(F(t),B(t))\ne0\) as a function. It
follows by the full symmetric action that the sum of \(L\)
over any invariant nonempty proper packet subset is nonzero
on a general path. Otherwise every subset sum of this size
vanishes, forcing all values equal and zero. The sum thus
supplies the indicated map. The independent function is the
sum of the characters on the same subset. Apply the
[arithmetic interpolation lemma](E6_ALL_INTERPOLATION.md), §§2–3,
with 21 replacing 6. The two strict bounds there become
\(2d-40\deg A<0\) and \(2d-20\deg A<d\).

## 2. The test at two orthogonal walls

When \(h\) lies in \(r^\perp\cap s^\perp\) for orthogonal roots,
the functional \(T(h,-)\) on symmetric matrices must be a
multiple of \(B\mapsto (r,Bs)\). It is odd under both commuting
reflections. Only the \(r,s\) mixed component has these two
eigenvalues. The multiple is nonzero at a general point.
All ordered orthogonal pairs are conjugate, since the roots
perpendicular to the highest root form A5. For
\(r=\alpha_1,s=\alpha_6\) one test uses Dynkin coordinates
\((0,2,3,5,7,0)\) and \(B=r\otimes s+s\otimes r\). The
[integer check](tools/check_e6_all_skew.py) gives residues 992
and 516 modulo 1009 and 1013, using \(3C^{-1}\) for pairings
and suppressing the fixed gradient and Hessian factors. Here
\(C\) is the Cartan matrix.

Hence it suffices to exhibit a regular torus point above the
intersection with \((r,Bs)\ne0\). Étaleness then allows a
general target on the intersection. Neither root wall is
used as a general path in the arithmetic conclusion.

## 3. The edge and square tests

Use the edges \(13,34,45,56,24\), support \(S\), labels \(d_i\),
simple roots of squared length two. A retained node \(i\) is
active. Use at most two retained nodes, nonadjacent. Write
\(R\) for the inactive nodes not neighboring any retained node,
\(D\) for all the remaining nodes outside the retained ones and
\(R\). In the lowering letters \(t^{-\alpha_k}\) put the letters
of \(R\) equal to 1, those of \(D\) equal to \(\varepsilon c_k\)
and keep independent letters at the retained nodes. Remove
\(t^\lambda\) after differentiating the character and suppress
the nonzero trace scalar.

Write \(S_d(x)=1+\cdots+x^d\), \(\partial_x=x\,d/dx\) and
\(A_{q,d}(x)=q S_d-\partial_x S_d\). For \(q\ge\max(2,d)\),
the polynomial has positive degree and simple roots strictly
outside the unit circle by [the edge proof](E6_ALL_AFFINE_REVIEW.md),
§2. In particular \(S_d\), \(1+x\) and \(xS_{d-1}\) are nonzero
at each root.

**One retained node.** Choose positive orthogonal roots \(r,s\)
with \((r,\alpha_i)=(s,\alpha_i)=1\), \(s-r\) supported on \(R\),
and \(q=(r,\lambda)\ge\max(2,d_i)\). The full gradient is
orthogonal to \(s-r\) by the fixed Weyl subgroup on \(R\).
Thus it suffices to solve the \(r\) equation. At grade zero it
is \(A_{q,d_i}(x)=0\). Take any root. The mixed Hessian entry
at grade zero is then \(-\partial_x A_{q,d_i}\ne0\).

**Two retained nodes.** Take \(i,j\) with no common inactive
neighbor. Put \(\delta=\alpha_i,\gamma=\alpha_j\), \(d=d_i\),
\(e=d_j\), and choose positive orthogonal \(r,s\) with
\[
             ((r,\delta),(r,\gamma))=(1,0),\qquad
             ((s,\delta),(s,\gamma))=(1,1).
\]
Require \(q=(r,\lambda)\ge\max(2,d)\) and
\(p=(s-r,\lambda)\ge\max(2,e)\).
With retained letters \(x,y\) the grade-zero equations for
\(r,s-r\) are
\[
                A_{q,d}(x)S_e(y)=S_d(x)A_{p,e}(y)=0 .
\]
Take roots of the two \(A\)'s. The Jacobian in \(x,y\) is
invertible. The mixed entry for \(r,s\) is
\(-(\partial_x A_{q,d})S_e\ne0\). These follow directly from
the grade-zero weights \(\lambda-a\delta-b\gamma\), each of
multiplicity one.

### Regularity of the perturbation

Let \(E\) be spanned by \(\lambda\) and the retained simple
roots. These are independent since all simple coordinates of
\(\lambda\) are positive. The grade-zero Hessian is nonsingular
on \(E\). After dividing by the product of the \(S\)'s, take
the Schur complement of the leading 1 in this basis of weight
vectors. Independence gives diagonal entries
\(-\partial_x A_{q,d}/S_d\) and, if present,
\(-\partial_y A_{p,e}/S_e\). They are nonzero.

For each \(k\in D\) the first layer using this letter is the
\(R\)-module of highest labels \(-\alpha_k|_R\) times a
polynomial \(P_k\) in the retained letters. For active \(k\)
the polynomial is the product of the retained \(S\)'s times
\(1+x_\ell\) for each retained neighbor \(\ell\) of \(k\).
For inactive \(k\) use the product of the \(S\)'s replacing the
factor at its unique retained neighbor by
\(x_\ell S_{d_\ell-1}(x_\ell)\).

For clarity, this assertion also holds when active \(k\)
touches both retained nodes. In the highest weight Verma
presentation first impose the integrability relations at all
grade-zero nodes. The resulting module is parabolically induced,
free over the negative radical by PBW. Degree one in \(k\) alone
is the tensor product of the grade-zero module with the root
spaces of that degree, an irreducible grade-zero Levi module
of highest labels \(-\alpha_k\) restricted to its nodes
(generated by \(f_k\) by Jacobi). A relation at a positive-grade
node \(l\) starts in degree \(d_l+1\) in that letter because
the generating vector is singular. Thus no further quotient is
taken here for active \(k\). For inactive \(k\) one removes
exactly the Levi summand generated by \(f_k v_\lambda\), the
highest summand of the tensor product. The ordinary two-factor
\(\mathfrak{sl}_2\) tensor rule gives the replacement stated
above. The hypothesis on common neighbors avoids extra summands
in this subtraction.

All \(P_k\) are nonzero at the chosen roots. Set \(c_k=1/P_k\)
there. The first-order block on \(E^\perp\) is now the sum of
squares of the projected vectors \(\alpha_k+\eta\) with positive
multiplicities, where \(\eta\) runs through the lowering deficits
of the indicated \(R\)-module. These real vectors span by the
zero deficits and the weight differences on every component of
\(R\), each touching \(D\). The block is positive definite.
The implicit function theorem solves the stated equations by
varying the retained letters by \(O(\varepsilon)\). Their
grade-zero variation stays in \(E\), and the off-diagonal blocks
have positive order. Thus for small nonzero \(\varepsilon\) the
Hessian is nonsingular and the mixed entry persists. All assigned
letters lift through the finite torus isogeny.

## 4. Finite part and its scope

Run `python tools/check_e6_all_skew.py` with SymPy.
The script generates the roots by reflections. For each of
the 63 supports, take all positive labels equal to one as a
lower bound. It finds an edge in 44 cases and a square in 12
more. For the square search impose \((s-r)_l\ge0\) in simple
coordinates for all active \(l\), with strict inequality at
\(j\). Also \(r_i\ge1\) by \((r,\alpha_i)=1\). Thus both lower
bounds persist whenever any labels increase. On each remaining
support the same tests work if **any one** label is raised to
two. This leaves exactly the weights with all positive labels
one on supports
\[
                         1,\quad2,\quad3,\quad5,\quad6,\quad
                         16,\quad126 .
\]
For these the script computes \(T\) directly, using the longest
word Demazure operators and the fundamental-weight torus values
\((2,3,5,7,11,13)\). In the order \(1,2,3,16,126\) the residues
modulo 1009 are \(753,536,332,782,132\), and modulo 1013 they
are \(10,78,745,630,424\). Diagram symmetry accounts for 5
and 6. Nonzero reduction proves characteristic-zero nonvanishing.
For these small entries this last calculation tests the tensor
itself. No assertion about simultaneous wall inverses for them
is required.
