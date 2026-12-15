# Exact root-binomial part of the F4 Jacobian

**Theorem.** Take a nonzero irreducible highest weight \(\lambda\)
of complex F4 and write \((d_1,d_2,d_3,d_4)\) for its **shifted**
Dynkin labels in Bourbaki order. Set
\[
   n_{\rm long}=\gcd(d_1,d_2,d_3,d_4),\qquad
   n_{\rm short}=\gcd(2d_1,2d_2,d_3,d_4).
\]
For the Springer–Cayley map on the torus the entire binomial part
of its Jacobian, up to a Laurent unit, is
\[
   \prod_{\alpha>0}
   \left(\frac{1-t^{n_{\mathrm{length}(\alpha)}\alpha}}
               {1-t^\alpha}\right)^2.
\]
This includes every translated subtorus of codimension one, including
contracted divisors. On a chamber wall the only possible factors
are \(1+t^\alpha\) at all short positive roots, exactly when both
ordinary short labels are odd. Each then has multiplicity **two**.
In that case the character vanishes along each of these divisors,
so the gradient takes values on its one-dimensional normal line.
Thus the deletion of binomial factors in the wall monodromy proof
costs at most this fixed product.

This project deduction uses the
[Kostant–Michor construction](https://arxiv.org/abs/math/0109066),
[Rogers's torus formula](https://arxiv.org/abs/1701.01538), standard
highest weight theory and the Weyl character formula. Up to nonzero
constant the Jacobian is \(J=\det D^2\chi_\lambda\) for logarithmic
derivatives \(D\). We use the [fan test](WALL_GEOMETRY.md), the
[ray](WALL_FOLD_F4_END.md) [results](WALL_FOLD_F4_INNER.md),
and the elementary face extractions of the
[bounded-width proof](WALL_F4_BINOMIAL.md). The exact sharpening
here is independent of any asymptotic monodromy argument. For
strict weights this recovers part of the stronger existing project
[determinant theorem](F4_UNRESTRICTED_DETERMINANT.md), which
also proves irreducibility of the remaining factor in that range.
The added classification is on walls.

## 1. Forced factors

For a root \(\alpha\), the gcd of the pairings of
\(\lambda+\rho\) with the coroots of all roots of its length
is the indicated \(n\). Indeed the orbit of a simple coroot of one
length generates the lattice on its two nodes, together with \(m\)
times the coroot lattice on the opposite pair, where
\(m=1\) for long \(\alpha\) and \(m=2\) for short \(\alpha\).
Reflect first across the middle bond, then across the adjacent end.
This gives those generators and the resulting lattice is invariant
under every simple reflection.

When \(\xi\ne1,\ \xi^n=1\), pair the Weyl numerator terms by
\(s_\alpha\) on \(t^{-\alpha}=\xi\). They cancel. The denominator
is generically nonzero there, so \(\chi_\lambda\) vanishes on
the divisor. The F4 character lattice is the root lattice, in which
the roots are primitive. The tangential three-by-three block of
the Hessian vanishes on this divisor and its determinant of size
four therefore vanishes to order at least two. The gradient lies on
the root line there. At the identity the weight moments are positive
definite, excluding \(\xi=1\).

## 2. Reduction to an active middle node

The fan test shows every possible normal is a root. On a single
fundamental ray there are no binomial factors, since the irreducible
determinant there is Weyl invariant and no root line is invariant
under F4. On other supports the same fan test lets us assume both
nodes of the chosen length are active, except possibly on supports
13 for long and 24 for short normals.

Use the variables \(y,x,z,u\) in chain order as in the bounded-width
proof, with \(y,x\) of the chosen length, \(x,z\) central. The
respective shifted labels are \(R,P,q,h\). We test \(x=\xi\).
For a face character \(f\) normalized by removing the highest
monomial, use the bordered log moment
\[
 G(f)=\det\begin{pmatrix} f & (Df)^t\\ Df&D^2f\end{pmatrix}.
\]
It gains only a monomial factor on multiplying \(f\) by a monomial,
by a row and column change. The extraction of the bounded-width proof
uses an arbitrary proper face subsystem, omitting one outside node
and including the others each once. This coefficient of the normalized
\(J\) is a nonzero constant times \(G(f)\) times the corresponding
first layers \(f_j\), one per included node.

For either exceptional support 13 or 24 retain \(x,y\), include
\(z\) and omit \(u\). Then \(x\) is inactive and
\(f=1+(1+x)y+O(y^2)\). Thus \(G(f)\) starts with \(xy^2\).
As \(z\) is active, \(f_z=f g_m\), where
\(g_m=h_m(1,x,xy)\) is the complete homogeneous symmetric polynomial
of degree \(m\). Its \(y^m\)-coefficient is \(x^m\). This excludes
all binomials in these remaining cases.

Assume henceforth \(P,R\ge2\). Put \(S_j=1+x+\cdots+x^j\),
\(S=S_{P-1}\), \(M=S_{m-1}\), \(W=S D_x^2 S-(D_x S)^2\).
By §2 of the bounded-width proof any candidate \(\xi\) kills
\[
          W S(1+x)
          \begin{cases}
             S S_m & q>1,\\
             M(S-1)&q=1,
          \end{cases}
\]
and \(W(\xi)\ne0\). The extraction there omits \(u\), so the
argument works equally when **all** labels are active.

## 3. The single-bond face

Retain \(x,y\). Its normalized A2 character is
\[
 f=\frac{1-x^P-y^R+x^{P+R}y^R+x^P y^{P+R}
                         -x^{P+R}y^{P+R}}{(1-x)(1-y)(1-xy)}.
\]
The first \(z\)-layer is \(f_z=f g_m\) if \(q>1\), and
\(f_z=f g_m-f'\) if \(q=1\), with \(P\) increased by \(m\)
in \(f'\). If \(h>1\) we may instead include the \(u\)-layer \(f\).

Suppose \(S(\xi)\ne0\). Then \(G(f)(\xi,y)\ne0\). Its first
coefficient is \(W S(1+x)\), except that we need the next term
at \(-1\). There \(P\) is odd, \(S=1,\ W=(P^2-1)/4\) and the
second coefficient is \(4W [y^2]f(-1,y)-1\), nonzero since
\([y^2]f(-1,y)=0\) or 1. These formulas follow by the bordered
determinant, using \([y]f=S(1+x)\) and
\([y^2]f=S S_2-\mathbf{1}_{R=2} S_{P+1}\).
So a binomial requires \(q=h=1\) and then \(S(\xi)=1\), by the
edge condition. But now the linear coefficient of \(f_z(\xi,y)\)
is \(\xi M(\xi)\), which could vanish only for \(m=2,\xi=-1\).
In this case the second coefficient is one, since \(g_2=1+y^2\)
there and \([y^2]f=[y^2]f'\). This excludes the case.

Hence \(S(\xi)=0\). If \(f(\xi,y)\ne0\), with first term \(C y^j\),
then \(j>0\) and
\[
      G(f)(\xi,y)=-(D_x S(\xi))^2 j^2 C y^j+O(y^{j+1}).
\]
This follows by expanding on the \(x\) entries, with \(D_x S\ne0\).
Thus whenever \(q>1\) or \(h>1\), a binomial requires
\(f(\xi,y)\equiv0\), equivalently \(\xi^P=\xi^R=1\).

For \(q=h=1\) this same necessity at \(m=2,\xi=-1\) needs
one more argument. Suppose \(P\) even and \(R\) odd. Here
\(g_2=1+y^2\) and \(f_z\) is a nonzero scalar times
\(y^R(y^2-y^P)/(1-y^2)\). This excludes \(P>2\).
For \(P=2\) retain \(y,x,z\), a C3 face, omitting \(u\).
In letters \(t_0,t_1,t_2\), take \(y=t_1/t_0,\ x=t_2/t_1,\ z=t_2^{-2}\), and \(w_i=t_i+t_i^{-1}\).
The unnormalized character \(F\) is the determinant with rows
evaluating the monic polynomials \(U_{R+2}(w),w^2-1,1\), divided
by the Vandermonde, where
\(U_j(t+t^{-1})=(t^{j+1}-t^{-j-1})/(t-t^{-1})\).
This is the usual sine determinant with frequencies \(R+3,3,1\).
At \(t_2=-t_1\), \(F\) equals \(U_{R+2}(w_1)/w_1\) up to sign,
independent of \(t_0\) and nonmonomial in \(t_1\). Its mixed
log derivative in \(t_2,t_0\) is nonzero there. Indeed the top
\(w_0^R\)-coefficient before restriction is up to sign \(w_1+w_2\).
Hence in the log frame \(t_0,t_1,x\) the bordered determinant
reduces to minus the square of this mixed entry times the nonzero
one-variable bordered moment in \(t_1\). A nonzero Laurent polynomial
has vanishing log curvature exactly when monomial. This contradiction
settles the special case.

## 4. The double-bond face and its extension

Write \(\delta=2\) for long \(x\) (type C along the \(x,z,u\)
face) and 1 for short \(x\) (type B). Use
\[
 x=t_0^{-\delta},\quad z=t_0/t_1,\quad u=t_1/t_2,\qquad
 E=\delta P/2,\qquad b^{-\delta}=\xi.
\]
We may use a cover. If \(b^2=1\), then \(m=2,\xi=-1\).
The preceding section forces \(P,R\) even, giving exactly a forced
factor. Assume \(b^2\ne1\). First retain just \(x,z\). Its character
is the two-variable sine quotient with frequencies \(E,E+q\).
Since \(b^{2E}=1\), this vanishes identically at \(t_0=b\) precisely
when \(b^{2q}=1\). The Weyl denominator is nonzero generically
and distinct positive sine frequencies are independent. The
attachment character in the extra \(y\)-layer cannot vanish
identically there. Its frequencies are \(\delta,\delta+1\),
which cannot both give zero at \(b\). The layer is the product of
these characters up to monomials because \(y\) is active. Thus if
\(b^{2q}\ne1\), the leading bordered determinant argument of §3
with \(z\) replacing \(y\) excludes the line. We must have
\(b^{2q}=1\), hence \(q>1\) and \(\xi^R=1\).

If \(b^{2h}=1\) too we have precisely a forced factor. Indeed
\(b^2=\xi^{-1}\) for long roots and \(\xi^{-2}\) for short roots.
We now
exclude \(b^{2h}\ne1\). Retain \(x,z,u\) and call the normalized
character \(F\). Its sine frequencies are \(E,E+q,E+q+h\). Write
\(s_a(t)=t^a-t^{-a}\), \(w_i=t_i+t_i^{-1}\). At \(t_0=b\)
only the last frequency survives in that column. Thus up to a
monomial and scalar
\[
 F(\xi,z,u)=
 \frac{s_E(t_1)s_{E+q}(t_2)-s_{E+q}(t_1)s_E(t_2)}
 {s_{\delta/2}(t_1)s_{\delta/2}(t_2)
  (w_1-w_0)(w_2-w_0)(w_2-w_1)}.
\]
Restore the highest weight normalization here. The first nonzero
\(u\)-term is \(u^h L(z)\), since the largest \(t_2\)-power in
the numerator alternant drops by \(h\). Up to monomial,
\[
                 L(z)=\frac{s_E(t_1)}{s_{\delta/2}(t_1)(w_1-w_0)}.
\]
Also \(D_x F(\xi,z,0)=A(z)\ne0\), by its \(z\)-constant \(D_x S\).

For \(E>\delta/2+1\) the indicated quotient grows at both zero
and infinity. Thus \(L\) is nonmonomial. In \(G(F)\) subtract
the \(u\) row divided by \(h\) from the initial row and similarly
for columns. The new first row starts with \(A\) in the \(x\)
column, everywhere else at order \(h+1\) or higher. This gives
\[
     [u^{2h}]G(F)(\xi,z,u)=-h^2 A^2(L D_z^2L-(D_zL)^2)\ne0 .
\]

Only the threshold \(E=\delta/2+1\) remains. Indeed for
\(\delta=1\) and \(P=2\) one would have \(b^2=1\).
At threshold either \(P=2,\delta=2,\xi=-1\) or
\(P=3,\delta=1,\xi\) has order three. In both cases the quotient
giving \(L\) is one and
\(s_{E+q}(t)/s_E(t)\) is a monic polynomial \(R_0(w)\) of degree
\(q\) with no term of degree \(q-1\). This follows by geometric
summation, since \(2\mid q\) or \(3\mid q\), respectively.
The character on the line is therefore, up to monomial and scalar,
\((R_0(w_2)-R_0(w_1))/(w_2-w_1)\). Remove a scalar times a
\(z\)-monomial from \(F\), and redefine \(A\) accordingly.
As \(t_2=b/(zu)\) and \(q\ge2\), the divided difference starts
with \(w_2^{q-1}+w_1 w_2^{q-2}\), giving
\[
          F(\xi,z,u)=u^h(1+u V+O(u^2)),\qquad V=1+z^2/b^2 .
\]
Apply the same row and column operations. In the submatrix at
indices first, \(z\), \(u\), the \(u,u\) term starts with
\(h^2 u^h\). The top two-by-two block starts at \(u^{h+1}\)
with entries \(V/h^2,-D_z V/h,D_z^2 V\), and the cross entries
to \(u\) also have order at least \(h+1\). The \(x\) entries
against first and \(z\) start with \(A,D_z A\). Consequently
\[
    [u^{2h+1}]G(F)(\xi,z,u)=
        -\big[h^2 A^2 D_z^2 V+2h A(D_z A)(D_z V)+(D_z A)^2 V\big].
\]
If zero, the largest and smallest candidate powers from the
Laurent polynomial \(A\) give
\((a_{\max}+2h)^2=a_{\min}^2=0\), where \(a_{\min}\le a_{\max}\)
are its extreme exponents. This is impossible.
This exhausts the possible extraneous binomials.

## 5. Multiplicity

For a forced factor return to the A2 face \(x,y\) and include \(z\).
Here \(f=(x-\xi)B(y)+O((x-\xi)^2)\), where \(B\) has nonzero
constant \(S'(\xi)\). It is nonmonomial. For \(\xi\ne-1\)
use the linear term, and at \(-1\) use the second term, which
is \(P/2\) if \(R>2\) and \(-1\) if \(R=2\).
In \(G(f)\) the coefficient of \(x-\xi\) is
\(-\xi^2 B(B D_y^2 B-(D_y B)^2)\ne0\).
For \(q>1\) the layer \(f_z=f g_m\) vanishes simply. For \(q=1\)
only \(m=2,\xi=-1\) is forced, and the \(y\)-constant
\((1+x)(S-1)\) of \(f_z\) has a simple zero. Thus the extracted
coefficient has order at most two, proving equality.

## 6. Independent checks

Run `sage -python tools/check_wall_f4_binomial_exact.py`. The
[checker](tools/check_wall_f4_binomial_exact.py) uses direct
weight multiplicities for A2 and the B3 and C3 faces, without
forming sine determinants. It checks the sign at \(-1\), the
normal coefficient for multiplicity, the example of a disappearing
attachment layer, both threshold expansions (including the next
bordered determinant coefficient), and both nonthreshold orders.
The examples include \(h>1\). Separately the checker differentiates
the two **full F4 alternants** through the required order by weighted
orbit sums and recombines them by the quotient rule. At test points
modulo 1009 the resulting determinant has the predicted orders zero
and two, including cases where the two root lengths give different
answers. These are checks on the characteristic-zero proof.

The first version of the threshold calculation used the reciprocal
of \(z^2/b^2\) in \(V\). Direct C3 moments caught this orientation
error. With \(u=t_1/t_2\) the linear correction is
\(u w_1/t_1=u(1+z^2/b^2)\), as used above. The extreme-exponent
contradiction survives the correction.
