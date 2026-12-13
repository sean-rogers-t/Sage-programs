# An orthogonal polar obstruction for two terms of different degrees

This is a project deduction used for the aligned angular charts in
[the F4 polar proof](F4_POLAR_REVIEW.md), §24 and following.
It handles the case in which a leading angular derivative survives
but the order of the radial component forces cancellation of two
leading values. We give two independent arguments for the finiteness
step. The first works without factoring the lower form.

## 1. Lemma

Use a real Euclidean three-space with its complexification.
Let \(P\) be a product of \(M\) distinct real linear forms up to
a nonzero scalar. Let \(R\) be a form of degree \(l<M\), allowing
a constant. Put \(G=P+R\). Let \(B\) be a product of real linear
forms, possibly 1. Suppose

* \(BP,BR,B\) are harmonic, and \(G\) is reflection invariant
  in each hyperplane of \(B\);
* \(m\) is a nonzero real covector, nonzero on each normal of
  \(B\), and the restriction of \(P\) to \(W=\ker m\) is a
  squarefree binary form of degree \(M\).

Fix \(a>1\) with \(K=(M-l)a-M>0\). For a general \(w\in W\)
there is **no** \(z\ne0\) satisfying
\[
       dG(z)=c m,\quad c\ne0,\qquad
       D^2G(z)w=0,\qquad aP(z)+(a-1)R(z)=0 .                \tag{1}
\]
The argument below assumes \(M\ge2\).

### Why only finitely many points need be considered

First drop the Hessian condition. Write \(s=m(z)\).
The equations \(d_W G=0\) are finite over the \(s\)-line.
Indeed in two coordinates on a translate of \(W\) the top
forms of those two equations are the partials of \(P|_W\).
They have no common projective zero by squarefreeness. Thus
the fiberwise projective closure of the equations misses
infinity, and the affine proper morphism is finite.

On the remaining locus \(P=-(a-1)G,\ R=aG\), so Euler gives
\(sc=-KG\). A curve of solutions would have nonconstant \(s\)
and \(G\ne0\) at its general point. Along that curve
\(dG=c\,ds\), whence \(G s^K\) is a nonzero constant for
integral \(K\). More generally taking orders at a point over
\(s=0\) on the normalization gives
\(\operatorname{ord}G=-K\operatorname{ord}s<0\).
Such a point exists by finiteness after taking the closure.
This contradicts regularity. Thus \(z\) belongs to a finite
list independent of \(w\).

### No point on that list works

For a general \(w\) equation (1) would now force
\(D^2G(z)\) to kill the whole of \(W\). The Euler identity for
the first derivatives gives \(dP(z),dR(z)\in\mathbb C m\).
If \(P(z)=0\), then \(s=0\) and \(d_W P(z)=0\), violating
squarefreeness. If \(z\) is on a wall of \(B\), reflection
invariance contradicts \(dG=c m\). We may thus set
\[
        x=z/s,\quad m(x)=1,\quad d\log P(x)=M m .
\]
The point \(x\) is real. Indeed evaluating at \(y=\Im x\)
and taking imaginary parts gives
\(-\sum_{\ell\mid P}\ell(y)^2/|\ell(x)|^2=0\).
All factors are real on \(x\), so \(y\in W\) and all factors
annihilate \(y\), which is impossible for \(y\ne0\).

Write \(C(x)=\sum_{b\mid B}\langle b,m\rangle/b(x)\).
Using harmonicity of \(B\) and the products, both \(P,R\)
satisfy
\[
          \Delta U+2\langle d\log B,dU\rangle=0 .
\]
For \(P\) at \(x\), this gives
\[
 -2M C(x)=\Delta P/P
    =M^2\|m\|^2-\sum_{\ell\mid P}\|\ell\|^2/\ell(x)^2
       \ \le\ M(M-1)\|m\|^2.                              \tag{2}
\]
The inequality is strict by Cauchy–Schwarz since the real
covectors \(\ell/\ell(x)\) are not all equal.
On the other hand the Hessian of \(G\) at \(z\) is a multiple
of \(m^{\otimes2}\). Put \(t=a/(a-1)\), so \(R=-tP\) there.
Evaluating on \(z,z\) and using the same differential equation
for \(G\) gives
\[
 [M(M-1)-t l(l-1)]\|m\|^2+2(M-t l) C(x)=0 .
\]
But \(M-t l=K/(a-1)>0\) and
\[
 M(M-1)-t l(l-1)-(M-1)(M-t l)=t l(M-l)\ge0 ,
\]
contradicting (2). This also handles \(l=0\).

## 2. Independent projective argument for the finiteness step

Here is another proof in the full range \(K>0\). The case \(s=0\)
is already finite by the binary top forms. Away from it \(P,R\)
are nonzero and the critical equation implies
\[
        (a-1)d\log P-a\,d\log R-K\,d\log m=0 .
\]
A curve of solutions has projective image a curve, since
the ratio \(P/R\) fixes scaling up to finitely many choices.
Meet its projective closure with \(m=0\). The valuation
of the displayed equation on a local branch gives
\[
         (a-1)\operatorname{ord} P
            =a\operatorname{ord} R+K\operatorname{ord} m .
\]
Thus \(P=0\) there. In a local affine chart take \(v=P,\ t=m\)
as coordinates, possible by squarefreeness. The \(dv\) coefficient of the differential equation
gives
\[
                (a-1)R=a v\,\partial_v R .
\]
Since \(\partial_v R\) is regular, \(\operatorname{ord} R\ge
\operatorname{ord} v\). This contradicts the displayed valuation
identity even if \(P,R\) have a common factor. This shorter
argument was isolated on independent review.

## 3. Application at the aligned tie

In the notation of [§9 of the polar proof](F4_POLAR_REVIEW.md)
the leading forms after division are \(P=P_9/B\) and
\(R=P_{r_0}/B\), including their nonzero scalar coefficients.
Here \(P_9\) and the changed form are harmonic by the angular
determinant eigenfunction equation, taking lowest homogeneous
terms. The pinned arrangement product \(B\) is harmonic because
it is anti-invariant for that subsystem and has minimal possible
degree among its nonzero anti-invariants. Both quotients are
reflection invariant for this subsystem. For a fully retained
orthogonal target the only roots perpendicular to \(m\) in F4
are the radial pair. The angular arrangement intersections are
axes, signed vectors of shape \((1,1,0)\), and signed diagonals.
The first two are angular root directions. For the third the
span with the radial direction contains another F4 root, as in
[the nonzero-row proof](F4_NONZERO_ROWS.md), §10. Hence \(P|_W\)
is squarefree and \(m\) is regular for the pinned subsystem.

When the two terms tie at displacement \(u^q z\), the common
order is \(Mq=1+lq\). If \(q<\delta\) and \(dG(z)\ne0\),
the angular order is \((M-1)q\) and the radial order is
\((M-1)q+\delta>Mq\). The leading angular target, conormal
and radial equations are exactly (1). On B3 the height \(a\)
is \(2d_1+4d_2+3d_3\ge9\), so \(K>0\) for the cubic and
quartic changes and the independent argument applies as well.
The lemma excludes these competitors. It makes no assertion
when the leading gradient itself vanishes.
