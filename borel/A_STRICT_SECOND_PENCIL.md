# A polynomial map with one unknown coefficient

This is a project deduction for the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
It uses the [real bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md)
and the [projective differential](A_STRICT_ALTERNATE.md).
All assertions concern the real marked family in those proofs,
over an algebraic angular coefficient field in characteristic
zero. In particular the image passes through the general point
of the reciprocal hypersurface over the absolute constants.

## The statement

Let \(W\subset K=\lambda^\perp\) have dimension \(m\ge2\).
Consider the first angular targets in a fixed translate of
\(W\), varying with rank \(m-1\). Their conormal on \(W\)
is \(n=v|_W\), a nonzero covector in general position. Its
projective directions fill a dense subset of \(\mathbb P(W^*)\)
by strict curvature. Indeed the normal variation paired with
the differential of the image induces a definite form on the
quotient by the kernel of the image differential. Thus the
projective normal has rank \(m-1\), and the tangent hyperplane
at each general point is the kernel of \(n\).

**Lemma.** There is no such family parametrized by a full
open set of \(Z\in W\) and given, up to the fixed translation,
by
\[
       Y(Z)=B(Z)+t(Z)D(Z),\qquad
       D(Z)=b+HZ,\quad H=H^t,\qquad n\cdot D(Z)=0,          \tag{1}
\]
where \(B\) is polynomial and \(t\) is an unknown scalar.
Formal families with full parameter rank are allowed.
The metric on \(W\) is the Euclidean metric on the sum-zero
letter space. No gradient hypothesis on \(B\) is needed.

## Proof

A zero slope everywhere gives a polynomial motion, impossible
by the projective differential, for instance on a general
line of nonzero image rank. A fixed nonzero slope direction
is ruled out by the moving normals. Along any line through
a general real point on which \(D\) is proportional to a
fixed direction, the target is constant. This is exactly
the last argument of §3 of the bounded chamber proof. Absorb
the proportionality factor into \(t\) near that point. The
reciprocal letters are polynomial on the line up to translation
and a scalar in a fixed direction, and both directions are
killed by the marked normal. The chamber argument is valid
for these formal branches by its uniqueness and specialization
argument.

Suppose \(D\) vanishes somewhere, say at \(Z_0\).
Along lines through \(Z_0\), the derivative of \(Y\) is zero.
In fact the chamber argument shows that \(B\) modulo the
fixed direction is constant on each such line. The polynomial
identity holds at \(Z_0\) even if the original scalar is
undefined there. Thus \(n\cdot(Y-B(Z_0))=0\) on the family.
Differentiation gives \(dn\cdot(Y-B(Z_0))=0\) as well.
Full projective variation of \(n\) forces \(Y=B(Z_0)\),
contrary to rank.

Otherwise \(H\) is singular, and all lines parallel to
\(\ker H\) have constant target. Rank forces this kernel
to have dimension one. In orthogonal coordinates \((U,y)\)
with last axis along the kernel, restrict to a general fixed
\(y\). The transverse affine slope has the form \((d(U),c)\),
where \(c\ne0\) is constant and \(d'\) is invertible and
constant. The first \(m-1\) components \(n_0\) of \(n\) are
not all zero since \(n\) kills the slope.
Writing \(B=(B_0,B_y)\), differentiation of (1) gives
\[
          n_0^t\big(B_0'-d B_y'/c +t d'\big)=0 .
\]
The determinant gives a monic equation after division by
\(\det d'\). Thus \(t\) is integral over the polynomial
ring in \(U\), of field degree at most \(m-1\). The
reciprocal letters of the original target are rational
in \(U,t\) by recovery of the normal on the general
marked sheet, and integral units by their fixed product
and integral differences. On the normalization of projective
\((m-1)\)-space in this extension, they have divisors
supported above infinity on at most \(m-1\) prime divisors.
As in §3 of the bounded chamber proof, their multiplicative
rank modulo constants is at most \(m-2\), inconsistent with
the target rank \(m-1\). This proves the lemma.

## Lifting a scalar through lower orders

Here is a convenient way this lemma applies. Let a series
\(P(Z,t)\) with polynomial coefficients have an actual
integral scalar \(t_\epsilon(Z)\) and satisfy
\[
   P(Z,t_\epsilon)=\epsilon Y+o(\epsilon),\qquad
          [\epsilon^s]P=B_s(Z)+tD(Z),\quad 0<s\le1
\]
with no lower terms, where the slope is as in (1).
Suppose \(n\cdot D=0\). For \(s=1\) the contradiction
is immediate. If \(s<1\), take the displayed coefficient
nonzero. Then \(D\not\equiv0\) since \(Z\) varies freely.
The components of \(D\) have no nonconstant common factor,
since otherwise the affine slope would have fixed direction.

Solve successively for the coefficients of \(t_\epsilon\)
at orders below \(1-s\). At each step the next coefficient
times \(D\) is a known polynomial vector, by the previous
steps and polynomiality of \(P\). Hence that coefficient is
polynomial by coprimality. At order one the remaining unknown
enters only as a scalar times \(D\), exactly (1).
The calculation can be done in the ring of formal series
in \(Z\) after using the actual \(Z\) coordinates as local
parameters, in common ramified orders. It never divides
by a scalar of positive valuation without accounting for
that valuation.

## Extra components of the moving target

There is a useful variant when the family passes through
the original fixed-radial family of rank \(m-1\) in a
translate of \(W\), yet the whole target may leave that
translate. Allow \(B,tD\) in (1) to take values in \(K\),
still with \(Z\) varying freely in \(W\), and require
\(v\cdot D=0\). Suppose
\[
         D(Z)=b+HZ,\qquad b\in K,\quad H:W\to W,\quad H=H^t.
\]
If the projection of \(b\) off \(W\) is nonzero,
assume also that \(B\) has constant projection there.
All other hypotheses about the rank and normals on the
original fixed-radial family are unchanged. In particular
the full target passes through a general point over the
absolute constants.

If the rank is \(m-1\), the full image stays in the
original translate. One justification without any
algebraicity assumption on the unknown scalar is the
formal constant rank theorem. Choose \(m-1\) components
with independent differentials on the original subfamily.
Use them as coordinates, adjoining a transverse parameter.
With these components fixed all other derivatives in the
last parameter vanish by rank. Thus every component is
already determined on the subfamily. With \(b\in W\)
this reduces to (1), by projection. With \(b\notin W\)
it forces \(t\) constant and gives a forbidden polynomial
motion.

If the rank is \(m\), lines of fixed slope direction
are impossible by the same bounded chamber argument
in the full target. They exist whenever \(H\) is singular
or \(b\in W\). A zero slope identically is already excluded.
In the remaining case \(H\) is invertible, so the covector
\(\pi_W v\ne0\) and \(v\cdot D=0\) give
\[
            \det(D_Z(\pi_W B)+tH)=0 .
\]
This yields integrality of degree at most \(m\), again
impossible by the unit argument, now in \(m\) variables
of image rank \(m\).

The lower-order lifting proof still applies with target
in \(K\) and \(b\in W\). In particular, when a lift from
orders below one is required, no constancy condition on
the extra components of the final polynomial \(B\) is
needed.
