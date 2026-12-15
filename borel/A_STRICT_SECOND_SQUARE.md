# Repeated stationary values of a longest-cycle polynomial

This is an algebraic deduction for the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
It concerns a different divisibility condition from the
[dense linear factor test](A_STRICT_ALTERNATE_CHORDS.md).
We work over an algebraically closed field of characteristic
zero.

Let \(H\) be a nonzero homogeneous polynomial of degree
\(d\ge4\) with the longest-cycle support in §§1–3 of that
test, including the indicated uniqueness on triples in
degree four. Explicitly, on the vertices of any contributing
cycle in its cyclic order, the full squarefree coefficient
is nonzero. On exact supports of size at least three only
the gap monomial is allowed. The exponent at a selected
slot is its distance from the preceding selected slot.
On pairs the same rule holds, allowing also the reverse
orientation on adjacent pairs. Pure powers are allowed.
Only these restriction rules are used. Call a slot active
if its coefficient in the linear form \(L\) is nonzero,
and assume at most one inactive slot.

**Lemma.** In degree four also assume \(H,L\) are real and
\(H\) harmonic for the real Euclidean metric. The factor
and the constant may still be complex. For \(c\ne0\), no square \(F^2\) with homogeneous
\(\deg F\ge2\) divides \(H-cL^d\).

## Cycles of length at least five

Fix a contributing cycle. Rescale each active coordinate
so that \(L\) on it has coefficient one. If \(i,j\) are
adjacent active slots and some active \(k\) on this cycle
neighbors neither, \(H_k\) restricts to zero on the
\(i,j\)-plane. This follows from the prescribed gaps,
including the absence of a first power of \(X_k\) in
either two-slot monomial. Here subscripts denote partial
derivatives. Thus on this plane \(F\) divides
\(-dc(X_i+X_j)^{d-1}\) by the square divisibility.

Consequently the binary restriction of \(H\) is divisible
by \((X_i+X_j)^4\). It has at most four monomials, so is zero.
Indeed at a nonzero point of the affine ratio, the first
four Euler derivatives starting at order zero give a
Vandermonde test. This argument also shows that \(F\)
does not vanish on either coordinate axis away from zero.

For \(d\ge6\) every active adjacent pair has such a \(k\),
since at least two cycle slots neighbor neither. This
also holds for \(d=5\) with all slots active. With five
vertices and one inactive \(h\), list the cycle as
\((h,1,2,3,4)\). The pairs \(1,2\) and \(3,4\) have
the required property. All active pure powers therefore
vanish in every case. The possibly untreated pair \(2,3\)
in this last case has only one possible monomial left.
Indeed at \(X_3=1,X_4=-1\) with other entries zero we
have \(L=F=0\), so \(H_2=0\). Only the coefficient
of \(X_2 X_3^4\) could contribute, by the chord \(2,4\)
and the gap three at slot 2 on the triple.

Suppose some nonzero term on this cycle uses active slots
only. Take a minimal such support. It has size at least
two and the restriction is a single monomial
\(a\prod X_i^{d_i}\), all \(d_i>0\). On this support
\(F\) is nonzero on all axes and vanishes at some projective
point in the torus. Indeed even in the binary case both
pure powers of \(F\) are present. At any such zero the
difference
\[
                    a\prod X_i^{d_i}-c(\sum X_i)^d
\]
and its first derivatives vanish.
 This forces \(\sum X_i\ne0\)
and \(X_i/\sum X_j=d_i/d\) for every \(i\), by taking
logarithmic derivatives. In size at least three this is
impossible by dimension. In size two that root has exactly
multiplicity two in the difference, since the second
derivative of \(d_1\log X_1+d_2\log(1-X_1)\) at \(d_1/d\)
is nonzero. Thus \(F\) can have only one simple projective
root and no others, impossible in degree at least two.

Hence the chosen cycle must contain \(h\) and \(H\)
vanishes on its active coordinate plane. There \(F\)
restricts to a nonzero multiple of a positive power of
the sum of the active coordinates. So the coefficient of
\(X_h\) on the cycle is divisible by this sum. The last
three active variables argument of
[the omitted-letter test](A_STRICT_CONTACT_CYCLE_FACTOR.md)
now contradicts the squarefree coefficient. To recall it,
write \(m=d-1\). This coefficient uses the last active
variable in every term except a possible pure power of
the first, excluded by setting the last to zero.
On the last three \(u,y,z\) it is
\[
     A z^m+B y^{m-1}z+C u^{m-2}z^2+D u^{m-2}yz .
\]
Putting \(z=1,y=-1-u\) and taking the first two coefficients
forces \(B=A=0\) since \(m\ge4\). No pure power remains.
A minimal nonzero support has just one monomial by the gap
rule, contradicting divisibility. This proves the lemma
for \(d\ge5\).

## A four-cycle

The only possible degree is two for \(F\), since \(H=cL^4\)
itself contradicts the support rules on any four-cycle
(use two adjacent active slots). After scaling write
\[
                   H=(X^t Q X)^2-c_0 L^4,\qquad c_0\ne0 ,
\]
with \(Q\) symmetric. Restrict to slots \(1,2,3,4\) in
cyclic order, the first three active. Write \(l_i\) for
the rescaled coefficient in \(L\), so \(l_1=l_2=l_3=1\)
and \(l_4\) is zero or one. In the symmetric tensor
\[
 T_{ijkl}=Q_{ij}Q_{kl}+Q_{ik}Q_{jl}
                     +Q_{il}Q_{jk}-3c_0 l_i l_j l_k l_l
\]
the entry \(T_{1234}\ne0\). The following vanish by the
gap rules:
* \(T_{iiij}\) on any ordered opposite pair,
* \(T_{iijj}\) on any adjacent pair,
* \(T_{iijk}\) when \(j,k\) are the two neighbors of \(i\).

The first rule gives
\[
        D=Q_{11}=Q_{33}\ne0,\qquad Q_{13}=c_0/D .
\]
Put \(E=Q_{22},\ a=Q_{12},\ b=Q_{23}\). The other rules give
\[
         DE+2a^2=DE+2b^2=E c_0/D+2ab=3c_0.              \tag{1}
\]
If \(D^2=c_0\), then \(a=b\), and the corresponding
calculation through slot 4 gives \(Q_{14}=Q_{34}\)
even if \(l_4=0\). Rows 1 and 3 agree on these four
slots, so \(T_{1234}=T_{1124}=0\), impossible.

If \(l_4=1\), \(E\ne0\) by the opposite pair \(2,4\),
and \(E^2\ne c_0\) by the same argument. Equation (1)
forces \(b=-a\) and \(DE+Ec_0/D=6c_0\). Interchanging
the pairs gives \(DE+Dc_0/E=6c_0\). Hence \(E=\pm D\).
Here \(Q\) may be taken real and \(c_0>0\), scaling \(H\)
by a nonzero real constant if necessary. Indeed before any
slot rescaling the imaginary part of the square of the
quadratic in the expression for \(H\) is proportional to
\(L^4\). If nonzero, both its real and imaginary quadratic
parts would be multiples of \(L^2\), already impossible.
Otherwise the quadratic is real or purely imaginary. In the
real expression after scaling, harmonicity forces \(c_0>0\)
by integrating over the original unit sphere, or taking
the Laplacian twice. This works over a real closed field
as well by the sum of squares formula. The minus sign
would give \(D^2=-7c_0\), impossible. The plus sign gives
\(D^2=5c_0\), also impossible by (1).

Finally if \(l_4=0\), the rules give \(Q_{44}Q_{24}=0\),
\(D Q_{44}+2Q_{i4}^2=0\) for \(i=1,3\), and
\(D Q_{24}+2Q_{i4}Q_{i2}=0\) for the same indices.
If \(Q_{44}=0\) then all three entries \(Q_{i4}\) for
\(i=1,2,3\) vanish. Otherwise \(Q_{24}=0\) and
\(Q_{12}=Q_{32}=0\). Either possibility contradicts
\(T_{1234}\ne0\). This proves the lemma.
