# Transfer out of a centered pin cluster

This project deduction uses the hypotheses of the
[velocity moment proof](A_STRICT_CHANGE_MEANS.md) for
\(k\ne0,\ \gamma=1<p\). A cluster means a maximal pin
cluster on the active slots, and a group is defined by
the limiting ratios after common rescaling of those slots.
There are at least two groups by the exposed-face
argument in the [pin transfer](A_STRICT_SECOND_FINAL_PIN.md).
Write \(S=\|\lambda\|^2,\ D_*=p-1=\nu u\).

Call a nonsingleton cluster \(C\) centered when
\(\sum_{i\in C}\lambda_i=0\). On such a cluster (3)
of the velocity moment proof gives
\[
       D\lambda=-\kappa_C\lambda,\quad
       \kappa_C>0,\quad m_i=m_C=a+2\kappa_C/S.
\]
On a singleton \(J\) put \(m_J=a\).

**Transfer theorem.** For a centered \(C\), take
any cluster \(J\) in a different group which is
centered or a singleton. No centering assumption
is imposed on any third cluster. Then \(C\) has
size two and for either \(i\in C\)
\[
      \frac{2m_C+m_J}{k}\lambda_i=-2d_i^0,
              \qquad \kappa_C=2(d_i^0)^2,                    \tag{1}
\]
where \(d_i^0\) denotes the pin denominator gradient.
When \(J\) is centered, (1) also holds after exchanging
\(C,J\). The constancy of \(m_j\) on the target cluster
is used below.

## 1. Contributions from a third slot

We spell out the modifications to §§2–4 of the pin
transfer proof. Put
\[
      \tau_{C,J}=(2m_C+m_J)/k,\qquad
      \tau_{J,C}=(2m_J+m_C)/k .
\]
The first parameter is nonzero. Indeed for opposite
coefficient signs in \(C\) and one slot in \(J\), the
product of the two triangle orientations costs \(2D_*\)
and has positive leading coefficient by the mixed pairs.
Their sum cannot vanish at order \(D_*\), by reality.
The same gives \(\tau_{J,C}\ne0\) when \(J\) is
nonsingleton.

Use the transpose interpolation gauge of the pin transfer.
For offsets \(z_i\) in \(C\) and
\(R_i=\prod_{l\in C,\ l\ne i}(z_i-z_l)\) its internal
block reduces to
\[
       (A_C)_{ii}=d_i^0,\qquad
       (A_C)_{il}=\frac{R_l}{R_i(z_l-z_i)}\quad(l\ne i).
\]
Likewise on \(J\), with zero matrix for a singleton.
This gauge follows from the internal unit pairs and
triangle comparisons, using the sign proof in
§1 of the [velocity moments](A_STRICT_CHANGE_MEANS.md).
Indeed all pairs meeting distinct clusters have positive
order and the internal triangle signs are recovered
from the repeated derivative sums. Each \(A_C\) is
nilpotent with kernel spanned by \((1/R_i)_i\) as in
the transpose interpolation proof.

Now the entries \(B_{ij}\) for \(i\in C,\ j\in J\)
have one order, since on a triangle containing an
internal pair and two such crossing pairs both
orientations cost exactly \(D_*\) by their sum and
product. Denote their leading coefficients by \(X_{ij}\).
The opposite rectangle has leading coefficients
proportional to \(\lambda_i\lambda_j/X_{ij}\), since
\(P_{ij}/u\to-k\lambda_i\lambda_j\).

Fix any active slot \(l\) outside \(C,J\). We claim
\(B_{il} B_{lj}/B_{ij}\) has **constant residue** on
\(C\times J\). Multiply numerator and denominator by
\(B_{ji}\). The product of the two triangle orientations
costs strictly more than \(2D_*\), since one more edge
crosses groups and the third pair has positive cost.
Their sum divided by \(u\) has residue
\(\lambda_i\lambda_j\lambda_l(m_C+m_J+m_l)\).
If this vanishes, the limit is zero. Otherwise exactly
one orientation survives. It is enough to show the choice
is constant in each of \(i,j\) separately.

Vary \(i\) first. If \(l\) is outside its group,
both crossing orders to \(l\) are constant over \(C\),
as just shown for \(j\). If \(l\) is in the group of
\(C\), fix \(j\) and gauge all entries \(B_{jv}\)
to one for \(v\) in the group of \(C\). The matrix
inside that group is integral, by the triangle bound
through \(j\) and the order-\(D_*\) pairs to \(j\).
The surviving orientation is the unique unit direction
between \(i\) and \(l\). Opposite choices for two slots
of \(C\) would give a unit directed triangle through
their unit pair, impossible since its reverse and sum
have positive order. Varying \(j\) gives the same proof
with the roles and directions reversed. Thus the
residue is either always zero or always
\(-\lambda_l(m_C+m_J+m_l)/k\). The isolated slot
also contributes zero, by (4) in the
[first velocity proof](A_STRICT_SECOND_LARGE.md).

## 2. The shifted transfer

Write \(c\) for the sum of the constant residues from
these other slots. Directly from the \(j\)-derivative
of \(P_{ij}\) in the pin displacement,
\[
     (B^2)_{ij}/B_{ij}-2B_{jj}
        =\partial_j P_{ij}/P_{ij}\ \longrightarrow\
                                    \tau_{J,C}\lambda_j .
\]
Indeed the reference pair and its derivative are
\(o(u)\) across different groups, and the repeated jet
gives the numerator after division by \(u\).
Consequently
\[
   A_C X=X\left(
       \operatorname{diag}_{j\in J}(2d_j^0+\tau_{J,C}\lambda_j)
                                      -A_J-c\,\mathrm{Id}\right).
                                                               \tag{2}
\]
In particular the column space of \(X\) is invariant.

For each fixed column put \(r_i=1/(R_i X_{ij})\).
The triangle equations involving two slots of \(C\)
give, as in §3 of the pin transfer,
\[
   \frac{r_i}{r_l\lambda_l}-\frac{r_l}{r_i\lambda_i}
                       =\tau_{C,J}(z_i-z_l).
\]
In size at least three, the two vectors
\(r_i,1/(\lambda_i r_i)\) are independent affine
functions of \(z_i\) by the nonzero skew identity.
Their product is the unique quadratic or lower-degree
polynomial taking the values \(1/\lambda_i\). Thus
all columns are proportional: factoring fixes the
two functions up to reciprocal scaling and interchange,
and interchange reverses the nonzero skew identity.
By (2) every column then lies in the kernel of \(A_C\).
Hence \(r_i\) is constant, so \(1/\lambda_i\)
is nonconstant affine in \(z_i\). Translating the
offsets gives \(\lambda_i=b/z_i\) for some \(b\ne0\).
Now \(\sum 1/z_i=0\) and the cluster eigenvalue gives
\[
       \kappa_C=1/z_i^2-d_i^0/z_i.
\]
Multiply by \(z_i^2\) and sum. This gives
\(\binom{|C|}{2}=|C|-\kappa_C\sum z_i^2<|C|\),
a contradiction. Thus \(C\) has size two. If \(J\)
is centered the reversed proof gives size two there too.

When \(X\) has rank one, including singleton target,
its columns again lie in the kernel and the skew identity
gives (1), since the two \(\lambda_i\) are opposites.
In rank two both clusters are pairs, and the reversed
rectangle also has rank two by the entrywise reciprocal
formula, which preserves rank for a \(2\times2\)
matrix of nonzero entries. Use the reversed (2).
Its shifted matrix on \(C\) is similar to the nilpotent
\(A_J\); its trace forces the scalar shift to vanish
since the \(d_i^0\) and \(\lambda_i\) each sum to zero.
The determinant then gives
\((d_i^0+\tau_{C,J}\lambda_i)^2=(d_i^0)^2\).
The parameter is nonzero, giving (1) again.

## 3. All nonsingleton and centered

Suppose every active cluster is centered and nonsingleton.
For fixed \(C\), all clusters \(J\) outside its group
share the same \(m_J\) by (1). They have the same
\(\kappa_J\), hence the same \(|d_j^0|\), and by the
reversed (1) the same \(|\lambda_j|\). Since each contains
an opposite pair, distinctness permits only one external
cluster. There are at least two limiting residue groups,
so applying this to every \(C\) leaves just two clusters
of size two. This contradicts \(n-1\ge6\).

This proves \(r\ge p\) in the all-centered case.
The proof uses neither the integral gauge nor an estimate
on higher closed walks. The
[exact controls](tools/check_a_strict_second_transfer.py)
test the transpose interpolation, skew identity and pair
specialization. The constancy across third slots and
the scalar trace argument above are additional deductions.
