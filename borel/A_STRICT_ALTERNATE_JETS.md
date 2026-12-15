# Three jets at a regular alternant normal

This is a local deduction for the [type A problem](A_STRICT_SESSION.md).
It strengthens the [affine-factor theorem](A_STRICT_ALTERNATE_ALTERNANT.md)
under the extra hypothesis that **no normal entry is zero**.
Only the cubic restriction on the tangent hyperplane is required.
The zero-radial-pairing application below uses the actual alternating
numerator, rather than just the radial Laplace equation.

## Rigidity theorem

Let \(B\) be a nilpotent endomorphism in dimension \(n\ge3\),
over an algebraically closed field of characteristic zero. Use
\[
                  D(X)=\det[\exp(X_j B)v_j]_{j=1}^n .
\]
Write \(D_l\) for homogeneous pieces. Suppose
\[
       D_0=0,\qquad D_1=\sum_i\lambda_i X_i,\qquad
       D_2=0,\qquad D_3|_{D_1=0}=0,
\]
with \(\lambda_i\) nonzero and pairwise distinct. Then \(B\)
has rank one and \(D=D_1\).

### Reduction to a skew matrix

Simultaneous translation preserves \(D\), hence \(\sum\lambda_i=0\).
The columns at the origin have rank \(n-1\), with one relation
using every column by the nonzero linear coefficients. Rescale
the columns so that \(\sum v_i=0\), compensating by the choice of
volume form to preserve \(D\). Their span is identified with
\(V_0=\mathbb C^n/\langle\mathbf1\rangle\) by the images of
the standard basis vectors, with the analogous convention over
the chosen field. Choose its annihilator \(l\) so that
\(l Bv_i=\lambda_i\). These equalities use the same scalar for
every column since the relation has all coefficients one.
The pure \(X_i^2\) coefficients give \(l B^2v_i=0\). Thus
\(l B^2\) is proportional to \(l\), necessarily zero by nilpotence.
Choose a complementary vector \(e\) with \(l(e)=1\),
\(l B e=0\), possible because \(lB\) is nonzero on \(V_0\).

In these coordinates \(B\) has lifted matrix
\[
              \begin{pmatrix} T&h\\ \lambda^t&0\end{pmatrix}.
\]
Choose the representative of each column of \(T\) modulo
\(\mathbf1\) with diagonal entry zero. Then \(T\mathbf1\)
is a multiple of \(\mathbf1\), and \(\lambda^t T=0\),
\(\lambda^t h=0\) by \(l B^2=0\).
Put \(X=\operatorname{diag}(X_i)\) in matrix expressions.
The lifted columns in \(V_0\) have matrix
\[
 U=I+TX+\tfrac12(T^2+h\lambda^t)X^2+\cdots .
\]
The last row of the actual columns is exactly \(\lambda^t X\).
Computing the determinant modulo the common-vector relation gives
\[
           D=\lambda^t X U^{-1}\mathbf1\cdot\det U .
\]
For example append the column \((\mathbf1,0)^t\) in the lifted
space, and choose the sign by the linear term. The quadratic
condition gives \(\lambda_i T_{ij}+\lambda_j T_{ji}=0\).
Thus \(T=u\operatorname{diag}(\lambda_i)\) for a skew matrix \(u\).
Now \(\lambda^tT=0\) gives \(u\lambda=0\) and \(T\mathbf1=0\).

### The cubic

Set \(s_i=\lambda_i X_i\), \(m=u\operatorname{diag}(\lambda_i)u\),
and
\[
     b_{ij}=(m_{ii}+h_i-m_{ij}-h_j)/\lambda_i,\qquad
     C_{ijk}=u_{ij}+u_{jk}+u_{ki}.
\]
Direct expansion gives
\[
     2D_3=\sum_{i\ne j} b_{ij}s_i^2s_j+
                     2\sum_{i<j<k} C_{ijk}^2 s_i s_j s_k.     \tag{1}
\]
For details write \(N=T^2+h\lambda^t\). Twice the cubic
coefficient is
\[
  2s^t T X T X\mathbf1-s^t N X^2\mathbf1+
          \Big(\sum s_i\Big)
           \left(\operatorname{tr}(NX^2)-\operatorname{tr}(TXTX)\right).
\]
The \(N\)-terms give the ordered pairs in (1) since
\(N_{ij}=\lambda_j(m_{ij}+h_i)\). The other two terms are
\(-2\sum s_i(us)_i^2+2(\sum s_i)\sum_{i<j}u_{ij}^2s_i s_j\),
giving the squares in (1).

Restrict first to \(s_i=-s_j\), other entries zero. Then \(b\)
is symmetric. Also \(b\lambda=0\) by \(m\lambda=0\) and
\(\lambda^t h=0\). Symmetry and \(m=m^t\) give the divided
difference rule
\[
       (\lambda_i-\lambda_j)b_{ij}=\rho_i-\rho_j,\qquad
                      \rho_i=m_{ii}+2h_i .
\]
Interpolate \(\rho_i=f(\lambda_i)\) with \(\deg f<n\).
The operator
\[
        (Lf)_i=\sum_{j\ne i}\lambda_j
            \frac{f(\lambda_i)-f(\lambda_j)}{\lambda_i-\lambda_j}
\]
on such evaluations has constants as its exact kernel.
Indeed for \(f(x)=x^d,\ 1\le d<n\), the sum is the value at
\(\lambda_i\) of
\[
            -d x^d+\sum_{l=1}^d x^{d-l}\sum_j\lambda_j^l .
\]
The triangular diagonal is nonzero in every positive degree.
Thus \(b=0\). On each triple the cubic restriction now gives
\(C_{ijk}=0\) by taking three nonzero \(s\)'s of sum zero.
Consequently \(u_{ij}=c_i-c_j\), with \(\sum \lambda_i c_i=0\).
All entries of \(m\) are then the same, so \(b=0\) makes \(h\)
a constant vector, zero in the quotient. In the original space
\(Bv_i=\lambda_i(e+\bar c)\), where \(\bar c\) is the class
of \(c\) in \(V_0\), and both \(e,\bar c\) are killed by \(B\).
Thus \(B\) has rank one, and expansion of the columns gives
exactly \(D_1\).

### Check and boundary case

The [exact checks](tools/check_a_strict_alternate_jets.py) expand
Taylor columns separately and test (1) coefficientwise at six
rational inputs, three linear and three nonlinear. They also
give a counterexample to dropping the nonzero-entry condition.
For a basis \(e_1,e_2,e_3,e,f\) take the five initial columns
\(e_1,e_2,e_3,-e_1-e_2-e_3,f\) and let
\[
              B e_i=i e,\quad Be=f,\quad Bf=2e_1-e_2 .
\]
Then \(B^4=0\), the rank is three and
\[
     D_0=D_2=D_3=0,\qquad D_1=X_1+2X_2+3X_3-6X_4 .
\]
But the coefficient of \(X_1^3 X_2\) is one. This also follows
by column expansion directly. Any term of degree two or three
must replace at least one of the first four columns, since they
are dependent. At degree two the two first derivatives in those
slots are collinear, and a single second derivative repeats the
last column. A derivative in the last slot contributes a vector
in \(\langle e_1,e_2,e_3\rangle\), so cannot supply the missing
\(f\) in combination with just one first derivative there.
In degree three the only way to recover direction \(e\) is to
take a first derivative in one of the first four slots. With a
second derivative in another, \(f\) is repeated, and the last
slot has zero second derivative. The stated quartic coefficient
uses \((2e_1-e_2)/6\) and \(2e\) in the first two slots.
The example concerns the nilpotent determinant alone. It makes
no assertion of realization by actual character letters.

## Application at an unpinned primary contact

Use the effective strictly dominant \(\mathrm{SL}_n\) comparison
of the [joint-scale test](A_STRICT_ALTERNATE_RADIAL.md), \(r=n-1\ge4\).
Use the ordered Cartan, the fixed real trace multipliers and
the varying real angular family of that note. Assume
\[
        p=0,\quad \lambda\cdot w=0,\quad
                   \lambda_i\ne0\text{ for every }i.
\]
Here the last entries are in the vector-letter coordinates,
so they are pairwise distinct by strictness. Assume further
that \(c=1\) and the fastest motion is purely radial
(\(k=1,\ j=0\)) in the joint-scale test. Write
\[
       q_0=\nu g(0),\qquad
       b_0=\max_{m\ge2} \frac{-\nu D^m g(0)}{m-1} .
\]
In this paragraph \(q_0\) is an order, with no relation to
central order. **Then \(0<q_0\le b_0<1\).**

Indeed the scaled full gradient at radius \(\epsilon\) is
\(\lambda+O(\epsilon)\) by the divergence proof in the
joint-scale note. For clarity, in this unpinned situation
any nonconstant leading variation of order \(a<1\) at that
scale is a gradient on the two-dimensional space orthogonal to
the slower residues. Its potential is harmonic by (5) of
the [primary test](A_STRICT_ALTERNATE.md) because the drift
is bounded and \(a<1\). The gradient vanishes along the
one-dimensional family of fastest motions, hence the potential
has a repeated factor after subtracting a constant. This
contradicts harmonic squarefreeness, independently of angular rank.
Thus the full Hessian \(J=D^2g(0)\) is bounded. Moreover \(q_0>0\)
by the radial scalar identity, and \(0<b_0<1\). The strict
positivity follows from the higher monomial pole, whose
nonconstant leading exponential sum has a nonzero Taylor
coefficient of some degree. The finite support bounds all
orders below, so a positive maximum is attained. Each fixed
quotient is strictly below one by the gradient estimate.

The unscaled angular matrix \(\partial_z\log s\) has all its
elementary-divisor orders strictly below one, and its normalized
residue span does not contain \(w\). Indeed the full column
\(\epsilon\dot{\log s}\) vanishes modulo \(\epsilon\), and
all \(r-2\) columns of lower order in the joint test must
therefore already be supplied by the angular matrix. If \(w\)
belonged to their span the radial column could be raised to
order greater than one. Let \(C<1\) be the largest of the
angular orders and \(l\ge1\) its multiplicity. We have \(C>0\).
Otherwise the angular residues and \(w\) would span \(r-1\)
directions in the singular face locus of dimension at most
\(r-2\). Here one uses scaling in direction \(w\) on the
leading torus units. Also all normalized angular residues
belong to \(K=\lambda^\perp\) by
\(\lambda\cdot\partial_z\log s=O(\epsilon)\), proved by the
scalar differentiation in the primary test without any
nonzero-pairing assumption.

Take the subspace \(T\subset K\) of normalized angular residues
of orders strictly below \(C\). Write \(E=T^\perp\), of
dimension \(l+2\). Follow the \(l\) motions of order \(C\),
subtracting slower angular derivatives to keep the displacement
in \(E\), as in the previous proofs. These motions keep
\(\epsilon\) fixed. The reduced displacement \(X\) has rank
\(l\), lies in \(E\cap K\), and the first transverse targets
\(\bar Y'\) vary with rank \(l\) in the affine plane
\(\bar Y+(E\cap K)\). The latter follows from pairing the two
angular derivative columns of different orders by symmetry of
\(J\). The slow columns have limiting directions in \(K\),
so the argument uses no radial correction. No nonzero fixed
vector of \(E\cap K\) is killed by all marked normals \(v'\)
along this family, by strict curvature as before.

The least order \(a\) of the nonconstant gradient terms at
\(\epsilon^C X\) is at most \(C\), by
\(J(-\dot{\log s})=A\lambda+O(\epsilon)\). If \(a<C\), the
leading variation is a gradient on the complement of
\(T+\mathbb Rw\), of dimension \(l+1\), by differentiation
in the slower angular and radial directions. Its potential
is harmonic since the drift stays bounded. The projection of
the \(l\)-parameter family to this complement has rank \(l\)
by independence of \(w\) and the angular residues. The same
repeated-factor contradiction gives \(a=C\).

Write the leading variation at order \(C\) as \(\nabla H(X)\)
with no linear or constant term in \(H\). It is independent
of \(T\). This time
\[
                    (D^2H)(X)w=A\lambda
\]
by radial differentiation, since the scaled gradient reduces
to the constant \(\lambda\). It follows that on \(K\) the
function \(H\) is invariant by \(w\)-translation. On the
reduced angular family its gradient vanishes, since the true
gradient there is \(\lambda+O(\epsilon)\). That family, together
with translations in \(T+\mathbb Rw\), fills a dense subset
of \(K\), by the same independence of residues. Thus \(H|_K=0\).
The polynomial \(H\) cannot be just quadratic. Otherwise its
Hessian is constant and kills \(v'\) along the entire family by
the actual kernel equation. By symmetry and the displayed
identity its image contains \(\lambda\) and also a vector
not parallel to \(\lambda\), since \(w\perp\lambda\) and
\(\lambda\ne0\). Project the latter to \(K\) to obtain the
forbidden nonzero fixed vector in \(E\cap K\).

If \(\deg H=d\ge3\), a coefficient of \(D^d g(0)\) has
order \(-(d-2)C\), so \(b_0\ge C/2\). Also the cubic term
of the Taylor series of \(g\) restricted to \(K\) has order
strictly greater than \(-C\), by \(H|_K=0\).
Suppose \(q_0>b_0\). Then the first coefficient of
\(g(\epsilon^{b_0}X)\), at order \(b_0\), has zero constant,
linear part \(\lambda\), no quadratic term since \(J\) is
bounded, and cubic term zero on \(K\) by \(2b_0\ge C\).
There are no pins, so the [lattice lemma](A_STRICT_ALTERNATE_ALTERNANT.md)
represents it by exactly (1) of that note. The three-jet
theorem makes it linear. This contradicts the definition of
\(b_0\), completing the order restriction.

The argument does not classify a nonzero leading constant at
scale \(b_0\), nor a scale controlled by a moving pin, nor a
normal with one zero letter.
