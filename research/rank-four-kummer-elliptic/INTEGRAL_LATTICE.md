# The integral locally split lattice in rank four

Write each generator in the character-first frame as
$M_p=\left(\begin{smallmatrix}K_p&0\\ X_p&E_p\end{smallmatrix}\right)$.
The mixed block in this note is in units of $\kappa=2\pi/\sqrt3$.
In these coordinates all six archived generators preserve $\mathbb Z^4$.
An integral local splitting requires the stronger equation
$E_p S_p-S_p K_p=X_p$ with $S_p\in M_2(\mathbb Z)$ for each meridian.
At 4 the first column would have to satisfy

$$
 (E_4+I)S_4e_1=X_4e_1,\qquad
 E_4+I=\begin{pmatrix}2&2\\0&2\end{pmatrix},\qquad
 X_4e_1=\binom{0}{-1}.
$$

The bottom coordinate gives an integral parity obstruction.

## The index-two sublattice

Let $K'=2\mathbb Ze_1\oplus\mathbb Ze_2$ in the Kummer quotient,
and take its inverse image in the four-state lattice. This is the unique
monodromy-stable index-two sublattice of the original lattice that contains
the entire original elliptic lattice. Indeed, any such sublattice is the
inverse image of an index-two sublattice of $K$. The latter corresponds
to a line in $K/2K$. The action of $K_{-4}$ there is
$\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)$, which fixes
only the line spanned by $e_2$. All other Kummer generators preserve this
line as well.

Set $T=\operatorname{diag}(2,1,1,1)$.
Conjugation gives $M'_p=T^{-1}M_pT$. In particular,
$X'_p=X_p\operatorname{diag}(2,1)$. The following integral matrices satisfy
$E_p S_p-S_p K'_p=X'_p$. Each listed quadruple is in row-major order.

| Meridian | Mixed block $X'_p$ | Integral shear $S_p$ |
|---|---|---|
| $4$ | $(0,-4,-2,0)$ | $(1,0,-1,-2)$ |
| $0$ | $(0,0,0,0)$ | $(0,0,0,0)$ |
| $-4$ | $(0,0,4,4)$ | $(0,0,0,2)$ |
| $-12$ | $(2,4,-2,-4)$ | $(1,2,0,0)$ |
| $-16$ | $(6,8,-12,-16)$ | $(1,2,1,0)$ |
| $\infty$ | $(4,0,-8,-8)$ | $(2,2,0,0)$ |

## Exact primitivity

The repaired class is primitive in integral parabolic cohomology with
coefficients $\operatorname{Hom}(K',E)$. To see this, suppose it equals
$n[Y]$ for a locally integrally split cocycle $Y$, with integer $n>1$.
Use an integral global shear to set $Y_0=0$, which is possible because
$Y$ splits locally at zero. In this normalization,

$$
 X'_p=nY_p+E_p A-AK'_p
$$

for a single integral matrix $A$. At zero, $X'_0=Y_0=0$ and
$K'_0=-I$, so $(E_0+I)A=0$. Its determinant is 4, forcing $A=0$.
All entries of all $X'_p$ must therefore be divisible by $n$. Their
greatest common divisor is 2.

The remaining possibility $n=2$ would require $Y_4e_1=(0,-1)^T$.
The first Kummer generator at 4 still sends $e_1$ to $-e_1$, so the
bottom entry of $(E_4+I)S_4e_1$ would have to be $-1$. The displayed
matrix $E_4+I$ excludes this. Hence no $n>1$ divides the parabolic
class. The rank-three restriction retains its previously established
divisibility by two, since its character generator $e_2$ is unchanged.

The verifier uses the generators recovered by the weighted braid calculation and checks the ordered product relation at infinity. [Physical comparison theorem](README.md)

[Exact integer verifier](verify_integral_lattice.py) · [Archived matrices](../rank-three-elliptic-character/source/integral_parabolic_candidate_certificate.json)
