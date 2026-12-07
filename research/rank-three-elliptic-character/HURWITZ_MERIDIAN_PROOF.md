# Four meridians from the relative Abel integral

Use a real base point $s_*>4$, stems passing above the intervening real punctures, and counterclockwise circles. Monodromy acts on the right of a fundamental matrix. In this convention the four entries of (77.7) are

$$
 (b,c,e,g)=\frac{2\pi}{\sqrt3}(0,4,-4,-16).
$$

Here the character has the Kummer frame normalization $16\pi i f_5$. The calculation below derives the meridian integers from the moving branch points. It uses the differential comparison verified in [verify_relative_section.py](verify_relative_section.py) and the scale proved in [KUMMER_COMPARISON_FRAME.md](KUMMER_COMPARISON_FRAME.md).

## 1. A model without poles on the finite parameter line

Put $S=s(s+12)$ and $X=St$, where $t$ is the Legendre coordinate. The resulting cubic, branch points and marked coordinate are

$$
 Y^2=X(X-B)(X-C),\qquad A=0,\quad B=S,\quad C=S-64,\quad P=-3s(s-4).
$$

Write $I_j=\int_{\infty}^{j}dX/(2Y)$. Use paths arriving along the upper side of the real line, with $Y>0$ at large positive $X$. The integral at the initial branch point at infinity converges. At the base the order is $P<A<C<B$. For $Y^2=t(t-1)(t-\lambda)$ in the Legendre coordinate, the upper choice at the marked point gives $Y=-i\sqrt{|t(t-1)(t-\lambda)|}$. Thus the endpoint differential there has positive imaginary coefficient. This specifies the lift of the marked point. Equivalently one can integrate from negative real infinity to the marked point along that sheet, since the integral over an upper semicircle of radius $R$ at infinity is $O(R^{-1/2})$.

Set $K=K(\lambda)$, $J=iK(1-\lambda)$, and let $U$ denote this upper-sheet Legendre Abel integral to $P/S$. At the base the four relative period coordinates are

$$
 \sqrt{S}(I_P,I_A,I_C,I_B)=(U,J,-K+J,-K).
$$

Indeed the integrals from $\infty$ to $1$, from $1$ to $\lambda$, and from $\lambda$ to $0$ in the Legendre coordinate are $-K,J,K$, respectively. Substituting $t=1/u^2$, $t=1-(1-\lambda)u^2$, and $t=\lambda u^2$ in these three intervals gives the complete elliptic integrals with the signs fixed by upper continuation. The first coordinate of the differential-system lift for the algebraic character $f_5$ is $\alpha f_E U$, with $\alpha=i\sqrt3/12$. The first coordinates of the homogeneous columns are $f_E K,f_E J$. Since $f_E\sqrt S=8/s$, all three first coordinates in the polynomial model carry the same single-valued factor $8/s$, apart from the constant $\alpha$ on the marked integral. Computing their continuation in the polynomial model therefore automatically includes the square-root signs of the elliptic gauge. The second coordinates follow by the first equation of the connection, and the character coordinate by its given quadratic action.

## 2. Continuation through an adjacent crossing

Order the four distinguished paths by the real endpoint positions, starting on the left. Consider a positive half twist in slots $i,i+1$. The old right endpoint passes above the old left endpoint and acquires the distinguished integral to the new left position. The old left endpoint passes below and ends in the new right position. Its path differs from the new upper path by passing around the new left endpoint, the old right label. If that label is a branch point, the part of the path beyond it lies on the opposite sheet. Shrinking the detour onto this branch point gives $I_{\mathrm{left}}-(I_{\mathrm{right}}-I_{\mathrm{left}})$. If that label is the unbranched marked point, the detour contracts on the same sheet. Thus the matrix expressing the old continued paths in the new distinguished paths is the identity outside these adjacent slots and has block

$$
 T_i=\begin{pmatrix}1-\epsilon&\epsilon\\1&0\end{pmatrix},
 \qquad
 \epsilon=\begin{cases}-1&\text{if the old right label is }A,B,C,\\
 +1&\text{if the old right label is }P.
 \end{cases}
$$

The label order is swapped after each multiplication. A common approach path from infinity to the boundary of the crossing disk cancels in this rule because its coefficients sum to one. The other paths can be held outside the crossing disk.

## 3. The five local braids

The six pairwise differences are, up to sign,

$$
 B-A=s(s+12),\quad C-A=(s-4)(s+16),\quad B-C=64,
 \qquad P-A=-3s(s-4),\quad P-B=-4s^2,\quad P-C=-4(s-4)(s+4).
$$

These list all finite collisions. On a small semicircle $s=a+\rho e^{i\theta}$, two distinct tracks whose difference first occurs in degree $k$ have difference $d\rho^k e^{ik\theta}(1+O(\rho))$, with $d\ne0$. For distinct first derivatives within a cluster, moving the tracks onto their linear terms gives the positive rigid half rotation, since their pairwise first-order separations stay nonzero throughout the deformation. Higher-order contacts can be treated inside disjoint smaller disks following the cluster centers.

At four, $P,A,C$ meet with distinct velocities $-12,0,20$. At zero, for $\delta=s$, the three tracks are $A=0$, $P=12\delta-3\delta^2$, and $B=12\delta+\delta^2$. De-rotating the whole cluster by the first power $e^{-i\theta}$ leaves the close pair separated by $4\rho^2 e^{i\theta}$, giving one additional positive half rotation inside the close pair. The midpoint drift within the close pair is a translation and has no effect on its braid. This argument applies both to $0\le\theta\le\pi$ and $\pi\le\theta\le2\pi$. The pair occupies different slots after the reversal of the outer triple. The three remaining collisions are simple pair crossings.

Here a digit is the left slot of a positive adjacent swap, numbered from zero. Each first word moves from just right of the puncture to just left along its upper semicircle. The second word returns to the right along its lower semicircle, continuing counterclockwise.

| Puncture | Order just right | First word | Order just left | Second word |
|---|---|---|---|---|
| $4$ | PACB | 010 | CAPB | 010 |
| $0$ | CAPB | 1211 | CPBA | 1212 |
| $-4$ | CPBA | 0 | PCBA | 0 |
| $-12$ | PCBA | 2 | PCAB | 2 |
| $-16$ | PCAB | 1 | PACB | 1 |

On real intervals between these events no labels cross and the distinguished paths vary continuously. Let $D$ be the product of first-word matrices from preceding punctures, initially the identity. If $H_1,H_2$ are the two word matrices on the current row, the based loop acts on the four integrals by $D H_1 H_2 D^{-1}$. Update $D$ to $D H_1$ for the next row. The matrix computation in [verify_hurwitz_meridians.py](verify_hurwitz_meridians.py) derives the two words directly from the Taylor coefficients of the four tracks. Its inputs are the four polynomials and the three base half periods.

## 4. The canonical shear and physical normalization

Expressing the result in the basis $(K,J,U)$ gives the following table. Here $E$ acts on the first two columns, $\chi$ multiplies the third, and $X$ gives its additive contribution in the first two. The common factor $8/s$ in the polynomial frame is understood throughout.

| $s$ | $E$ | $\chi$ | $X$ for the distinguished lift | $X$ for the zero-meridian lift |
|---|---|---:|---|---|
| $4$ | $\left(\begin{smallmatrix}1&2\\0&1\end{smallmatrix}\right)$ | 1 | $(2,0)$ | $(2,0)$ |
| $0$ | $\left(\begin{smallmatrix}3&2\\-2&-1\end{smallmatrix}\right)$ | −1 | $(4,-2)$ | $(0,0)$ |
| $-4$ | $I$ | −1 | $(2,-2)$ | $(0,-2)$ |
| $-12$ | $\left(\begin{smallmatrix}3&2\\-2&-1\end{smallmatrix}\right)$ | 1 | $(0,0)$ | $(-2,2)$ |
| $-16$ | $\left(\begin{smallmatrix}5&2\\-8&-3\end{smallmatrix}\right)$ | 1 | $(0,0)$ | $(-4,8)$ |

The zero-meridian condition uniquely changes the geometric lift to $U-K$. Indeed the correction vector is $-(E_0+I)^{-1}(4,-2)^t=(-1,0)^t$; the change on every column is $(E-\chi I)(-1,0)^t$. The inverse ordered product gives the infinity column $(0,4)^t$ in this geometric normalization. Finally, the scalar multiplying these canonical columns in (77.7) is

$$
 (16\pi i)\,\alpha=-\frac{4\pi}{\sqrt3}.
$$

Thus the physical columns divided by $2\pi/\sqrt3$, in order $(4,0,-4,-12,-16,\infty)$, are $(-4,0),(0,0),(0,4),(4,-4),(8,-16),(0,-8)$. Reading $b,c$ at $-4$, $e$ at $-12$, and $g$ at $-16$ proves the assertion. In the unscaled algebraic character frame of (77.6) the four entries equal $\alpha(0,-2,2,8)$. The statement concerns the restored rational rank-three system and its specified frame. Its connection to the selected physical threshold germ uses the archived physical identification.
