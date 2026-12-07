# Exact physical mixed meridians of the rank-three Annular connection

**7 December 2026.** This theorem resolves the four-period comparison posed in Section 77 of the restored Annular manuscript. Its input is the archived rank-eleven rational connection at commit `323956bd89222aeff99aba580f21be2381933e1b`. As in that manuscript, the identification of the marked rational connection with the selected physical threshold germ is an inherited hypothesis. [Restored Theorem 77](RANK_THREE_PARABOLIC_OBSTRUCTION_THEOREM.md) · [Exact input](source/B11_polynomial_gauge.json)

**Theorem.** Use the positive branches at real $s>4$, upper-half-plane stems, counterclockwise meridians, and right monodromy on columns. Fix the elliptic columns by $K(\lambda),iK(1-\lambda)$, the first Kummer character by $f_1=\sqrt{(s-4)/s}$, and the lift by $X_0=0$. In the integral Kummer frame of (77.7),

$$
\boxed{(b,c,e,g)_{\mathrm{phys}}=\frac{2\pi}{\sqrt3}(0,4,-4,-16).}
$$

In the positive algebraic frame for $f_5$ that appears in the integrand (77.6), the tuple is $\frac{i\sqrt3}{12}(0,-2,2,8)$. Passing between these frames multiplies each mixed column by $16\pi i$.

Write $\kappa=2\pi/\sqrt3$. The elliptic block acts in the same basis at all six punctures.

| Meridian | Character | Elliptic block | Physical mixed column divided by $\kappa$ |
|---|---:|---|---|
| $4$ | $+1$ | $\left(\begin{smallmatrix}1&2\\0&1\end{smallmatrix}\right)$ | $(-4,0)^t$ |
| $0$ | $-1$ | $\left(\begin{smallmatrix}3&2\\-2&-1\end{smallmatrix}\right)$ | $(0,0)^t$ |
| $-4$ | $-1$ | $I$ | $(0,4)^t$ |
| $-12$ | $+1$ | $\left(\begin{smallmatrix}3&2\\-2&-1\end{smallmatrix}\right)$ | $(4,-4)^t$ |
| $-16$ | $+1$ | $\left(\begin{smallmatrix}5&2\\-8&-3\end{smallmatrix}\right)$ | $(8,-16)^t$ |
| $\infty$ | $+1$ | $\left(\begin{smallmatrix}1&0\\-4&1\end{smallmatrix}\right)$ | $(0,-8)^t$ |

## 1. A moving point that realizes the forcing

Let $S=s(s+12)$ and $m=\lambda=1-64/S$. On the cubic $Y^2=X(X-S)(X-S+64)$ consider a marked coordinate of the form $d\,s(s-4)$. Requiring its difference from $S$ to have a double zero at $s=0$ gives $d=-3$. For $X_P=-3s(s-4)$, the product on the right is exactly

$$
  -48\,s(s+4)\,[s(s-4)]^2.
$$

The marked point therefore has the square-root character carried by $f_5$ in this polynomial model. In the Legendre coordinate $x=X/S$, choose the point

$$
 x_P=-\frac{3(s-4)}{s+12},\qquad
 y_P=\frac{4i\sqrt3(s-4)\sqrt{s+4}}{(s+12)^{3/2}},\qquad
 y_P^2=x_P(x_P-1)(x_P-m).
$$

The sign makes $y_P$ positive imaginary on the base interval.

Put $f_E=\sqrt{1-m}/s$, $f_5=\sqrt{s/(s+4)^3}$, $t=i/\sqrt{-x_P}$, and set

$$
 w(z,m)=\big((1-z^2)(1-mz^2)\big)^{-1/2},\quad
 H(t,m)=\int_0^t w(z,m)\,dz,\quad
 h=\binom{H}{m\,\partial_m H|_t}.
$$

The initial path is the straight imaginary segment with $w(0,m)=1$. Under $x=1/z^2,\ y=x/(z w)$, the differential becomes $-dx/(2y)$, and the lower endpoint goes to the point at infinity $O$. Thus $H$ is an Abel integral from $O$ to $P$. Holding the endpoint fixed in the partial derivative is essential.

Let $F=(B,D)^t$ and $A_E,b_5$ be the exact blocks of the restored connection. A lift of its algebraic character is $(f_5,V)^t$ with

$$
 \boxed{V=f_5r+\alpha f_Eh,\qquad
 r=\binom{0}{(s-2)/16},\qquad \alpha=\frac{i\sqrt3}{12}.}
$$

To verify it, the Picard–Fuchs operator
$L_m=m(1-m)\partial_m^2+(1-2m)\partial_m-1/4$ satisfies the identity

$$
 L_mw=\partial_z\!\left(-\frac{z(1-z^2)}{4(1-mz^2)}w\right).
$$

The lower boundary vanishes. The upper boundary and the chain-rule term $w(t,m)t'=-x'_P/(2y_P)$ give the rational vector

$$
 R=\frac{i\sqrt3}{f_5}\big((f_Eh)'-A_E f_Eh\big)
   =\binom{48(s+4)/[s^2(s-4)(s+12)]}{3(s+8)/[s^2(s+12)]}.
$$

Here $i\sqrt3 f_E/(f_5 y_P)=2(s+4)(s+12)/[s^2(s-4)]$ with the chosen signs. The two rational identities

$$
  F=r'-(A_E-b_5I)r+R/12,\qquad f'_5=b_5f_5
$$

give $V'=A_EV+F f_5$. Consequently $d(F_E^{-1}V)=F_E^{-1}F f_5\,ds=\Omega_5$ on each continued branch. This constructs a primitive of the two-component form (77.6). The verifier re-extracts the blocks from the rank-eleven input and checks both rows of the forcing. [Symbolic certificate](verify_relative_section.py)

For the complementary Wronskian, Euler's hypergeometric transformation gives

$$
m K'(1-m)=\frac{\pi}{8}\,{}_2F_1(1/2,1/2;2;1-m).
$$

Gauss summation gives the limit $1/2$ at $m=0$. In the Euler integral the endpoint singularity for $K(1-m)$ has the bound $O(1+|\log m|)$, so $mK'(m)K(1-m)$ tends to zero. The differential equation makes $m(1-m)[K(m)K'(1-m)+K'(m)K(1-m)]$ constant. Its value is therefore $\pi/4$, since $K(0)=\pi/2$. This fixes $\det F_E=-i\pi/(4s^2)$ and both signs in (77.6). Here a prime always denotes the derivative with respect to the argument of $K$. [Euler transformation](https://dlmf.nist.gov/15.8.E1) · [Gauss summation](https://dlmf.nist.gov/15.4.E20)

## 2. The period lattice and the Kummer scale

At the base, the lifts of the cuts $[0,m]$ and $[m,1]$, traversed out on one sheet and back on the other, give periods $2K(m)$ and $2iK(1-m)$ up to orientation. The substitutions $x=mu^2$ and $x=1-(1-m)u^2$ give their magnitudes. The cycles have intersection number of absolute value one at the common branch point, as seen in its square-root coordinate. They generate the integral first homology of the elliptic curve.

For a closed loop in the parameter, $P$ returns to $P$ or $-P$. Inversion fixes $O$ and negates the differential. Subtract the corresponding original or inverted path from the continued path. The result is a closed integral cycle. The sign of $y_P$ changes at $-4,-12$, the sign of $f_E$ at $0,-12$, and their product gives exactly $\chi_5$. The algebraic correction $f_5r$ transforms by the same character. It follows that the mixed column of this particular lift belongs to

$$
 q\,\mathbb Z^2,\qquad q=2\alpha=i\sqrt3/6
$$

in the literal frame of (77.6). The equality of Abel integrals is an identity of local germs in $m,x_P$. Differentiating at fixed endpoint gives the corresponding equality for the second row. Equivalently, the first equation of the rational system determines that row on a dense open set and continuation extends it.

The periods of the Kummer quotient supply the frame scale. In its first column write $y_5=f_5 L$ and choose $L(4)=0$. For $w_0=\sqrt{s^2-16}>0$ on the base interval,

$$
 L'=8w_0/s^2,\qquad L=8\left(\log\frac{s+w_0}{4}-\frac{w_0}{s}\right).
$$

At $-4$ on the upper stem the logarithm takes the value $+\pi i$, giving $L\mapsto16\pi i-L$. Since $f_5$ changes sign there, the lower-left entry in the Kummer monodromy with second column $\mu f_5$ is $-16\pi i/\mu$. The prescribed entry $-1$ fixes $\mu=16\pi i$, independently of the elliptic comparison. [Kummer frame proof](KUMMER_COMPARISON_FRAME.md)

## 3. Exact continuation by braids

Track the three branch coordinates $0,S-64,S$ and the marked coordinate $-3s(s-4)$ in the polynomial cubic. At the base, the four Abel integrals to these points, in order from the left and with the common scale $\sqrt S$, are $(H,iK_c,-K+iK_c,-K)$, where $K_c=K(1-m)$. Passing an interval endpoint gives a half period. A positive half twist of adjacent tracks changes the distinguished Abel paths by the integer block

$$
 \begin{pmatrix}1-\epsilon&\epsilon\\1&0\end{pmatrix},
 \qquad \epsilon=-1\ \text{for a right-hand branch point},\quad
 \epsilon=1\ \text{for a right-hand marked point}.
$$

The sign records whether the detour reverses the sheet. All crossings follow from factoring the six pairwise differences of the four polynomials. At zero the pair $X_P,S$ has difference $-4s^2$. After rotating the colliding triple by a half turn, the close pair needs a second half turn inside the triple. The proof gives the path orientations, both words for each meridian, and all matrices. [Hurwitz calculation](HURWITZ_MERIDIAN_PROOF.md) · [Exact integer verifier](verify_hurwitz_meridians.py)

In units of $\alpha$, the distinguished mixed column at zero is $(4,-2)^t$. Adding the period $-K$ to $H$ makes it zero, since $(E_0+I)(-1,0)^t=(-4,2)^t$ and $\det(E_0+I)=4$. In this uniquely normalized frame, the five finite geometric columns in units of $\alpha$ are

$$
 (2,0)^t,\ (0,0)^t,\ (0,-2)^t,\ (-2,2)^t,\ (-4,8)^t .
$$

Multiplying by $16\pi i\alpha=-4\pi/\sqrt3$ gives the physical columns in the table. Their inverse ordered product supplies the infinity column. Substitution in (77.7) proves the stated four identities.

## 4. Independent proof by validated continuation

There is also a way to recover the integers directly from the rank-eleven input without the braid words. After Section 2, the elliptic blocks are integral because they act on the closed cycles. They are the identity modulo two because the Legendre two-torsion sections are labeled and the sign of $f_E$ acts trivially modulo two. The canonical mixed column still belongs to $q\mathbb Z^2$. Indeed in the relative lift the correction to clear zero is $-(E_0+I)^{-1}X_0$; $2(E_0+I)^{-1}$ is integral, and $E_p-\chi_p I$ is even at each puncture. This argument applies to the unique canonical result regardless of the initial choice of lift. The verifier isolates the integral elliptic blocks before using them in this argument.

Start the analytic frame at $s=6$ with zero elliptic part in the character lift. Transport it along stems at imaginary height 2 and positive squares of half-width 1. The center of every step lies at least one unit from every pole. Partial fractions of the rational connection give the uniform row-norm bound $125/6<32$ on every disk of radius $1/2$ centered there. The local fundamental solution with initial matrix $I$ has norm at most $\exp(16)<2^{32}$ on the disk. Cauchy's inequality therefore bounds the entrywise tail beyond Taylor degree 128 on a step of length $1/4$ by

$$
 2^{32}\sum_{n>128}2^{-n}=2^{-96}.
$$

The verifier adds this tail to every matrix entry on every step. Complex ball arithmetic encloses the base elliptic integrals, finite Taylor recurrence, matrix products, solves and the zero-meridian correction. Each normalized entry lands at complex distance less than $2^{-40}$ from its isolated integer. The lattice bound above makes the selection exact. The archived rank-three generators are read for the final comparison after isolation. [Validated implementation](certify_meridians.py) · [Machine-readable enclosure and integer receipt](results/physical_meridians_certified.json)

This construction addresses the two requirements identified in Crest–Root’s elliptic period reconstruction work. Here the relative point proves which lattice contains the answer, and the analytic truncation bound gives certified enclosures in that lattice. The four-track braid computation additionally determines the same entries over the integers. [Crest–Root period reconstruction](https://github.com/towre676-cloud/crest-root-calculus/blob/eb23d2f69815984e9e5492e92f57aedce18b0ef9/research/elliptic-quotients/period-reconstruction/README.md)

## 5. Arithmetic consequences and scope

Scaling the elliptic basis by $\kappa$ realizes the listed integer matrices for the actual rank-three connection. In this lattice its integrally locally split extension class is exactly twice a primitive class. Section 77 supplies integral local splittings for the half-class. To see that the divisor can be at most two, first normalize any proposed integral locally split divisor class to zero at the zero-meridian by an integral shear. The invertibility of $E_0+I$ kills the remaining global adjustment. At 4 the image of $E_4-I$ is $2\mathbb Z(1,0)^t$, and $X_4/\kappa=(-4,0)^t$, forcing the divisor to divide two. This divisibility statement is relative to the displayed lattice and integral local splittings.

The marked point has infinite order. At the smooth fiber $s=8$, $m=3/5$, $x_P=-3/5$. Over $\mathbb Q(\sqrt{-5})$ the change $X=-5x,\ Y=(-5)^{3/2}y$ gives

$$
 Y^2=X(X+3)(X+5),\qquad P=(3,\pm12).
$$

Its double has $X=1/16$. The duplication law is $X(2Q)=(X^2-15)^2/[4X(X+3)(X+5)]$. If $v_2(X)<0$, this formula gives $v_2(X(2Q))=v_2(X)-2$, so the successive doubles are distinct. A generic torsion relation would specialize on this smooth fiber. This yields an arithmetic check on the geometric source of the nonsplitting.

The restored exact rational and finite-field receipts reproduce byte for byte. The separate SciPy integration agrees with the physical mixed columns to a maximum absolute residual of about $4.0\times10^{-12}$ on the recorded replay. This is floating-point corroboration. The subsequent [rank-four theorem](../rank-four-kummer-elliptic/README.md) supplies the remaining entries $(a,d,f)$. The seven higher states, the signed loaded physical contour, its proposed coefficient $c_*$, and twisted first-regulator transport remain open. [Replay commands and dependencies](README.md)
