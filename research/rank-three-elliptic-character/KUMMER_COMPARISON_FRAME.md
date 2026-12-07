# The character normalization in the four-period comparison

Equation (77.6) uses the positive algebraic branch
$f_5=\sqrt{s/(s+4)^3}$ on $s>4$.
With the first character normalized by $f_1=\sqrt{(s-4)/s}$,
the second column of the integral Kummer frame used in (77.7) has first
nonzero entry $16\pi i f_5$. Thus a normalized mixed column computed with
the literal one-form (77.6) must be multiplied by $16\pi i$ for the
comparison in (77.7).

## Proof of the scale and sign

Write the solutions of the Kummer quotient as the columns of

$$
  H_\mu(s)=
  \begin{pmatrix} f_1&0\\ f_5 L&\mu f_5\end{pmatrix}.
$$

Use upper-half-plane stems from a real base point $s_*>4$,
counterclockwise positive loops, and right monodromy on a matrix of columns.
Set $w=\sqrt{s^2-16}$, positive at the base point. From the exact
off-diagonal entry $8/[s(s+4)]$ in the Kummer connection,

$$
  L'=\frac{8 f_1}{s(s+4) f_5}=\frac{8w}{s^2},\qquad
  L=8\left(\log\frac{s+w}{4}-\frac{w}{s}\right).
$$

Indeed $(\log((s+w)/4))'=1/w$ and $(w/s)'=1/w-w/s^2$.
The displayed primitive tends to zero at $s=4$. This fixes the additive
freedom in $L$ by making the lower-left entry of the 4-meridian vanish.

Since $(s+w)(s-w)=16$, a loop about either branch point exchanges
$(s+w)/4$ and its reciprocal. At $4$ the logarithm continues through
zero and changes sign. At $-4$ the upper stem fixes the logarithm to
$+\pi i$ at the branch point. One can read this choice directly from
$s=4\cos\theta,\ w=4i\sin\theta$ on the upper lip of the cut:
$(s+w)/4=e^{i\theta}$ with $0<\theta<\pi$. The pole of $w/s$
at zero is meromorphic and contributes no additive period. The continuation
at $-4$ therefore sends $L\mapsto16\pi i-L$. Here $f_1$
returns to itself and $f_5$ changes sign. Thus

$$
 H_\mu\longmapsto H_\mu
 \begin{pmatrix}1&0\\-16\pi i/\mu&-1\end{pmatrix}.
$$

The lower-left entry of the archived Kummer generator at $-4$ is
$-1$, fixing $\mu=16\pi i$. At $4$ the same formula for $L$
gives the diagonal action $(-1,1)$, and at zero both characters change
sign while $L$ is meromorphic on the selected local sheet. The Kummer
meridians at $-12,-16$ act trivially. These are all the finite diagonal
blocks in the archived four-state generators.

## Zero-meridian splitting

In the ordered rank-three frame $(f_5,E_1,E_2)$, let a based meridian
have matrix $\left(\begin{smallmatrix}\chi_p&0\\X_p&E_p\end{smallmatrix}\right)$.
Adding an elliptic column combination $u$ to the character lift sends
$X_p$ to $X_p+(E_p-\chi_p I)u$.
The zero-meridian condition fixes

$$
 u=-(E_0-\chi_0 I)^{-1}X_0.
$$

Here $\chi_0=-1$ and $\det(E_0+I)=4$. Both the columns and this
unique correction depend linearly on the input character. The factor
$16\pi i$ therefore survives zero-meridian normalization unchanged.

In this convention the four entries proved in the [mixed-meridian theorem](PHYSICAL_MIXED_MERIDIAN_THEOREM.md) take the following values in the literal (77.6) frame.

$$
 (b,c,e,g)_{77.6}
  =\frac{-i}{8\sqrt3}(0,4,-4,-16).
$$


The rational source and the generator that fixes the scale are in
[B11_polynomial_gauge.json](source/B11_polynomial_gauge.json) and
[integral_parabolic_candidate_certificate.json](source/integral_parabolic_candidate_certificate.json).
