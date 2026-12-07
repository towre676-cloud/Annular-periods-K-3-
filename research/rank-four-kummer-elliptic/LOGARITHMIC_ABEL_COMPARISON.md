# The logarithmic Abel integral for the fourth state

In the restored elliptic gauge, write $E=(E_1,E_2)^t$ and set $t=sE_1/8$. Normalize the first Kummer solution by

$$
 y_1=f_1=\sqrt{(s-4)/s},\qquad y_5=f_5 L,\qquad
 L=8(\log z-w/s),\qquad z=(s+w)/4,\qquad w=\sqrt{s^2-16}.
$$

Square roots are positive on the base ray $s>4$. Put $\alpha=i\sqrt3/12$. This first Kummer column has the particular elliptic lift

$$
 t=4\alpha V_P, \qquad
 V_P=\int_{-\infty}^{-4s^2}\log(-r)\,\frac{du}{2q\sqrt{u+S}},
 \quad S=s(s+12),\quad q^2=u(u+64),\quad r=(u+32+q)/32.
$$

On the initial real path take $q<0$, $\sqrt{u+S}\in i\mathbb R_{>0}$, and the real logarithm of $-r>0$. The integrand at infinity is $O(|u|^{-3/2}\log|u|)$. The upper lift of the negative real axis is the same one used for the ordinary Abel integral in the rank-three comparison. The coordinate in its moving cubic is $X=u+S$. For the geometric braid computation one can use $V_P-V_A$ in place of $V_P$, where $A$ is the branch point $X=0$.

## The telescoper and the moving endpoint

Write $\xi=\rho\,du$, $\rho=(2q\sqrt{u+S})^{-1}$. At fixed $u$ one has $\rho_S=-\rho/(2(u+S))$. Direct differentiation gives the exact identity

$$
 \left[S(S-64)\partial_S^2+(2S-64)\partial_S+\tfrac14\right]\rho
  =\partial_u(h\rho),\qquad h=-\frac{u(u+64)}{2(u+S)}.
$$

The conic identity $(u+32)^2-q^2=1024$ gives $d\log(-r)=du/q$. Multiplying the telescoper by $\log(-r)$ and integrating by parts adds just

$$
 -\int_{-\infty}^{\eta}h\rho\,\frac{du}{q}
 =\int_{-\infty}^{\eta}\frac{du}{4(u+S)^{3/2}}
 =-\frac{1}{2\sqrt{\eta+S}}.
$$

Both $h\rho$ and $h\rho\log(-r)$ vanish at infinity. Uniform convergence on compact regular parameter disks permits differentiating the integrals there.

Let $U_\eta=\int_{-\infty}^{\eta}\xi$ and $V_\eta=\int_{-\infty}^{\eta}\log(-r)\xi$. With primes denoting $s$-derivatives, set

$$
 k=\frac{S'^2}{S(S-64)},\qquad
 M=\frac{(2S-64)S'}{S(S-64)}-\frac{S''}{S'},\qquad
 \mathcal P=\partial_s^2+M\partial_s+k/4.
$$

The moving-endpoint chain rule gives

$$
 \mathcal P V_\eta
 =\log(-r(\eta))\,\mathcal P U_\eta+
 \frac{1}{2\sqrt{\eta+S}}\left(\frac{\eta'^2}{q(\eta)^2}-k\right).
 \tag{1}
$$

Indeed all moving-endpoint terms agree with their unweighted counterparts multiplied by $\log(-r(\eta))$, except the term $\eta'^2\rho(\eta)/q(\eta)$ arising from the second derivative. The integrated telescoper contributes the term $-k/(2\sqrt{\eta+S})$. On disks meeting the apparent scalar singularity $S'=0$ these identities continue meromorphically from their common regular locus.

At the marked point $\eta=-4s^2$ the chosen sheets give

$$
 q(\eta)=-4s w,\qquad \sqrt{\eta+S}=i\sqrt3\,s f_1,\qquad
 r(\eta)=-z^2,\qquad \log(-r(\eta))=2\log z.
$$

In particular the same logarithm as in the Kummer solution is the value of a logarithm on the elliptic cover at the marked endpoint.

## Comparison with the source connection

Write the actual elliptic equation as $E'=A_E E+C_1 y_1+C_5 y_5$, with $C_j=(B_j,D_j)^t$. Put $H=s/8$, $\widetilde A=A_E+(H'/H)I$, $a=\widetilde A_{11},\ b=\widetilde A_{12}$, and

$$
 p_j=HB_j,\qquad
 R_j=p_j'+(M+a+f_j'/f_j)p_j+bH D_j .
$$

Eliminating the second elliptic coordinate gives exactly the operator $\mathcal P$ above. The scalar source for the column $(f_1,f_5L)^t$ is

$$
 R_1 f_1 +R_5 f_5 L+p_5 f_5 L'.
$$

The ordinary Abel comparison gives $\alpha\mathcal P U_P=R_5 f_5$. Substitute it into (1), multiply by $4\alpha$, and use

$$
 L'=8w/s^2,\qquad \frac{f_5}{f_1}=\frac{s}{(s+4)w}.
$$

Equality with the actual scalar source reduces to the following rational identity:

$$
 R_1+\frac{8p_5}{s(s+4)}-\frac{8R_5}{s+4}
 =\frac{1}{6(s-4)}\left(\frac{\eta'^2}{q(\eta)^2}-k\right).
 \tag{2}
$$

The verifier extracts both columns and the elliptic and Kummer diagonal blocks from the rank-eleven JSON, then proves (2) by cancellation over $\mathbb Q(s)$. Recovering $HE_2=(t'-at-p_1 f_1-p_5 f_5 L)/b$ gives the full first-order solution wherever $b\ne0$, hence throughout by analytic continuation. This calculation fixes the coefficient $4\alpha$ including its phase.

## The fixed branch point contributes a homogeneous solution

Set $A=-S$ in the $u$-coordinate. To control the endpoint singularity, first take $\eta=\epsilon-S$ with fixed negative $\epsilon$ near zero. In (1),

$$
 \frac{\eta'^2}{q(\eta)^2}-k
 =S'^2\left(\frac{1}{(\epsilon-S)(\epsilon-S+64)}-
 \frac{1}{S(S-64)}\right)=O(\epsilon).
$$

The correction term therefore tends to zero as $O(\sqrt{|\epsilon|})$. In the local coordinate $v=\sqrt{u+S}$, the differential is $dv/q(v^2-S)$. Both it and its logarithmically weighted counterpart depend holomorphically on $s,v$ at $v=0$ on any simply connected parameter disk avoiding the singular fibers, after choosing the sheets. The endpoint integrals and their first two parameter derivatives converge to the branch-point values locally uniformly. Since $U_A$ is a half period and $\log(-r(A))$ is finite, (1) now yields $\mathcal P V_A=0$.

Consequently $4\alpha(V_P-V_A)$ is another physical first-column lift. The subtraction fixes an Abel arc with both endpoints in the finite plane and changes the lift only by homogeneous elliptic periods with constant coefficients. It can be made before applying the canonical zero-meridian shear.

**Replay.** Run `python verify_logarithmic_abel.py` beside this document. The rank-three ordinary Abel comparison used above is certified independently by [verify_relative_section.py](../rank-three-elliptic-character/verify_relative_section.py).
