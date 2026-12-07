# The logarithmically weighted Abel integral at $X=0$

For real $s>4$, put $S=s(s+12)$ and $m=(S-64)/S$, so $0<m<1$.
Consider the double cover of the Legendre cubic given by

$$
 X=T^2,\qquad q^2=(T^2-S)(T^2-S+64),\qquad Y=Tq .
$$

On a fixed fiber, $dX/(2Y)=dT/q$. Define

$$
 r=\frac{T^2-S+32+q}{32},\qquad L=\log(-r).
$$

Let $O_+$ be the infinity where $q/T^2\to1$. Let $A$ be the point
over $X=0$ reached from $O_+$ on the positive imaginary $T$-axis.
The branch of $L$ is real on this path. With $K$ written in the
parameter convention, the two endpoint integrals satisfy

$$
 \boxed{\displaystyle
  U_A=\int_{O_+}^{A}\frac{dT}{q}=\frac{iK(1-m)}{\sqrt S},\qquad
  V_A=\int_{O_+}^{A}L\,\frac{dT}{q}=\frac{\pi iK(m)}{\sqrt S}.}
$$

## Branch and orientation

At large positive $X$, take $T=\sqrt X>0$ and $q\sim X>0$.
Turning $X$ through the upper half-plane to the negative real axis
turns $T$ to $iv$, $v>0$, with $q\sim-v^2$. This picks the same
lift as an upper distinguished arc from infinity to the left of all three finite
roots. The physical marked point $X=-3s(s-4)$ lies on the ray from
infinity to $A$. There $q=-4s\sqrt{s^2-16}$ and
$-r=((s+\sqrt{s^2-16})/4)^2$. Thus the real logarithm on the ray
gives the positive-basepoint Kummer branch. Equivalently, near positive
real infinity its continued value is $\log r-\pi i$.
Both improper integrals converge since their tails have integrands
of orders $O(v^{-2})$ and $O(v^{-2}\log v)$, respectively.

## Evaluation

For $T=iv$, set $a=v^2+S$ and $b=v^2+S-64$. Then $a-b=64$,
$a>b>0$, and $q=-\sqrt{ab}$. In particular,

$$
 -r=\frac{a+b+2\sqrt{ab}}{64}
     =\frac{\sqrt a+\sqrt b}{\sqrt a-\sqrt b},\qquad
 \frac{L}{\sqrt{ab}}
     =\frac{2\operatorname{arctanh}\sqrt{b/a}}{\sqrt{ab}}
     =2\int_0^1\frac{du}{a-bu^2}.
$$

The orientation $v:\infty\to0$ gives a factor $+i$ when the limits
are reversed. Tonelli's theorem applies to the nonnegative real
integrand. Integrating over $v$ first gives

$$
 \begin{aligned}
 \frac{V_A}{i}
 &=2\int_0^1\!\!\int_0^\infty
    \frac{dv\,du}{(1-u^2)v^2+S-(S-64)u^2}\\
 &=\frac{\pi}{\sqrt S}\int_0^1
     \frac{du}{\sqrt{(1-u^2)(1-mu^2)}}
  =\frac{\pi}{\sqrt S}K(m).
 \end{aligned}
$$

The final integral is finite for $0<m<1$. The unweighted identity
follows by substituting $v=\sqrt{S-64}\tan\theta$ in
$\int_0^\infty dv/\sqrt{ab}$. In the normalized Legendre coordinate
$x=X/S$, the differential is multiplied by $\sqrt S$. Thus the
weighted value is exactly $\pi i K(m)$ in that frame. Equality
continues on every common analytic continuation of these germs.
