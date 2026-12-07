# Exact rank-four physical monodromy of the Annular connection

**7 December 2026.** In the comparison frame of (77.7), the three remaining entries are

$$
 \boxed{(a,d,f)=\frac{2\pi}{\sqrt3}(-1,-1,-6).}
$$

Together with the [rank-three theorem](../rank-three-elliptic-character/PHYSICAL_MIXED_MERIDIAN_THEOREM.md), this proves the full four-state comparison for the restored rational connection. The four-state monodromy is arithmetic of index **12,288** in the integral block group specified below. As in the original manuscript, identification with the selected physical threshold germ uses the inherited contour hypothesis. [Arithmetic index and translation kernel](ARITHMETIC_MONODROMY.md)

## The seven entries and the six meridians

Put $\kappa=2\pi/\sqrt3$. Use positive branches for real $s>4$, upper-half-plane stems, positive meridians and right monodromy on fundamental columns. The Kummer frame has columns $(f_1,f_5 L)^t,(0,16\pi i f_5)^t$. The elliptic frame comes from $K(m),iK(1-m)$ with $m=1-64/[s(s+12)]$. The unique splitting at zero sets both mixed columns to zero. In these conventions
$(a,b,c,d,e,f,g)/\kappa=(-1,0,4,-1,-4,-6,-16)$.

| Meridian | First physical mixed column divided by $\kappa$ | Second physical mixed column divided by $\kappa$ |
|---|---|---|
| $4$ | $(0,-1)^t$ | $(-4,0)^t$ |
| $0$ | $(0,0)^t$ | $(0,0)^t$ |
| $-4$ | $(0,2)^t$ | $(0,4)^t$ |
| $-12$ | $(1,-1)^t$ | $(4,-4)^t$ |
| $-16$ | $(3,-6)^t$ | $(8,-16)^t$ |
| $\infty$ | $(2,-4)^t$ | $(0,-8)^t$ |

The infinity generator is the inverse ordered product of the five finite generators. [All six exact $4\times4$ matrices](results/exact_generators.json)

## The fourth state as a weighted Abel integral

Set $S=s(s+12)$ and write the moving cubic as $Y^2=X(X-S)(X-S+64)$. The polynomial marked point from the rank-three theorem has $X_P=-3s(s-4)$. Introduce $u=X-S$ and the two-sheeted cover given by

$$
 T^2=X,\qquad q^2=u(u+64),\qquad Y=Tq,\qquad
 r=\frac{u+32+q}{32},\qquad \xi=\frac{du}{2Tq}=\frac{dT}{q}.
$$

With $w=\sqrt{s^2-16}>0$ and $z=(s+w)/4$, the marked point has $u_P=-4s^2$. On its upper sheet, $q(P)=-4sw$ and $r(P)=-z^2$. Thus $\log(-r(P))=2\log z$, precisely the logarithm in $L=8(\log z-w/s)$.

Write $U_j=\int_{O_+}^j\xi$ and $V_j=\int_{O_+}^j\log(-r)\,\xi$ on the distinguished upper arcs. In the scalar elliptic coordinate $t=sE_1/8$, the first Kummer solution has the lift $4\alpha V_P$, where $\alpha=i\sqrt3/12$. The rank-three lift for $f_5$ is $\alpha U_P$. The key differential identity is $d\log(-r)=du/q$. After integration by parts in the elliptic Picard–Fuchs equation, the additional forcing term has the algebraic primitive $-1/(2T)$. Exact cancellation against the original two coupling columns reconstructs both components of the four-state solution. [Differential proof](LOGARITHMIC_ABEL_COMPARISON.md) · [Symbolic source comparison](verify_logarithmic_abel.py)

Let $A$ denote the finite branch point $X=0$. Its weighted half period evaluates to

$$
 V_A=\frac{\pi i}{\sqrt S}K(m).
$$

On the positive imaginary $T$-axis the logarithm is real. Extracting the overall factor $i$ gives a nonnegative double integral, and the inner integral is elementary. This evaluation allows $V_P-V_A$ as an explicit lift of the first Kummer column. [Weighted half-period evaluation](WEIGHTED_HALF_PERIOD.md)

## Continuation of the weighted arcs

Use the polynomial coordinates $A=0$, $B=S$, $C=S-64$, $P=-3s(s-4)$. On the upper distinguished path choose $\ell=\log r-\pi i$ near large positive $X$. It continues to $\log(-r)$ real at $P$. At $B$ one has $\ell=-\pi i$ and at $C$ one has $\ell=0$; between them $r$ traverses the upper unit semicircle. The position of $A$ relative to this interval has no effect on $r$, since only $B,C$ branch $q$.

The basis of differentials for the braid action is $(\xi,\ell\xi/(\pi i))^t$. Around $A$, $T$ changes sign. Around $B$ or $C$, $q$ changes sign, $r\mapsto r^{-1}$, and $\ell\mapsto2\ell(j)-\ell$. The marked point has trivial sheet action on these differentials. This gives the matrices

$$
 R_A=-I,\quad R_B=\begin{pmatrix}-1&0\\2&1\end{pmatrix},\quad
 R_C=\begin{pmatrix}-1&0\\0&1\end{pmatrix},\quad R_P=I .
$$

At a positive adjacent half twist the old right path becomes the new left path. The old left path detours around the old right label $j$. If $v_l,v_r$ are the two new distinguished period vectors, shrinking that detour gives $v_l+R_j(v_r-v_l)$. The small arc around a finite branch contributes zero in the limit since the forms are integrable there. Thus the block acting on the two slots is

$$
 \begin{pmatrix} I-R_j&R_j\\ I&0\end{pmatrix}.
$$

The distinguished path begins at the point $O_+$ at infinity. It may first be truncated at a common large real $X$ outside the compact braid; the tail is single-valued on that braid and its coefficients in the detour formula sum to the identity. The five words are recovered from the polynomial collisions, including the quadratic tangency $P-B=-4s^2$ at zero. [Derivation of the crossing words](../rank-three-elliptic-character/HURWITZ_MERIDIAN_PROOF.md)

To see explicitly where the four-dimensional action closes, put $k=K(m)/\sqrt S$, $j=iK(1-m)/\sqrt S$, $U=U_P$, $J_n=V_n/(\pi i)$ and $W=J_P-J_A$. The ordered period pairs at $P,A,C,B$ are

$$
 (U,W+k),\quad (j,k),\quad (j-k,J_C),\quad (-k,J_B).
$$

The verifier carries $J_B,J_C$ as independent symbols. Their coefficients cancel identically in all four continued basis functions $k,j,U,W$. In that order the raw mixed block at zero is $\left(\begin{smallmatrix}4&2\\-2&-2\end{smallmatrix}\right)$, the Kummer block is $-I$, and the elliptic block is $E_0=\left(\begin{smallmatrix}3&2\\-2&-1\end{smallmatrix}\right)$. The unique elliptic correction for the two lifts is

$$
 -(E_0+I)^{-1}\begin{pmatrix}4&2\\-2&-2\end{pmatrix}
 =\begin{pmatrix}-1&-1\\0&1\end{pmatrix}.
$$

Finally the scales of $U,W$ relative to $\kappa$ are $16\pi i\alpha/\kappa=-2$ and $4\pi i\alpha/\kappa=-1/2$. Reordering to first Kummer, second Kummer, then the elliptic pair gives the six generators in the table. The Kummer quotient action agrees with the elementary logarithm calculation. The second elliptic coordinate is recovered from the first scalar and the two quotient coordinates by the source equation on a dense open set, so these continuation matrices act on the complete first-order system. This derivation uses the coordinate polynomials and sheet actions; comparison with the archived proposal is the last assertion. [Weighted braid verifier](verify_weighted_braids.py)

## The integral lattice and independent checks

The original comparison lattice is invariant under all six generators. Its local integral splitting at $4$ has a parity obstruction. Doubling the first Kummer basis element gives the unique stable index-two sublattice containing the original elliptic lattice. All six generators then split locally over the integers, and the full parabolic extension class is primitive. In the original comparison basis the pure mixed translations form a rank-four lattice of index 1,024. Together with the diagonal projection this gives the exact arithmetic index 12,288. [Integral splittings](INTEGRAL_LATTICE.md) · [Group index proof](ARITHMETIC_MONODROMY.md)

Independent validated continuation starts from the rank-eleven source at $s=6$. Each Taylor disk has connection norm bounded by $527/18<32$ and radius $1/2$. Each step has length $1/4$, degree 256 and an entrywise tail bound $2^{-224}$. At 512-bit working precision the six normalized matrices, including the one from the product relation, agree with the candidate within $2^{-180}$ in every entry. The three individual certified bounds are

$$
 |a/\kappa+1|<2^{-199},\qquad |d/\kappa+1|<2^{-196},\qquad |f/\kappa+6|<2^{-192}.
$$

The exact equalities follow from the differential and braid proofs. The interval verifier independently establishes these inequalities. [Enclosure receipt](results/certified_rank_four_enclosures.json) · [Validated transport](enclose_rank_four.py)

From this directory run the following commands with Python assertions enabled. The symbolic checks require SymPy; the enclosure computation also requires python-flint. The tested versions are SymPy 1.14.0 and python-flint 0.9.0.

```bash
python verify_logarithmic_abel.py
python verify_weighted_braids.py
python verify_integral_lattice.py
python verify_monodromy_index.py
python enclose_rank_four.py
```

The seven additional states of the rank-eleven connection and the signed physical contour and regulator comparison remain open.

**Subsequent development.** The [marked-connection monograph](../marked-period-monograph/README.md) now determines the seven-state quotient and the full eleven-state differential Galois group, and extends the integral comparison above to all index-$m$ Kummer markings. The loaded contour and twisted regulator comparison remain separate questions.
