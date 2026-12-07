# The globally nonsplit elliptic–Kummer extension

**Exact theorem for the marked K→3π crossed-box system, 4 November 2026**

## Theorem

Let \(K=\mathbb C(s)\) and let \(\mathcal M_4\) be the four-dimensional differential submodule of the certified cubic-free rank-eleven crossed-box connection, written in the verified elliptic gauge as

\[
\frac{d}{ds}\binom{y_\chi}{y_E}
=\begin{pmatrix}A_\chi&0\\ C&A_E\end{pmatrix}\binom{y_\chi}{y_E}.
\]

The character and elliptic diagonal matrices are

\[
A_\chi=\begin{pmatrix}
\frac{2}{s(s-4)}&0\\\frac8{s(s+4)}&\frac{2-s}{s(s+4)}
\end{pmatrix},\quad
A_E=\begin{pmatrix}
-\frac{2(s+9)}{s(s+12)}&\frac{128(s+6)}{s(s-4)(s+12)(s+16)}\\
\frac{s+6}{2s(s+12)}&-\frac6{s(s+12)}
\end{pmatrix},
\]

and the exact mixed coupling is

\[
C=\begin{pmatrix}
\frac{64(s+11)}{s^2(s-4)(s+12)(s+16)}&-\frac{4(2s^2+15s+16)}{s^2(s+12)(s+16)}\\
\frac{s^4+7s^3-54s^2+64s-224}{2s^2(s-4)(s+4)(s+12)}&\frac{7s^3+54s^2-24s+64}{8s^2(s+4)(s+12)}
\end{pmatrix}.
\]

**The four-state extension**

\[
0\longrightarrow\mathcal M_{E_2}\longrightarrow\mathcal M_4\longrightarrow\mathcal M_\chi\longrightarrow0
\]

**is nonsplit over \(\mathbb C(s)\), and remains nonsplit after every finite algebraic extension of \(\mathbb C(s)\).** In particular, the degree-four biquadratic character cover previously constructed does not remove its global extension class.

The previous exact theorem establishes local analytic splitting at all six punctures \(\{0,4,-4,-12,-16,\infty\}\). Thus, using the Riemann–Hilbert identification for regular-singular connections, the underlying monodromy sequence of complex local systems is **globally nonsplit while split in a punctured neighborhood of every puncture**. Equivalently, its extension class is a nonzero *parabolic cohomology* class in

\[
H^1_{\mathrm{par}}\bigl(U,\operatorname{Hom}(\mathscr L_\chi,\mathscr L_{E_2})\bigr),\qquad
U=\mathbb P^1\setminus\{0,4,-4,-12,-16,\infty\}.
\]

## Proof: exhaustive rational obstruction

A splitting of the connection is equivalent to a rational matrix \(S\in \operatorname{Mat}_2(K)\) solving

\[
\tag{1} S'=A_ES-SA_\chi+C.
\]

The equivalence follows by the unipotent block change of splitting
\(\begin{psmallmatrix}I&0\\S&I\end{psmallmatrix}\); its mixed entry becomes \(C+A_ES-SA_\chi-S'\).

The coefficient matrices have no finite poles outside \(D=\{0,4,-4,-12,-16\}\). Hence a rational solution \(S\) can have no poles elsewhere. At a point \(a\in D\), the residues of the Hom connection \(X\mapsto A_EX-XA_\chi\) have the following spectra (multiplicities shown):

| \(a\) | Hom-residue spectrum |
|---|---|
| \(-16,-12\) | \(0^{\times4}\) |
| \(-4\) | \(0^{\times2},(3/2)^{\times2}\) |
| \(4\) | \(0^{\times2},(-1/2)^{\times2}\) |
| \(0\) | \((-1/2)^{\times2},(-3/2)^{\times2}\) |

At \(a\ne0\), the forcing \(C\) has at most a simple pole. A pole of order \(m\ge1\) in \(S\) would require \(-m\) as a Hom-residue eigenvalue. None exists. Thus **\(S\) has no pole** at \(-16,-12,-4,4\).

At zero, \(C\) has a double pole, so a rational \(S\) has at most a simple pole. Its uniquely determined principal part is

\[
\tag{2}
S(s)=\frac Ks+O(1),\qquad K=\begin{pmatrix}-4/3&-2/3\\5/12&1/3\end{pmatrix}.
\]

The exact equation for \(K\) is \(C_{-2}+R_EK-KR_\chi+K=0\). It has a unique solution since \(-1\) is not an eigenvalue of the Hom residue at zero.

At infinity, the Hom-residue spectrum is \(\{-2,-1,0,1\}\), and \(C=O(1/s)\). A polynomial part of degree \(m\ge2\) in \(S\) would force \(m\) into that spectrum, which is impossible. Therefore **every possible rational splitting**, with no degree cutoff assumed, must be

\[
\tag{3}
\boxed{S(s)=sA_1+A_0+K/s},\qquad A_1,A_0\in\operatorname{Mat}_2(\mathbb C).
\]

Substitute (3) in (1). The eight scalar equations at \(s=2\) and \(s=3\) have coefficient determinant

\[
\tag{4}\boxed{\det L_{2,3}=\frac{11215808}{2256674175}\ne0.}
\]

They uniquely force, in row-major matrix order,

\[
A_1=\begin{pmatrix}-\frac{20979473}{132486732}&-\frac{92749}{326322}\\
-\frac{4518413}{58882992}&\frac{5119}{386752}\end{pmatrix},
\quad
A_0=\begin{pmatrix}\frac{8447537}{37853352}&\frac{42637}{163161}\\
\frac{88673}{117765984}&\frac{20015}{96688}\end{pmatrix}.
\]

But the first entry of the differential-equation residual at \(s=5\) is

\[
\tag{5}
\boxed{\left(S'-A_ES+SA_\chi-C\right)_{11}\big|_{s=5}
=-\frac{97265001413}{118244408310}\ne0.}
\]

The same invertible eight-by-eight coefficient matrix, now with zero forcing and no principal pole at zero, also proves \(\operatorname{Hom}_\nabla(\mathcal M_\chi,\mathcal M_{E_2})=0\). Thus there is no nonzero global horizontal map between the two constituents, and no hidden choice of splitting could mask the obstruction.

This contradiction proves there is no rational splitting over \(\mathbb C(s)\). Equations (2)–(5) are checked against the **source rank-eleven JSON**, not just manually retyped formulas, by `verify_global_nonsplitting.py`.

## Why algebraic covers cannot split the extension

Suppose a matrix solution \(S\) existed in a finite algebraic extension \(L/K\). The derivation \(d/ds\) extends uniquely to \(L\), and normalized field trace commutes with this derivation. Applying \([L:K]^{-1}\operatorname{Tr}_{L/K}\) entrywise to the inhomogeneous linear equation (1) gives a matrix over \(K\) solving the **same equation**. This contradicts (5). Thus the extension persists on every finite algebraic cover, including the rational degree-four cover of the two quadratic characters.

## Why this is a monodromy theorem and why it is not yet an integral-lattice theorem

The inherited exact gauges and Frobenius certificates show that the four-dimensional connection is regular singular and that the mixed extension is analytically split locally at every puncture. By regular-singular Riemann–Hilbert correspondence, a splitting of the global monodromy local system would provide a rational splitting of the connection, contradicting (5). The cocycle is therefore **globally nonzero and locally cohomologically trivial**, i.e. parabolic.

This theorem **does not** exclude a global preserved integral lattice. Indeed, a nontrivial extension of integral local systems can be globally nonsplit. The next arithmetic question is whether this nonzero parabolic class belongs, in compatible geometric period normalizations, to the image of a lattice-valued cohomology class. Exact rational differential algebra determines nonvanishing; it does not supply the signed Betti lattice or physical Feynman contour normalization.

## Reproducibility and limits

Run `python verify_global_nonsplitting.py`. The script regenerates `results/global_nonsplitting_certificate.json` and validates the source blocks, pole spectra, unique principal part, finite linear system, and the exact contradiction. It uses SymPy, exact rational arithmetic, and no numerical period values, Arb, pickle files, or rounded monodromy matrices.

The *rational rank-eleven connection* has the inherited proof certificate; the *physical identification* of its marked scalar continues to depend on the archived threshold-germ theorem and Arb lower-bound calculation. This new theorem concerns its exact rank-four differential submodule, not the unproved physical integral Betti realization of the complete eleven-state system.
