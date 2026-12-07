# The marked Annular connection

**Differential Galois groups, logarithmic periods and elliptic K3 surfaces**

Annular Periods Project · Expanded edition · December 7, 2026

[Read the monograph](monograph.pdf) · [LaTeX source](monograph.tex) · [Machine certificates](certificates/) · [Run the calculations](replay.py)

## Results

The input is the eleven-state rational connection at repository revision `a8ce526b3df64546b9be9b464636e6ab8a879956`. Its SHA-256 is `6d1db2bd808622da52962a9fb2f7cc1061053282d23189e45743cb8efbd1ccb0`. The original marked-generator receipt has SHA-256 `d877475ad297cb25575874a25bdd061ba5cc2755dbe1093734d6b1ba4d17df2c`.

| Object | Exact result |
| --- | --- |
| Seven-state quotient | Two reflected sunrise planes, two copies of the square-root character, and one trivial component. Connected Galois group dimension 20. |
| Full eleven-state equation | Three independent elliptic planes. Reductive dimension 9, unipotent radical dimension 39, Picard–Vessiot transcendence degree 48. |
| Natural scalar output | Source coordinate 9 in zero-based indexing has minimal universal order 11. Its leading coefficient has degree 107, with 88 simple apparent points. |
| Further locally split trivial quotient | One parabolic extension class up to scale. The explicit nonsplit rank-twelve realization has connected group dimension 51 and vanishing natural parabolic cohomology. |
| Index-$m$ four-state marking | Arithmetic index $12288m^3$ and exact principal congruence level $\mathrm{lcm}(4m,16)$. |
| Logarithmic moment $n$ | With $a=\lfloor n/2\rfloor+1$, absolute order $2a$ and marked order $2a+n+1$. Transcendence degree after continuation $3a+2(n+1)+\mathbf1_{n>0}$. |
| Twisted and covered K3 surfaces | Both have Picard rank 19. Their transcendental forms are $\langle2,4,-4\rangle$ and $\langle4,8,-8\rangle$. The second is Kummer. |
| Kummer elliptic factors | A 2-isogenous pair with $j=-2848\pm544\sqrt{-3}$. |
| Repeated-character base change | On $w^2=s$, a Picard-rank-20 K3 has Néron–Severi determinant $-48$. Its anti-invariant section gives the third class complementary to the two independent elliptic coupling columns. Over the complex numbers, this K3 is the Kummer surface of the square of the CM elliptic curve with $j=54000$. |
| Physical chamber | The unshifted Betti coordinate maps $s>4$ strictly decreasingly onto $(1/6,1/2)$. Torsion there is described by the reduced fractions in that interval. |
| Specialization arithmetic | All 39 nonlinear primitive division factors through order 20 have full symmetric Galois group and jointly linearly disjoint splitting fields. |
| Finite characteristic | At every prime from 29 through 101, the curvature partition across every regular geometric fiber is $(4,3,2,2)$, except at $(p,s)=(37,18)$ where it is $(3,3,3,2)$. |

## Results of the expanded edition

| Object | Result |
| --- | --- |
| Physical seed | With positive based meridians the threshold scalar is multiplied by $-2\pi^2i/3^{15/2}$. Its subsequent $-16$ variation has coefficient $-17496\sqrt3\,\pi$ in the ordinary seed convention. |
| Integral eleven-state action | The physical normalized moment belongs to $\mathbb Z$ for every continued word. The nine archived matrices give an invariant lattice. Two analytic comparisons use 81,000 and 1,210 entries respectively. |
| Regulator tower | The local variation at regulator order $j$ has block length $j+2$. Its highest logarithm is fixed by the signed ordinary physical period. |
| Discrete elliptic image | Two rank-three free modular groups with equal winding number, times the rank-two free projective Legendre group. This Zariski-dense subgroup has infinite index. |
| Actual pure translations | Hirsch rank 33, lower central dimensions 33, 12, 4, and center dimension six. At every prime $\ell\ge5$ their image modulo $\ell^a$ has order $\ell^{33a}$. |
| Full local closures | The first complete positive-depth levels are exactly 16 at two and 9 at three. At each $\ell\ge5$ the congruence kernels of the full group have order $\ell^{48}$ from the first level onward. |
| Repeated character | An explicit birational map identifies the two K3 twists over $\mathbb Q$. Their common transcendental form is $\langle2,6\rangle$. The minimum product of adjacent pencil indices is three. |
| Cyclic Jacobians | The genus-$N-1$ family has full-rank actual relative translations of rank $2N-2$. Its absolute group is thin for $N\ge4$. The software computes primitive Euler factors by Frobenius orbits. |
| Fixed spectral weights | At a rational nonresonant weight the marked scalar has minimal order three and continued transcendence degree five. The entire joint field has degree $3a+2b$ for the equivalence classes specified in the paper. |
| Uniform curvature | The seven-state quotient has generic partition $(4,2,1)$. A degree-three relative period proves the full fourth power vanishes at all sufficiently large good primes, giving full generic partition $(4,3,2,2)$. At those primes only $s^2=-9$ can support a vanishing full cube. |

The threshold proof fixes both labeled cuts and the upper connector to the nodal comparison point. The large-prime curvature proof and fixed-weight lattice theorems are uniform. Individual prime receipts and historical Taylor balls have their specific coverage documented beside the relevant inputs.

## Reproduction

Use Python with SymPy 1.14.0 and python-flint 0.9.0. Install the core dependencies with `python -m pip install sympy==1.14.0 python-flint==0.9.0`. The display-only figures additionally use Matplotlib, SciPy and NumPy. LaTeX compilation uses pdfLaTeX with the standard AMS, Latin Modern, microtype, geometry, booktabs, caption, enumitem, fancyhdr and hyperref packages. The complete source supplement preserves the sibling `research/` directories containing the input data and predecessor checks.

From this directory:

```bash
python replay.py --jobs 4 --inherited
export SOURCE_DATE_EPOCH=1796644800
pdflatex -interaction=nonstopmode -halt-on-error monograph.tex
pdflatex -interaction=nonstopmode -halt-on-error monograph.tex
```

The replay recomputes the new JSON receipts in memory and compares them to the published values. The inherited option additionally executes the nine predecessor symbolic and interval checks. To regenerate the six PDF illustrations after reproducing their inputs, run `python make_figures.py`. The mathematical tests do not depend on the figures. The standalone arithmetic and analytic checks include full polynomial identities at every odd prime through 101 for the spectral family. The general odd-prime result is proved in the monograph.

## Reading the certificates

- [Full group](certificates/gluing_exact.json), [seven-state gauge and exhaustive ranks](certificates/rank_seven.json), and [orbit and invariant dimensions](certificates/group_geometry.json).
- [Scalar differential operator](certificates/scalar_operator.json), [indicial roots and local Jordan data](certificates/local_types.json), [independent first-order check](certificates/direct_jordan.json), and [rank-twelve extension](certificates/rank_twelve.json). Coefficient indices increase from the constant term upward.
- [Congruence quotients](certificates/congruences.json) and [parabolic lattices](certificates/parabolic_lattices_receipt.json).
- [All-weight symbolic checks](certificates/moment_tower_exact.json), [moment enclosures](certificates/moment_enclosures.json), [Cartier lifts](certificates/cartier_lifts.json), [weight-group calculations](certificates/weight_groups.json), and the [spectral curvature verification](certificates/spectral_pcurvature.json).
- [Surface rank and height certificate](certificates/elliptic_surface_certificate.json), [division polynomials](certificates/torsion_specializations.json), and [Frobenius and squareclass witnesses](certificates/torsion_galois.json).
- [Independent K3 discriminant-form check](certificates/eta_discriminant.json), [deformation identity and CM list](certificates/modular_deformation_receipt.json), [independent analytic period enclosure](certificates/k3_period_receipt.json), and [geometric curvature strata](certificates/rank_eleven_pcurvature.json).

The scalar operator, factorization witnesses and characteristic-$p$ calculations concern this explicit source. The general results on all indices, all logarithmic degrees, and the K3 period map are proved in the text.

## Expanded source materials

The sibling [physical source directory](../uncut-threshold-source/) contains the losslessly compressed 65-state two-parameter equation, the 38-state analysis inputs, the nine integral matrices and the enclosures used for the first comparison. The [provenance](../uncut-threshold-source/PHYSICAL_SOURCE_PROVENANCE.md) distinguishes recomputed matrix products from the archived Taylor bounds. The independent eleven-state transport can be repeated from the rational differential equation and its two scalar normalization anchors.

The program [cyclic_euler.py](cyclic_euler.py) computes the zeta numerator of a spectral curve, subject to an explicit finite-field size budget.

## Finite images at all moduli

Write $G(m)$ for the image of the complete eleven-state representation modulo $m$. For $p\ge5$ its order at $p^a$ is $8[p(p^2-1)]^3p^{39+48(a-1)}$. The low-prime layer dimensions and initial orders in the dedicated receipts determine $G(2^a)$ and $G(3^a)$. For arbitrary $m>1$, multiply the primary orders and divide by $8^{\omega(m)-1}$. The denominator measures the three shared sign characters. These statements apply in the identified physical lattice.

## Extended replay

The default checks include the recovered threshold lattice and its first comparison, the physical threefold, both K3 pencils, the integral enveloping algebra, the two residual matrix groups and the Lie algebra computations. Add **--transport** to repeat the independent eleven-state Taylor comparison with rigorous balls. Add **--survey** to recompute the extended prime-by-prime polynomials and fiber ranks. The survey uses the requested job count within a single prime range at a time. Both options can be combined with **--inherited**.

On the unvaried physical sheet the scalar is holomorphic through −16. At the neighboring threshold −18 its leading nonanalytic term is $z^2\log(z)\,\pi/(8748\sqrt3)$, with $z=s+18$.

The geometric proof is independent of prime enumeration. The native eleven-state gauge has a denominator divisible by 467, so this prime is studied separately in an equivalent triangular integral model. The extended finite survey certifies generic index four at all 364 primes from 7 through 2477. Its two exceptional regular cube fibers are (37,18) and (313,238).

The supplementary quadratic-locus test then inspects the next 1,125 primes through 12,497. Across all 1,489 primes from 7 through that point its only vanishing cubes occur at (37,18) and (313,238). Unlike the 77-site verification through 2477, this extension tests the two candidate geometric points at each prime.

For the optional physical regulator midpoint illustration, install NumPy, SciPy and mpmath and run [illustrate_physical_loading.py](illustrate_physical_loading.py). Its output depends on floating-point tolerances. The exact regulated-line generator and the main analytic and algebraic receipts use the stated SymPy/FLINT dependencies.
