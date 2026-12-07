# The marked Annular connection

**Differential Galois groups, logarithmic periods and elliptic K3 surfaces**

Annular Periods Project · December 7, 2026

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

The monograph distinguishes the rational connection, its marked abstract cycles and a particular normalization of the original loaded physical threshold contour. The last comparison retains the hypothesis attached to the archived manuscript.

## Reproduction

Use Python with SymPy 1.14.0 and python-flint 0.9.0. Install the core dependencies with `python -m pip install sympy==1.14.0 python-flint==0.9.0`. The display-only figures additionally use Matplotlib, SciPy and NumPy. LaTeX compilation uses pdfLaTeX with the standard AMS, Latin Modern, microtype, geometry, booktabs, caption, enumitem, fancyhdr and hyperref packages. The complete source supplement preserves the sibling `research/` directories containing the input data and predecessor checks.

From this directory:

```bash
python replay.py --jobs 4 --inherited
export SOURCE_DATE_EPOCH=1796644800
pdflatex -interaction=nonstopmode -halt-on-error monograph.tex
pdflatex -interaction=nonstopmode -halt-on-error monograph.tex
```

The replay recomputes the new JSON receipts in memory and compares them to the published values. The inherited option additionally executes the nine predecessor symbolic and interval checks. To regenerate the four PDF illustrations after reproducing their inputs, run `python make_figures.py`. The mathematical tests do not depend on the figures. The standalone arithmetic and analytic checks include full polynomial identities at every odd prime through 101 for the spectral family. The general odd-prime result is proved in the monograph.

## Reading the certificates

- [Full group](certificates/gluing_exact.json), [seven-state gauge and exhaustive ranks](certificates/rank_seven.json), and [orbit and invariant dimensions](certificates/group_geometry.json).
- [Scalar differential operator](certificates/scalar_operator.json), [indicial roots and local Jordan data](certificates/local_types.json), [independent first-order check](certificates/direct_jordan.json), and [rank-twelve extension](certificates/rank_twelve.json). Coefficient indices increase from the constant term upward.
- [Congruence quotients](certificates/congruences.json) and [parabolic lattices](certificates/parabolic_lattices_receipt.json).
- [All-weight symbolic checks](certificates/moment_tower_exact.json), [moment enclosures](certificates/moment_enclosures.json), [Cartier lifts](certificates/cartier_lifts.json), [weight-group calculations](certificates/weight_groups.json), and the [spectral curvature verification](certificates/spectral_pcurvature.json).
- [Surface rank and height certificate](certificates/elliptic_surface_certificate.json), [division polynomials](certificates/torsion_specializations.json), and [Frobenius and squareclass witnesses](certificates/torsion_galois.json).
- [Independent K3 discriminant-form check](certificates/eta_discriminant.json), [deformation identity and CM list](certificates/modular_deformation_receipt.json), [independent analytic period enclosure](certificates/k3_period_receipt.json), and [geometric curvature strata](certificates/rank_eleven_pcurvature.json).

The scalar operator, factorization witnesses and characteristic-$p$ calculations concern this explicit source. The general results on all indices, all logarithmic degrees, and the K3 period map are proved in the text.
