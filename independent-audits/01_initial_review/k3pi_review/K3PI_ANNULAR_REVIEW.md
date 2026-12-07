# K→3π package — independent annular research review

**Source:** `k3pi_full_package (3).zip` (112 entries; sha256 in `audit_receipt.json`).

## Exact results independently replayed

- `k3pi2/pell_equal.py`: verifies the equal-mass Pell identity `A²−QB² = 4(x−1)^4` and the logarithmic derivative `(3w−x−3) dw/v` symbolically.
- `k3pi2/dictionary.py`: verifies that the `t=−s/2` elliptic quotient is the `x+mu=s+8, x mu=16` three-body curve, and verifies the order-6 polynomial Pell unit at `(s,t)=(9,−9/2)`.
- `k3pi3/isog.py`: independently replays the sector-55 quartic identity (zero residual). This is a curve isomorphism of algebraic families, not a claim of physical kaon kinematics for sector 55.
- `recheck_stored_enclosures.py`: with **independent decimal outward error budgeting applied to the printed input intervals** in `k3pi5/V_path.txt`, `k3pi5/phi_circle.txt`, verifies `W_60≈2180.4572276834+676.9074270206 i`, with a conservative complex input-product error `<7·10^-14`; hence `W_60 ≠0` conditional on the provided input intervals. This does **not** rerun Arb integration or certify that its starting data and ODE are correct.

## Distinctions that govern whether this changes the monograph

1. The 90° *exact line* has a computed 3+2 decomposition of the genus-two compact periods, with the even scalar in the 3-dimensional elliptic block. At nearby `eta=s+2t=1/100`, the package claims an Arb-certified physical loop variation `W_60 != 0`; the direct `eta=0` continuation still needs a desingularizing gauge or a uniform limit.
2. The genus-two puncture divisor can be torsion on special fibers (exact order six at `(9,−9/2)`), despite its generic non-torsion. The package also claims an Arb Poincare–Miranda certificate for dense torsion fibers in an open real physical region. That full interval integration was not rerun here because `python-flint` is missing.
3. The uncut 65-master anchor vector at `(3,−1)` is numerically off the Gram hyperplane that defines the threshold-selected physical rank-16 frame. This is a scope correction, **not** a disproof of rank-16 for the chosen physical threshold scalar. It means the old claim that the same 16-state frame numerically gives both anchor values is unsupported until a bridge is proved.
4. The `rho=7/8, 1, 9/8` two-moment finite-mass envelope provides rigorous *symbolic* bounds in terms of exact `I(1)` and `I'(1)`, but the package's numerical anchor values are DE extrapolations and QMC estimates, not certified absolute enclosures. The easy anchor shows no numerical efficiency advantage over correlated QMC.
5. The package does not contain the `arc/recovered-research/annular-periods/physics` source that its main monodromy, Gram and DE replay scripts depend on. `python-flint` is not installed in this audit environment. Therefore the full Arb monodromy and Poincare–Miranda runs are recorded claims plus inspectable scripts, not independently reproduced results here.

## Best tightly bounded next theorem

**One-meridian physical elliptic activation on the exact 90° line.** Construct a rational or algebraic gauge regular at the crossing-symmetry divisor `eta=s+2t=0` by separating even/odd (under `eta -> -eta`) directions. Pull back the threshold-normalized physical germ, certify a nonzero compact `E₂` period of its `s=-16` variation, and identify the regulator-jet extension quotient with exact, not floating, monodromy data. This would turn the nearby Arb activation into an exact-line, single-loop theorem. Do not identify the nonzero `W_60` with the compact projection before a certified cut-gauge transport.

**Parallel publication repair:** restrict the rank-16 wording to the threshold-selected scalar; preserve the 65-master uncut numerical benchmark as a separate target. Insert the exact genus-one/Pell/torsion results as an auxiliary family, preserving the theorem's generic-vs-special-fiber scope and the fact that physical kaon masses do not fall on the crossed-box dictionary.
