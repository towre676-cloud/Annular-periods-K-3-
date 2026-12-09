# Lean 4 formalization of the Annular marked-cover integral-index machinery

**Status:** The algebraic, finite Artin, and Fox-calculus certificates have been
accepted by Lean 4 v4.36.0 and Mathlib v4.36.0 in GitHub Actions
[successful run #18](https://github.com/towre676-cloud/Annular-periods-K-3-/actions/runs/48434621140).
The full geometric theorem remains CONDITIONAL on the topological bridge below.

This is a separate research branch. Do not call the result "the all-N index
theorem formalized in Lean" until the geometric bridge itself is a theorem.

## Reproduction

```bash
cd research/marked-period-monograph/lean4
lake update
lake exe cache get
lake build
```

Pinned `lean-toolchain`: `leanprover/lean4:v4.36.0`.
Pinned Mathlib release: `v4.36.0`. CI workflow:
`.github/workflows/annular-lean4.yml`.

## What Lean checks

- **AnnularBraid.lean:** encoded Artin automorphisms for the four rational
  meridians X,Y,Z,W, including purity, using `native_decide`.
- **AnnularFox.lean:** two marked tethers, exact integer Laurent Fox
  derivatives, absolute monodromy, pure translation vectors and
  `det(v,w)=T^3`, using `native_decide`.
- **AnnularIndex.lean:** explicit universal (4\times4) polynomial
  matrix and two-sided inverse over *every commutative ring*,
  reconstruction, and ( (T+T^{-1})I=2I+(A-I)(B-I)+(B-I)(A-I) ).
  These use ordinary Lean proof tactics.
- **AnnularGeometry.lean:** quartic endpoint and singular/ramification
  factorization identities using `ring`.
- **AnnularSaturation.lean:** if an R-submodule contains the four
  columns of the universal matrix, it is the full (R^4). No `sorry`.
- **AnnularAudit.lean:** `#print axioms` for the key public theorems.

## What is not yet a Lean theorem

Two missing geometric implications prevent an unconditional Lean theorem
`index_one_of_marked_covers (N : Nat) (hN : 2 <= N) : ...`:

1. Formalized rational geometry that identifies the four *based polygonal
   parameter loops* with the encoded Artin braids. The earlier exact
   rational-Sturm and sign certificates cover 104 crossings, but they have
   not been translated into kernel-checked topology.
2. Formalized Picard-Lefschetz / cyclic-cover cellular homology and
   basepoint/tether correspondence proving these Artin/Fox outputs are
   exactly the relative homology classes of actual monodromy loops, together
   with the integral identification (H_1(C_N;\mathbb Z)\cong
   (\mathbb Z[T]/(1+\cdots+T^{N-1}))^2).

The final index-one theorem follows from the verified algebra once those
interfaces are proved. Leaving them explicitly open is deliberate; no
unproved `axiom`, `sorry`, or fake proof has been added.

## Assurance

`native_decide` relies on Lean's native evaluation mechanism. The actual
`#print axioms` audit confirms each finite-word certificate carries one
`._native.native_decide.ax_1_1` auxiliary axiom, in addition to Lean's
standard `propext`, `Classical.choice`, and `Quot.sound`. The symbolic
matrix, trace and saturation theorems have only standard foundational
axioms; they do **not** use `native_decide`. An independent Python
verifier exists in the companion research package for cross-checking.
