# Annular Lean 4 formalization

Target: Lean 4 v4.36.0 with Mathlib v4.36.0.

This project formalizes the universal trace-ring saturation matrix, its
two-sided inverse, and the scalar identity from the audited Annular proof.
It deliberately does not use axioms, sorry, or opaque numerical witnesses.

**Open interface:** The Artin braid action on the four strands, its based
point-pushing tethers, and the identification with geometric relative
monodromy remain to be mechanized before the full all-denominator index
theorem can be claimed as Lean-verified.

Verify with: `lake update && lake exe cache get && lake build`.
