import AnnularTraceRing
import Mathlib

/-!
Saturation as an ADDITIVE lattice (not assuming the translation image is
already a polynomial submodule): A,B invariance forces multiplication
by X, hence by every integer polynomial in X. The integral inverse
of F then gives all additive translations.
-/
namespace AnnularIndex

abbrev PR := Polynomial ℤ
abbrev PV := Fin 4 → PR

theorem Xpow_stable (L : AddSubgroup PV)
    (hX : ∀ v ∈ L, (Polynomial.X : PR) • v ∈ L)
    (n : ℕ) (v : PV) (hv : v ∈ L) :
    ((Polynomial.X : PR)^n) • v ∈ L := by
  induction n with
  | zero => simpa using hv
  | succ n ih =>
      simpa only [pow_succ', mul_smul] using hX _ ih

theorem polynomial_smul_stable (L : AddSubgroup PV)
    (hX : ∀ v ∈ L, (Polynomial.X : PR) • v ∈ L)
    (p : PR) (v : PV) (hv : v ∈ L) : p • v ∈ L := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq =>
      simpa only [add_smul] using L.add_mem hp hq
  | monomial n a =>
      have hx := Xpow_stable L hX n v hv
      have hc : (Polynomial.C a : PR) • ((Polynomial.X : PR)^n • v) ∈ L := by
        simpa [Polynomial.C_eq_intCast, Int.cast_smul_eq_zsmul] using L.zsmul_mem a hx
      simpa only [← Polynomial.C_mul_X_pow_eq_monomial, mul_smul] using hc

def addSubgroupAsSubmodule (L : AddSubgroup PV)
    (hX : ∀ v ∈ L, (Polynomial.X : PR) • v ∈ L) : Submodule PR PV where
  carrier := L
  add_mem' := fun _ _ hx hy => L.add_mem hx hy
  zero_mem' := L.zero_mem
  smul_mem' := fun p v hv => polynomial_smul_stable L hX p v hv

theorem all_additive_translations_of_two_pure_loops
    (L : AddSubgroup PV)
    (hA : ∀ v ∈ L, (liftA (Polynomial.X : PR)).mulVec v ∈ L)
    (hB : ∀ v ∈ L, (liftB (Polynomial.X : PR)).mulVec v ∈ L)
    (hAv : (liftA (Polynomial.X : PR)).mulVec (integralV (Polynomial.X : PR)) ∈ L)
    (hAw : (liftA (Polynomial.X : PR)).mulVec (integralW (Polynomial.X : PR)) ∈ L)
    (hBv : (liftB (Polynomial.X : PR)).mulVec (integralV (Polynomial.X : PR)) ∈ L)
    (hBw : (liftB (Polynomial.X : PR)).mulVec (integralW (Polynomial.X : PR)) ∈ L) :
    L = ⊤ := by
  have hX : ∀ v ∈ L, (Polynomial.X : PR) • v ∈ L :=
    fun v hv => z_stable_of_AB_invariant (Polynomial.X : PR) L hA hB v hv
  have hfull := all_of_conjugate_translations (Polynomial.X : PR)
      (addSubgroupAsSubmodule L hX) hAv hAw hBv hBw
  apply top_unique
  intro v hv
  have hmem : v ∈ addSubgroupAsSubmodule L hX := by rw [hfull]; trivial
  exact hmem

end AnnularIndex
