import AnnularRelativeMonodromy
import AnnularPolynomialSaturation
import Mathlib

/-!
Conditional final integral-kernel theorem. All group theory, trace-ring
stability and lattice saturation are proved in Lean; the remaining geometric
hypotheses assert actual pure loops and their action on actual homology.
No unproved axioms or sorry are introduced for those hypotheses.
-/
namespace AnnularRelativeMonodromy

variable {G V : Type*} [Group G] [AddCommGroup V]

def kernelTranslations (C : Cocycle (G := G) (V := V)) : AddSubgroup V where
  carrier := {v | ∃ k : G, (∀ x : V, C.lin k x = x) ∧ C.b k = v}
  zero_mem' := by
    refine ⟨1, C.lin_one, ?_⟩
    exact b_one C
  add_mem' := by
    rintro _ _ ⟨k, hk, rfl⟩ ⟨l, hl, rfl⟩
    refine ⟨k*l, ?_, ?_⟩
    · intro x
      rw [C.lin_mul, hk, hl]
    · rw [C.b_mul, hk]
  neg_mem' := by
    rintro _ ⟨k, hk, rfl⟩
    have hki : ∀ x : V, C.lin k⁻¹ x = x := by
      intro x
      have he := C.lin_mul k k⁻¹ x
      simpa [hk, C.lin_one] using he.symm
    have hb : C.b k⁻¹ = -C.b k := by
      have he := C.b_mul k k⁻¹
      have hz : C.b k + C.b k⁻¹ = 0 := by
        simpa [hk, b_one C] using he.symm
      exact eq_neg_of_add_eq_zero_right hz
    exact ⟨k⁻¹, hki, hb⟩

theorem stable_under_absolute (C : Cocycle (G := G) (V := V))
    (g : G) {v : V} (hv : v ∈ kernelTranslations C) :
    C.lin g v ∈ kernelTranslations C := by
  rcases hv with ⟨k, hk, rfl⟩
  exact ⟨g*k*g⁻¹, linear_kernel_normal C g k hk,
    (b_conjugate C g k hk).symm⟩

open AnnularIndex

theorem kernel_integral_index_one_from_geometric_witnesses
    {G : Type*} [Group G]
    (C : Cocycle (G := G) (V := PV))
    (gA gB kV kW : G)
    (hkv : ∀ x, C.lin kV x = x)
    (hkw : ∀ x, C.lin kW x = x)
    (hlinA : ∀ x, C.lin gA x = (liftA (Polynomial.X : PR)).mulVec x)
    (hlinB : ∀ x, C.lin gB x = (liftB (Polynomial.X : PR)).mulVec x)
    (hbV : C.b kV = integralV (Polynomial.X : PR))
    (hbW : C.b kW = integralW (Polynomial.X : PR)) :
    kernelTranslations C = ⊤ := by
  let L := kernelTranslations C
  have hA : ∀ v ∈ L, (liftA (Polynomial.X : PR)).mulVec v ∈ L := by
    intro v hv
    rw [← hlinA]
    exact stable_under_absolute C gA hv
  have hB : ∀ v ∈ L, (liftB (Polynomial.X : PR)).mulVec v ∈ L := by
    intro v hv
    rw [← hlinB]
    exact stable_under_absolute C gB hv
  have mkv : C.b kV ∈ L := ⟨kV, hkv, rfl⟩
  have mkw : C.b kW ∈ L := ⟨kW, hkw, rfl⟩
  have hAv : (liftA (Polynomial.X : PR)).mulVec (integralV (Polynomial.X : PR)) ∈ L := by
    rw [← hbV, ← hlinA]
    exact stable_under_absolute C gA mkv
  have hAw : (liftA (Polynomial.X : PR)).mulVec (integralW (Polynomial.X : PR)) ∈ L := by
    rw [← hbW, ← hlinA]
    exact stable_under_absolute C gA mkw
  have hBv : (liftB (Polynomial.X : PR)).mulVec (integralV (Polynomial.X : PR)) ∈ L := by
    rw [← hbV, ← hlinB]
    exact stable_under_absolute C gB mkv
  have hBw : (liftB (Polynomial.X : PR)).mulVec (integralW (Polynomial.X : PR)) ∈ L := by
    rw [← hbW, ← hlinB]
    exact stable_under_absolute C gB mkw
  exact all_additive_translations_of_two_pure_loops L hA hB hAv hAw hBv hBw

end AnnularRelativeMonodromy
