import AnnularConjugate
import Mathlib

/-!
From geometric pure loops to a full integral translation module.
The statement is CONDITIONAL on the actual geometric meridian and homology
identification, not an assertion that the Annular family satisfies it.
-/

namespace AnnularRelativeMonodromy

variable {G V : Type*} [Group G] [AddCommGroup V]

structure Cocycle where
  lin : G → V → V
  b : G → V
  lin_one : ∀ x, lin 1 x = x
  lin_mul : ∀ g h x, lin (g * h) x = lin g (lin h x)
  b_mul : ∀ g h, b (g * h) = b g + lin g (b h)

variable (C : Cocycle (G := G) (V := V))

theorem b_one : C.b 1 = 0 := by
  have hh := C.b_mul 1 1
  have h0 : C.b 1 + 0 = C.b 1 + C.b 1 := by simpa [C.lin_one] using hh
  exact (add_left_cancel h0).symm

theorem b_conjugate (g k : G)
    (hker : ∀ x : V, C.lin k x = x) :
    C.b (g * k * g⁻¹) = C.lin g (C.b k) := by
  have hinv : C.b g + C.lin g (C.b g⁻¹) = 0 := by
    have h := C.b_mul g g⁻¹
    rw [mul_inv_cancel, b_one C] at h
    exact h.symm
  calc
    C.b (g * k * g⁻¹) = C.b (g*k) + C.lin (g*k) (C.b g⁻¹) := C.b_mul _ _
    _ = C.b g + C.lin g (C.b k) + C.lin g (C.lin k (C.b g⁻¹)) := by
      rw [C.b_mul, C.lin_mul]; rfl
    _ = C.b g + C.lin g (C.b k) + C.lin g (C.b g⁻¹) := by rw [hker]
    _ = (C.b g + C.lin g (C.b g⁻¹)) + C.lin g (C.b k) := by abel
    _ = C.lin g (C.b k) := by rw [hinv, zero_add]

theorem linear_kernel_normal (g k : G)
    (hker : ∀ x : V, C.lin k x = x) :
    ∀ x : V, C.lin (g * k * g⁻¹) x = x := by
  intro x
  calc
    C.lin (g * k * g⁻¹) x = C.lin g (C.lin k (C.lin g⁻¹ x)) := by
      rw [C.lin_mul, C.lin_mul]; rfl
    _ = C.lin g (C.lin g⁻¹ x) := by rw [hker]
    _ = C.lin (g*g⁻¹) x := by rw [C.lin_mul]
    _ = x := by simp [C.lin_one]

theorem all_translations_of_two_pure_loops
    {R : Type*} [CommRing R]
    (z : R) {G : Type*} [Group G]
    (C : Cocycle (G := G) (V := Fin 4 → R))
    (L : Submodule R (Fin 4 → R))
    (gA gB kV kW : G)
    (hkv : ∀ x, C.lin kV x = x)
    (hkw : ∀ x, C.lin kW x = x)
    (hlinA : ∀ x, C.lin gA x = (AnnularIndex.liftA z).mulVec x)
    (hlinB : ∀ x, C.lin gB x = (AnnularIndex.liftB z).mulVec x)
    (hbV : C.b kV = AnnularIndex.integralV z)
    (hbW : C.b kW = AnnularIndex.integralW z)
    (hmem : ∀ k : G, (∀ x, C.lin k x = x) → C.b k ∈ L) :
    L = ⊤ := by
  apply AnnularIndex.all_of_conjugate_translations z L
  · have hk := linear_kernel_normal C gA kV hkv
    have hm := hmem (gA*kV*gA⁻¹) hk
    rw [b_conjugate C gA kV hkv, hbV, hlinA] at hm
    exact hm
  · have hk := linear_kernel_normal C gA kW hkw
    have hm := hmem (gA*kW*gA⁻¹) hk
    rw [b_conjugate C gA kW hkw, hbW, hlinA] at hm
    exact hm
  · have hk := linear_kernel_normal C gB kV hkv
    have hm := hmem (gB*kV*gB⁻¹) hk
    rw [b_conjugate C gB kV hkv, hbV, hlinB] at hm
    exact hm
  · have hk := linear_kernel_normal C gB kW hkw
    have hm := hmem (gB*kW*gB⁻¹) hk
    rw [b_conjugate C gB kW hkw, hbW, hlinB] at hm
    exact hm

end AnnularRelativeMonodromy
