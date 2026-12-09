import AnnularIndex
import Mathlib

/-! Saturation criterion. This is conditional only on the four column
membership inputs, which must eventually be connected to point-push loops. -/
namespace AnnularIndex
variable {R : Type*} [CommRing R]

private theorem mulVec_as_column_sum (z : R) (y : Fin 4 → R) :
    (F z).mulVec y = ∑ j : Fin 4, y j • (F z).col j := by
  ext i
  simp [Matrix.mulVec_apply_eq_sum, Matrix.col_apply, Finset.sum_apply,
    Pi.smul_apply, smul_eq_mul, mul_comm]

theorem all_of_four_columns (z : R) (L : Submodule R (Fin 4 → R))
    (h : ∀ j : Fin 4, (F z).col j ∈ L) : L = ⊤ := by
  have hmul (y : Fin 4 → R) : (F z).mulVec y ∈ L := by
    rw [mulVec_as_column_sum]
    apply Submodule.sum_mem
    intro j hj
    exact L.smul_mem _ (h j)
  apply top_unique
  intro x hx
  rw [← reconstruction z x]
  exact hmul _
end AnnularIndex
