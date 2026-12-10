import AnnularConjugate
import Mathlib

/-!
# Scalar endomorphism from two integral monodromies

The integral matrix operators force multiplication by Z=T+T⁻¹ on an
additive invariant subgroup. All arguments are uniform in the base ring.
-/
namespace AnnularIndex
variable {R : Type*} [CommRing R]

theorem lift_trace_identity (z : R) :
    z • (1 : Matrix (Fin 4) (Fin 4) R) =
    (2 : R) • (1 : Matrix (Fin 4) (Fin 4) R) +
    (liftA z - 1) * (liftB z - 1) +
    (liftB z - 1) * (liftA z - 1) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [liftA, liftB, Matrix.mul_apply, Fin.sum_univ_succ,
      Matrix.smul_apply, Matrix.one_apply, Matrix.vecHead,
      Matrix.vecTail, Function.comp_apply] <;> ring

theorem z_stable_of_AB_invariant (z : R)
    (L : AddSubgroup (Fin 4 → R))
    (hA : ∀ v ∈ L, (liftA z).mulVec v ∈ L)
    (hB : ∀ v ∈ L, (liftB z).mulVec v ∈ L)
    (v : Fin 4 → R) (hv : v ∈ L) : z • v ∈ L := by
  let A := liftA z
  let B := liftB z
  have hAv : A.mulVec v ∈ L := hA v hv
  have hBv : B.mulVec v ∈ L := hB v hv
  have hBm : (B - 1).mulVec v ∈ L := by
    rw [Matrix.sub_mulVec, Matrix.one_mulVec]
    exact L.sub_mem hBv hv
  have hAm : (A - 1).mulVec v ∈ L := by
    rw [Matrix.sub_mulVec, Matrix.one_mulVec]
    exact L.sub_mem hAv hv
  have hAB : ((A - 1) * (B - 1)).mulVec v ∈ L := by
    rw [← Matrix.mulVec_mulVec, Matrix.sub_mulVec, Matrix.one_mulVec]
    exact L.sub_mem (hA _ hBm) hBm
  have hBA : ((B - 1) * (A - 1)).mulVec v ∈ L := by
    rw [← Matrix.mulVec_mulVec, Matrix.sub_mulVec, Matrix.one_mulVec]
    exact L.sub_mem (hB _ hAm) hAm
  have h2 : ((2 : R) • (1 : Matrix (Fin 4) (Fin 4) R)).mulVec v ∈ L := by
    rw [Matrix.smul_mulVec, Matrix.one_mulVec]
    simpa [two_smul] using L.add_mem hv hv
  have hsum :
      (((2 : R) • (1 : Matrix (Fin 4) (Fin 4) R)) +
        (A - 1) * (B - 1) + (B - 1) * (A - 1)).mulVec v ∈ L := by
    simp only [Matrix.add_mulVec]
    exact L.add_mem (L.add_mem h2 hAB) hBA
  have htarget : (z • (1 : Matrix (Fin 4) (Fin 4) R)).mulVec v ∈ L := by
    rw [lift_trace_identity z]
    exact hsum
  simpa only [Matrix.smul_mulVec, Matrix.one_mulVec] using htarget
end AnnularIndex
