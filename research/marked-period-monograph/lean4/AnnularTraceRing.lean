import AnnularConjugate
import Mathlib

/-!
The two integral monodromies generate multiplication by Z = T + T⁻¹.
Any additive subgroup invariant under A and B is consequently stable
under multiplication by Z. No deck invariance is assumed.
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
      Matrix.smul_apply, Matrix.one_apply] <;> ring

theorem z_stable_of_AB_invariant (z : R)
    (L : AddSubgroup (Fin 4 → R))
    (hA : ∀ v ∈ L, (liftA z).mulVec v ∈ L)
    (hB : ∀ v ∈ L, (liftB z).mulVec v ∈ L)
    (v : Fin 4 → R) (hv : v ∈ L) : z • v ∈ L := by
  let A := liftA z
  let B := liftB z
  have heq : z • v =
      (A.mulVec (B.mulVec v) + B.mulVec (A.mulVec v)) -
      (A.mulVec v + A.mulVec v) -
      (B.mulVec v + B.mulVec v) +
      (v + v + v + v) := by
    ext i
    fin_cases i <;>
      simp [A, B, liftA, liftB, Matrix.mulVec_apply,
        Fin.sum_univ_succ, Pi.smul_apply, Pi.add_apply,
        Pi.sub_apply] <;> ring
  have hAv : A.mulVec v ∈ L := hA v hv
  have hBv : B.mulVec v ∈ L := hB v hv
  have hAB : A.mulVec (B.mulVec v) ∈ L := hA _ hBv
  have hBA : B.mulVec (A.mulVec v) ∈ L := hB _ hAv
  have hsum := L.add_mem hAB hBA
  have h2A := L.add_mem hAv hAv
  have h2B := L.add_mem hBv hBv
  have h4 : (v + v + v + v) ∈ L :=
    L.add_mem (L.add_mem (L.add_mem hv hv) hv) hv
  rw [heq]
  exact L.add_mem (L.sub_mem (L.sub_mem hsum h2A) h2B) h4

end AnnularIndex
