import AnnularFox
import Mathlib

/-!
Annular integral-index certificate, algebraic core. The geometric claim
that the certified polygonal braids induce the expected relative Fox
translations is NOT assumed or proved in this file. No axioms or sorry.
-/

namespace AnnularIndex

variable {R : Type*} [CommRing R]

def F (z : R) : Matrix (Fin 4) (Fin 4) R :=
  !![0, -1, 1, z - 3;
     0, z, 1 - z, -(z^2) + 3*z;
     0, 1, 0, 4 - z;
     -1, 1 - z, z - 3, z^2 - 5*z + 4]

def Finverse (z : R) : Matrix (Fin 4) (Fin 4) R :=
  !![z^2 - 3*z, z - 3, 1 - z, -1;
     -(z^2) + 5*z - 4, 4 - z, z - 3, 0;
     z, 1, 0, 0;
     1 - z, -1, 1, 0]

theorem F_mul_Finverse (z : R) : F z * Finverse z = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [F, Finverse, Matrix.mul_apply, Fin.sum_univ_succ] <;> ring

theorem Finverse_mul_F (z : R) : Finverse z * F z = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [F, Finverse, Matrix.mul_apply, Fin.sum_univ_succ] <;> ring

theorem reconstruction (z : R) (x : Fin 4 → R) :
    (F z).mulVec ((Finverse z).mulVec x) = x := by
  have h := congrArg (fun M : Matrix (Fin 4) (Fin 4) R => M.mulVec x)
    (F_mul_Finverse z)
  simpa [Matrix.mulVec_mulVec] using h

def A (t : R) : Matrix (Fin 2) (Fin 2) R :=
  !![1, 1 - t; 0, 1]

def B (tInv : R) : Matrix (Fin 2) (Fin 2) R :=
  !![1, 0; tInv - 1, 1]

theorem cross_term (t tInv : R) (h : t * tInv = 1) :
    (1 - t) * (tInv - 1) = t + tInv - 2 := by
  calc
    (1 - t) * (tInv - 1) = tInv - 1 - t * tInv + t := by ring
    _ = t + tInv - 2 := by rw [h]; ring

theorem trace_identity (t tInv : R) (h : t * tInv = 1) :
    (t + tInv) • (1 : Matrix (Fin 2) (Fin 2) R) =
      (2 : R) • (1 : Matrix (Fin 2) (Fin 2) R) +
      (A t - 1) * (B tInv - 1) +
      (B tInv - 1) * (A t - 1) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [A, B, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.smul_apply,
      Matrix.one_apply] <;> (first | ring | (rw [h]; ring))

end AnnularIndex
