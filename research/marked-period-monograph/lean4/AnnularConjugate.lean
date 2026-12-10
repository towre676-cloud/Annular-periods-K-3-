import AnnularSaturation
import Mathlib

/-!
Exact basis change from two Laurent translation vectors into
four Z[T+T⁻¹]-coordinate columns, avoiding any deck-action assumption.
The topological identification of these vectors with actual loops is a
separate, still open formalization obligation.
-/
namespace AnnularIndex
variable {R : Type*} [CommRing R]

def liftA (z : R) : Matrix (Fin 4) (Fin 4) R :=
  !![1, 0, 1, 1;
     0, 1, -1, 1-z;
     0, 0, 1, 0;
     0, 0, 0, 1]

def liftB (z : R) : Matrix (Fin 4) (Fin 4) R :=
  !![1, 0, 0, 0;
     0, 1, 0, 0;
     z-1, 1, 1, 0;
     -1, -1, 0, 1]

def integralV (z : R) : Fin 4 → R := ![1, 1-z, 0, -1]
def integralW (z : R) : Fin 4 → R := ![z-3, -(z^2)+3*z, 1, 1-z]

theorem column_zero (z : R) :
    (F z).col 0 = (liftA z).mulVec (integralV z) := by
  ext i
  fin_cases i <;>
    simp [F, liftA, integralV, Matrix.mulVec_apply, Fin.sum_univ_succ] <;> ring

theorem column_one (z : R) :
    (F z).col 1 = (liftA z).mulVec (integralW z) := by
  ext i
  fin_cases i <;>
    simp [F, liftA, integralW, Matrix.mulVec_apply, Fin.sum_univ_succ] <;> ring

theorem column_two (z : R) :
    (F z).col 2 = (liftB z).mulVec (integralV z) := by
  ext i
  fin_cases i <;>
    simp [F, liftB, integralV, Matrix.mulVec_apply, Fin.sum_univ_succ] <;> ring

theorem column_three (z : R) :
    (F z).col 3 = (liftB z).mulVec (integralW z) := by
  ext i
  fin_cases i <;>
    simp [F, liftB, integralW, Matrix.mulVec_apply, Fin.sum_univ_succ] <;> ring

theorem all_of_conjugate_translations
    (z : R) (L : Submodule R (Fin 4 → R))
    (hAv : (liftA z).mulVec (integralV z) ∈ L)
    (hAw : (liftA z).mulVec (integralW z) ∈ L)
    (hBv : (liftB z).mulVec (integralV z) ∈ L)
    (hBw : (liftB z).mulVec (integralW z) ∈ L) : L = ⊤ := by
  apply all_of_four_columns z L
  intro j
  have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by
    fin_cases j <;> decide
  rcases hj with h | h | h | h
  · subst j
    rw [column_zero]
    exact hAv
  · subst j
    rw [column_one]
    exact hAw
  · subst j
    rw [column_two]
    exact hBv
  · subst j
    rw [column_three]
    exact hBw

end AnnularIndex
