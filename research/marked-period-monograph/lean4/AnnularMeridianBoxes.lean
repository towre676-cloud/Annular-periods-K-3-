import Mathlib

/-!
The four real branch factors have certified opposite signs at the
rational horizontal endpoints of their designated meridian rectangles.
This is a geometric algebraic certificate, but does not yet establish
that the full polygonal paths realize the recorded braid words.
-/
namespace AnnularMeridianBoxes

private theorem sqrt3_bounds :
    (173205 : ℝ) / 100000 < Real.sqrt 3 ∧
    Real.sqrt 3 < (173206 : ℝ) / 100000 := by
  have hsq : (Real.sqrt (3 : ℝ)) ^ 2 = 3 :=
    Real.sq_sqrt (by norm_num)
  have hpos : 0 ≤ Real.sqrt (3 : ℝ) := Real.sqrt_nonneg _
  constructor <;> nlinarith

noncomputable def Amin (x : ℝ) : ℝ := x^2 + (6-4*Real.sqrt 3)*x+7-4*Real.sqrt 3
noncomputable def Aplus (x : ℝ) : ℝ := x^2 + (6+4*Real.sqrt 3)*x+7+4*Real.sqrt 3
noncomputable def Bmin (x : ℝ) : ℝ := x^2 + (8-4*Real.sqrt 3)*x-7+4*Real.sqrt 3
noncomputable def Bplus (x : ℝ) : ℝ := x^2 + (8+4*Real.sqrt 3)*x-7-4*Real.sqrt 3

theorem X_signs :
    Bmin ((61:ℝ)/1000) < 0 ∧ 0 < Bmin ((67:ℝ)/1000) := by
  rcases sqrt3_bounds with ⟨h1,h2⟩
  constructor <;> dsimp [Bmin] <;> nlinarith

theorem Y_signs :
    0 < Amin ((81:ℝ)/1000) ∧ Amin ((89:ℝ)/1000) < 0 := by
  rcases sqrt3_bounds with ⟨h1,h2⟩
  constructor <;> dsimp [Amin] <;> nlinarith

theorem Z_signs :
    Aplus (-(119:ℝ)/100) < 0 ∧ 0 < Aplus (-(591:ℝ)/500) := by
  rcases sqrt3_bounds with ⟨h1,h2⟩
  constructor <;> dsimp [Aplus] <;> nlinarith

theorem W_signs :
    Bplus ((439:ℝ)/500) < 0 ∧ 0 < Bplus ((221:ℝ)/250) := by
  rcases sqrt3_bounds with ⟨h1,h2⟩
  constructor <;> dsimp [Bplus] <;> nlinarith

end AnnularMeridianBoxes
