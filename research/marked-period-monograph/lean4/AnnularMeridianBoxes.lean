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


private theorem intermediate_root (f : ℝ → ℝ) (a b : ℝ)
    (hab : a < b) (hcont : Continuous f)
    (ha : f a < 0) (hb : 0 < f b) :
    ∃ x : ℝ, a < x ∧ x < b ∧ f x = 0 := by
  have hzero : (0 : ℝ) ∈ Set.Icc (f a) (f b) := ⟨ha.le, hb.le⟩
  obtain ⟨x, hx, hval⟩ :=
    (intermediate_value_Icc hab.le hcont.continuousOn hzero :
      (0 : ℝ) ∈ f '' Set.Icc a b)
  refine ⟨x, ?_, ?_, hval⟩
  · by_contra hnot
    have heq : x = a := le_antisymm (le_of_not_gt hnot) hx.1
    rw [heq] at hval
    linarith
  · by_contra hnot
    have heq : x = b := le_antisymm hx.2 (le_of_not_gt hnot)
    rw [heq] at hval
    linarith

theorem X_exists :
    ∃ x : ℝ, (61:ℝ)/1000 < x ∧ x < (67:ℝ)/1000 ∧ Bmin x = 0 := by
  apply intermediate_root Bmin _ _ (by norm_num) (by unfold Bmin; fun_prop)
  · exact X_signs.1
  · exact X_signs.2

theorem Y_exists :
    ∃ x : ℝ, (81:ℝ)/1000 < x ∧ x < (89:ℝ)/1000 ∧ Amin x = 0 := by
  have hcont : Continuous (fun x : ℝ => -Amin x) := by unfold Amin; fun_prop
  have hl : -(Amin ((81:ℝ)/1000)) < 0 := by linarith [Y_signs.1]
  have hr : 0 < -(Amin ((89:ℝ)/1000)) := by linarith [Y_signs.2]
  obtain ⟨x, hxlo, hxhi, hx0⟩ :=
    intermediate_root (fun x : ℝ => -Amin x) _ _ (by norm_num) hcont hl hr
  exact ⟨x, hxlo, hxhi, by linarith⟩

theorem Z_exists :
    ∃ x : ℝ, -(119:ℝ)/100 < x ∧ x < -(591:ℝ)/500 ∧ Aplus x = 0 := by
  apply intermediate_root Aplus _ _ (by norm_num) (by unfold Aplus; fun_prop)
  · exact Z_signs.1
  · exact Z_signs.2

theorem W_exists :
    ∃ x : ℝ, (439:ℝ)/500 < x ∧ x < (221:ℝ)/250 ∧ Bplus x = 0 := by
  apply intermediate_root Bplus _ _ (by norm_num) (by unfold Bplus; fun_prop)
  · exact W_signs.1
  · exact W_signs.2

theorem X_unique :
    ∃! x : ℝ, (61:ℝ)/1000 < x ∧ x < (67:ℝ)/1000 ∧ Bmin x = 0 := by
  rcases X_exists with ⟨x, hxa, hxb, hx⟩
  refine ⟨x, ⟨hxa, hxb, hx⟩, ?_⟩
  intro y hy
  have hp : 0 < x + y + (8 - 4*Real.sqrt 3) := by
    rcases sqrt3_bounds with ⟨hlo, hhi⟩
    nlinarith [hxa, hy.1]
  have hd : (x-y)*(x+y+(8-4*Real.sqrt 3)) = 0 := by
    calc
      (x-y)*(x+y+(8-4*Real.sqrt 3)) = Bmin x - Bmin y := by dsimp [Bmin]; ring
      _ = 0 := by rw [hx, hy.2.2]; ring
  have hdiff : x-y = 0 := (mul_eq_zero.mp hd).resolve_right (ne_of_gt hp)
  exact (sub_eq_zero.mp hdiff).symm

theorem Y_unique :
    ∃! x : ℝ, (81:ℝ)/1000 < x ∧ x < (89:ℝ)/1000 ∧ Amin x = 0 := by
  rcases Y_exists with ⟨x, hxa, hxb, hx⟩
  refine ⟨x, ⟨hxa, hxb, hx⟩, ?_⟩
  intro y hy
  have hp : x + y + (6 - 4*Real.sqrt 3) < 0 := by
    rcases sqrt3_bounds with ⟨hlo, hhi⟩
    nlinarith [hxb, hy.2.1]
  have hd : (x-y)*(x+y+(6-4*Real.sqrt 3)) = 0 := by
    calc
      (x-y)*(x+y+(6-4*Real.sqrt 3)) = Amin x - Amin y := by dsimp [Amin]; ring
      _ = 0 := by rw [hx, hy.2.2]; ring
  have hdiff : x-y = 0 := (mul_eq_zero.mp hd).resolve_right (ne_of_lt hp)
  exact (sub_eq_zero.mp hdiff).symm

theorem Z_unique :
    ∃! x : ℝ, -(119:ℝ)/100 < x ∧ x < -(591:ℝ)/500 ∧ Aplus x = 0 := by
  rcases Z_exists with ⟨x, hxa, hxb, hx⟩
  refine ⟨x, ⟨hxa, hxb, hx⟩, ?_⟩
  intro y hy
  have hp : 0 < x + y + (6 + 4*Real.sqrt 3) := by
    rcases sqrt3_bounds with ⟨hlo, hhi⟩
    nlinarith [hxa, hy.1]
  have hd : (x-y)*(x+y+(6+4*Real.sqrt 3)) = 0 := by
    calc
      (x-y)*(x+y+(6+4*Real.sqrt 3)) = Aplus x - Aplus y := by dsimp [Aplus]; ring
      _ = 0 := by rw [hx, hy.2.2]; ring
  have hdiff : x-y = 0 := (mul_eq_zero.mp hd).resolve_right (ne_of_gt hp)
  exact (sub_eq_zero.mp hdiff).symm

theorem W_unique :
    ∃! x : ℝ, (439:ℝ)/500 < x ∧ x < (221:ℝ)/250 ∧ Bplus x = 0 := by
  rcases W_exists with ⟨x, hxa, hxb, hx⟩
  refine ⟨x, ⟨hxa, hxb, hx⟩, ?_⟩
  intro y hy
  have hp : 0 < x + y + (8 + 4*Real.sqrt 3) := by
    rcases sqrt3_bounds with ⟨hlo, hhi⟩
    nlinarith [hxa, hy.1]
  have hd : (x-y)*(x+y+(8+4*Real.sqrt 3)) = 0 := by
    calc
      (x-y)*(x+y+(8+4*Real.sqrt 3)) = Bplus x - Bplus y := by dsimp [Bplus]; ring
      _ = 0 := by rw [hx, hy.2.2]; ring
  have hdiff : x-y = 0 := (mul_eq_zero.mp hd).resolve_right (ne_of_gt hp)
  exact (sub_eq_zero.mp hdiff).symm

end AnnularMeridianBoxes
