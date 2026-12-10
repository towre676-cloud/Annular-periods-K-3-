import Mathlib

/-!
This is an exact rational sign-change certificate for the first projected
crossing on connector segment 1 of meridian X (strands a,b). It certifies
the numerical bracket without assuming a theorem that the pinned Mathlib
version does not provide. It does not establish uniqueness or the full braid.
-/
namespace AnnularFirstCrossing

def projectionCoeffs : List ℤ :=
 [-1574669256935554407536983489990234375, 25037558386799520357847213745117187500,
 -180825303659328876817941665649414062500, 787795916617210580131439208984375000000,
 -2315914243570049273334997558593750000000, 4863030116920169825087718750000000000000,
 -7523473687283647023914777343750000000000, 8709193819031074860309517800000000000000,
 -7574486815916960249494967040000000000000, 4918050283247847320291010639360000000000,
 -2341115374956992618435648917401600000000, 789295759032208850649120290203238400000,
 -177085841978205312872664589239582720000, 23425206606064302274849917770756259840,
 -1352723198378361117280065674085924864]

def evaluation (x : ℚ) : ℚ :=
  projectionCoeffs.foldr (fun c a => (c : ℚ) + x * a) 0

def lower : ℚ := (99947893 : ℚ) / 296270046
def upper : ℚ := (90292114 : ℚ) / 267647951

theorem bracket_order : lower < upper := by native_decide
theorem bracket_inside_segment : 0 < lower ∧ upper < 1 := by native_decide
theorem lower_negative : evaluation lower < 0 := by native_decide
theorem upper_positive : 0 < evaluation upper := by native_decide

end AnnularFirstCrossing
