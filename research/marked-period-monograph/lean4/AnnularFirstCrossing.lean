import Mathlib

/-!
# First exact geometric crossing check

For meridian X, connector segment 1 and strands a,b, the real-projection
numerator is a rational degree-14 polynomial. This module proves it has
exactly one root on (0,1) by Mathlib's certified Sturm machinery.

This is an isolated geometric certificate; it does not yet prove all 104
crossings or bridge braid actions to relative homology.
-/
namespace AnnularFirstCrossing
open Mathlib.Tactic.RealRootCount

def projectionPolynomial : List ℚ :=
  ([-1574669256935554407536983489990234375, 25037558386799520357847213745117187500, -180825303659328876817941665649414062500, 787795916617210580131439208984375000000, -2315914243570049273334997558593750000000, 4863030116920169825087718750000000000000, -7523473687283647023914777343750000000000, 8709193819031074860309517800000000000000, -7574486815916960249494967040000000000000, 4918050283247847320291010639360000000000, -2341115374956992618435648917401600000000, 789295759032208850649120290203238400000, -177085841978205312872664589239582720000, 23425206606064302274849917770756259840, -1352723198378361117280065674085924864] : List ℤ).map (fun x => (x : ℚ))

def sturmCertificate : Nat × SturmCertificate ℤ :=
  SturmCertificate.fromCoeffList projectionPolynomial

set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem one_projection_root :
    realRootCountIoo? sturmCertificate.2 0 1 1 1 = some 1 := by
  native_decide

end AnnularFirstCrossing
