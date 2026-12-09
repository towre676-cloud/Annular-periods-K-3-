import Mathlib
import Mathlib

/-! Combinatorial Artin action on the four finite punctures.
No topological correspondence is assumed. Encoded generator letters:
a,b,c = positive braid generators 0,1,2; A,B,C = their inverses. -/
namespace AnnularBraid

abbrev Letter := Nat × Bool
abbrev Word := List Letter

def invLetter (x : Letter) : Letter := (x.1, !x.2)
def inverse (w : Word) : Word := (w.reverse.map invLetter)
def redStep (stack : Word) (x : Letter) : Word :=
  match stack with
  | [] => [x]
  | y :: ys => if y == invLetter x then ys else x :: y :: ys
def reduce (w : Word) : Word := (w.foldl redStep []).reverse

def sigma (i : Nat) (positive : Bool) (j : Nat) : Word :=
  if positive then
    if j == i then [(i,true),(i+1,true),(i,false)]
    else if j == i+1 then [(i,true)] else [(j,true)]
  else
    if j == i then [(i+1,true)]
    else if j == i+1 then [(i+1,false),(i,true),(i+1,true)] else [(j,true)]

def actWord (f : Array Word) (w : Word) : Word :=
  reduce (w.flatMap fun (j,sgn) =>
    if sgn then f[j]! else inverse (f[j]!))

def compose (f g : Array Word) : Array Word :=
  Array.ofFn fun j : Fin 4 => actWord f (g[j.val]!)

def braidAction (braid : List Letter) : Array Word :=
  braid.foldl (fun f (i,sgn) =>
    compose (Array.ofFn fun j : Fin 4 => sigma i sgn j.val) f)
    (Array.ofFn fun j : Fin 4 => [(j.val,true)])

def conjugateCenter (w : Word) (j : Nat) : Bool :=
  let n := w.length / 2
  (w[n]? == some (j, true)) && (w.drop (n+1) == inverse (w.take n))

def isPure (f : Array Word) : Bool :=
  (List.range 4).all fun j => conjugateCenter (f[j]!) j

def parseLetter (c : Char) : Letter :=
  if c.toNat < 97 then (c.toNat - 65, false)
  else (c.toNat - 97, true)
def parseBraid (s : String) : List Letter := s.toList.map parseLetter

def wordX : List Letter := parseBraid "abaACBCcbcbaaBCBCcbcaABA"
def wordY : List Letter := parseBraid "abaACBCcbcbbcbCcbcaABA"
def wordZ : List Letter := parseBraid "abaACBCBBCBACcccabcbbcbcaABA"
def wordW : List Letter := parseBraid "abaACBCBCABAabaabaabacbcbcaABA"

example : wordX.length = 24 := by native_decide
example : wordY.length = 22 := by native_decide
example : wordZ.length = 28 := by native_decide
example : wordW.length = 30 := by native_decide

set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem X_pure : isPure (braidAction wordX) = true := by native_decide
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem Y_pure : isPure (braidAction wordY) = true := by native_decide
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem Z_pure : isPure (braidAction wordZ) = true := by native_decide
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem W_pure : isPure (braidAction wordW) = true := by native_decide

end AnnularBraid
