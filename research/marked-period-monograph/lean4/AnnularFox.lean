import Mathlib
import AnnularBraid

/-! Combinatorial Artin/Fox replay using exact integer Laurent polynomials.
The geometry-to-braid identification is intentionally not assumed or proved. -/

namespace AnnularFox
open AnnularBraid
abbrev LP := List (Int × Int)

def addTerm (ex coeff : Int) : LP → LP
  | [] => if coeff == 0 then [] else [(ex, coeff)]
  | (ex',coeff') :: rest =>
    if ex < ex' then
      if coeff == 0 then (ex',coeff') :: rest else (ex,coeff) :: (ex',coeff') :: rest
    else if ex == ex' then
      if coeff+coeff' == 0 then rest else (ex,coeff+coeff') :: rest
    else (ex',coeff') :: addTerm ex coeff rest

def lpAdd (a b : LP) : LP := b.foldl (fun acc q => addTerm q.1 q.2 acc) a
def lpNeg (a : LP) : LP := a.map fun q => (q.1, -q.2)
def lpSub (a b : LP) : LP := lpAdd a (lpNeg b)
def lpMul (a b : LP) : LP :=
  b.foldl (fun acc q =>
    a.foldl (fun acc' p => addTerm (p.1 + q.1) (p.2*q.2) acc') acc) []
def lpOne : LP := [(0,1)]
def lpT (e : Int) : LP := [(e,1)]

structure Vec2 where
  a : LP
  b : LP
  deriving Repr, DecidableEq
structure Mat2 where
  a00 : LP
  a01 : LP
  a10 : LP
  a11 : LP
  deriving Repr, DecidableEq
structure Aff where
  m : Mat2
  v : Vec2
  deriving Repr, DecidableEq

def vadd (a b : Vec2) : Vec2 := ⟨lpAdd a.a b.a,lpAdd a.b b.b⟩
def vneg (a : Vec2) : Vec2 := ⟨lpNeg a.a,lpNeg a.b⟩
def vsub (a b : Vec2) : Vec2 := vadd a (vneg b)
def matVec (M : Mat2) (v : Vec2) : Vec2 :=
  ⟨lpAdd (lpMul M.a00 v.a) (lpMul M.a01 v.b),
   lpAdd (lpMul M.a10 v.a) (lpMul M.a11 v.b)⟩
def matMul (M N : Mat2) : Mat2 :=
  ⟨lpAdd (lpMul M.a00 N.a00) (lpMul M.a01 N.a10),
   lpAdd (lpMul M.a00 N.a01) (lpMul M.a01 N.a11),
   lpAdd (lpMul M.a10 N.a00) (lpMul M.a11 N.a10),
   lpAdd (lpMul M.a10 N.a01) (lpMul M.a11 N.a11)⟩
def matInv (M : Mat2) : Mat2 :=
  ⟨M.a11, lpNeg M.a01, lpNeg M.a10, M.a00⟩
def matDet (M : Mat2) : LP := lpSub (lpMul M.a00 M.a11) (lpMul M.a01 M.a10)
def affComp (g h : Aff) : Aff :=
  ⟨matMul h.m g.m, vadd (matVec h.m g.v) h.v⟩
def affInv (g : Aff) : Aff :=
  let m := matInv g.m
  ⟨m, vneg (matVec m g.v)⟩

structure FoxState where
  e : Int
  b : LP
  d : LP
  deriving Repr, DecidableEq

def chiWeight (j : Nat) : Int :=
  if j == 0 then 1 else if j == 2 then 0 else -1
def chi (w : Word) : Int :=
  w.foldl (fun s (j,sgn) => s + (if sgn then chiWeight j else -(chiWeight j))) 0
def foxStep (s : FoxState) (letter : Letter) : FoxState := Id.run do
  let (j,sgn) := letter
  let shift := chiWeight j
  let newE := if sgn then s.e else s.e - shift
  let coeff : Int := if sgn then 1 else -1
  return {
    e := if sgn then s.e + shift else newE
    b := if j == 1 then addTerm newE coeff s.b else s.b
    d := if j == 3 then addTerm newE coeff s.d else s.d
  }
def fox (w : Word) : FoxState := w.foldl foxStep ⟨0,[],[]⟩
def foxVec (w : Word) : Vec2 :=
  let f := fox w
  ⟨f.b,f.d⟩
def conjugator (w : Word) : Word := w.take (w.length / 2)
def normalizedA (wa : Word) : Word :=
  let n := chi wa
  reduce (wa ++ List.replicate n.natAbs (0, if n > 0 then false else true))
def affineOfWord (braid : List Letter) : Aff :=
  let f := braidAction braid
  let ca := normalizedA (conjugator (f[0]!))
  let cp := conjugator (f[2]!)
  let fba := foxVec (actWord f [(1,true),(0,true)])
  let fda := foxVec (actWord f [(3,true),(0,true)])
  ⟨⟨fba.a,fda.a,fba.b,fda.b⟩,
   vsub (foxVec cp) (foxVec ca)⟩

def X : Aff := affineOfWord wordX
def Y : Aff := affineOfWord wordY
def Z : Aff := affineOfWord wordZ
def W : Aff := affineOfWord wordW
def expectedA : Mat2 := ⟨lpOne, lpSub lpOne (lpT 1), [], lpOne⟩
def expectedB : Mat2 := ⟨lpOne, [], lpSub (lpT (-1)) lpOne, lpOne⟩
def v : Vec2 := vsub Z.v Y.v
def sec : Aff := affComp (affComp (affInv Y) X) Y
def w : Vec2 := vsub W.v sec.v
def vExpected : Vec2 := ⟨[(1,1),(2,-1)],[(1,-1)]⟩
def wExpected : Vec2 := ⟨[(1,-1),(2,3),(3,-1)],[(1,1),(2,-1)]⟩

set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem X_absolute : X.m = expectedA := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem Y_absolute : Y.m = matMul (matMul (matInv expectedA) expectedB) expectedA := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem YZ_same_absolute : Y.m = Z.m := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem Y_det_one : matDet Y.m = lpOne := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem v_formula : v = vExpected := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem w_formula : w = wExpected := by native_decide
set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
theorem det_vw : lpSub (lpMul v.a w.b) (lpMul v.b w.a) = lpT 3 := by native_decide

end AnnularFox
