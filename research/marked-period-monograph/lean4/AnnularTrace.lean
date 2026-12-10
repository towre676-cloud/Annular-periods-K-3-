import AnnularBraid

/-!
# Archived crossing-trace replay (not root-exhaustiveness)
Each four-digit event is (segment, strand i, strand j, height-positive bit).
Data are independently transcribed from all 104 exact rational enclosures.
Kernel-compilable native_decide checks that all swaps are adjacent and yield
exactly the four Artin braid words. This does NOT certify the analytical
crossing detection or the underlying path-to-braid theorem.
-/
namespace AnnularTrace
open AnnularBraid

structure Crossing where
  segment : Nat
  i : Nat
  j : Nat
  heightPositive : Bool
  deriving DecidableEq, Repr

def decode (s : String) : Option Crossing := do
  match s.toList with
  | [a,b,c,d] =>
    let v := [a,b,c,d].map (fun x => x.toNat - 48)
    if v.all (fun n => decide (n < 10)) && decide (v[3]! < 2) then
      some ⟨v[0]!,v[1]!,v[2]!,v[3]! == 1⟩
    else none
  | _ => none

def decoded (s : String) : Option (List Crossing) :=
  (s.splitOn ";").mapM decode

structure State where
  order : List Nat
  word : Word
  legal : Bool
  deriving DecidableEq, Repr

def step (st : State) (e : Crossing) : State := Id.run do
  let a := st.order.idxOf e.i
  let b := st.order.idxOf e.j
  let adjacent := decide (a < 4 ∧ b < 4 ∧ (a + 1 = b ∨ b + 1 = a))
  let left := st.order[(min a b)]!
  let sgn := if left == e.i then !e.heightPositive else e.heightPositive
  let ord := (List.range 4).map fun n =>
    if n == a then st.order[b]!
    else if n == b then st.order[a]!
    else st.order[n]!
  return ⟨ord,st.word ++ [(min a b,sgn)],st.legal && adjacent⟩

def replay (es : List Crossing) : State :=
  es.foldl step ⟨[0,1,2,3],[],true⟩

def check (s : String) (target : Word) (length : Nat) : Bool :=
  match decoded s with
  | none => false
  | some es =>
    let result := replay es
    (es.length == length) &&
    (result.order == [0,1,2,3]) &&
    result.legal &&
    (result.word == target)

def traceX : String := "1010;1020;1120;1120;1031;1231;1020;2020;2231;2031;2021;3011;5010;8021;8031;8231;8020;9020;9231;9031;9120;9120;9020;9010"
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem traceX_correct : check traceX wordX 24 = true := by native_decide

def traceY : String := "1010;1020;1120;1120;1031;1231;1020;2020;3231;3031;3021;5020;5030;5230;8020;9020;9231;9031;9120;9120;9020;9010"
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem traceY_correct : check traceY wordY 22 = true := by native_decide

def traceZ : String := "1010;1020;1120;1120;1031;1231;1020;1030;1031;1021;1230;2121;2030;3030;5031;8030;8121;9230;9021;9031;9030;9020;9231;9031;9120;9120;9020;9010"
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem traceZ_correct : check traceZ wordZ 28 = true := by native_decide

def traceW : String := "1010;1020;1120;1120;1031;1231;2020;2030;2230;2010;2121;2021;3021;3121;3010;5011;5120;5020;8021;8121;8010;8230;8030;8020;9231;9031;9120;9120;9020;9010"
set_option maxRecDepth 16384 in
set_option maxHeartbeats 0 in
theorem traceW_correct : check traceW wordW 30 = true := by native_decide

end AnnularTrace
