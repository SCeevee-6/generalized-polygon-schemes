import GO24.Check
import GO24.Base

/-! The certificate score as a pure function. `certOK` is the only statement
that later has to be evaluated; nothing here uses compiled evaluation. -/
namespace GO24.Check

/-- Decimal encoding of an eight-letter pattern row. -/
def enc (l : List Nat) : Nat := l.foldl (fun t k => 10 * t + k) 0

/-- Sorted copy of three numbers. -/
def srt (a b c : Nat) : Nat × Nat × Nat :=
  (min a (min b c), a + b + c - min a (min b c) - max a (max b c), max a (max b c))

def patOf (m : Std.HashMap (Nat × Nat × Nat) Int) (k : Nat × Nat × Nat) : Int := (m.get? k).getD 0

/-- The pattern weight as a function of the three observer words. -/
def weightOf (m : Std.HashMap (Nat × Nat × Nat) Int) : List (List Nat) → Int
  | [a, b, c] => patOf m (srt (enc a) (enc b) (enc c))
  | _ => 0

/-- Contribution of one observer point: heights `h`, weights `v`, inward mask `m`. -/
def loc (N : Nat) (h : Array Nat) (v : Array Int) (m : Nat) : Int :=
  total (fun y => if 0 < h[y]! ∧ h[y]! < 8 then
    (if m.testBit y then 4 * v[y]! else -v[y]!) else 0) (List.range N)

/-- Anchor paid by an observer point equal to the first diagram vertex. -/
def anc (A : Int) (w : Word) : Int := if w[0]! = 0 then A else 0

def rowOf (cyc : List (List Nat)) (w : Word) : Array Nat :=
  (cyc.map fun c => enc (c.map fun i => w[i]!)).toArray

def scoreO (K : Int) (N C : Nat) (pats : Std.HashMap (Nat × Nat × Nat) Int)
    (an : Array Int) (hs : Array (Array Nat)) (vs : Array (Array Int)) (rows : Array (Array Nat))
    (O : Observer) : Int :=
  (an[O.i]! + loc N hs[O.i]! vs[O.i]! O.inward[0]!) + (an[O.j]! + loc N hs[O.j]! vs[O.j]! O.inward[1]!) +
    (an[O.k]! + loc N hs[O.k]! vs[O.k]! O.inward[2]!) +
    K * total (fun c => patOf pats (srt rows[O.i]![c]! rows[O.j]![c]! rows[O.k]![c]!)) (List.range C)

/-- Weights of a word; a word without an entry has weight zero everywhere. -/
def look (tab : Std.HashMap Word (Array Int)) (w : Word) : Array Int :=
  (tab.get? w).getD (Array.replicate 57 0)

/-- Every surviving triple scores at most `B`. -/
def certOK (W : Array Word) (lines : Array Tri) (N : Nat) (A K B : Int)
    (tab : Std.HashMap Word (Array Int)) (pats : Std.HashMap (Nat × Nat × Nat) Int)
    (cyc : List (List Nat)) : Bool :=
  let an := W.map (anc A)
  let hs := W.map fun w => heights w lines
  let vs := W.map (look tab)
  let rows := W.map (rowOf cyc)
  (prune W lines (triples W lines).1).1.toList.all fun O =>
    decide (scoreO K N cyc.length pats an hs vs rows O ≤ B)

/-- Ordered pairs of distinct arms. -/
def armPairs (n : Nat) : List (Nat × Nat) :=
  (List.range n).flatMap fun r => ((List.range n).filter (r ≠ ·)).map fun s => (r, s)

def pointCyc : List (List Nat) :=
  (armPairs 5).map fun (r, s) => [0, 7*r+2, 7*r+3, 7*r+4, 1, 7*s+4, 7*s+3, 7*s+2]

def lineCyc : List (List Nat) :=
  ((armPairs 3).map fun (r, s) => [7*r, 7*r+1, 7*r+2, 7*r+3, 7*s+3, 7*s+2, 7*s+1, 7*s]) ++
  ((armPairs 3).map fun (r, s) => [7*r+3, 7*r+2, 7*r+1, 7*r, 7*s, 7*s+1, 7*s+2, 7*s+3])

set_option compiler.extract_closed false in
/-- A function of `Unit`, so that loading this module does not run it. -/
def pointOK (_ : Unit) : Bool :=
  certOK pointWords (fan 5) 57 600000000 600 3288 (weightTable true).1 patterns pointCyc

set_option compiler.extract_closed false in
def lineOK (_ : Unit) : Bool :=
  certOK lineWords #[] 21 0 (-1000) 3720 (weightTable false).1 patterns lineCyc

/-! ### The weight does not depend on the order of the three words -/

theorem weightOf_perm (m : Std.HashMap (Nat × Nat × Nat) Int) {l l' : List (List Nat)}
    (p : l.Perm l') (len : l.length = 3) : weightOf m l = weightOf m l' := by
  have sw (a b c : Nat) : srt b a c = srt a b c := by simp only [srt, Prod.mk.injEq]; omega
  have cs (a b c : Nat) : srt a c b = srt a b c := by simp only [srt, Prod.mk.injEq]; omega
  induction p with
  | nil => rfl
  | cons x q _ =>
    rename_i l1 l2 _
    match l1, len with
    | [a, b], _ =>
      have q2 : l2 = [a, b] ∨ l2 = [b, a] := by
        have ln := q.length_eq
        match l2, ln with
        | [c, d], _ =>
          have hc := q.mem_iff.mpr (show c ∈ [c, d] by simp)
          simp only [List.mem_cons, List.not_mem_nil, or_false] at hc
          rcases hc with rfl | rfl
          · have := (List.perm_cons _).mp q
            rw [List.perm_singleton] at this
            left; simp_all
          · have := (List.perm_cons _).mp ((List.Perm.swap a c []).trans q)
            rw [List.perm_singleton] at this
            right; simp_all
      rcases q2 with rfl | rfl
      · rfl
      · simp only [weightOf, cs]
  | swap x y t =>
    match t, len with
    | [c], _ => simp only [weightOf, sw]
  | trans p q ih1 ih2 => rw [ih1 len, ih2 (p.length_eq ▸ len)]

end GO24.Check
#print axioms GO24.Check.weightOf_perm
