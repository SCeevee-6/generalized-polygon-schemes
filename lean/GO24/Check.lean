import Std
import GO24.CheckData

/-! Computable port of thin/apartment_direct.cpp, kept line for line so the
two programs can be compared. Words are arrays of point distances (in units
of two incidence steps). `run point` returns a validity flag (every C++
assertion holds) and the largest individual line score. -/
namespace GO24.Check
open Std

abbrev Tri := Nat × Nat × Nat

def parseInt (s : String) : Int :=
  if s.startsWith "-" then -((s.drop 1).toNat! : Int) else (s.toNat! : Int)

def fields (l : String) : List String := (l.splitOn " ").filter (· ≠ "")

def pairsOf : List String → Array (Nat × Int)
  | a :: b :: r => #[(a.toNat!, parseInt b)] ++ pairsOf r
  | _ => #[]

set_option compiler.extract_closed false in
def anchor : Int := parseInt ((weightsText.splitOn "\n").headD "0").trim

def rowsOf (tag : String) : Array (String × Array (Nat × Int)) :=
  ((weightsText.splitOn "\n").filterMap fun l => match fields l with
    | t :: w :: rest => if t == tag then some (w, pairsOf rest) else none
    | _ => none).toArray

def pRows := rowsOf "P"
def lRows := rowsOf "L"
def tRows : Array (Nat × Nat × Nat × Int) :=
  ((weightsText.splitOn "\n").filterMap fun l => match fields l with
    | ["T", a, b, c, v] => some (a.toNat!, b.toNat!, c.toNat!, parseInt v)
    | _ => none).toArray

abbrev Word := Array Nat

def third (x y : Nat) : Option Nat :=
  if x + 1 < y || y + 1 < x then none
  else if x == y then (if x == 0 then none else some (x - 1))
  else some (max x y)

def min3 (a b c : Nat) : Nat := min (min a b) c
def max3 (a b c : Nat) : Nat := max (max a b) c

def fan (n : Nat) : Array Tri := Id.run do
  let mut ls : Array Tri := #[]
  for i in List.range (n) do
    let a := 2 + 7 * i
    ls := ls.push (0, a, a+3) |>.push (a, a+1, a+4) |>.push (a+1, a+2, a+5)
      |>.push (a+2, 1, a+6)
  return ls

def theta : Array Tri := Id.run do
  let mut ls : Array Tri := #[(0, 7, 14), (3, 10, 17)]
  for a in [0, 7, 14] do
    for i in [a, a+1, a+2] do
      ls := ls.push (i, i+1, i+4)
  return ls

/-- Distances to point vertices, doubled, then distances to line vertices. -/
def heights (x : Word) (lines : Array Tri) : Array Nat :=
  x.map (2 * ·) ++ lines.map fun (a, b, c) => 1 + min3 (2 * x[a]!) (2 * x[b]!) (2 * x[c]!)

structure Diagram where
  n : Nat
  lines : Array Tri
  d : Array (Array Nat)
  ok : Bool
deriving DecidableEq

def set2 (d : Array (Array Nat)) (i j v : Nat) : Array (Array Nat) :=
  d.modify i (·.set! j v)

def mkDiagram (n : Nat) (lines : Array Tri) (fs : Nat) : Diagram := Id.run do
  let m := n + lines.size
  let mut d : Array (Array Nat) := Array.replicate m (Array.replicate m 100)
  for i in List.range n do d := set2 d i i 0
  for (a, b, c) in lines.toList do
    for i in [a, b, c] do
      for j in [a, b, c] do
        if i != j then d := set2 d i j 1
  for k in List.range n do
    for i in List.range n do
      for j in List.range n do
        let v := d[i]![k]! + d[k]![j]!
        if v < d[i]![j]! then d := set2 d i j v
  let mut core := Array.replicate n true
  for j in (List.range (lines.size - fs)).map (· + fs) do core := core.set! lines[j]!.2.2 false
  let mut ok := true
  for flag in [true, false] do
    for i in List.range n do
      if core[i]! == flag then
        for j in (List.range (lines.size - fs)).map (· + fs) do
          let (a, b, c) := lines[j]!
          match third d[i]![a]! d[i]![b]! with
          | some r =>
            if r ≤ 4 then
              d := set2 d c i r
              d := set2 d i c r
            else ok := false
          | none => ok := false
  for i in List.range n do
    for j in List.range n do
      d := set2 d i j (2 * d[i]![j]!)
  for i in List.range m do
    for j in (List.range (m - n)).map (· + n) do
      let (a, b, c) := lines[j - n]!
      let v := if i == j then 0 else 1 + min3 d[i]![a]! d[i]![b]! d[i]![c]!
      d := set2 d i j v
      d := set2 d j i v
  return ⟨n, lines, d, ok⟩

def absDiff (a b : Nat) : Nat := if a ≤ b then b - a else a - b

/-- The branch test: in a short closed tour the largest sum is attained twice. -/
def fourOK (a b c : Nat) : Bool :=
  !(min3 (a+b) (b+c) (c+a) < 16) ||
    (let z := max3 a b c
     decide ((if a == z then 1 else 0) + (if b == z then 1 else 0) + (if c == z then 1 else 0) ≥ 2))

def onLine (t : Tri) (i : Nat) : Bool := t.1 == i || t.2.1 == i || t.2.2 == i

/-- At most one line through a point at distance below 8 descends. -/
def incomingOK (D : Diagram) (h : Nat → Nat) : Bool :=
  (List.range D.n).all fun i =>
    decide (((List.range D.lines.size).filter fun j =>
      onLine D.lines[j]! i && decide (h i < 8) && decide (h (D.n + j) < h i)).length ≤ 1)

def pairsOK (D : Diagram) (h : Nat → Nat) : Bool :=
  (List.range (D.n + D.lines.size)).all fun i => (List.range i).all fun j =>
    decide (D.d[i]![j]! ≤ h i + h j) && decide (absDiff (h i) (h j) ≤ D.d[i]![j]!) &&
    (List.range j).all fun k =>
      fourOK (h i + D.d[j]![k]!) (h j + D.d[i]![k]!) (h k + D.d[i]![j]!)

def possibleH (D : Diagram) (h : Nat → Nat) : Bool := incomingOK D h && pairsOK D h

def possible (D : Diagram) (x : Word) : Bool :=
  let hs := heights x D.lines
  possibleH D fun i => hs[i]!

/-- The forced third distances along a sequence of points. -/
def chain : List Nat → Option (List Nat)
  | u :: w :: rest => do
    let r ← third u w
    let rs ← chain (w :: rest)
    pure (r :: rs)
  | _ => some []

/-- All fillings of one arm, including its spare points. -/
def armsL (a b : Nat) (point : Bool) : List Word :=
  (List.range 5).flatMap fun i => (List.range 5).flatMap fun j =>
    (List.range (if point then 5 else 1)).filterMap fun k =>
      let v : List Nat := if point then [a, i, j, k, b] else [a, i, j, b]
      let x0 : List Nat := if point then [i, j, k] else v
      (chain v).map fun ts => (x0 ++ ts).toArray

def arms (a b : Nat) (point : Bool) : Array Word := (armsL a b point).toArray

def ofDigits (s : String) : Word := (s.toList.map fun c => c.toNat - '0'.toNat).toArray

def armWordOf (arm : Array Word) (ends : Word) (choice : List Nat) : Word :=
  choice.foldl (fun w i => w ++ arm[i]!) ends

/-- Depth-first choice of five arms, as `visit` in the C++ source. -/
def visit (arm : Array Word) (ok : Array (Array Bool)) (a b : Nat) (ends : Word) :
    Nat → List Nat → Nat → Nat → List Word
  | 0, choice, left, right =>
    if (0 < a && a < 4 && left != 1) || (0 < b && b < 4 && right != 1) then []
    else [armWordOf arm ends choice]
  | fuel+1, choice, left, right => (List.range arm.size).flatMap fun i =>
    if choice.all (fun j => ok[j]![i]!) then
      visit arm ok a b ends fuel (choice ++ [i])
        (left + (if arm[i]![0]! ≤ a then 1 else 0)) (right + (if arm[i]![2]! ≤ b then 1 else 0))
    else []

def okTable (cyc : Diagram) (ends : Word) (arm : Array Word) : Array (Array Bool) :=
  (Array.range arm.size).map fun i => (Array.range arm.size).map fun j =>
    possible cyc (ends ++ arm[i]! ++ arm[j]!)

def pointWordsAt (cyc : Diagram) (a b : Nat) : List Word :=
  let arm := arms a b true
  visit arm (okTable cyc #[a, b] arm) a b #[a, b] 5 [] 0 0

def pointWords : Array Word :=
  let cyc := mkDiagram 16 (fan 2) 0
  ((List.range 5).flatMap fun a => (List.range 5).flatMap fun b => pointWordsAt cyc a b).toArray

/-- Distances to the three points of a line: one value `a`, two `a+1`. -/
def lineEnds : List (Array Nat) :=
  (List.range 4).flatMap fun a => (List.range 3).map fun i => (#[a+1, a+1, a+1] : Array Nat).set! i a

/-- The six spare distances that would mark a seventh point. -/
def seventh (x : Word) : Bool := [4, 6, 11, 13, 18, 20].all fun t => x[t]! == 3

def lineWordsAt (D : Diagram) (A B : Array Nat) : List Word :=
  (armsL A[0]! B[0]! false).flatMap fun u => (armsL A[1]! B[1]! false).flatMap fun v =>
    (armsL A[2]! B[2]! false).filterMap fun w =>
      let x := u ++ v ++ w
      if !seventh x && possible D x then some x else none

def lineWords : Array Word :=
  let D := mkDiagram 21 theta 2
  (lineEnds.flatMap fun A => lineEnds.flatMap fun B => lineWordsAt D A B).toArray

structure Observer where
  i : Nat
  j : Nat
  k : Nat
  inward : Array Nat

/-- Word index of each word (the last occurrence). -/
def indexMap (words : Array Word) : HashMap Word Nat :=
  (List.range words.size).foldl (fun m i => m.insert words[i]! i) {}

/-- The third word of a line, letter by letter. -/
def completeL : List Nat → List Nat → Option (List Nat)
  | [], [] => some []
  | a :: as', b :: bs => do
    let c ← third a b
    let cs ← completeL as' bs
    pure (c :: cs)
  | _, _ => none

/-- Distance from the target line, given the distances from its three points. -/
def dOf (x y w : Nat) : Nat := if x == 1 && y == 1 && w == 1 then 0 else min3 x y w + 1

def needOf (d : Nat) : Nat := if d == 0 then 0 else if d == 8 then 3 else 1

def obsGood (x y w : Nat) : Bool :=
  let d := dOf x y w
  decide (d ≤ 8) &&
    ((if x < d then 1 else 0) + (if y < d then 1 else 0) + (if w < d then 1 else 0) == needOf d)

/-- Targets where one point is farther than the line and below distance 8. -/
def maskOf (e hi hj hk : Array Nat) : Nat :=
  (List.range hi.size).foldl (fun acc a =>
    if dOf hi[a]! hj[a]! hk[a]! < e[a]! && e[a]! < 8 then acc ||| 2 ^ a else acc) 0

def observe (h : Array (Array Nat)) (i j k : Nat) : Option Observer :=
  let hi := h[i]!
  let hj := h[j]!
  let hk := h[k]!
  if (List.range hi.size).all (fun a => obsGood hi[a]! hj[a]! hk[a]!) then
    some ⟨i, j, k, #[maskOf hi hi hj hk, maskOf hj hi hj hk, maskOf hk hi hj hk]⟩
  else none

def triplesL (words : Array Word) (lines : Array Tri) : List Observer :=
  let idx := indexMap words
  let h := words.map fun w => heights w lines
  let wl := words.map Array.toList
  (List.range words.size).flatMap fun i => (List.range (words.size - i)).filterMap fun t =>
    let j := i + t
    match completeL wl[i]! wl[j]! with
    | none => none
    | some z => match idx.get? z.toArray with
      | none => none
      | some k => if j ≤ k then observe h i j k else none

def triples (words : Array Word) (lines : Array Tri) : Array Observer × Bool :=
  ((triplesL words lines).toArray, (indexMap words).size == words.size)

/-- Exact cover of `rem` by at most `slots` of the given sets. -/
def cover (sets : List Nat) : Nat → Nat → Nat → Bool
  | rem, slots, fuel =>
    if rem = 0 then slots == 0 || sets.contains 0
    else if slots = 0 then false
    else match fuel with
      | 0 => false
      | fuel+1 =>
        let bit := 2 ^ rem.log2
        sets.any fun s => (s &&& bit != 0) && (s &&& rem == s) &&
          cover sets (rem ^^^ s) (slots - 1) fuel

def dedupAdj : List Nat → List Nat
  | a :: b :: l => if a == b then dedupAdj (b :: l) else a :: dedupAdj (b :: l)
  | l => l

def dedup (l : List Nat) : List Nat := dedupAdj (l.mergeSort (· ≤ ·))

def activeOf (h : Array Nat) : Nat :=
  (List.range h.size).foldl (fun s a => if 0 < h[a]! && h[a]! < 8 then s ||| 2 ^ a else s) 0

def choicesOf (n : Nat) (all : List Observer) : Array (List Nat) :=
  all.foldl (fun ch H =>
    ((ch.modify H.i (H.inward[0]! :: ·)).modify H.j (H.inward[1]! :: ·)).modify H.k (H.inward[2]! :: ·))
    (Array.replicate n [])

def badOf (active : Array Nat) (ch : Array (List Nat)) (i : Nat) : Bool :=
  !cover (dedup ch[i]!) active[i]! 5 6

def pruneStep (active : Array Nat) (n : Nat) (all : List Observer) : List Observer :=
  let ch := choicesOf n all
  let bad := (Array.range n).map (badOf active ch)
  all.filter fun H => !(bad[H.i]! || bad[H.j]! || bad[H.k]!)

def pruneL (active : Array Nat) (n : Nat) : Nat → List Observer → List Observer
  | 0, all => all
  | f+1, all =>
    let kept := pruneStep active n all
    if kept.length == all.length then all else pruneL active n f kept

/-- Iterated pruning; returns survivors and whether a fixed point was reached. -/
def prune (words : Array Word) (lines : Array Tri) (all : Array Observer) :
    Array Observer × Nat × Bool :=
  let n := words.size
  let active := words.map fun w => activeOf (heights w lines)
  let res := pruneL active n 200 all.toList
  let ch := choicesOf n res
  let fixed := (pruneStep active n res).length == res.length
  (res.toArray, n - ((List.range n).filter (badOf active ch)).length, fixed)

def perms : Nat → List (List Nat)
  | 0 => [[]]
  | n+1 => (perms n).flatMap fun p =>
      (List.range (n+1)).map fun i => p.take i ++ [n] ++ p.drop i

/-- Expand the compact weight rows over arm permutations (and flips for lines). -/
def weightTable (point : Bool) : HashMap Word (Array Int) × Bool := Id.run do
  let rows := if point then pRows else lRows
  let size := if point then 37 else 21
  let narm := if point then 5 else 3
  let off := if point then 2 else 0
  let mut tab : HashMap Word (Array Int) := {}
  let mut ok := true
  for (s, pairs) in rows do
    let word := ofDigits s
    if word.size != size then ok := false
    let mut w : Array Int := Array.replicate 57 (0 : Int)
    for (a, v) in pairs do
      if a < (if point then 57 else 21) then w := w.set! a v else ok := false
    for pi in perms narm do
      for flip in (if point then [0] else [0, 1]) do
        let mut g : Array Nat := Array.range 57
        for i in List.range (narm) do
          for j in List.range (7) do
            let t := if flip == 1 then (if j < 4 then 3 - j else 10 - j) else j
            g := g.set! (off + 7*i + j) (off + 7*pi[i]! + t)
          if point then
            for j in List.range (4) do g := g.set! (37 + 4*i + j) (37 + 4*pi[i]! + j)
        let name : Word := (Array.range word.size).map fun j => word[g[j]!]!
        let old := (tab.get? name).getD (Array.replicate 57 (0 : Int))
        let new := (Array.range 57).map fun j =>
          old[j]! + (if point then (1 : Int) else 10) * w[g[j]!]!
        tab := tab.insert name new
  return (tab, ok)

def patterns : HashMap (Nat × Nat × Nat) Int :=
  tRows.foldl (fun m (a, b, c, v) => m.insert (a, b, c) v) {}

def cycles (point : Bool) : Array (Array Nat) := Id.run do
  let n := if point then 5 else 3
  let mut r : Array (Array Nat) := #[]
  for i in List.range (n) do
    for j in List.range (n) do
      if i != j then
        let a := 7*i
        let b := 7*j
        if point then r := r.push #[0, a+2, a+3, a+4, 1, b+4, b+3, b+2]
        else
          r := r.push #[a, a+1, a+2, a+3, b+3, b+2, b+1, b]
          r := r.push #[a+3, a+2, a+1, a, b, b+1, b+2, b+3]
  return r

def sort3 (a b c : Nat) : Nat × Nat × Nat :=
  let l := #[a, b, c].qsort (· < ·)
  (l[0]!, l[1]!, l[2]!)

structure Report where
  words : Nat
  rawTriples : Nat
  supported : Nat
  surviving : Nat
  largest : Int
  valid : Bool
deriving Repr

def run (point : Bool) : Report := Id.run do
  let words := if point then pointWords else lineWords
  let lines := if point then fan 5 else theta
  let tl : Array Tri := if point then lines else #[]
  let (raw, unique) := triples words tl
  let (all, supported, fixed) := prune words tl raw
  let (tab, wok) := weightTable point
  let marked := cycles point
  let mut valid := unique && fixed && wok && (anchor == 5000000) &&
    (mkDiagram 16 (fan 2) 0).ok && (mkDiagram 21 theta 2).ok
  let mut base : Array Int := #[]
  let mut beta : Array (Array Int) := #[]
  let mut row : Array (Array Nat) := #[]
  for x in words do
    let h := heights x tl
    let v := (tab.get? x).getD (Array.replicate 57 (0 : Int))
    let mut c : Int := if point && x[0]! == 0 then 120 * anchor else 0
    for j in List.range (57) do
      if v[j]! != 0 then
        if !(j < h.size && 0 < h[j]! && h[j]! < 8) then valid := false
        c := c - v[j]!
    base := base.push c
    beta := beta.push v
    row := row.push (marked.map fun cyc => cyc.foldl (fun t k => 10*t + x[k]!) 0)
  let mut largest : Option Int := none
  for H in all do
    let ids := #[H.i, H.j, H.k]
    let mut score : Int := 0
    for r in List.range (3) do
      let i := ids[r]!
      score := score + base[i]!
      for a in List.range (57) do
        if H.inward[r]!.testBit a then
          score := score + 5 * beta[i]![a]!
    for t in List.range (marked.size) do
      let key := sort3 row[H.i]![t]! row[H.j]![t]! row[H.k]![t]!
      match patterns.get? key with
      | some p => score := score + (if point then 600 else -1000) * p
      | none => pure ()
    largest := some (match largest with | some l => max l score | none => score)
  match largest with
  | some l => return ⟨words.size, raw.size, supported, all.size, l, valid⟩
  | none => return ⟨words.size, raw.size, supported, all.size, 0, false⟩

end GO24.Check
