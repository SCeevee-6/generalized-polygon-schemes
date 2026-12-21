import GO24.Grid
import GO24.Nine
import GO24.NetData

/-! Computable exclusion of direction words. Every update intersects a mask
with a sound mask; soundness is proved in `GO24.NetSound`. -/
namespace GO24.Net
open Geometry
set_option compiler.extract_closed false

abbrev Tri := Nat × Nat × Nat

/-- Bounded loop with a threaded state. -/
@[specialize] def loop {σ : Type} : Nat → (Nat → σ → σ) → σ → σ
  | 0, _, s => s
  | n+1, f, s => loop n f (f n s)

def doms : Array Param := domains.toArray
def full : Nat := 2^39 - 1

/-- Bits `c` with `f c`. -/
def maskBits (n : Nat) (f : Nat → Bool) : Nat :=
  (List.range n).foldl (fun acc c => if f c then acc ||| 2^c else acc) 0

def fin3 (i : Nat) : Fin 3 := ⟨i % 3, Nat.mod_lt _ (by decide)⟩

/-- The twelve labels of three faces: line, then its three points. -/
def lab (k : Nat) : Label := (fin3 (k/4), if k%4 = 0 then none else some (fin3 (k%4 - 1)))

/-- Triangle and four-point tests on unordered subsets of the twelve labels. -/
def compatFast (p q r : Param) : Bool :=
  let T : Array Nat := (Array.range 144).map fun k => matrix p q r (lab (k/12)) (lab (k%12))
  (List.range 12).all fun i => (List.range i).all fun j => (List.range j).all fun k =>
    let x := T[i*12+j]!
    let y := T[j*12+k]!
    let z := T[i*12+k]!
    decide (x ≤ y + z ∧ y ≤ x + z ∧ z ≤ x + y) && (List.range k).all fun l =>
      let u := T[i*12+l]! + y
      let v := T[j*12+l]! + z
      let w := T[k*12+l]! + x
      !(decide (u + v < 16) || decide (v + w < 16) || decide (w + u < 16)) ||
        ((decide (u ≤ v) || decide (u ≤ w)) && (decide (v ≤ u) || decide (v ≤ w)) &&
          (decide (w ≤ u) || decide (w ≤ v)))

/-- `J[p*39+q]` holds every `r` compatible with `p, q`. -/
def joined (_ : Unit) : Array Nat :=
  (Array.range 1521).map fun k =>
    let p := doms[k/39]!
    let q := doms[k%39]!
    maskBits 39 fun r => compatFast p q doms[r]!

/-- `C[(3i+j)*5+d]` holds every pattern with distance `d` in cell `i, j`. -/
def cells (_ : Unit) : Array Nat :=
  (Array.range 45).map fun k => maskBits 39 fun r =>
    cell doms[r]! (fin3 (k/15)) (fin3 (k/5)) / 2 == k%5

structure Net where
  n : Nat
  D : Array Nat
  ls : Array Tri

def Net.at (N : Net) (i j : Nat) : Nat := N.D[i*N.n+j]!
def tget (t : Tri) (i : Nat) : Nat := if i = 0 then t.1 else if i = 1 then t.2.1 else t.2.2

@[inline] def andAt (A : Array Nat) (k m : Nat) : Array Nat := A.set! k (A[k]! &&& m)

/-- Union of `f x` over bits `x` of `m`; stops once `goal` is covered. -/
@[specialize] def orBits (f : Nat → Nat) (goal : Nat) : Nat → Nat → Nat → Nat
  | 0, _, _ => full
  | fuel+1, m, acc =>
    if acc &&& goal = goal then acc else
    if m = 0 then acc else
      let k := m.log2
      orBits f goal fuel (m ^^^ 2^k) (acc ||| f k)

def allow (C : Array Nat) (c dm : Nat) : Nat :=
  (if dm.testBit 0 then C[c*5]! else 0) ||| (if dm.testBit 1 then C[c*5+1]! else 0) |||
  (if dm.testBit 2 then C[c*5+2]! else 0) ||| (if dm.testBit 3 then C[c*5+3]! else 0) |||
  (if dm.testBit 4 then C[c*5+4]! else 0)

def keep (C : Array Nat) (c m : Nat) : Nat :=
  (if m &&& C[c*5]! = 0 then 0 else 1) ||| (if m &&& C[c*5+1]! = 0 then 0 else 2) |||
  (if m &&& C[c*5+2]! = 0 then 0 else 4) ||| (if m &&& C[c*5+3]! = 0 then 0 else 8) |||
  (if m &&& C[c*5+4]! = 0 then 0 else 16)

def passM (C : Array Nat) (n : Nat) (ls : Array Tri) (D M : Array Nat) : Array Nat :=
  let L := ls.size
  loop L (fun a M => let ta := ls[a]!
    loop L (fun b M => let tb := ls[b]!
      loop 3 (fun i M => loop 3 (fun j M =>
        andAt M (a*L+b) (allow C (3*i+j) D[tget ta i * n + tget tb j]!)) M) M) M) M

def passD (C : Array Nat) (n : Nat) (ls : Array Tri) (M D : Array Nat) : Array Nat :=
  let L := ls.size
  loop L (fun a D => let ta := ls[a]!
    loop L (fun b D => let tb := ls[b]!
      let m := M[a*L+b]!
      loop 3 (fun i D => loop 3 (fun j D =>
        andAt D (tget ta i * n + tget tb j) (keep C (3*i+j) m)) D) D) D) D

/-- Support through every middle line. Triples unchanged since `P`, the input of
the previous pass, are skipped. -/
def passT (J : Array Nat) (L : Nat) (P M : Array Nat) : Array Nat :=
  loop L (fun b M => if M.contains 0 then M else loop L (fun a M =>
    let ab := M[a*L+b]!
    let old := ab == P[a*L+b]!
    loop L (fun c M =>
      let ac := M[a*L+c]!
      let bc := M[b*L+c]!
      if old && bc == P[b*L+c]! && ac == P[a*L+c]! then M else
      andAt M (a*L+c) (orBits (fun x => orBits (fun y => J[x*39+y]!) ac 40 bc 0) ac 40 ab 0)) M) M) M

/-- Alternate the three passes; `none` means some mask became empty. -/
def rounds (J C : Array Nat) (n : Nat) (ls : Array Tri) :
    Nat → Array Nat → Array Nat → Array Nat → Option (Array Nat)
  | 0, D, _, _ => some D
  | f+1, D, P, M =>
    let M1 := passM C n ls D M
    if M1.contains 0 then none else
    let D1 := passD C n ls M1 D
    if D1.contains 0 then none else
    let M2 := passT J ls.size P M1
    if M2.contains 0 then none else
    if M2 == M && D1 == D then some D1 else rounds J C n ls f D1 M1 M2

def close (J C : Array Nat) (N : Net) : Option Net :=
  (rounds J C N.n N.ls 60 N.D (Array.replicate (N.ls.size * N.ls.size) 0)
    (Array.replicate (N.ls.size * N.ls.size) full)).map
    fun D => ⟨N.n, D, N.ls⟩

/-- Add a label whose masks against the old labels are `row`. -/
def addLabel (N : Net) (row : Nat → Nat) : Net :=
  ⟨N.n+1, (Array.range ((N.n+1)*(N.n+1))).map fun k =>
    let i := k/(N.n+1)
    let j := k%(N.n+1)
    if i < N.n then (if j < N.n then N.at i j else row i) else (if j < N.n then row j else 1), N.ls⟩

/-- Name the second point of the geodesic from `a` to `b`, if their distance is forced. -/
def mid (N : Net) (a b : Nat) : Net × Nat :=
  if a < N.n ∧ b < N.n ∧ a ≠ b then
    let go (d : Nat) : Net × Nat :=
      match (List.range N.n).find? fun x => N.at a x == 2 && N.at x b == 2^(d-1) with
      | some x => (N, x)
      | none => (addLabel N fun x => if x = a then 2 else if x = b then 2^(d-1) else 31, N.n)
    if N.at a b = 4 then go 2 else if N.at a b = 8 then go 3 else (N, a)
  else (N, a)

/-- Add the full line through two points at forced distance one. -/
def edge (N : Net) (a b : Nat) : Net :=
  if a < N.n ∧ b < N.n ∧ N.at a b = 2 then
    if N.ls.any fun t => (t.1 == a || t.2.1 == a || t.2.2 == a) && (t.1 == b || t.2.1 == b || t.2.2 == b)
    then N
    else let N' := addLabel N fun x => if x = a ∨ x = b then 2 else 31
      ⟨N'.n, N'.D, N'.ls.push (a, b, N.n)⟩
  else N

def path (N : Net) (a b : Nat) : Net :=
  let long := N.at a b == 8
  let r := mid N a b
  let N1 := edge r.1 a r.2
  if long then
    let s := mid N1 r.2 b
    edge (edge s.1 r.2 s.2) s.2 b
  else edge N1 r.2 b

/-- `true` when a contradiction is reached. -/
def refute (J C : Array Nat) : Net → List (List (Nat × Nat)) → Bool
  | N, bs => match close J C N with
    | none => true
    | some N' => match bs with
      | [] => false
      | b :: rest => refute J C (b.foldl (fun N q => path N q.1 q.2) N') rest

/-! ### The seed -/

def offTips (a : Nat) : List Nat := (List.range 9).filter fun z => decide (a/3 ≠ z/3 ∧ a%3 ≠ z%3)
def oth (a i : Nat) : Nat := (offTips a).getD i 0
/-- Position of `b` among the off tips of `a`. -/
def posOf (a b : Nat) : Nat := (offTips a).idxOf b
/-- The mate of the off tip `b` at `a` under the word `w`. -/
def mateW (w : Nat → Nat) (a b : Nat) : Nat := oth a (posOf a b ^^^ (1 + w a))

def pairs : List (Nat × Nat) :=
  (List.range 9).flatMap fun a => ((offTips a).filter (a < ·)).map fun b => (a, b)

/-- Half distance from seed label `i` to tip `z`. -/
def fprof (w : Nat → Nat) (a b z : Nat) : Nat :=
  if z = a then 1 else if z = b then 2 else if z = mateW w a b then 3 else 4

def prof (w : Nat → Nat) (i z : Nat) : Option Nat :=
  if i < 9 then some (Ni.M (18+i) (18+z) / 2)
  else if i < 27 then some (Ni.M (if i%2 = 1 then (i-9)/2 else 9+(i-10)/2) (18+z) / 2)
  else if i < 63 then some (fprof w ((i-27)/4) (oth ((i-27)/4) ((i-27)%4)) z)
  else let q := pairs.getD (i-63) (0,0)
    third (fprof w q.1 q.2 z) (fprof w q.2 q.1 z)

def seedLines (w : Nat → Nat) : Array Tri :=
  ((List.range 9).map (fun x => (x, 9+2*x, 10+2*x)) ++
   ((List.range 9).flatMap fun x => ((List.range 4).filter fun i => i < i ^^^ (1 + w x)).map fun i =>
      (x, 27+4*x+i, 27+4*x+(i ^^^ (1 + w x)))) ++
   (List.range 3).map (fun i => (9+6*i, 11+6*i, 13+6*i)) ++
   (List.range 3).map (fun i => (10+2*i, 16+2*i, 22+2*i)) ++
   (List.range 18).map (fun k => let q := pairs.getD k (0,0)
      (27+4*q.1+posOf q.1 q.2, 27+4*q.2+posOf q.2 q.1, 63+k))).toArray

def excluded (J C : Array Nat) (w : Nat → Nat) (hint : List (List (Nat × Nat))) : Bool :=
  let pr : Array (Option Nat) := (Array.range 729).map fun k => prof w (k/9) (k%9)
  if (List.range 81).any fun i => (List.range 9).any (fun z => pr[i*9+z]! == none) ||
      decide (3 ≤ ((List.range 9).filter fun z => pr[i*9+z]! == some 2).length) then true
  else
    let D := (Array.range 6561).map fun k =>
      let i := k/81
      let j := k%81
      if i = j then 1
      else if j < 9 then 2 ^ (pr[i*9+j]!.getD 0)
      else if i < 9 then 2 ^ (pr[j*9+i]!.getD 0)
      else if (List.range 9).all (fun z => pr[i*9+z]! == pr[j*9+z]!) then 31 else 30
    refute J C ⟨81, D, seedLines w⟩ hint

def digit (k a : Nat) : Nat := k / 3^(8-a) % 3

def parseHints (_ : Unit) : Std.HashMap Nat (List (List (Nat × Nat))) :=
  let nums (s : String) : List Nat := ((s.splitOn " ").filter (· ≠ "")).map (·.toNat?.getD 0)
  let rec prs : List Nat → List (Nat × Nat)
    | a :: b :: r => (a, b) :: prs r
    | _ => []
  (hintText.splitOn "\n").foldl (fun m l => match l.splitOn "/" with
    | w :: bs => m.insert (w.trim.toList.foldl (fun t c => 3*t + (c.toNat - 48)) 0) (bs.map (prs ∘ nums))
    | _ => m) {}

/-- Every direction word is excluded. -/
def allExcluded (_ : Unit) : Bool :=
  let J := joined ()
  let C := cells ()
  let H := parseHints ()
  (List.range 19683).all fun k => excluded J C (digit k) ((H.get? k).getD [])

end GO24.Net
