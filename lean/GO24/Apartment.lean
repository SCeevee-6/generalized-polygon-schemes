import GO24.CheckSound
import GO24.Marking

/-! A ring realizes the checker's two-arm apartment diagram. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V} {b : Bool}

/-- Ring vertices indexed by natural numbers modulo 16. -/
def ringV (r : G.Ring b) (i : Nat) : V := r.atV ⟨i % 16, Nat.mod_lt _ (by decide)⟩

theorem ringFin (i : Nat) (k : Nat) :
    (⟨i % 16, Nat.mod_lt _ (by decide)⟩ : Fin 16) + ⟨k % 16, Nat.mod_lt _ (by decide)⟩ =
      ⟨(i + k) % 16, Nat.mod_lt _ (by decide)⟩ := by
  apply Fin.ext
  simp [Fin.val_add]

theorem ringEdge (r : G.Ring b) (i : Nat) : ringV r (i+1) ∈ G.near (ringV r i) := by
  have e := r.edge ⟨i % 16, Nat.mod_lt _ (by decide)⟩
  have h := ringFin i 1
  rw [show (1 : Fin 16) = ⟨1 % 16, by decide⟩ from rfl, h] at e
  exact e

theorem ringNb (r : G.Ring b) (i : Nat) : ringV r i ≠ ringV r (i+2) := by
  have e := r.nb ⟨i % 16, Nat.mod_lt _ (by decide)⟩
  have h := ringFin i 2
  rw [show (2 : Fin 16) = ⟨2 % 16, by decide⟩ from rfl, h] at e
  exact e

theorem ringAround (r : G.Ring b) (i : Nat) : G.d (ringV r i) (ringV r (i+8)) = 8 := by
  have e := around r ⟨i % 16, Nat.mod_lt _ (by decide)⟩
  have h := ringFin i 8
  rw [show (8 : Fin 16) = ⟨8 % 16, by decide⟩ from rfl, h] at e
  exact e

theorem ringMod (r : G.Ring b) (i : Nat) : ringV r (i + 16) = ringV r i := by
  unfold ringV; congr 2; omega

theorem ringUpper (r : G.Ring b) (i k : Nat) : G.d (ringV r i) (ringV r (i+k)) ≤ k := by
  induction k with
  | zero => simp [(G.zero _ _).mpr rfl]
  | succ k ih =>
    have t := G.triangle (ringV r i) (ringV r (i+k)) (ringV r (i+k+1))
    have f := G.firstDist (ringEdge r (i+k))
    have s := G.symDist (ringV r (i+k)) (ringV r (i+k+1))
    rw [show i + (k+1) = i+k+1 by omega]
    omega

theorem ringDist (r : G.Ring b) (i k : Nat) (hk : k ≤ 8) :
    G.d (ringV r i) (ringV r (i+k)) = k := by
  have a := ringAround r i
  have u := ringUpper r i k
  have v := ringUpper r (i+k) (8-k)
  have t := G.triangle (ringV r i) (ringV r (i+k)) (ringV r (i+8))
  rw [show i + k + (8-k) = i+8 by omega] at v
  omega

def cycd (i j : Nat) : Nat :=
  let e := if i ≤ j then j - i else i - j
  if e ≤ 8 then e else 16 - e

theorem ringCyc (r : G.Ring b) (i j : Nat) (hi : i < 16) (hj : j < 16) :
    G.d (ringV r i) (ringV r j) = cycd i j := by
  unfold cycd
  by_cases ij : i ≤ j
  · simp only [ij, if_true]
    by_cases s : j - i ≤ 8
    · simp only [s, if_true]
      have := ringDist r i (j-i) s
      rwa [show i + (j-i) = j by omega] at this
    · simp only [s, if_false]
      have := ringDist r j (16-(j-i)) (by omega)
      rw [show j + (16-(j-i)) = i + 16 by omega, ringMod] at this
      rw [G.symDist]; exact this
  · simp only [ij, if_false]
    by_cases s : i - j ≤ 8
    · simp only [s, if_true]
      have := ringDist r j (i-j) s
      rw [show j + (i-j) = i by omega] at this
      rw [G.symDist]; exact this
    · simp only [s, if_false]
      have := ringDist r i (16-(i-j)) (by omega)
      rwa [show i + (16-(i-j)) = j + 16 by omega, ringMod] at this

/-- Distance from a line is one more than the least distance from its points. -/
theorem lineMin {L a b c y : V} (ord : (G.near L).Perm [a, b, c]) (ne : L ≠ y) :
    G.d L y = 1 + Check.min3 (G.d a y) (G.d b y) (G.d c y) := by
  have pos : 0 < G.d L y := Nat.pos_of_ne_zero (fun h => ne ((G.zero L y).mp h))
  obtain ⟨w, ew, dw⟩ := G.down L y pos
  have ea := G.step L a y (ord.mem_iff.mpr (by simp))
  have eb := G.step L b y (ord.mem_iff.mpr (by simp))
  have ec := G.step L c y (ord.mem_iff.mpr (by simp))
  have ww := ord.mem_iff.mp ew
  simp only [List.mem_cons, List.not_mem_nil, or_false] at ww
  unfold Check.min3
  simp only [Nat.min_def]
  rcases ww with rfl|rfl|rfl <;> (repeat' split) <;> omega

/-- The third point of a line through two given neighbours. -/
theorem thirdExists {L p q : V} (hp : p ∈ G.near L) (hq : q ∈ G.near L) (ne : p ≠ q)
    (line : G.point L = false) : ∃ c, (G.near L).Perm [p, q, c] := by
  classical
  have len := G.degree L
  rw [line] at len
  simp only [Bool.false_eq_true, if_false] at len
  have nd := G.distinct L
  have p1 := List.perm_cons_erase hp
  have hq' : q ∈ (G.near L).erase p := (List.mem_erase_of_ne (Ne.symm ne)).mpr hq
  have p2 := List.perm_cons_erase hq'
  match h : ((G.near L).erase p).erase q with
  | [c] => exact ⟨c, p1.trans (List.Perm.cons p (h ▸ p2))⟩
  | [] =>
    have := congrArg List.length h
    simp [List.length_erase_of_mem hq', List.length_erase_of_mem hp, len] at this
  | _ :: _ :: _ =>
    have := congrArg List.length h
    simp [List.length_erase_of_mem hq', List.length_erase_of_mem hp, len] at this


/-! ## The checker's apartment diagram as a literal, and its role tables -/
namespace Ap
open Check

def lit : Diagram := ⟨16, fan 2, #[#[0, 8, 2, 4, 6, 2, 4, 6, 8, 2, 4, 6, 2, 4, 6, 8, 1, 3, 5, 7, 1, 3, 5, 7], #[8, 0, 6, 4, 2, 8, 6, 4, 2, 6, 4, 2, 8, 6, 4, 2, 7, 5, 3, 1, 7, 5, 3, 1], #[2, 6, 0, 2, 4, 2, 2, 4, 6, 4, 6, 8, 4, 6, 8, 8, 1, 1, 3, 5, 3, 5, 7, 7], #[4, 4, 2, 0, 2, 4, 2, 2, 4, 6, 8, 6, 6, 8, 8, 6, 3, 1, 1, 3, 5, 7, 7, 5], #[6, 2, 4, 2, 0, 6, 4, 2, 2, 8, 6, 4, 8, 8, 6, 4, 5, 3, 1, 1, 7, 7, 5, 3], #[2, 8, 2, 4, 6, 0, 4, 6, 8, 4, 6, 8, 4, 6, 8, 6, 1, 3, 5, 7, 3, 5, 7, 7], #[4, 6, 2, 2, 4, 4, 0, 4, 6, 6, 8, 8, 6, 8, 6, 8, 3, 1, 3, 5, 5, 7, 7, 7], #[6, 4, 4, 2, 2, 6, 4, 0, 4, 8, 8, 6, 8, 6, 8, 6, 5, 3, 1, 3, 7, 7, 7, 5], #[8, 2, 6, 4, 2, 8, 6, 4, 0, 8, 6, 4, 6, 8, 6, 4, 7, 5, 3, 1, 7, 7, 5, 3], #[2, 6, 4, 6, 8, 4, 6, 8, 8, 0, 2, 4, 2, 2, 4, 6, 3, 5, 7, 7, 1, 1, 3, 5], #[4, 4, 6, 8, 6, 6, 8, 8, 6, 2, 0, 2, 4, 2, 2, 4, 5, 7, 7, 5, 3, 1, 1, 3], #[6, 2, 8, 6, 4, 8, 8, 6, 4, 4, 2, 0, 6, 4, 2, 2, 7, 7, 5, 3, 5, 3, 1, 1], #[2, 8, 4, 6, 8, 4, 6, 8, 6, 2, 4, 6, 0, 4, 6, 8, 3, 5, 7, 7, 1, 3, 5, 7], #[4, 6, 6, 8, 8, 6, 8, 6, 8, 2, 2, 4, 4, 0, 4, 6, 5, 7, 7, 7, 3, 1, 3, 5], #[6, 4, 8, 8, 6, 8, 6, 8, 6, 4, 2, 2, 6, 4, 0, 4, 7, 7, 7, 5, 5, 3, 1, 3], #[8, 2, 8, 6, 4, 6, 8, 6, 4, 6, 4, 2, 8, 6, 4, 0, 7, 7, 5, 3, 7, 5, 3, 1], #[1, 7, 1, 3, 5, 1, 3, 5, 7, 3, 5, 7, 3, 5, 7, 7, 0, 2, 4, 6, 2, 4, 6, 8], #[3, 5, 1, 1, 3, 3, 1, 3, 5, 5, 7, 7, 5, 7, 7, 7, 2, 0, 2, 4, 4, 6, 8, 6], #[5, 3, 3, 1, 1, 5, 3, 1, 3, 7, 7, 5, 7, 7, 7, 5, 4, 2, 0, 2, 6, 8, 6, 4], #[7, 1, 5, 3, 1, 7, 5, 3, 1, 7, 5, 3, 7, 7, 5, 3, 6, 4, 2, 0, 8, 6, 4, 2], #[1, 7, 3, 5, 7, 3, 5, 7, 7, 1, 3, 5, 1, 3, 5, 7, 2, 4, 6, 8, 0, 2, 4, 6], #[3, 5, 5, 7, 7, 5, 7, 7, 7, 1, 1, 3, 3, 1, 3, 5, 4, 6, 8, 6, 2, 0, 2, 4], #[5, 3, 7, 7, 5, 7, 7, 7, 5, 3, 1, 1, 5, 3, 1, 3, 6, 8, 6, 4, 4, 2, 0, 2], #[7, 1, 7, 5, 3, 7, 7, 5, 3, 5, 3, 1, 7, 5, 3, 1, 8, 6, 4, 2, 6, 4, 2, 0]], true⟩

set_option maxRecDepth 100000 in
theorem cycEq : mkDiagram 16 (fan 2) 0 = lit := by decide +kernel

/-- Ring position of each non-spare diagram vertex. -/
def pos (i : Nat) : Nat :=
  [0, 8, 2, 4, 6, 0, 0, 0, 0, 14, 12, 10, 0, 0, 0, 0, 1, 3, 5, 7, 15, 13, 11, 9].getD i 0

def spare (i : Nat) : Bool := [5, 6, 7, 8, 12, 13, 14, 15].contains i

/-- The line index carrying a spare point. -/
def lineOf (c : Nat) : Nat := [0, 0, 0, 0, 0, 0, 1, 2, 3, 0, 0, 0, 4, 5, 6, 7].getD c 0

def L (i j : Nat) : Nat := lit.d[i]![j]!
def ln (j : Nat) : Tri := (fan 2)[j]!

theorem factCore : ∀ i, i < 24 → ∀ j, j < 24 → spare i = false → spare j = false →
    L i j = cycd (pos i) (pos j) := by decide +kernel

theorem factSym : ∀ i, i < 24 → ∀ j, j < 24 → L i j = L j i := by decide +kernel

theorem factDiag : ∀ i, i < 24 → L i i = 0 := by decide +kernel

theorem factSpare : ∀ c, c < 16 → spare c = true → ∀ y, y < 16 → y ≠ c →
    Geometry.third (L (ln (lineOf c)).1 y / 2) (L (ln (lineOf c)).2.1 y / 2) = some (L c y / 2) ∧
    L c y % 2 = 0 := by decide +kernel

theorem factLine : ∀ j, j < 8 → ∀ c, c < 16 → spare c = true →
    L (16 + j) c = 1 + min3 (L (ln j).1 c) (L (ln j).2.1 c) (L (ln j).2.2 c) := by decide +kernel

theorem factLines : ∀ j, j < 8 →
    (ln j).1 < 16 ∧ (ln j).2.1 < 16 ∧ (ln j).2.2 < 16 ∧
    spare (ln j).1 = false ∧ spare (ln j).2.1 = false ∧ spare (ln j).2.2 = true ∧
    lineOf (ln j).2.2 = j ∧ spare (16 + j) = false ∧
    cycd (pos (ln j).1) (pos (16 + j)) = 1 ∧ cycd (pos (ln j).2.1) (pos (16 + j)) = 1 ∧
    pos (ln j).1 ≠ pos (ln j).2.1 ∧ pos (16 + j) % 2 = 1 := by decide +kernel

theorem factSpareLine : ∀ c, c < 16 → spare c = true → lineOf c < 8 ∧ (ln (lineOf c)).2.2 = c := by
  decide +kernel

theorem factPos : ∀ i, i < 24 → pos i < 16 ∧ (spare i = false → (pos i % 2 = 0 ↔ i < 16)) := by
  decide +kernel

theorem factLineDistinct : ∀ j, j < 8 → ∀ j', j' < 8 → L (16 + j) (16 + j') = 0 → j = j' := by
  decide +kernel

theorem factSpareLt : ∀ i, i < 24 → spare i = true → i < 16 := by decide +kernel

theorem litShape : lit.n = 16 ∧ lit.lines = fan 2 ∧ (fan 2).size = 8 := by decide

end Ap

theorem cycdSym (i j : Nat) : cycd i j = cycd j i := by
  dsimp only [cycd]; repeat' split
  all_goals omega

theorem cycdZero (k : Nat) (hk : k < 16) : cycd 0 k % 2 = k % 2 := by
  dsimp only [cycd]; repeat' split
  all_goals omega

theorem nearOfDist1 {x y : V} (h : G.d x y = 1) : y ∈ G.near x := by
  obtain ⟨w, ew, dw⟩ := G.down x y (by omega)
  have := (G.zero w y).mp (by omega)
  subst this; exact ew

theorem ringModEq (r : G.Ring b) (k : Nat) : ringV r (k % 16) = ringV r k := by
  unfold ringV; congr 2; omega

theorem ringColor (r : G.Ring true) (k : Nat) : G.point (ringV r k) = decide (k % 2 = 0) := by
  have c0 : G.point (ringV r 0) = true := r.color
  have d := ringCyc r 0 (k % 16) (by decide) (Nat.mod_lt _ (by decide))
  rw [ringModEq] at d
  have p := G.parity (ringV r 0) (ringV r k)
  have z := cycdZero (k % 16) (Nat.mod_lt _ (by decide))
  rw [d, c0] at p
  have m : k % 16 % 2 = k % 2 := by omega
  by_cases e : k % 2 = 0
  · simp only [e, decide_true]; exact (p.mp (by omega)).symm
  · simp only [e, decide_false]
    cases h : G.point (ringV r k)
    · rfl
    · exact absurd (p.mpr h.symm) (by omega)

open Ap in
theorem lineNbr (r : G.Ring true) (j : Nat) (hj : j < 8) :
    ringV r (pos (ln j).1) ∈ G.near (ringV r (pos (16 + j))) ∧
    ringV r (pos (ln j).2.1) ∈ G.near (ringV r (pos (16 + j))) ∧
    ringV r (pos (ln j).1) ≠ ringV r (pos (ln j).2.1) ∧
    G.point (ringV r (pos (16 + j))) = false := by
  obtain ⟨_, _, _, _, _, _, _, _, da, db, ne, odd⟩ := factLines j hj
  have pa := (factPos _ (show (ln j).1 < 24 by have := (factLines j hj).1; omega)).1
  have pb := (factPos _ (show (ln j).2.1 < 24 by have := (factLines j hj).2.1; omega)).1
  have pl := (factPos (16 + j) (by omega)).1
  refine ⟨nearOfDist1 ?_, nearOfDist1 ?_, ?_, ?_⟩
  · rw [ringCyc r _ _ pl pa, cycdSym, da]
  · rw [ringCyc r _ _ pl pb, cycdSym, db]
  · intro e
    have := ringCyc r _ _ pa pb
    rw [e, (G.zero _ _).mpr rfl] at this
    dsimp only [cycd] at this
    by_cases h1 : pos (ln j).1 ≤ pos (ln j).2.1 <;> simp only [h1, if_true, if_false] at this <;>
      (by_cases h2 : pos (ln j).2.1 - pos (ln j).1 ≤ 8 <;> by_cases h3 : pos (ln j).1 - pos (ln j).2.1 ≤ 8 <;>
        simp only [h2, h3, if_true, if_false] at this <;> omega)
  · rw [ringColor]; simp [odd]

/-- The spare point of the `j`-th diagram line. -/
noncomputable def sparePt (r : G.Ring true) (j : Nat) : V :=
  if h : j < 8 then
    Classical.choose (thirdExists (lineNbr r j h).1 (lineNbr r j h).2.1
      (lineNbr r j h).2.2.1 (lineNbr r j h).2.2.2)
  else ringV r 0

theorem sparePerm (r : G.Ring true) (j : Nat) (h : j < 8) :
    (G.near (ringV r (Ap.pos (16 + j)))).Perm
      [ringV r (Ap.pos (Ap.ln j).1), ringV r (Ap.pos (Ap.ln j).2.1), sparePt r j] := by
  unfold sparePt; simp only [h, dite_true]
  exact Classical.choose_spec (thirdExists (lineNbr r j h).1 (lineNbr r j h).2.1
    (lineNbr r j h).2.2.1 (lineNbr r j h).2.2.2)

/-- Diagram vertex `i` in the ring's apartment. -/
noncomputable def apV (r : G.Ring true) (i : Nat) : V :=
  if Ap.spare i then sparePt r (Ap.lineOf i) else ringV r (Ap.pos i)

open Ap in
theorem apPerm (r : G.Ring true) (j : Nat) (hj : j < 8) :
    (G.near (apV r (16 + j))).Perm [apV r (ln j).1, apV r (ln j).2.1, apV r (ln j).2.2] := by
  obtain ⟨_, _, _, sa, sb, sc, lc, sl, _⟩ := factLines j hj
  unfold apV
  rw [sa, sb, sc, sl, lc]
  simpa using sparePerm r j hj

open Ap in
theorem apLine (r : G.Ring true) (j : Nat) (hj : j < 8) : G.point (apV r (16 + j)) = false := by
  have sl := (factLines j hj).2.2.2.2.2.2.2.1
  unfold apV; rw [sl]; simpa using (lineNbr r j hj).2.2.2

open Ap in
theorem apPoint (r : G.Ring true) (i : Nat) (hi : i < 16) : G.point (apV r i) = true := by
  by_cases s : spare i = true
  · obtain ⟨lt, c⟩ := factSpareLine i hi s
    have e : apV r i ∈ G.near (apV r (16 + lineOf i)) := by
      have m : apV r i ∈ [apV r (ln (lineOf i)).1, apV r (ln (lineOf i)).2.1,
          apV r (ln (lineOf i)).2.2] := by rw [c]; simp
      exact (apPerm r _ lt).mem_iff.mpr m
    have := G.bipartite _ _ e
    rw [apLine r _ lt] at this
    cases h : G.point (apV r i) <;> simp_all
  · have f := (factPos i (by omega)).2 (by simpa using s)
    unfold apV; simp only [s, if_false, Bool.false_eq_true]
    rw [ringColor]; simp; omega

open Ap in
/-- Distances between the non-spare vertices are ring distances. -/
theorem apCore (r : G.Ring true) (i j : Nat) (hi : i < 24) (hj : j < 24)
    (si : spare i = false) (sj : spare j = false) : G.d (apV r i) (apV r j) = L i j := by
  unfold apV; rw [si, sj]
  simp only [Bool.false_eq_true, if_false]
  rw [ringCyc r _ _ (factPos i hi).1 (factPos j hj).1, factCore i hi j hj si sj]

open Ap in
/-- Spare point against a non-spare point, by the projection rule. -/
theorem apSpareCore (r : G.Ring true) (c y : Nat) (hc : c < 16) (sc : spare c = true)
    (hy : y < 16) (sy : spare y = false) : G.d (apV r c) (apV r y) = L c y := by
  obtain ⟨lt, cc⟩ := factSpareLine c hc sc
  have ord := apPerm r _ lt
  rw [cc] at ord
  have tr := G.triple (apLine r _ lt) ord (apPoint r y hy)
  obtain ⟨ha, hb, _, sa, sb, _⟩ := factLines _ lt
  rw [apCore r _ _ (by omega) (by omega) sa sy, apCore r _ _ (by omega) (by omega) sb sy] at tr
  have ne : y ≠ c := by intro e; subst e; simp_all
  obtain ⟨f, ev⟩ := factSpare c hc sc y hy ne
  rw [f] at tr
  have ev2 := (G.parity (apV r c) (apV r y)).mpr (by rw [apPoint r c hc, apPoint r y hy])
  have := Option.some.inj tr
  omega

open Ap in
/-- Two spare points. -/
theorem apSpareSpare (r : G.Ring true) (c y : Nat) (hc : c < 16) (sc : spare c = true)
    (hy : y < 16) (sy : spare y = true) : G.d (apV r c) (apV r y) = L c y := by
  by_cases ne : y = c
  · subst ne; rw [(G.zero _ _).mpr rfl, factDiag y (by omega)]
  obtain ⟨lt, cc⟩ := factSpareLine c hc sc
  have ord := apPerm r _ lt
  rw [cc] at ord
  have tr := G.triple (apLine r _ lt) ord (apPoint r y hy)
  obtain ⟨ha, hb, _, sa, sb, _⟩ := factLines _ lt
  rw [G.symDist (apV r _) (apV r y), apSpareCore r y _ hy sy ha sa,
    G.symDist (apV r (ln (lineOf c)).2.1) (apV r y), apSpareCore r y _ hy sy hb sb,
    factSym y (by omega) _ (by omega), factSym y (by omega) (ln (lineOf c)).2.1 (by omega)] at tr
  obtain ⟨f, ev⟩ := factSpare c hc sc y hy ne
  rw [f] at tr
  have ev2 := (G.parity (apV r c) (apV r y)).mpr (by rw [apPoint r c hc, apPoint r y hy])
  have := Option.some.inj tr
  omega

open Ap in
theorem apPoints (r : G.Ring true) (i j : Nat) (hi : i < 16) (hj : j < 16) :
    G.d (apV r i) (apV r j) = L i j := by
  cases si : spare i <;> cases sj : spare j
  · exact apCore r i j (by omega) (by omega) si sj
  · rw [G.symDist, apSpareCore r j i hj sj hi si, factSym j (by omega) i (by omega)]
  · exact apSpareCore r i j hi si hj sj
  · exact apSpareSpare r i j hi si hj sj

open Ap in
/-- The full realization: every diagram distance is the geometry distance. -/
theorem apReal (r : G.Ring true) (i j : Nat) (hi : i < 24) (hj : j < 24) :
    G.d (apV r i) (apV r j) = L i j := by
  -- reduce to the case where a spare point meets a line, all others are known
  have spareLine : ∀ c j', c < 16 → spare c = true → j' < 8 →
      G.d (apV r (16 + j')) (apV r c) = L (16 + j') c := by
    intro c j' hc sc hj'
    have ne : apV r (16 + j') ≠ apV r c := by
      intro e; have := apLine r j' hj'; rw [e, apPoint r c hc] at this; simp at this
    obtain ⟨ha, hb, hcc, _⟩ := factLines j' hj'
    rw [lineMin (apPerm r j' hj') ne, apPoints r _ _ ha hc, apPoints r _ _ hb hc,
      apPoints r _ _ hcc hc, factLine j' hj' c hc sc]
  by_cases pi : i < 16 <;> by_cases pj : j < 16
  · exact apPoints r i j pi pj
  · cases sj : spare j
    · cases si : spare i
      · exact apCore r i j hi hj si sj
      · obtain ⟨j', rfl⟩ : ∃ j', j = 16 + j' := ⟨j - 16, by omega⟩
        rw [G.symDist, spareLine i j' pi si (by omega), factSym _ (by omega) i hi]
    · have := factSpareLt j hj sj; omega
  · cases si : spare i
    · cases sj : spare j
      · exact apCore r i j hi hj si sj
      · obtain ⟨i', rfl⟩ : ∃ i', i = 16 + i' := ⟨i - 16, by omega⟩
        exact spareLine j i' pj sj (by omega)
    · have := factSpareLt i hi si; omega
  · have si : spare i = false := by
      cases h : spare i
      · rfl
      · have := factSpareLt i hi h; omega
    have sj : spare j = false := by
      cases h : spare j
      · rfl
      · have := factSpareLt j hj h; omega
    exact apCore r i j hi hj si sj

open Ap in
/-- For any ring and any observer point, the checker's two-arm diagram test passes
on the word the observer reads off the ring's apartment. -/
theorem apPossible (r : G.Ring true) (z : V) (pz : G.point z = true) :
    Check.possible (Check.mkDiagram 16 (Check.fan 2) 0) (Check.realWord G (apV r) z 16) = true := by
  rw [cycEq]
  obtain ⟨hn, hl, hs⟩ := litShape
  unfold Check.possible
  apply Check.possibleH_complete G lit (apV r) z
  · intro i j hi hj
    rw [hn, hl, hs] at hi hj
    exact apReal r i j hi hj
  · intro i hi
    rw [hn, hl, hs] at hi
    apply Check.heights_real G (Check.fan 2) 16 (apV r) z pz (fun i h => apPoint r i h)
    · intro j hj
      rw [hs] at hj
      obtain ⟨ha, hb, hc, _⟩ := factLines j hj
      exact ⟨apLine r j hj, ha, hb, hc, apPerm r j hj⟩
    · rw [hs]; exact hi
  · intro i j hi hj ol
    rw [hn] at hi ⊢
    rw [hl, hs] at hj
    rw [hl] at ol
    have ord := apPerm r j hj
    have m : apV r i ∈ [apV r (ln j).1, apV r (ln j).2.1, apV r (ln j).2.2] := by
      unfold Check.onLine at ol
      simp only [Bool.or_eq_true, beq_iff_eq] at ol
      unfold ln
      rcases ol with (e|e)|e <;> simp [e]
    exact G.undirected _ _ (ord.mem_iff.mpr m)
  · intro j j' hj hj' e
    rw [hn] at e
    rw [hl, hs] at hj hj'
    have d := apReal r (16 + j) (16 + j') (by omega) (by omega)
    rw [e, (G.zero _ _).mpr rfl] at d
    exact factLineDistinct j hj j' hj' d.symm

#print axioms apReal
#print axioms apPossible
end GO24.Geometry
