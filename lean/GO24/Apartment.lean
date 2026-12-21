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

end GO24.Geometry
