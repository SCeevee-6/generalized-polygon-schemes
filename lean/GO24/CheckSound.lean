import GO24.Check
import GO24.Metric

/-! Bridges from the computable checker in GO24.Check to the geometry. -/
namespace GO24.Check

/-- The checker's projection rule is the one proved in `Geometry.triple`. -/
theorem third_eq (x y : Nat) : third x y = Geometry.third x y := by
  unfold third Geometry.third
  repeat' split
  all_goals first
    | rfl
    | (simp_all [Nat.max_def]; done)
    | (simp_all [Nat.max_def]; omega)
    | (exfalso; simp_all; omega)
    | (simp only [Option.some.injEq, Nat.max_def]; split <;> omega)

/-- The branch test inside `possible` is `Geometry.Tree` on three sums. -/
theorem treeTest (a b c : Nat) :
    (let z := max3 a b c
     (if a == z then 1 else 0) + (if b == z then 1 else 0) + (if c == z then 1 else 0) ≥ 2)
      ↔ Geometry.Tree a b c := by
  simp only [max3, Geometry.Tree]
  simp only [Nat.max_def, beq_iff_eq]
  repeat' split
  all_goals omega

theorem fourOK_of_tree {a b c : Nat} (t : Geometry.Tree a b c) : fourOK a b c = true := by
  unfold fourOK
  have := (treeTest a b c).mpr t
  simp only [Bool.or_eq_true, decide_eq_true_eq] at *
  exact Or.inr this

theorem length_le_one {l : List Nat} (nd : l.Nodup) (same : ∀ a ∈ l, ∀ b ∈ l, a = b) :
    l.length ≤ 1 := by
  match l, nd, same with
  | [], _, _ => simp
  | [_], _, _ => simp
  | a :: b :: _, nd, same =>
    have e := same a (by simp) b (by simp)
    subst e
    simp at nd

section
variable {V : Type} (G : Geometry V)

/-- Completeness of `possibleH`: real distances from an observer to a realized
diagram pass every test. `f` sends diagram vertices to geometry vertices. -/
theorem possibleH_complete (D : Diagram) (f : Nat → V) (z : V) (h : Nat → Nat)
    (hd : ∀ i j, i < D.n + D.lines.size → j < D.n + D.lines.size →
      G.d (f i) (f j) = D.d[i]![j]!)
    (hh : ∀ i, i < D.n + D.lines.size → h i = G.d (f i) z)
    (inc : ∀ i j, i < D.n → j < D.lines.size → onLine D.lines[j]! i = true →
      f (D.n + j) ∈ G.near (f i))
    (inj : ∀ j j', j < D.lines.size → j' < D.lines.size →
      f (D.n + j) = f (D.n + j') → j = j') :
    possibleH D h = true := by
  unfold possibleH
  simp only [Bool.and_eq_true]
  constructor
  · unfold incomingOK
    simp only [List.all_eq_true, List.mem_range, decide_eq_true_eq]
    intro i hi
    apply length_le_one (List.nodup_range.filter _)
    intro a ha b hb
    simp only [List.mem_filter, List.mem_range, Bool.and_eq_true, decide_eq_true_eq] at ha hb
    obtain ⟨ia, ⟨ol, lt8⟩, da⟩ := ha
    obtain ⟨ib, ⟨ol', _⟩, db⟩ := hb
    have ea := inc i a hi ia ol
    have eb := inc i b hi ib ol'
    rw [hh i (by omega)] at lt8 da db
    rw [hh _ (by omega)] at da
    rw [hh _ (by omega)] at db
    have sa := G.step (f i) _ z ea
    have sb := G.step (f i) _ z eb
    have u := G.uniqueDown lt8 ea eb (by omega) (by omega)
    exact inj a b ia ib u
  · unfold pairsOK
    simp only [List.all_eq_true, List.mem_range, Bool.and_eq_true, decide_eq_true_eq]
    intro i hi j hj
    have hij := hd i j hi (by omega)
    have t1 := G.triangle (f i) z (f j)
    have t2 := G.triangle (f i) (f j) z
    have t3 := G.triangle (f j) (f i) z
    have s1 := G.symDist z (f j)
    have s2 := G.symDist (f j) (f i)
    rw [hh i hi, hh j (by omega), ← hij]
    refine ⟨⟨by omega, by unfold absDiff; split <;> omega⟩, ?_⟩
    intro k hk
    rw [hh k (by omega), ← hd j k (by omega) (by omega), ← hd i k hi (by omega)]
    unfold fourOK
    simp only [Bool.or_eq_true, Bool.not_eq_true', decide_eq_false_iff_not,
      decide_eq_true_eq]
    by_cases small : min3 (G.d (f i) z + G.d (f j) (f k) + (G.d (f j) z + G.d (f i) (f k)))
        (G.d (f j) z + G.d (f i) (f k) + (G.d (f k) z + G.d (f i) (f j)))
        (G.d (f k) z + G.d (f i) (f j) + (G.d (f i) z + G.d (f j) (f k))) < 16
    · right
      have tr := G.four z (f i) (f j) (f k) (by
        simp only [min3, Nat.min_def] at small
        dsimp only
        repeat' split at small
        all_goals omega)
      exact (treeTest _ _ _).mpr tr
    · exact Or.inl small

/-- The word an observer `z` reads on the first `n` diagram vertices. -/
def realWord (f : Nat → V) (z : V) (n : Nat) : Word :=
  (Array.range n).map fun i => G.d (f i) z / 2

theorem lineHeight {L a b c z : V} (line : G.point L = false) (pz : G.point z = true)
    (ord : (G.near L).Perm [a, b, c]) :
    1 + min3 (G.d a z) (G.d b z) (G.d c z) = G.d L z := by
  have odd := G.parity L z
  simp [line, pz] at odd
  have dia := G.diameter L z
  have pr := G.projection (t := z) line (by omega) (by omega)
  have q := (ord.symm.map (fun y => (G.d y z : Int))).trans pr
  simp only [List.map_cons, List.map_nil] at q
  have ea := q.mem_iff.mp (show (G.d a z : Int) ∈ [(G.d a z : Int), (G.d b z : Int), (G.d c z : Int)] by simp)
  have eb := q.mem_iff.mp (show (G.d b z : Int) ∈ [(G.d a z : Int), (G.d b z : Int), (G.d c z : Int)] by simp)
  have ec := q.mem_iff.mp (show (G.d c z : Int) ∈ [(G.d a z : Int), (G.d b z : Int), (G.d c z : Int)] by simp)
  have sum := permTotal (fun (n : Int) => n) q
  simp only [List.mem_cons, List.not_mem_nil, or_false, total] at ea eb ec sum
  unfold min3
  simp only [Nat.min_def]
  repeat' split
  all_goals omega

/-- Heights computed by the checker from a real word are the real distances. -/
theorem heights_real (lines : Array Tri) (n : Nat) (f : Nat → V) (z : V)
    (pz : G.point z = true) (pts : ∀ i, i < n → G.point (f i) = true)
    (ln : ∀ j, j < lines.size → G.point (f (n + j)) = false ∧
      lines[j]!.1 < n ∧ lines[j]!.2.1 < n ∧ lines[j]!.2.2 < n ∧
      (G.near (f (n + j))).Perm [f lines[j]!.1, f lines[j]!.2.1, f lines[j]!.2.2]) :
    ∀ i, i < n + lines.size → (heights (realWord G f z n) lines)[i]! = G.d (f i) z := by
  have word : ∀ i, i < n → 2 * (realWord G f z n)[i]! = G.d (f i) z := by
    intro i hi
    have ev := (G.parity (f i) z).mpr (by rw [pts i hi, pz])
    rw [getElem!_pos (realWord G f z n) i (by simp [realWord]; omega)]
    simp [realWord]
    omega
  intro i hi
  have sz : (realWord G f z n).size = n := by simp [realWord]
  unfold heights
  by_cases small : i < n
  · rw [getElem!_pos _ i (by simp; omega), Array.getElem_append_left (by simp; omega)]
    simp only [Array.getElem_map]
    rw [← getElem!_pos (realWord G f z n) i (by omega)]
    exact word i small
  · obtain ⟨j, rfl⟩ : ∃ j, i = n + j := ⟨i - n, by omega⟩
    have hj : j < lines.size := by omega
    obtain ⟨line, ha, hb, hc, ord⟩ := ln j hj
    rw [getElem!_pos _ (n + j) (by simp; omega), Array.getElem_append_right (by simp; omega)]
    simp only [Array.getElem_map, Array.size_map, sz, Nat.add_sub_cancel_left]
    rw [← getElem!_pos lines j hj]
    rw [word _ ha, word _ hb, word _ hc]
    exact lineHeight G line pz ord

end

end GO24.Check
#print axioms GO24.Check.possibleH_complete
#print axioms GO24.Check.heights_real
#print axioms GO24.Check.third_eq
#print axioms GO24.Check.treeTest
