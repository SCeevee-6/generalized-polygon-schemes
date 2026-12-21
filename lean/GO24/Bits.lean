import GO24.Check

/-! Bitmask facts for the pruning step: masks, exact cover, dedup, choices. -/
namespace GO24.Check

theorem testBit_pow (a b : Nat) : (2 ^ a).testBit b = decide (a = b) := Nat.testBit_two_pow

/-- A mask built by folding over `0, …, n-1` has exactly the selected bits. -/
theorem foldMask (c : Nat → Bool) (n b : Nat) :
    ((List.range n).foldl (fun acc a => if c a then acc ||| 2 ^ a else acc) 0).testBit b =
      (decide (b < n) && c b) := by
  induction n with
  | zero => simp [Nat.zero_testBit]
  | succ n ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil]
    split
    · rw [Nat.testBit_or, ih, testBit_pow]
      by_cases e : n = b
      · subst e; simp_all
      · by_cases lt : b < n
        · simp [lt, show b < n + 1 by omega, e]
        · simp [lt, e, show ¬ b < n + 1 by omega]
    · rw [ih]
      by_cases e : n = b
      · subst e; simp_all
      · by_cases lt : b < n
        · simp [lt, show b < n + 1 by omega]
        · simp [lt, show ¬ b < n + 1 by omega]

theorem maskOf_bit (e hi hj hk : Array Nat) (a : Nat) :
    (maskOf e hi hj hk).testBit a =
      (decide (a < hi.size) && (decide (dOf hi[a]! hj[a]! hk[a]! < e[a]!) && decide (e[a]! < 8))) := by
  unfold maskOf
  have := foldMask (fun a => decide (dOf hi[a]! hj[a]! hk[a]! < e[a]!) && decide (e[a]! < 8)) hi.size a
  exact this

theorem activeOf_bit (h : Array Nat) (a : Nat) :
    (activeOf h).testBit a = (decide (a < h.size) && (decide (0 < h[a]!) && decide (h[a]! < 8))) := by
  unfold activeOf
  exact foldMask (fun a => decide (0 < h[a]!) && decide (h[a]! < 8)) h.size a

/-! ### Exact cover -/

def unionOf : List Nat → Nat
  | [] => 0
  | s :: l => s ||| unionOf l

theorem unionOf_bit (l : List Nat) (b : Nat) : (unionOf l).testBit b = l.any (·.testBit b) := by
  induction l with
  | nil => simp [unionOf, Nat.zero_testBit]
  | cons s l ih => simp [unionOf, Nat.testBit_or, ih]

def Disjoint (a b : Nat) : Prop := ∀ i, ¬ (a.testBit i = true ∧ b.testBit i = true)

theorem eq_zero_of_bits {x : Nat} (h : ∀ i, x.testBit i = false) : x = 0 :=
  Nat.eq_of_testBit_eq (fun i => by rw [h, Nat.zero_testBit])

theorem log2_bit {rem : Nat} (h : rem ≠ 0) : rem.testBit rem.log2 = true := by
  rw [Nat.testBit_to_div_mod]
  have lo := Nat.log2_self_le h
  have hi := @Nat.lt_log2_self rem
  have pos : 0 < 2 ^ rem.log2 := Nat.two_pow_pos _
  have q1 : 1 ≤ rem / 2 ^ rem.log2 := (Nat.le_div_iff_mul_le pos).mpr (by omega)
  have q2 : rem / 2 ^ rem.log2 < 2 := by
    apply (Nat.div_lt_iff_lt_mul pos).mpr
    rw [Nat.pow_succ] at hi; omega
  simp; omega

/-- Completeness of `cover`: a pairwise disjoint list of available sets whose
union is `rem` is found. -/
theorem cover_complete (sets : List Nat) :
    ∀ (fuel : Nat) (parts : List Nat), (∀ s ∈ parts, s ∈ sets) → parts.length ≤ fuel →
      parts.Pairwise Disjoint → cover sets (unionOf parts) parts.length fuel = true := by
  intro fuel
  induction fuel with
  | zero =>
    intro parts sub len _
    have : parts = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst this; simp [cover, unionOf]
  | succ f ih =>
    intro parts sub len disj
    unfold cover
    by_cases z : unionOf parts = 0
    · rw [if_pos z]
      cases parts with
      | nil => simp
      | cons s l =>
        have s0 : s = 0 := eq_zero_of_bits fun i => by
          have := congrArg (·.testBit i) z
          simp only [unionOf, Nat.testBit_or, Nat.zero_testBit, Bool.or_eq_false_iff] at this
          exact this.1
        simp only [Bool.or_eq_true, beq_iff_eq, List.contains_iff_mem]
        right; exact s0 ▸ sub s (by simp)
    rw [if_neg z]
    have ne : parts.length ≠ 0 := by
      intro e; rw [List.eq_nil_of_length_eq_zero e] at z; exact z rfl
    rw [if_neg ne]
    simp only
    rw [List.any_eq_true]
    obtain ⟨s, sm, sb⟩ : ∃ s ∈ parts, s.testBit (unionOf parts).log2 = true := by
      have := log2_bit z
      rw [unionOf_bit, List.any_eq_true] at this
      exact this
    refine ⟨s, sub s sm, ?_⟩
    have p := List.perm_cons_erase sm
    have restDisj : (s :: parts.erase s).Pairwise Disjoint := disj.perm p (fun h i hi => h i ⟨hi.2, hi.1⟩)
    have sDisj : ∀ {u}, u ∈ parts.erase s → Disjoint s u := fun h => List.rel_of_pairwise_cons restDisj h
    have unionPerm : ∀ i, (unionOf parts).testBit i = (s.testBit i || (unionOf (parts.erase s)).testBit i) := by
      intro i
      rw [unionOf_bit, unionOf_bit]
      apply Bool.eq_iff_iff.mpr
      simp only [List.any_eq_true, Bool.or_eq_true]
      constructor
      · intro ⟨u, um, ub⟩
        have := p.mem_iff.mp um
        simp only [List.mem_cons] at this
        rcases this with rfl | h
        · exact Or.inl ub
        · exact Or.inr ⟨u, h, ub⟩
      · intro h
        rcases h with h | ⟨u, um, ub⟩
        · exact ⟨s, sm, h⟩
        · exact ⟨u, List.mem_of_mem_erase um, ub⟩
    have restBits : unionOf parts ^^^ s = unionOf (parts.erase s) := Nat.eq_of_testBit_eq fun i => by
      rw [Nat.testBit_xor, unionPerm]
      cases hs : s.testBit i <;> cases hu : (unionOf (parts.erase s)).testBit i <;> simp
      rw [unionOf_bit, List.any_eq_true] at hu
      obtain ⟨u, um, ub⟩ := hu
      exact sDisj um i ⟨hs, ub⟩
    simp only [Bool.and_eq_true, bne_iff_ne, ne_eq, beq_iff_eq]
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · intro e
      have := congrArg (·.testBit (unionOf parts).log2) e
      simp only [Nat.testBit_and, sb, testBit_pow, decide_true, Bool.and_self, Nat.zero_testBit] at this
      cases this
    · exact Nat.eq_of_testBit_eq fun i => by
        rw [Nat.testBit_and, unionPerm]; cases s.testBit i <;> simp
    · rw [restBits]
      have l1 := List.length_erase_of_mem sm
      have := ih (parts.erase s) (fun u hu => sub u (List.mem_of_mem_erase hu)) (by omega)
        (List.Pairwise.of_cons restDisj)
      rw [l1] at this
      exact this

/-! ### Dedup keeps membership -/

theorem dedupAdj_mem : ∀ (l : List Nat) (x : Nat), x ∈ dedupAdj l ↔ x ∈ l
  | [], x => by simp [dedupAdj]
  | [a], x => by simp [dedupAdj]
  | a :: b :: l, x => by
    unfold dedupAdj
    have ih := dedupAdj_mem (b :: l) x
    split
    · next h => rw [ih]; simp at h; subst h; simp
    · simp only [List.mem_cons] at ih ⊢; rw [ih]

theorem dedup_mem (l : List Nat) (x : Nat) : x ∈ dedup l ↔ x ∈ l := by
  unfold dedup; rw [dedupAdj_mem]; exact (List.mergeSort_perm l _).mem_iff

/-! ### Choices collect every observer's masks -/

theorem modify_get! (ch : Array (List Nat)) (j i : Nat) (f : List Nat → List Nat) (hi : i < ch.size) :
    (ch.modify j f)[i]! = if j = i then f ch[i]! else ch[i]! := by
  rw [getElem!_pos _ i (by simp; omega), Array.getElem_modify, getElem!_pos _ i hi]

def chStep (ch : Array (List Nat)) (H : Observer) : Array (List Nat) :=
  ((ch.modify H.i (H.inward[0]! :: ·)).modify H.j (H.inward[1]! :: ·)).modify H.k (H.inward[2]! :: ·)

theorem chStep_size (ch : Array (List Nat)) (H : Observer) : (chStep ch H).size = ch.size := by
  simp [chStep]

theorem chStep_mono (ch : Array (List Nat)) (H : Observer) (i x : Nat) (hi : i < ch.size)
    (h : x ∈ ch[i]!) : x ∈ (chStep ch H)[i]! := by
  unfold chStep
  rw [modify_get! _ _ _ _ (by simp; omega), modify_get! _ _ _ _ (by simp; omega),
    modify_get! _ _ _ _ (by omega)]
  repeat' split
  all_goals simp_all

theorem fold_size : ∀ (l : List Observer) (ch : Array (List Nat)), (l.foldl chStep ch).size = ch.size
  | [], _ => rfl
  | H :: l, ch => by rw [List.foldl_cons, fold_size l, chStep_size]

theorem fold_mono : ∀ (l : List Observer) (ch : Array (List Nat)) (i x : Nat), i < ch.size →
    x ∈ ch[i]! → x ∈ (l.foldl chStep ch)[i]!
  | [], _, _, _, _, h => h
  | H :: l, ch, i, x, hi, h => by
    rw [List.foldl_cons]
    exact fold_mono l _ i x (by rw [chStep_size]; exact hi) (chStep_mono ch H i x hi h)

theorem chStep_new (ch : Array (List Nat)) (H : Observer) (hi : H.i < ch.size) (hj : H.j < ch.size)
    (hk : H.k < ch.size) :
    H.inward[0]! ∈ (chStep ch H)[H.i]! ∧ H.inward[1]! ∈ (chStep ch H)[H.j]! ∧
      H.inward[2]! ∈ (chStep ch H)[H.k]! := by
  unfold chStep
  refine ⟨?_, ?_, ?_⟩
  · rw [modify_get! _ _ _ _ (by simp; omega), modify_get! _ _ _ _ (by simp; omega),
      modify_get! _ _ _ _ (by omega)]
    repeat' split
    all_goals simp_all
  · rw [modify_get! _ _ _ _ (by simp; omega), modify_get! _ _ _ _ (by simp; omega)]
    repeat' split
    all_goals simp_all
  · rw [modify_get! _ _ _ _ (by simp; omega)]
    simp

theorem choices_mem (n : Nat) (all : List Observer) (H : Observer) (hH : H ∈ all)
    (hi : H.i < n) (hj : H.j < n) (hk : H.k < n) :
    H.inward[0]! ∈ (choicesOf n all)[H.i]! ∧ H.inward[1]! ∈ (choicesOf n all)[H.j]! ∧
      H.inward[2]! ∈ (choicesOf n all)[H.k]! := by
  show H.inward[0]! ∈ (all.foldl chStep (Array.replicate n []))[H.i]! ∧
    H.inward[1]! ∈ (all.foldl chStep (Array.replicate n []))[H.j]! ∧
    H.inward[2]! ∈ (all.foldl chStep (Array.replicate n []))[H.k]!
  obtain ⟨pre, post, rfl⟩ := List.append_of_mem hH
  rw [List.foldl_append, List.foldl_cons]
  have sz0 : (pre.foldl chStep (Array.replicate n [])).size = n := by rw [fold_size]; simp
  obtain ⟨a, b, c⟩ := chStep_new (pre.foldl chStep (Array.replicate n [])) H
    (by omega) (by omega) (by omega)
  have sz1 := chStep_size (pre.foldl chStep (Array.replicate n [])) H
  exact ⟨fold_mono post _ _ _ (by omega) a, fold_mono post _ _ _ (by omega) b,
    fold_mono post _ _ _ (by omega) c⟩

end GO24.Check
