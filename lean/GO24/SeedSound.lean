import GO24.NetSound

/-! The direction configuration of a real grid is the search's seed for some word,
so excluding every word forces a centred transversal. -/
namespace GO24.Net
open Geometry
variable {V : Type} {G : Geometry V}

theorem mapRangeG {α : Type} [Inhabited α] (n k : Nat) (f : Nat → α) (h : k < n) :
    ((Array.range n).map f)[k]! = f k := by
  rw [getElem!_pos _ k (by simpa using h)]; simp

theorem othFact : ∀ a, a < 9 → ∀ i, i < 4 → oth a i < 9 ∧ off a (oth a i) ∧ posOf a (oth a i) = i := by
  decide +kernel
theorem posFact : ∀ a, a < 9 → ∀ b, b < 9 → off a b → posOf a b < 4 ∧ oth a (posOf a b) = b := by
  decide +kernel
theorem pairFact : ∀ k, k < 18 → (pairs.getD k (0,0)).1 < 9 ∧ (pairs.getD k (0,0)).2 < 9 ∧
    off (pairs.getD k (0,0)).1 (pairs.getD k (0,0)).2 := by decide +kernel
theorem xorFact : ∀ i, i < 4 → ∀ w, w < 3 → i ^^^ (1+w) < 4 := by decide

/-- A fixed-point-free involution of four positions is one of three translations. -/
theorem invol4F : ∀ t0 t1 t2 t3 : Fin 4,
    (t0 ≠ 0 ∧ t1 ≠ 1 ∧ t2 ≠ 2 ∧ t3 ≠ 3) ∧
    ([t0,t1,t2,t3].getD t0.val 0 = 0 ∧ [t0,t1,t2,t3].getD t1.val 0 = 1 ∧ [t0,t1,t2,t3].getD t2.val 0 = 2 ∧
      [t0,t1,t2,t3].getD t3.val 0 = 3) →
    (t0 = 1 ∧ t1 = 0 ∧ t2 = 3 ∧ t3 = 2) ∨ (t0 = 2 ∧ t1 = 3 ∧ t2 = 0 ∧ t3 = 1) ∨
      (t0 = 3 ∧ t1 = 2 ∧ t2 = 1 ∧ t3 = 0) := by decide +kernel

theorem invol4 (t0) (h0 : t0 < 4) (t1) (h1 : t1 < 4) (t2) (h2 : t2 < 4) (t3) (h3 : t3 < 4)
    (n : t0 ≠ 0 ∧ t1 ≠ 1 ∧ t2 ≠ 2 ∧ t3 ≠ 3)
    (v : [t0,t1,t2,t3].getD t0 9 = 0 ∧ [t0,t1,t2,t3].getD t1 9 = 1 ∧ [t0,t1,t2,t3].getD t2 9 = 2 ∧
      [t0,t1,t2,t3].getD t3 9 = 3) :
    ∃ w, w < 3 ∧ t0 = 0 ^^^ (1+w) ∧ t1 = 1 ^^^ (1+w) ∧ t2 = 2 ^^^ (1+w) ∧ t3 = 3 ^^^ (1+w) := by
  have fe (a : Nat) (ha : a < 4) (b : Fin 4) : (⟨a, ha⟩ : Fin 4) = b ↔ a = b.val := Fin.ext_iff
  have look (a) (ha : a < 4) (c : Nat) (hc : c < 4) (e : [t0,t1,t2,t3].getD a 9 = c) :
      [(⟨t0,h0⟩ : Fin 4),⟨t1,h1⟩,⟨t2,h2⟩,⟨t3,h3⟩].getD a 0 = ⟨c, hc⟩ := by
    have : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 := by omega
    rcases this with rfl|rfl|rfl|rfl <;> exact Fin.ext e
  have r := invol4F ⟨t0,h0⟩ ⟨t1,h1⟩ ⟨t2,h2⟩ ⟨t3,h3⟩
    ⟨⟨fun e => n.1 (congrArg Fin.val e), fun e => n.2.1 (congrArg Fin.val e),
      fun e => n.2.2.1 (congrArg Fin.val e), fun e => n.2.2.2 (congrArg Fin.val e)⟩,
     look t0 h0 0 (by omega) v.1, look t1 h1 1 (by omega) v.2.1, look t2 h2 2 (by omega) v.2.2.1,
     look t3 h3 3 (by omega) v.2.2.2⟩
  rcases r with ⟨a,b,c,d⟩|⟨a,b,c,d⟩|⟨a,b,c,d⟩
  · exact ⟨0, by omega, congrArg Fin.val a, congrArg Fin.val b, congrArg Fin.val c, congrArg Fin.val d⟩
  · exact ⟨1, by omega, congrArg Fin.val a, congrArg Fin.val b, congrArg Fin.val c, congrArg Fin.val d⟩
  · exact ⟨2, by omega, congrArg Fin.val a, congrArg Fin.val b, congrArg Fin.val c, congrArg Fin.val d⟩

theorem digitLt (k a : Nat) : digit k a < 3 := Nat.mod_lt _ (by decide)

theorem wordNumber (w : Nat → Nat) (h : ∀ a, a < 9 → w a < 3) :
    ∃ k, k < 19683 ∧ ∀ a, a < 9 → digit k a = w a := by
  have h0 := h 0 (by omega); have h1 := h 1 (by omega); have h2 := h 2 (by omega)
  have h3 := h 3 (by omega); have h4 := h 4 (by omega); have h5 := h 5 (by omega)
  have h6 := h 6 (by omega); have h7 := h 7 (by omega); have h8 := h 8 (by omega)
  refine ⟨6561 * w 0 + 2187 * w 1 + 729 * w 2 + 243 * w 3 + 81 * w 4 + 27 * w 5 + 9 * w 6 + 3 * w 7 + w 8,
    by omega, ?_⟩
  intro a ha
  have : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 ∨ a = 5 ∨ a = 6 ∨ a = 7 ∨ a = 8 := by omega
  rcases this with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> simp only [digit, Nat.reduceSub, Nat.reducePow] <;> omega

section
variable {g : Nat → V} {F H : Nat → Nat → V} {T : Nat → Nat → Nat}

/-- Every configuration has a word. -/
theorem wordExists (S : Dirs G g F H T) :
    ∃ k, k < 19683 ∧ ∀ a, a < 9 → ∀ b, b < 9 → off a b → T a b = mateW (digit k) a b := by
  have each (a : Nat) : ∃ w, a < 9 → w < 3 ∧ ∀ b, b < 9 → off a b → T a b = oth a (posOf a b ^^^ (1+w)) := by
    by_cases ha : a < 9
    · let t (i : Nat) := posOf a (T a (oth a i))
      have tl (i) (hi : i < 4) : t i < 4 ∧ oth a (t i) = T a (oth a i) ∧ t i ≠ i := by
        obtain ⟨h1, h2, h3⟩ := othFact a ha i hi
        obtain ⟨l1, l2, l3⟩ := S.lt a _ ha h1 h2
        obtain ⟨p1, p2⟩ := posFact a ha _ l1 l2
        exact ⟨p1, p2, fun e => l3 (by rw [← p2]; exact congrArg (oth a) e)⟩
      have tt (i) (hi : i < 4) : t (t i) = i := by
        obtain ⟨h1, h2, h3⟩ := othFact a ha i hi
        show posOf a (T a (oth a (t i))) = i
        rw [(tl i hi).2.1, S.inv a _ ha h1 h2]; exact h3
      have look (j) (hj : j < 4) : [t 0, t 1, t 2, t 3].getD j 9 = t j := by
        have : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
        rcases this with rfl|rfl|rfl|rfl <;> rfl
      have inv (i) (hi : i < 4) : [t 0, t 1, t 2, t 3].getD (t i) 9 = i := by
        rw [look _ (tl i hi).1]; exact tt i hi
      obtain ⟨w, hw, e0, e1, e2, e3⟩ := invol4 (t 0) (tl 0 (by omega)).1 (t 1) (tl 1 (by omega)).1
        (t 2) (tl 2 (by omega)).1 (t 3) (tl 3 (by omega)).1
        ⟨(tl 0 (by omega)).2.2, (tl 1 (by omega)).2.2, (tl 2 (by omega)).2.2, (tl 3 (by omega)).2.2⟩
        ⟨inv 0 (by omega), inv 1 (by omega), inv 2 (by omega), inv 3 (by omega)⟩
      refine ⟨w, fun _ => ⟨hw, fun b hb o => ?_⟩⟩
      obtain ⟨p1, p2⟩ := posFact a ha b hb o
      have e : t (posOf a b) = posOf a b ^^^ (1+w) := by
        generalize posOf a b = j at p1
        have : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
        rcases this with rfl|rfl|rfl|rfl <;> assumption
      rw [← e, (tl _ p1).2.1, p2]
    · exact ⟨0, fun h => absurd h ha⟩
  obtain ⟨w, hw⟩ := Classical.axiomOfChoice each
  obtain ⟨k, hk, e⟩ := wordNumber w fun a ha => (hw a ha).1
  refine ⟨k, hk, fun a ha b hb o => ?_⟩
  unfold mateW; rw [e a ha]; exact (hw a ha).2 b hb o

/-- Seed labels as vertices. -/
def ptS (g : Nat → V) (F H : Nat → Nat → V) (i : Nat) : V :=
  if i < 9 then g (18+i)
  else if i < 27 then g (if i%2 = 1 then (i-9)/2 else 9+(i-10)/2)
  else if i < 63 then F ((i-27)/4) (oth ((i-27)/4) ((i-27)%4))
  else H (pairs.getD (i-63) (0,0)).1 (pairs.getD (i-63) (0,0)).2

variable (N : Nine G g) (S : Dirs G g F H T) (w : Nat → Nat) (hw : ∀ a, w a < 3)
  (hT : ∀ a, a < 9 → ∀ b, b < 9 → off a b → T a b = mateW w a b)

include S in
theorem firstPt (a b) (ha : a < 9) (hb : b < 9) (o : off a b) : G.point (F a b) = true := by
  obtain ⟨L, l, pr⟩ := S.side a b ha hb o
  exact pointsOf l (pr.mem_iff.mpr (by simp))

include N S in
theorem seedPt (i : Nat) (hi : i < 81) : G.point (ptS g F H i) = true := by
  unfold ptS
  split
  · exact N.pts _ (by omega)
  split
  · exact N.pts _ (by split <;> omega)
  split
  · obtain ⟨h1, h2, _⟩ := othFact ((i-27)/4) (by omega) ((i-27)%4) (by omega)
    exact firstPt S _ _ (by omega) h1 h2
  · obtain ⟨h1, h2, h3⟩ := pairFact (i-63) (by omega)
    obtain ⟨L, l, pr⟩ := S.mid _ _ h1 h2 h3
    exact pointsOf l (pr.mem_iff.mpr (by simp))

include S hT in
theorem fprof_sound (a b z) (ha : a < 9) (hb : b < 9) (o : off a b) (hz : z < 9) :
    fprof w a b z = G.d (F a b) (g (18+z)) / 2 := by
  rw [S.val a b ha hb o z hz, hT a ha b hb o]
  unfold fprof
  repeat' split
  all_goals rfl

include N S hT in
theorem prof_sound (i z : Nat) (hi : i < 81) (hz : z < 9) :
    prof w i z = some (G.d (ptS g F H i) (g (18+z)) / 2) := by
  unfold prof ptS
  by_cases h1 : i < 9
  · rw [if_pos h1, if_pos h1, N.dist _ _ (by omega) (by omega)]
  rw [if_neg h1, if_neg h1]
  by_cases h2 : i < 27
  · rw [if_pos h2, if_pos h2, N.dist _ _ (by split <;> omega) (by omega)]
  rw [if_neg h2, if_neg h2]
  by_cases h3 : i < 63
  · rw [if_pos h3, if_pos h3]
    obtain ⟨o1, o2, _⟩ := othFact ((i-27)/4) (by omega) ((i-27)%4) (by omega)
    rw [fprof_sound S w hT _ _ _ (by omega) o1 o2 hz]
  · rw [if_neg h3, if_neg h3]
    obtain ⟨h4, h5, h6⟩ := pairFact (i-63) (by omega)
    simp only
    rw [fprof_sound S w hT _ _ _ h4 h5 h6 hz, fprof_sound S w hT _ _ _ h5 h4 (offSym h6) hz]
    obtain ⟨L, l, pr⟩ := S.mid _ _ h4 h5 h6
    exact G.triple l pr (N.pts _ (by omega))

include N S hw hT in
theorem seedLines_sound (t : Tri) (ht : t ∈ (seedLines w).toList) :
    t.1 < 81 ∧ t.2.1 < 81 ∧ t.2.2 < 81 ∧ G.Full (ptS g F H t.1) (ptS g F H t.2.1) (ptS g F H t.2.2) := by
  have vt (x) (h : x < 9) : ptS g F H x = g (18+x) := by unfold ptS; rw [if_pos h]
  have vp (x) (h : x < 9) : ptS g F H (9+2*x) = g x := by
    unfold ptS; rw [if_neg (by omega), if_pos (by omega), if_pos (by omega), show (9+2*x-9)/2 = x by omega]
  have vq (x) (h : x < 9) : ptS g F H (10+2*x) = g (9+x) := by
    unfold ptS; rw [if_neg (by omega), if_pos (by omega), if_neg (by omega), show (10+2*x-10)/2 = x by omega]
  have vF (x i) (h : x < 9) (hi : i < 4) : ptS g F H (27+4*x+i) = F x (oth x i) := by
    unfold ptS; rw [if_neg (by omega), if_neg (by omega), if_pos (by omega),
      show (27+4*x+i-27)/4 = x by omega, show (27+4*x+i-27)%4 = i by omega]
  have vH (k) (h : k < 18) : ptS g F H (63+k) = H (pairs.getD k (0,0)).1 (pairs.getD k (0,0)).2 := by
    unfold ptS; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), show 63+k-63 = k by omega]
  simp only [seedLines, List.mem_append, List.mem_map, List.mem_flatMap, List.mem_range, List.mem_filter,
    decide_eq_true_eq] at ht
  rcases ht with (((⟨x, hx, rfl⟩ | ⟨x, hx, i, ⟨hi, _⟩, rfl⟩) | ⟨i, hi, rfl⟩) | ⟨i, hi, rfl⟩) | ⟨k, hk, rfl⟩
  · refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
    simp only [vt x hx, vp x hx, vq x hx]
    have pr := N.perm (6+x) (by omega)
    rw [show Ni.ln (6+x) = (x, 9+x, 18+x) by
      unfold Ni.ln; rw [if_neg (by omega), if_neg (by omega), show 6+x-6 = x by omega]] at pr
    refine ⟨_, N.line (6+x) (by omega), pr.trans ?_⟩
    exact ((List.Perm.cons _ (List.Perm.swap _ _ [])).trans (List.Perm.swap _ _ _))
  · have xl := xorFact i hi (w x) (hw x)
    refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
    simp only [vt x hx, vF x i hx hi, vF x _ hx xl]
    obtain ⟨o1, o2, o3⟩ := othFact x hx i hi
    have s := S.side x _ hx o1 o2
    rw [hT x hx _ o1 o2] at s
    unfold mateW at s; rw [o3] at s; exact s
  · refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
    simp only [show 9+6*i = 9+2*(3*i) by omega, show 11+6*i = 9+2*(3*i+1) by omega,
      show 13+6*i = 9+2*(3*i+2) by omega]
    rw [vp _ (by omega), vp _ (by omega), vp _ (by omega)]
    have pr := N.perm i (by omega)
    rw [show Ni.ln i = (3*i, 3*i+1, 3*i+2) by unfold Ni.ln; rw [if_pos hi]] at pr
    exact ⟨_, N.line i (by omega), pr⟩
  · refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
    simp only [show 16+2*i = 10+2*(3+i) by omega, show 22+2*i = 10+2*(6+i) by omega]
    rw [vq _ (by omega), vq _ (by omega), vq _ (by omega)]
    have pr := N.perm (3+i) (by omega)
    rw [show Ni.ln (3+i) = (9+i, 9+(3+i), 9+(6+i)) by
      unfold Ni.ln; rw [if_neg (by omega), if_pos (by omega)]; simp only [Prod.mk.injEq]; omega] at pr
    exact ⟨_, N.line (3+i) (by omega), pr⟩
  · obtain ⟨h1, h2, h3⟩ := pairFact k hk
    obtain ⟨p1, p2⟩ := posFact _ h1 _ h2 h3
    obtain ⟨p3, p4⟩ := posFact _ h2 _ h1 (offSym h3)
    refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
    simp only [vF _ _ h1 p1, vF _ _ h2 p3, vH k hk, p2, p4]
    exact S.mid _ _ h1 h2 h3

include N S hw hT in
/-- The word of a real configuration is never excluded. -/
theorem excluded_sound (hint : List (List (Nat × Nat))) :
    excluded (joined ()) (cells ()) w hint = false := by
  have PR (i z) (hi : i < 81) (hz : z < 9) :
      ((Array.range 729).map fun k => prof w (k/9) (k%9))[i*9+z]! =
        some (G.d (ptS g F H i) (g (18+z)) / 2) := by
    rw [mapRangeG _ _ _ (by omega), show (i*9+z)/9 = i by omega, show (i*9+z)%9 = z by omega]
    exact prof_sound N S w hT i z hi hz
  unfold excluded
  simp only
  rw [if_neg]
  · apply refute_sound _ (ptS g F H)
    refine ⟨by simp, seedPt N S, ?_, ?_⟩
    · intro i j hi hj
      change i < 81 at hi
      change j < 81 at hj
      simp only [Net.at]
      rw [mapRange _ _ _ (by omega)]
      simp only [show (i*81+j)/81 = i by omega, show (i*81+j)%81 = j by omega]
      have vt (x) (h : x < 9) : ptS g F H x = g (18+x) := by unfold ptS; rw [if_pos h]
      by_cases e : i = j
      · subst e; rw [if_pos rfl, (G.zero _ _).mpr rfl]; rfl
      rw [if_neg e]
      by_cases h1 : j < 9
      · rw [if_pos h1, PR i j hi h1, vt j h1]; simp
      rw [if_neg h1]
      by_cases h2 : i < 9
      · rw [if_pos h2, PR j i hj h2, vt i h2, G.symDist (ptS g F H j)]; simp
      rw [if_neg h2]
      split
      · exact bit31
      · next h =>
        have ne : ptS g F H i ≠ ptS g F H j := by
          intro eq; apply h
          rw [List.all_eq_true]
          intro z hz
          have hz := List.mem_range.mp hz
          rw [PR i z hi hz, PR j z hj hz, eq]; simp
        have nz : G.d (ptS g F H i) (ptS g F H j) ≠ 0 := fun h => ne ((G.zero _ _).mp h)
        have ev := (G.parity (ptS g F H i) (ptS g F H j)).mpr (by rw [seedPt N S i hi, seedPt N S j hj])
        have dia := G.diameter (ptS g F H i) (ptS g F H j)
        have r1 : 1 ≤ G.d (ptS g F H i) (ptS g F H j) / 2 := by omega
        have r2 : G.d (ptS g F H i) (ptS g F H j) / 2 < 5 := by omega
        revert r1 r2
        generalize G.d (ptS g F H i) (ptS g F H j) / 2 = e
        intro r1 r2
        have : e = 1 ∨ e = 2 ∨ e = 3 ∨ e = 4 := by omega
        rcases this with rfl|rfl|rfl|rfl <;> rfl
    · intro l hl
      apply seedLines_sound N S w hw hT
      change l < (seedLines w).size at hl
      show (seedLines w)[l]! ∈ _
      rw [getElem!_pos _ l hl]; exact Array.getElem_mem_toList hl
  · intro bad
    rw [List.any_eq_true] at bad
    obtain ⟨i, hi, bad⟩ := bad
    have hi := List.mem_range.mp hi
    rw [Bool.or_eq_true] at bad
    rcases bad with bad | bad
    · obtain ⟨z, hz, e⟩ := List.any_eq_true.mp bad
      rw [PR i z hi (List.mem_range.mp hz)] at e
      simp at e
    · have bad := of_decide_eq_true bad
      have nd : ((List.range 9).filter fun z =>
        ((Array.range 729).map fun k => prof w (k/9) (k%9))[i*9+z]! == some 2).Nodup := List.nodup_range.filter _
      have mem : ∀ z ∈ ((List.range 9).filter fun z =>
          ((Array.range 729).map fun k => prof w (k/9) (k%9))[i*9+z]! == some 2),
          z < 9 ∧ G.d (ptS g F H i) (g (18+z)) = 4 := by
        intro z hz
        obtain ⟨h1, h2⟩ := List.mem_filter.mp hz
        have h1 := List.mem_range.mp h1
        rw [PR i z hi h1] at h2
        have h2 : G.d (ptS g F H i) (g (18+z)) / 2 = 2 := by simpa using h2
        have ev := (G.parity (ptS g F H i) (g (18+z))).mpr (by rw [seedPt N S i hi, tipPoint N z h1])
        exact ⟨h1, by omega⟩
      generalize ((List.range 9).filter fun z =>
        ((Array.range 729).map fun k => prof w (k/9) (k%9))[i*9+z]! == some 2) = l at bad nd mem
      match l, bad with
      | a :: b :: c :: _, _ =>
        obtain ⟨a1, a2⟩ := mem a (by simp)
        obtain ⟨b1, b2⟩ := mem b (by simp)
        obtain ⟨c1, c2⟩ := mem c (by simp)
        simp only [List.nodup_cons, List.mem_cons, not_or] at nd
        exact noThree (seedPt N S i hi) a2 b2 c2 (tipDist N a b a1 b1 nd.1.1) (tipDist N a c a1 c1 nd.1.2.1)
          (tipDist N b c b1 c1 nd.2.1.1)
end

/-- If every word is excluded, every grid has a centred transversal. -/
theorem centredOf (h : allExcluded () = true) {g : Nat → V} (N : Nine G g) : Centred G g := by
  apply Classical.byContradiction
  intro nc
  obtain ⟨F, H, T, S⟩ := dirsExist N nc
  obtain ⟨k, hk, hT⟩ := wordExists S
  have := List.all_eq_true.mp h k (List.mem_range.mpr hk)
  rw [excluded_sound N S (digit k) (digitLt k) hT] at this
  cases this

/-- Item 5 from the two certificates. -/
theorem centredGrid (G : Geometry V) (cert : G.LocalCertificate) (h : allExcluded () = true) :
    ∃ g, Nine G g ∧ Centred G g := by
  obtain ⟨g, N, _⟩ := gridOfCertificate G cert
  exact ⟨g, N, centredOf h N⟩

end GO24.Net
#print axioms GO24.Net.centredGrid
