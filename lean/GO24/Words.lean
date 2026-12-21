import GO24.Apartment

/-! Completeness of the checker's point-word enumeration. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

/-! ### Pigeonhole for lists -/

theorem nodupLength {α : Type} [DecidableEq α] :
    ∀ (l m : List α), l.Nodup → (∀ a ∈ l, a ∈ m) → l.length ≤ m.length
  | [], _, _, _ => by simp
  | a :: l, m, nd, sub => by
    have am := sub a (by simp)
    have nd' := (List.nodup_cons.mp nd)
    have ih := nodupLength l (m.erase a) nd'.2 (fun b hb => by
      have ne : b ≠ a := fun e => nd'.1 (e ▸ hb)
      exact (List.mem_erase_of_ne ne).mpr (sub b (by simp [hb])))
    rw [List.length_erase_of_mem am] at ih
    have : 0 < m.length := List.length_pos_of_mem am
    simp; omega

/-- Five distinct members of a five-element list exhaust it. -/
theorem cover5 {α : Type} [DecidableEq α] (m : List α) (len : m.length = 5)
    (f : Nat → α) (mem : ∀ r, r < 5 → f r ∈ m) (inj : ∀ r s, r < 5 → s < 5 → f r = f s → r = s)
    (w : α) (hw : w ∈ m) : ∃ r, r < 5 ∧ f r = w := by
  apply Classical.byContradiction
  intro no
  have nd : (w :: (List.range 5).map f).Nodup := by
    refine List.nodup_cons.mpr ⟨?_, ?_⟩
    · simp only [List.mem_map, List.mem_range]
      intro ⟨r, hr, e⟩; exact no ⟨r, hr, e⟩
    · unfold List.Nodup
      rw [List.pairwise_map]
      apply (List.pairwise_lt_range (n := 5)).imp_of_mem
      intro r s hr hs lt e
      have := inj r s (List.mem_range.mp hr) (List.mem_range.mp hs) e; omega
  have := nodupLength _ m nd (by
    intro a ha
    simp only [List.mem_cons, List.mem_map, List.mem_range] at ha
    rcases ha with rfl | ⟨r, hr, rfl⟩
    · exact hw
    · exact mem r hr)
  simp at this; omega

/-! ### The third point of a line through two given points -/

open Classical in
noncomputable def thirdOf (G : Geometry V) (L u v : V) : V :=
  if h : ∃ c, (G.near L).Perm [u, v, c] then Classical.choose h else L

theorem thirdOf_eq {L u v c : V} (h : (G.near L).Perm [u, v, c]) : thirdOf G L u v = c := by
  have ex : ∃ c, (G.near L).Perm [u, v, c] := ⟨c, h⟩
  unfold thirdOf; rw [dif_pos ex]
  have s := Classical.choose_spec ex
  have q := s.symm.trans h
  rw [List.perm_cons, List.perm_cons, List.perm_singleton] at q
  exact List.singleton_inj.mp q

/-! ### Routes -/

section route
variable {x t : V} {p : Nat → V} (rt : G.Route x t p) (opp : G.d x t = 8)
include rt opp

theorem routeLevel (i : Nat) (hi : i ≤ 8) : G.d (p i) t = 8 - i := by
  have := rt.level i (by omega); omega

theorem routeEnd : p 8 = t := (G.zero _ _).mp (by have := routeLevel rt opp 8 (by decide); omega)

theorem routeEdge (i : Nat) (hi : i < 8) : p (i+1) ∈ G.near (p i) := rt.edge i (by omega)

theorem routeColor (px : G.point x = true) (i : Nat) (hi : i ≤ 8) :
    G.point (p i) = decide (i % 2 = 0) := by
  have pt : G.point t = true := by
    have := (G.parity x t).mp (by omega); rw [← this, px]
  have par := G.parity (p i) t
  rw [routeLevel rt opp i hi, pt] at par
  by_cases e : i % 2 = 0
  · simp only [e, decide_true]; exact par.mp (by omega)
  · simp only [e, decide_false]
    cases h : G.point (p i)
    · rfl
    · exact absurd (par.mpr h) (by omega)

theorem routePerm (px : G.point x = true) (k : Nat) (hk : k < 4) :
    (G.near (p (2*k+1))).Perm [p (2*k), p (2*k+2), thirdOf G (p (2*k+1)) (p (2*k)) (p (2*k+2))] := by
  have e1 := G.undirected _ _ (routeEdge rt opp (2*k) (by omega))
  have e2 := routeEdge rt opp (2*k+1) (by omega)
  have ne : p (2*k) ≠ p (2*k+2) := by
    intro e
    have a := routeLevel rt opp (2*k) (by omega)
    have b := routeLevel rt opp (2*k+2) (by omega)
    rw [e] at a; omega
  have line : G.point (p (2*k+1)) = false := by
    rw [routeColor rt opp px _ (by omega)]; simp only [decide_eq_false_iff_not]; omega
  obtain ⟨c, h⟩ := thirdExists e1 e2 ne line
  rw [thirdOf_eq h]; exact h

end route

/-- The seven distances an observer reads on one arm: three ring points, then
the spare point of each of the four lines. -/
noncomputable def armWord (G : Geometry V) (p : Nat → V) (z : V) : Check.Word :=
  #[G.d (p 2) z / 2, G.d (p 4) z / 2, G.d (p 6) z / 2,
    G.d (thirdOf G (p 1) (p 0) (p 2)) z / 2, G.d (thirdOf G (p 3) (p 2) (p 4)) z / 2,
    G.d (thirdOf G (p 5) (p 4) (p 6)) z / 2, G.d (thirdOf G (p 7) (p 6) (p 8)) z / 2]

/-- Step 1: each real arm reading is one of the checker's arm fillings. -/
theorem armMem {x t z : V} {p : Nat → V} (rt : G.Route x t p) (opp : G.d x t = 8)
    (px : G.point x = true) (pz : G.point z = true) :
    armWord G p z ∈ Check.armsL (G.d x z / 2) (G.d t z / 2) true := by
  have tri (k : Nat) (hk : k < 4) :
      Check.third (G.d (p (2*k)) z / 2) (G.d (p (2*k+2)) z / 2) =
        some (G.d (thirdOf G (p (2*k+1)) (p (2*k)) (p (2*k+2))) z / 2) := by
    rw [Check.third_eq]
    have line : G.point (p (2*k+1)) = false := by
      rw [routeColor rt opp px _ (by omega)]; simp only [decide_eq_false_iff_not]; omega
    exact G.triple line (routePerm rt opp px k hk) pz
  have h0 := tri 0 (by decide)
  have h1 := tri 1 (by decide)
  have h2 := tri 2 (by decide)
  have h3 := tri 3 (by decide)
  simp only [Nat.mul_zero, Nat.zero_add, Nat.mul_one] at h0 h1 h2 h3
  rw [← rt.start, ← routeEnd rt opp]
  have bd (v : V) : G.d v z / 2 < 5 := by have := G.diameter v z; omega
  unfold Check.armsL
  simp only [List.mem_flatMap, List.mem_range, List.mem_filterMap, if_true]
  refine ⟨_, bd (p 2), _, bd (p 4), _, bd (p 6), ?_⟩
  simp only [Check.chain, h0, h1, h2, h3]
  rfl

/-! ### The ring through two routes -/

/-- Route `p` out to position 8, then route `q` back. -/
def pairV (p q : Nat → V) (n : Nat) : V :=
  if n % 16 ≤ 8 then p (n % 16) else q (16 - n % 16)

theorem pairMod (p q : Nat → V) (n : Nat) : pairV p q (n % 16) = pairV p q n := by
  unfold pairV; rw [Nat.mod_mod]

theorem pairLo (p q : Nat → V) (n : Nat) (h : n ≤ 8) : pairV p q n = p n := by
  unfold pairV; rw [Nat.mod_eq_of_lt (by omega), if_pos h]

theorem pairHi (p q : Nat → V) (n : Nat) (h1 : 8 < n) (h2 : n < 16) : pairV p q n = q (16 - n) := by
  unfold pairV; rw [Nat.mod_eq_of_lt h2, if_neg (by omega)]

theorem finVal (i : Fin 16) (k : Nat) : (i + ⟨k % 16, Nat.mod_lt _ (by decide)⟩).val = (i.val + k) % 16 := by
  simp [Fin.val_add]

section pair
variable {x t : V} {p q : Nat → V} (rp : G.Route x t p) (rq : G.Route x t q)
  (opp : G.d x t = 8) (diff : p 1 ≠ q 1)
include rp rq opp

theorem pairEdge (k : Nat) (hk : k < 16) : pairV p q (k+1) ∈ G.near (pairV p q k) := by
  have q0 : q 0 = p 0 := rq.start.trans rp.start.symm
  have q8 : q 8 = p 8 := (routeEnd rq opp).trans (routeEnd rp opp).symm
  by_cases a : k ≤ 7
  · rw [pairLo p q k (by omega), pairLo p q (k+1) (by omega)]; exact routeEdge rp opp k (by omega)
  by_cases b : k = 8
  · subst b; rw [pairLo p q 8 (by omega), pairHi p q 9 (by omega) (by omega), ← q8]
    exact G.undirected _ _ (routeEdge rq opp 7 (by omega))
  by_cases c : k ≤ 14
  · rw [pairHi p q k (by omega) (by omega), pairHi p q (k+1) (by omega) (by omega)]
    have e := routeEdge rq opp (15 - k) (by omega)
    rw [show 15 - k + 1 = 16 - k by omega] at e
    rw [show 16 - (k+1) = 15 - k by omega]
    exact G.undirected _ _ e
  · have k15 : k = 15 := by omega
    subst k15
    rw [pairHi p q 15 (by omega) (by omega), ← pairMod, show (15+1) % 16 = 0 by rfl,
      pairLo p q 0 (by omega), ← q0]
    exact G.undirected _ _ (routeEdge rq opp 0 (by omega))

include diff in
theorem pairNb (k : Nat) (hk : k < 16) : pairV p q k ≠ pairV p q (k+2) := by
  have ap := G.apartment rp rq opp diff
  have lp (i : Nat) (h : i ≤ 8) := routeLevel rp opp i h
  have lq (i : Nat) (h : i ≤ 8) := routeLevel rq opp i h
  intro e
  by_cases a : k ≤ 6
  · rw [pairLo p q k (by omega), pairLo p q (k+2) (by omega)] at e
    have := lp k (by omega); rw [e, lp (k+2) (by omega)] at this; omega
  by_cases b : k = 7
  · subst b; rw [pairLo p q 7 (by omega), pairHi p q 9 (by omega) (by omega)] at e
    have := ap.meet 7 7 (by omega) (by omega) e; omega
  by_cases c : k = 8
  · subst c; rw [pairLo p q 8 (by omega), pairHi p q 10 (by omega) (by omega)] at e
    have := lp 8 (by omega); rw [e, lq 6 (by omega)] at this; omega
  by_cases d : k ≤ 13
  · rw [pairHi p q k (by omega) (by omega), pairHi p q (k+2) (by omega) (by omega)] at e
    have := lq (16 - k) (by omega); rw [e, lq (16 - (k+2)) (by omega)] at this; omega
  by_cases f : k = 14
  · subst f
    rw [pairHi p q 14 (by omega) (by omega), ← pairMod p q (14+2), show (14+2) % 16 = 0 by rfl,
      pairLo p q 0 (by omega)] at e
    have := lq 2 (by omega); rw [e, lp 0 (by omega)] at this; omega
  · have k15 : k = 15 := by omega
    subst k15
    rw [pairHi p q 15 (by omega) (by omega), ← pairMod p q (15+2), show (15+2) % 16 = 1 by rfl,
      pairLo p q 1 (by omega)] at e
    exact diff e.symm

include diff in
/-- The ring formed by two routes from `x` to `t` with different first lines. -/
noncomputable def mkRing {b : Bool} (px : G.point x = b) : G.Ring b where
  atV i := pairV p q i.val
  color := by
    show G.point (pairV p q 0) = b
    rw [pairLo p q 0 (by omega), rp.start]; exact px
  edge i := by
    have h := finVal i 1
    rw [show (1 : Fin 16) = ⟨1 % 16, by decide⟩ from rfl, h, pairMod]
    exact pairEdge rp rq opp i.val i.isLt
  nb i := by
    have h := finVal i 2
    rw [show (2 : Fin 16) = ⟨2 % 16, by decide⟩ from rfl, h, pairMod]
    exact pairNb rp rq opp diff i.val i.isLt

theorem mkRingV {b : Bool} (px : G.point x = b) (n : Nat) :
    ringV (mkRing rp rq opp diff px) n = pairV p q n := by
  show pairV p q (n % 16) = pairV p q n
  exact pairMod p q n

end pair

/-! ### The ring's word is two arm readings -/

theorem apV_core (r : G.Ring true) (i : Nat) (h : Ap.spare i = false) : apV r i = ringV r (Ap.pos i) := by
  unfold apV; rw [h]; rfl

theorem apV_spare (r : G.Ring true) (i j : Nat) (h : Ap.spare i = true) (hl : Ap.lineOf i = j)
    (hj : j < 8) : apV r i = thirdOf G (ringV r (Ap.pos (16 + j))) (ringV r (Ap.pos (Ap.ln j).1))
      (ringV r (Ap.pos (Ap.ln j).2.1)) := by
  unfold apV; rw [h, if_pos rfl, hl]
  exact (thirdOf_eq (sparePerm r j hj)).symm


theorem apTable :
    Ap.ln 0 = (0, 2, 5) ∧ Ap.ln 1 = (2, 3, 6) ∧ Ap.ln 2 = (3, 4, 7) ∧ Ap.ln 3 = (4, 1, 8) ∧
    Ap.ln 4 = (0, 9, 12) ∧ Ap.ln 5 = (9, 10, 13) ∧ Ap.ln 6 = (10, 11, 14) ∧ Ap.ln 7 = (11, 1, 15) := by
  decide +kernel

section pairword
variable {x t : V} {p q : Nat → V} (rp : G.Route x t p) (rq : G.Route x t q)
  (opp : G.d x t = 8) (diff : p 1 ≠ q 1) (px : G.point x = true)
include rp rq opp diff px

set_option maxHeartbeats 2000000 in
theorem pairWord (z : V) :
    Check.realWord G (apV (mkRing rp rq opp diff px)) z 16 =
      #[G.d x z / 2, G.d t z / 2] ++ armWord G p z ++ armWord G q z := by
  have v := mkRingV rp rq opp diff px
  have q0 : p 0 = q 0 := rp.start.trans rq.start.symm
  have q8 : p 8 = q 8 := (routeEnd rp opp).trans (routeEnd rq opp).symm
  generalize mkRing rp rq opp diff px = R at v
  have core (i k : Nat) (h : Ap.spare i = false) (hp : Ap.pos i = k) : apV R i = pairV p q k := by
    rw [apV_core R i h, hp, v]
  have e0 : apV R 0 = x := by rw [core 0 0 (by decide) (by decide), pairLo p q 0 (by omega), rp.start]
  have e1 : apV R 1 = t := by rw [core 1 8 (by decide) (by decide), pairLo p q 8 (by omega), routeEnd rp opp]
  have e2 : apV R 2 = p 2 := by rw [core 2 2 (by decide) (by decide), pairLo p q 2 (by omega)]
  have e3 : apV R 3 = p 4 := by rw [core 3 4 (by decide) (by decide), pairLo p q 4 (by omega)]
  have e4 : apV R 4 = p 6 := by rw [core 4 6 (by decide) (by decide), pairLo p q 6 (by omega)]
  have e9 : apV R 9 = q 2 := by rw [core 9 14 (by decide) (by decide), pairHi p q 14 (by omega) (by omega)]
  have e10 : apV R 10 = q 4 := by rw [core 10 12 (by decide) (by decide), pairHi p q 12 (by omega) (by omega)]
  have e11 : apV R 11 = q 6 := by rw [core 11 10 (by decide) (by decide), pairHi p q 10 (by omega) (by omega)]
  have sp (i j a b c u w : Nat) (hs : Ap.spare i = true) (hl : Ap.lineOf i = j) (hj : j < 8)
      (hln : Ap.ln j = (a, b, i)) (hc : Ap.pos (16 + j) = c) (ha : Ap.pos a = u) (hb : Ap.pos b = w) :
      apV R i = thirdOf G (pairV p q c) (pairV p q u) (pairV p q w) := by
    rw [apV_spare R i j hs hl hj, hln, hc, ha, hb, v, v, v]
  have e5 : apV R 5 = thirdOf G (p 1) (p 0) (p 2) := by
    rw [sp 5 0 0 2 1 0 2 (by decide) (by decide) (by decide) apTable.1 (by decide) (by decide) (by decide),
      pairLo p q 1 (by omega), pairLo p q 0 (by omega), pairLo p q 2 (by omega)]
  have e6 : apV R 6 = thirdOf G (p 3) (p 2) (p 4) := by
    rw [sp 6 1 2 3 3 2 4 (by decide) (by decide) (by decide) apTable.2.1 (by decide) (by decide) (by decide),
      pairLo p q 3 (by omega), pairLo p q 2 (by omega), pairLo p q 4 (by omega)]
  have e7 : apV R 7 = thirdOf G (p 5) (p 4) (p 6) := by
    rw [sp 7 2 3 4 5 4 6 (by decide) (by decide) (by decide) apTable.2.2.1 (by decide) (by decide) (by decide),
      pairLo p q 5 (by omega), pairLo p q 4 (by omega), pairLo p q 6 (by omega)]
  have e8 : apV R 8 = thirdOf G (p 7) (p 6) (p 8) := by
    rw [sp 8 3 4 1 7 6 8 (by decide) (by decide) (by decide) apTable.2.2.2.1 (by decide) (by decide) (by decide),
      pairLo p q 7 (by omega), pairLo p q 6 (by omega), pairLo p q 8 (by omega)]
  have e12 : apV R 12 = thirdOf G (q 1) (q 0) (q 2) := by
    rw [sp 12 4 0 9 15 0 14 (by decide) (by decide) (by decide) apTable.2.2.2.2.1 (by decide) (by decide) (by decide),
      pairHi p q 15 (by omega) (by omega), pairLo p q 0 (by omega), pairHi p q 14 (by omega) (by omega), q0]
  have e13 : apV R 13 = thirdOf G (q 3) (q 2) (q 4) := by
    rw [sp 13 5 9 10 13 14 12 (by decide) (by decide) (by decide) apTable.2.2.2.2.2.1 (by decide) (by decide) (by decide),
      pairHi p q 13 (by omega) (by omega), pairHi p q 14 (by omega) (by omega), pairHi p q 12 (by omega) (by omega)]
  have e14 : apV R 14 = thirdOf G (q 5) (q 4) (q 6) := by
    rw [sp 14 6 10 11 11 12 10 (by decide) (by decide) (by decide) apTable.2.2.2.2.2.2.1 (by decide) (by decide) (by decide),
      pairHi p q 11 (by omega) (by omega), pairHi p q 12 (by omega) (by omega), pairHi p q 10 (by omega) (by omega)]
  have e15 : apV R 15 = thirdOf G (q 7) (q 6) (q 8) := by
    rw [sp 15 7 11 1 9 10 8 (by decide) (by decide) (by decide) apTable.2.2.2.2.2.2.2 (by decide) (by decide) (by decide),
      pairHi p q 9 (by omega) (by omega), pairHi p q 10 (by omega) (by omega), pairLo p q 8 (by omega), q8]
  show (Array.range 16).map (fun i => G.d (apV R i) z / 2) = _
  rw [show (Array.range 16).map (fun i => G.d (apV R i) z / 2) =
    #[G.d (apV R 0) z / 2, G.d (apV R 1) z / 2, G.d (apV R 2) z / 2, G.d (apV R 3) z / 2,
      G.d (apV R 4) z / 2, G.d (apV R 5) z / 2, G.d (apV R 6) z / 2, G.d (apV R 7) z / 2,
      G.d (apV R 8) z / 2, G.d (apV R 9) z / 2, G.d (apV R 10) z / 2, G.d (apV R 11) z / 2,
      G.d (apV R 12) z / 2, G.d (apV R 13) z / 2, G.d (apV R 14) z / 2, G.d (apV R 15) z / 2] from rfl]
  rw [e0, e1, e2, e3, e4, e5, e6, e7, e8, e9, e10, e11, e12, e13, e14, e15]
  rfl

/-- Two real arms pass the checker's pairwise compatibility test. -/
theorem pairPossible (z : V) (pz : G.point z = true) :
    Check.possible (Check.mkDiagram 16 (Check.fan 2) 0)
      (#[G.d x z / 2, G.d t z / 2] ++ armWord G p z ++ armWord G q z) = true := by
  rw [← pairWord rp rq opp diff px z]
  exact apPossible _ z pz

end pairword

/-! ### Step 2: exactly one arm descends at each end -/

theorem descCount {y z : V} (py : G.point y = true) (pz : G.point z = true)
    (pos : 0 < G.d y z) (lt : G.d y z < 8) (L w : Nat → V)
    (mem : ∀ r, r < 5 → L r ∈ G.near y) (inj : ∀ r s, r < 5 → s < 5 → L r = L s → r = s)
    (wm : ∀ r, r < 5 → w r ∈ G.near (L r)) (wne : ∀ r, r < 5 → w r ≠ y) :
    ((List.range 5).map fun r => if G.d (w r) z / 2 ≤ G.d y z / 2 then 1 else 0).sum = 1 := by
  classical
  have ev := (G.parity y z).mpr (by rw [py, pz])
  have key : ∀ r, r < 5 → (G.d (w r) z / 2 ≤ G.d y z / 2 ↔ G.d (L r) z + 1 = G.d y z) := by
    intro r hr
    have s1 := G.step y (L r) z (mem r hr)
    have s2 := G.step (L r) (w r) z (wm r hr)
    constructor
    · intro le
      rcases s1 with h | h
      · exact h
      · exfalso
        have back := G.undirected _ _ (mem r hr)
        rcases s2 with h2 | h2
        · exact wne r hr (G.uniqueDown (t := z) (by have := G.diameter (L r) z; omega)
            (wm r hr) back h2 (by omega))
        · omega
    · intro h; omega
  obtain ⟨u, eu, du⟩ := G.down y z pos
  obtain ⟨r0, hr0, e0⟩ := cover5 (G.near y) (by rw [G.degree, py]; rfl) L mem inj u eu
  have ind : ∀ r, r ∈ List.range 5 →
      (if G.d (w r) z / 2 ≤ G.d y z / 2 then 1 else 0) = if r = r0 then 1 else 0 := by
    intro r hr
    have hr := List.mem_range.mp hr
    by_cases e : r = r0
    · subst e; rw [if_pos ((key r hr).mpr (e0 ▸ du)), if_pos rfl]
    · rw [if_neg e, if_neg]
      intro le
      have d := (key r hr).mp le
      exact e (inj r r0 hr hr0 (G.uniqueDown lt (mem r hr) (mem r0 hr0) d (e0 ▸ du)))
  rw [List.map_congr_left ind]
  have : r0 = 0 ∨ r0 = 1 ∨ r0 = 2 ∨ r0 = 3 ∨ r0 = 4 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> rfl

/-! ### Step 3: the enumeration reaches the real word -/

/-- Any sequence of arm indices that is pairwise compatible and meets the
descent counts is produced by `visit`. -/
theorem visit_mem (arm : Array Check.Word) (ok : Array (Array Bool)) (a b : Nat) (ends : Check.Word) :
    ∀ (rest choice : List Nat) (left right : Nat),
    (∀ i ∈ rest, i < arm.size) →
    (∀ j ∈ choice, ∀ i ∈ rest, ok[j]![i]! = true) →
    rest.Pairwise (fun j i => ok[j]![i]! = true) →
    ((0 < a ∧ a < 4) → left + (rest.map fun i => if arm[i]![0]! ≤ a then 1 else 0).sum = 1) →
    ((0 < b ∧ b < 4) → right + (rest.map fun i => if arm[i]![2]! ≤ b then 1 else 0).sum = 1) →
    Check.armWordOf arm ends (choice ++ rest) ∈
      Check.visit arm ok a b ends rest.length choice left right
  | [], choice, left, right, _, _, _, hl, hr => by
    simp only [List.map_nil, List.sum_nil, Nat.add_zero] at hl hr
    simp only [List.length_nil, Check.visit, List.append_nil]
    rw [if_neg]
    · simp
    · simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq, bne_iff_ne, ne_eq]
      intro h
      rcases h with ⟨⟨h1, h2⟩, h3⟩ | ⟨⟨h1, h2⟩, h3⟩
      · exact h3 (hl ⟨h1, h2⟩)
      · exact h3 (hr ⟨h1, h2⟩)
  | i :: rest, choice, left, right, hs, hc, hp, hl, hr => by
    simp only [List.length_cons, Check.visit]
    rw [List.mem_flatMap]
    refine ⟨i, List.mem_range.mpr (hs i (by simp)), ?_⟩
    rw [if_pos (by
      rw [List.all_eq_true]
      intro j hj
      exact hc j hj i (by simp))]
    have ih := visit_mem arm ok a b ends rest (choice ++ [i])
      (left + (if arm[i]![0]! ≤ a then 1 else 0)) (right + (if arm[i]![2]! ≤ b then 1 else 0))
      (fun k hk => hs k (by simp [hk]))
      (by
        intro j hj k hk
        rcases List.mem_append.mp hj with hj | hj
        · exact hc j hj k (by simp [hk])
        · simp only [List.mem_singleton] at hj
          subst hj
          exact List.rel_of_pairwise_cons hp hk)
      (List.Pairwise.of_cons hp)
      (by intro h; have := hl h; simp only [List.map_cons, List.sum_cons] at this; omega)
      (by intro h; have := hr h; simp only [List.map_cons, List.sum_cons] at this; omega)
    simpa [List.append_assoc] using ih

theorem okTable_get (cyc : Check.Diagram) (ends : Check.Word) (arm : Array Check.Word)
    (j i : Nat) (hj : j < arm.size) (hi : i < arm.size) :
    (Check.okTable cyc ends arm)[j]![i]! = Check.possible cyc (ends ++ arm[j]! ++ arm[i]!) := by
  unfold Check.okTable
  rw [getElem!_pos _ j (by simp; omega)]
  simp only [Array.getElem_map, Array.getElem_range]
  rw [getElem!_pos _ i (by simp; omega)]
  simp only [Array.getElem_map, Array.getElem_range]

theorem foldl_congr_mem {α β : Type} (f g : β → α → β) :
    ∀ (l : List α) (s : β), (∀ a ∈ l, ∀ s, f s a = g s a) → l.foldl f s = l.foldl g s
  | [], _, _ => rfl
  | a :: l, s, h => by
    simp only [List.foldl_cons]
    rw [h a (by simp) s]
    exact foldl_congr_mem f g l _ (fun b hb => h b (by simp [hb]))

/-- The 37-letter word an observer `z` reads on five routes from `x` to `t`. -/
noncomputable def fullWord (G : Geometry V) (x t z : V) (p : Nat → Nat → V) : Check.Word :=
  (List.range 5).foldl (fun w r => w ++ armWord G (p r) z) #[G.d x z / 2, G.d t z / 2]

/-- Completeness of the point-word enumeration: for opposite points `x`, `t`,
five routes from `x` to `t` through distinct lines at `x`, and any observer
point `z`, the word `z` reads is one of `Check.pointWords`. -/
theorem wordComplete {x t z : V} (opp : G.d x t = 8) (px : G.point x = true)
    (pz : G.point z = true) (p : Nat → Nat → V) (rt : ∀ r, r < 5 → G.Route x t (p r))
    (diff : ∀ r s, r < 5 → s < 5 → r ≠ s → p r 1 ≠ p s 1) :
    fullWord G x t z p ∈ Check.pointWords := by
  classical
  have pt : G.point t = true := by
    have := (G.parity x t).mp (by omega); rw [← this, px]
  generalize ha : G.d x z / 2 = a
  generalize hb : G.d t z / 2 = b
  have a5 : a < 5 := by have := G.diameter x z; omega
  have b5 : b < 5 := by have := G.diameter t z; omega
  have mem : ∀ r, r < 5 → armWord G (p r) z ∈ Check.armsL a b true := by
    intro r hr; rw [← ha, ← hb]; exact armMem (rt r hr) opp px pz
  have idx : ∀ r, r < 5 → ∃ i, ∃ h : i < (Check.armsL a b true).length,
      (Check.armsL a b true)[i] = armWord G (p r) z := fun r hr => List.mem_iff_getElem.mp (mem r hr)
  let ix : Nat → Nat := fun r => if h : r < 5 then Classical.choose (idx r h) else 0
  have ixLt : ∀ r, r < 5 → ix r < (Check.armsL a b true).length := by
    intro r hr; simp only [ix, dif_pos hr]; exact (Classical.choose_spec (idx r hr)).1
  have ixGet : ∀ r, r < 5 → (Check.arms a b true)[ix r]! = armWord G (p r) z := by
    intro r hr
    unfold Check.arms
    rw [getElem!_pos _ (ix r) (by simpa using ixLt r hr)]
    simp only [List.getElem_toArray]
    simp only [ix, dif_pos hr]
    exact (Classical.choose_spec (idx r hr)).2
  have size : (Check.arms a b true).size = (Check.armsL a b true).length := by simp [Check.arms]
  let rest := (List.range 5).map ix
  have hv := visit_mem (Check.arms a b true) (Check.okTable (Check.mkDiagram 16 (Check.fan 2) 0)
      #[a, b] (Check.arms a b true)) a b #[a, b] rest [] 0 0
    (by
      intro i hi
      simp only [rest, List.mem_map, List.mem_range] at hi
      obtain ⟨r, hr, rfl⟩ := hi
      rw [size]; exact ixLt r hr)
    (by simp)
    (by
      simp only [rest]
      rw [List.pairwise_map]
      apply (List.pairwise_lt_range (n := 5)).imp_of_mem
      intro r s hr hs lt
      have hr := List.mem_range.mp hr
      have hs := List.mem_range.mp hs
      rw [okTable_get _ _ _ _ _ (by rw [size]; exact ixLt r hr) (by rw [size]; exact ixLt s hs),
        ixGet r hr, ixGet s hs, ← ha, ← hb]
      exact pairPossible (rt r hr) (rt s hs) opp (diff r s hr hs (by omega)) px z pz)
    (by
      intro ⟨h1, h2⟩
      simp only [rest, List.map_map, Nat.zero_add]
      have c := descCount (y := x) (z := z) px pz (by omega) (by omega)
        (fun r => p r 1) (fun r => p r 2)
        (fun r hr => by have e := routeEdge (rt r hr) opp 0 (by omega); rwa [(rt r hr).start] at e)
        (fun r s hr hs e => Classical.byContradiction fun ne => diff r s hr hs ne e)
        (fun r hr => routeEdge (rt r hr) opp 1 (by omega))
        (fun r hr e => by
          have e' : p r 2 = x := e
          have u := routeLevel (rt r hr) opp 2 (by omega)
          rw [e', opp] at u; omega)
      rw [ha] at c
      refine Eq.trans ?_ c
      congr 1
      apply List.map_congr_left
      intro r hr
      have hr := List.mem_range.mp hr
      simp only [Function.comp_apply, ixGet r hr]
      rfl)
    (by
      intro ⟨h1, h2⟩
      simp only [rest, List.map_map, Nat.zero_add]
      have c := descCount (y := t) (z := z) pt pz (by omega) (by omega)
        (fun r => p r 7) (fun r => p r 6)
        (fun r hr => by
          have e := G.undirected _ _ (routeEdge (rt r hr) opp 7 (by omega))
          rwa [routeEnd (rt r hr) opp] at e)
        (fun r s hr hs e => Classical.byContradiction fun ne => by
          have ap := G.apartment (rt r hr) (rt s hs) opp (diff r s hr hs ne)
          have := ap.meet 7 7 (by omega) (by omega) e; omega)
        (fun r hr => G.undirected _ _ (routeEdge (rt r hr) opp 6 (by omega)))
        (fun r hr e => by
          have e' : p r 6 = t := e
          have u := routeLevel (rt r hr) opp 6 (by omega)
          rw [e', (G.zero _ _).mpr rfl] at u; omega)
      rw [hb] at c
      refine Eq.trans ?_ c
      congr 1
      apply List.map_congr_left
      intro r hr
      have hr := List.mem_range.mp hr
      simp only [Function.comp_apply, ixGet r hr]
      rfl)
  have word : Check.armWordOf (Check.arms a b true) #[a, b] ([] ++ rest) = fullWord G x t z p := by
    unfold Check.armWordOf fullWord
    simp only [List.nil_append, rest, List.foldl_map, ha, hb]
    apply foldl_congr_mem
    intro r hr s
    rw [ixGet r (List.mem_range.mp hr)]
  rw [word] at hv
  have len : rest.length = 5 := by simp [rest]
  rw [len] at hv
  unfold Check.pointWords
  simp only [Array.mem_toArray, List.mem_flatMap, List.mem_range]
  exact ⟨a, a5, b, b5, hv⟩

#print axioms wordComplete

end GO24.Geometry
