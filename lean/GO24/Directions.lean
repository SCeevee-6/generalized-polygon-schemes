import GO24.Nine
import GO24.SurviveG
import GO24.Certificate

/-! Directions at the nine tips when no transversal is centred. At a tip `a`,
each of the four tips `b` outside its row and column has a first point
`p` of the geodesic from `a`; exactly one further tip, the mate of `b`, leaves
`a` along the same line, through the third point of that line. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

def off (a b : Nat) : Prop := a / 3 ≠ b / 3 ∧ a % 3 ≠ b % 3
instance (a b : Nat) : Decidable (off a b) := by unfold off; infer_instance

/-- Some transversal of the grid is centred. -/
def Centred (G : Geometry V) (g : Nat → V) : Prop :=
  ∃ a b c, a < 9 ∧ b < 9 ∧ c < 9 ∧ off a b ∧ off a c ∧ off b c ∧
    ∃ M, G.d M (g (18+a)) = 3 ∧ G.d M (g (18+b)) = 3 ∧ G.d M (g (18+c)) = 3

def nearTips (a : Nat) : List Nat := (List.range 9).filter fun z => z ≠ a ∧ ¬ off a z
def restTips (a b : Nat) : List Nat := (List.range 9).filter fun z => off a z ∧ z ≠ b

theorem tipOrder : ((List.range 9).all fun a => (List.range 9).all fun b => !decide (off a b) ||
    ((a :: b :: (nearTips a ++ restTips a b)).isPerm (List.range 9) &&
      (nearTips a).length == 4 && (restTips a b).length == 3)) = true := by decide +kernel

theorem totalTips (f : Nat → Int) {a b : Nat} (ha : a < 9) (hb : b < 9) (o : off a b) :
    total f (List.range 9) = f a + f b + total f (nearTips a) + total f (restTips a b) ∧
      (nearTips a).length = 4 ∧ (restTips a b).length = 3 := by
  have h := tipOrder
  simp only [List.all_eq_true, List.mem_range, Bool.or_eq_true, Bool.not_eq_true', decide_eq_false_iff_not,
    Bool.and_eq_true, beq_iff_eq] at h
  rcases h a ha b hb with h | ⟨⟨p, l1⟩, l2⟩
  · exact absurd o h
  · refine ⟨?_, l1, l2⟩
    rw [← permTotal f (List.isPerm_iff.mp p)]
    simp only [total, appendTotal]; omega

theorem nearMem {a z : Nat} (h : z ∈ nearTips a) : z < 9 ∧ z ≠ a ∧ ¬ off a z := by
  simpa [nearTips] using h
theorem restMem {a b z : Nat} : z ∈ restTips a b ↔ z < 9 ∧ off a z ∧ z ≠ b := by
  simp [restTips]

section
variable {g : Nat → V} (N : Nine G g)
include N

theorem tipPoint (a : Nat) (ha : a < 9) : G.point (g (18+a)) = true := N.pts _ (by omega)

theorem tipDist (a b : Nat) (ha : a < 9) (hb : b < 9) (ne : a ≠ b) : G.d (g (18+a)) (g (18+b)) = 6 := by
  have fact : ∀ a, a < 9 → ∀ b, b < 9 → a ≠ b → Ni.M (18+a) (18+b) = 6 := by decide +kernel
  rw [N.dist _ _ (by omega) (by omega)]; exact fact a ha b hb ne

/-- The nine tip vectors sum to zero. -/
theorem nineZero (w : V) (pw : G.point w = true) :
    total (fun k => G.weight w (g (18+k))) (List.range 9) = 0 := by
  have z (j : Nat) (hj : j < 15) := G.lineZero (w := w) ⟨_, N.line j hj, N.perm j hj⟩ pw
  let W (k : Nat) : Int := G.weight w (g k)
  have h0 : W 0 + W 1 + W 2 = 0 := z 0 (by omega)
  have h1 : W 3 + W 4 + W 5 = 0 := z 1 (by omega)
  have h2 : W 6 + W 7 + W 8 = 0 := z 2 (by omega)
  have h3 : W 9 + W 12 + W 15 = 0 := z 3 (by omega)
  have h4 : W 10 + W 13 + W 16 = 0 := z 4 (by omega)
  have h5 : W 11 + W 14 + W 17 = 0 := z 5 (by omega)
  have h6 : W 0 + W 9 + W 18 = 0 := z 6 (by omega)
  have h7 : W 1 + W 10 + W 19 = 0 := z 7 (by omega)
  have h8 : W 2 + W 11 + W 20 = 0 := z 8 (by omega)
  have h9 : W 3 + W 12 + W 21 = 0 := z 9 (by omega)
  have h10 : W 4 + W 13 + W 22 = 0 := z 10 (by omega)
  have h11 : W 5 + W 14 + W 23 = 0 := z 11 (by omega)
  have h12 : W 6 + W 15 + W 24 = 0 := z 12 (by omega)
  have h13 : W 7 + W 16 + W 25 = 0 := z 13 (by omega)
  have h14 : W 8 + W 17 + W 26 = 0 := z 14 (by omega)
  show W 18 + (W 19 + (W 20 + (W 21 + (W 22 + (W 23 + (W 24 + (W 25 + (W 26 + 0)))))))) = 0
  omega

/-- A line at distance 3 from two tips of one row or column is that row or column,
so it is not at distance 3 from a tip outside it. -/
theorem noMixed (nc : ¬ Centred G g) {a b c : Nat} (ha : a < 9) (hb : b < 9) (hc : c < 9)
    (ab : off a b) (ac : off a c) (bc : b ≠ c) {m : V} (hma : G.d m (g (18+a)) = 3)
    (hmb : G.d m (g (18+b)) = 3) (hmc : G.d m (g (18+c)) = 3) : False := by
  by_cases o : off b c
  · exact nc ⟨a, b, c, ha, hb, hc, ab, ac, o, m, hma, hmb, hmc⟩
  have fact : ((List.range 9).all fun a => (List.range 9).all fun b => (List.range 9).all fun c =>
      !decide (off a b ∧ off a c ∧ b ≠ c ∧ ¬ off b c) || (List.range 6).any fun l =>
        Ni.M (27+l) (18+b) == 3 && Ni.M (27+l) (18+c) == 3 && Ni.M (27+l) (18+a) != 3) = true := by
    decide +kernel
  simp only [List.all_eq_true, List.mem_range, Bool.or_eq_true, Bool.not_eq_true',
    decide_eq_false_iff_not, List.any_eq_true, Bool.and_eq_true, beq_iff_eq, bne_iff_ne] at fact
  rcases fact a ha b hb c hc with h | ⟨l, hl, ⟨lb, lc⟩, la⟩
  · exact h ⟨ab, ac, bc, o⟩
  rw [← N.dist _ _ (by omega) (by omega)] at lb lc la
  obtain ⟨r, hr⟩ := G.route (g (18+b)) (g (18+c))
  have bc6 := tipDist N b c hb hc bc
  have e1 := reuse hr (by omega) (z := m) (by rw [G.symDist (g (18+b)) m]; omega)
  have e2 := reuse hr (by omega) (z := g (27+l)) (by rw [G.symDist (g (18+b)) (g (27+l))]; omega)
  rw [G.symDist, hmb] at e1
  rw [G.symDist, lb] at e2
  rw [← e2, e1] at la
  exact la hma

/-- First points and mates at a tip. -/
theorem mate (nc : ¬ Centred G g) {a b : Nat} (ha : a < 9) (hb : b < 9) (o : off a b) :
    ∃ (u v : V) (c : Nat), c < 9 ∧ off a c ∧ c ≠ b ∧ G.Full (g (18+a)) u v ∧
      (∀ z, z < 9 → G.d u (g (18+z)) = if z = a then 2 else if z = b then 4 else if z = c then 6 else 8) ∧
      (∀ z, z < 9 → G.d v (g (18+z)) = if z = a then 2 else if z = c then 4 else if z = b then 6 else 8) := by
  have pa := tipPoint N a ha
  have pb := tipPoint N b hb
  have ab : a ≠ b := fun e => o.1 (by rw [e])
  have dab := tipDist N a b ha hb ab
  obtain ⟨L, eL, dL⟩ := G.down (g (18+a)) (g (18+b)) (by omega)
  have lL : G.point L = false := by
    have := G.bipartite _ _ eL; rw [pa] at this; simpa using this.symm
  obtain ⟨u, eu, du⟩ := G.down L (g (18+b)) (by omega)
  have pu := pointsOf lL eu
  have hL := G.undirected _ _ eL
  have nu : g (18+a) ≠ u := by intro e; rw [← e] at du; omega
  obtain ⟨v, pv⟩ := thirdExists hL eu nu lL
  have ev : v ∈ G.near L := pv.mem_iff.mpr (by simp)
  have pV := pointsOf lL ev
  have nd := pv.nodup_iff.mp (G.distinct L)
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
  obtain ⟨⟨_, nv⟩, uv, _⟩ := nd
  have ua : G.d u (g (18+a)) = 2 := twoOnLine lL eu hL (Ne.symm nu)
  have va : G.d v (g (18+a)) = 2 := twoOnLine lL ev hL (Ne.symm nv)
  -- values at a companion tip
  have base (y : V) (ya : G.d y (g (18+a)) = 2) (py : G.point y = true) (z : Nat) (hz : z < 9) (n : z ≠ a) :
      G.d y (g (18+z)) = 4 ∨ G.d y (g (18+z)) = 6 ∨ G.d y (g (18+z)) = 8 := by
    have t := G.triangle (g (18+a)) y (g (18+z))
    have s := G.symDist (g (18+a)) y
    have d := tipDist N a z ha hz (Ne.symm n)
    have e := (G.parity y (g (18+z))).mpr (by rw [py, tipPoint N z hz])
    have := G.diameter y (g (18+z))
    omega
  -- the joining line of `a` is not `L`
  have joinNe : L ≠ g (33+a) := by
    intro e
    have fact : ∀ a, a < 9 → ∀ b, b < 9 → off a b → Ni.M (33+a) (18+b) = 7 := by decide +kernel
    have := fact a ha b hb o
    rw [← N.dist _ _ (by omega) (by omega), ← e] at this
    omega
  have near8 (y : V) (hy : y ∈ G.near L) (ny : y ≠ g (18+a)) (z : Nat) (hz : z ∈ nearTips a) :
      G.d y (g (18+z)) = 8 := by
    obtain ⟨hz, za, no⟩ := nearMem hz
    have fact : ∀ a, a < 9 → ∀ z, z < 9 → z ≠ a → ¬ off a z → Ni.M (33+a) (18+z) = 5 := by decide +kernel
    have f := fact a ha z hz za no
    rw [← N.dist _ _ (by omega) (by omega)] at f
    have d := tipDist N a z ha hz (Ne.symm za)
    have jn : g (33+a) ∈ G.near (g (18+a)) := by
      have on : ∀ a, a < 9 → Ni.on (6+a) (18+a) = true := by decide
      have := G.undirected _ _ (N.inc (l := 6+a) (by omega) (on a ha))
      rwa [show 27 + (6+a) = 33+a by omega] at this
    have s1 := G.step _ L (g (18+z)) eL
    have L7 : G.d L (g (18+z)) = 7 := by
      rcases s1 with h | h
      · exact absurd (G.uniqueDown (t := g (18+z)) (by omega) eL jn (by omega) (by omega)) joinNe
      · omega
    rcases G.step L y (g (18+z)) hy with h | h
    · exact absurd (G.uniqueDown (t := g (18+z)) (by omega) hy hL (by omega) (by omega)) ny
    · omega
  -- no second tip at distance 4
  have rest68 (z : Nat) (hz : z ∈ restTips a b) : G.d u (g (18+z)) = 6 ∨ G.d u (g (18+z)) = 8 := by
    obtain ⟨hz, az, zb⟩ := restMem.mp hz
    have za : z ≠ a := fun e => az.1 (by rw [e])
    rcases base u ua pu z hz za with h | h
    · exfalso
      have dub : G.d u (g (18+b)) = 4 := by omega
      obtain ⟨m, em, dm⟩ := G.down u (g (18+b)) (by omega)
      have mb : G.d m (g (18+b)) = 3 := by omega
      have mz := middleStep dub h (tipDist N b z hb hz (Ne.symm zb)) em mb
      have ma : G.d m (g (18+a)) = 3 := by
        rcases G.step u m (g (18+a)) em with k | k
        · have t := G.triangle (g (18+a)) m (g (18+b))
          have := G.symDist (g (18+a)) m
          omega
        · omega
      exact noMixed N nc ha hb hz o az (Ne.symm zb) ma mb mz
    · exact h
  -- the tip sum leaves exactly one tip at distance 6
  have sum := nineZero N u pu
  obtain ⟨split, l4, l3⟩ := totalTips (fun k => G.weight u (g (18+k))) ha hb o
  rw [split] at sum
  have dub : G.d u (g (18+b)) = 4 := by omega
  have w1 : G.weight u (g (18+a)) = -8 := by unfold weight; rw [G.symDist, ua]; rfl
  have w2 : G.weight u (g (18+b)) = 4 := by unfold weight; rw [G.symDist, dub]; rfl
  have w3 : total (fun k => G.weight u (g (18+k))) (nearTips a) = 4 := by
    rw [agree _ _ (fun _ => 1) (fun z hz => by
      unfold weight; rw [G.symDist, near8 u eu (Ne.symm nu) z hz]; rfl), constant, l4]; rfl
  have one : ∃ c, c ∈ restTips a b ∧ G.d u (g (18+c)) = 6 ∧
      ∀ z ∈ restTips a b, z ≠ c → G.d u (g (18+z)) = 8 := by
    have wt (z) (hz : z ∈ restTips a b) : (G.d u (g (18+z)) = 6 ∧ G.weight u (g (18+z)) = -2) ∨
        (G.d u (g (18+z)) = 8 ∧ G.weight u (g (18+z)) = 1) := by
      rcases rest68 z hz with h | h
      · left; exact ⟨h, by unfold weight; rw [G.symDist, h]; rfl⟩
      · right; exact ⟨h, by unfold weight; rw [G.symDist, h]; rfl⟩
    match hl : restTips a b, l3 with
    | [c1, c2, c3], _ =>
      rw [hl] at sum wt
      simp only [total] at sum
      have h1 := wt c1 (by simp)
      have h2 := wt c2 (by simp)
      have h3 := wt c3 (by simp)
      rcases h1 with ⟨h1, k1⟩ | ⟨h1, k1⟩ <;> rcases h2 with ⟨h2, k2⟩ | ⟨h2, k2⟩ <;>
        rcases h3 with ⟨h3, k3⟩ | ⟨h3, k3⟩ <;> (try omega)
      · refine ⟨c1, by simp, h1, fun z hz n => ?_⟩
        simp only [List.mem_cons, List.not_mem_nil, or_false] at hz
        rcases hz with rfl | rfl | rfl
        · exact absurd rfl n
        · exact h2
        · exact h3
      · refine ⟨c2, by simp, h2, fun z hz n => ?_⟩
        simp only [List.mem_cons, List.not_mem_nil, or_false] at hz
        rcases hz with rfl | rfl | rfl
        · exact h1
        · exact absurd rfl n
        · exact h3
      · refine ⟨c3, by simp, h3, fun z hz n => ?_⟩
        simp only [List.mem_cons, List.not_mem_nil, or_false] at hz
        rcases hz with rfl | rfl | rfl
        · exact h1
        · exact h2
        · exact absurd rfl n
  obtain ⟨c, cm, c6, c8⟩ := one
  obtain ⟨hc, oc, cb⟩ := restMem.mp cm
  have ca : c ≠ a := fun e => oc.1 (by rw [e])
  have cls (z : Nat) (hz : z < 9) : z = a ∨ z = b ∨ z = c ∨ z ∈ nearTips a ∨ (z ∈ restTips a b ∧ z ≠ c) := by
    by_cases h1 : z = a
    · exact Or.inl h1
    by_cases h2 : z = b
    · exact Or.inr (Or.inl h2)
    by_cases h3 : z = c
    · exact Or.inr (Or.inr (Or.inl h3))
    by_cases h4 : off a z
    · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨restMem.mpr ⟨hz, h4, h2⟩, h3⟩)))
    · exact Or.inr (Or.inr (Or.inr (Or.inl (by simp [nearTips]; exact ⟨hz, h1, h4⟩))))
  have uval (z : Nat) (hz : z < 9) :
      G.d u (g (18+z)) = if z = a then 2 else if z = b then 4 else if z = c then 6 else 8 := by
    rcases cls z hz with rfl | rfl | rfl | h | ⟨h, n⟩
    · rw [if_pos rfl]; exact ua
    · rw [if_neg (Ne.symm ab), if_pos rfl]; exact dub
    · rw [if_neg ca, if_neg cb, if_pos rfl]; exact c6
    · obtain ⟨_, h1, h2⟩ := nearMem h
      rw [if_neg h1, if_neg (fun (e : z = b) => h2 (by rw [e]; exact o)), if_neg (fun (e : z = c) => h2 (by rw [e]; exact oc))]
      exact near8 u eu (Ne.symm nu) z h
    · obtain ⟨_, h1, h2⟩ := restMem.mp h
      rw [if_neg (fun e => h1.1 (by rw [e])), if_neg h2, if_neg n]; exact c8 z h n
  refine ⟨u, v, c, hc, oc, cb, ⟨L, lL, pv⟩, uval, ?_⟩
  intro z hz
  by_cases h1 : z = a
  · rw [if_pos h1, h1]; exact va
  rw [if_neg h1]
  have da := tipDist N a z ha hz (Ne.symm h1)
  have uz := uval z hz
  rw [if_neg h1] at uz
  have full : G.Full (g (18+a)) u v := ⟨L, lL, pv⟩
  have pz := tipPoint N z hz
  by_cases h2 : z = b
  · rw [if_pos h2] at uz
    rw [if_neg (fun e => cb (e.symm.trans h2)), if_pos h2]
    exact spareDistance full pz da uz (n := 3) (by decide)
  rw [if_neg h2] at uz
  by_cases h3 : z = c
  · rw [if_pos h3] at uz ⊢
    exact spareDistance full pz da uz (n := 2) (by decide)
  · rw [if_neg h3] at uz ⊢
    rw [if_neg h2]
    exact spareDistance full pz da uz (n := 4) (by decide)

/-- Chosen first points `F a b` and mates `T a b`, with the point `H a b` completing
the middle line of each off-row, off-column geodesic. -/
structure Dirs (G : Geometry V) (g : Nat → V) (F H : Nat → Nat → V) (T : Nat → Nat → Nat) : Prop where
  lt : ∀ a b, a < 9 → b < 9 → off a b → T a b < 9 ∧ off a (T a b) ∧ T a b ≠ b
  inv : ∀ a b, a < 9 → b < 9 → off a b → T a (T a b) = b
  side : ∀ a b, a < 9 → b < 9 → off a b → G.Full (g (18+a)) (F a b) (F a (T a b))
  mid : ∀ a b, a < 9 → b < 9 → off a b → G.Full (F a b) (F b a) (H a b)
  val : ∀ a b, a < 9 → b < 9 → off a b → ∀ z, z < 9 →
    G.d (F a b) (g (18+z)) = if z = a then 2 else if z = b then 4 else if z = T a b then 6 else 8

/-- The first point is determined by its distances to the two tips. -/
theorem firstUnique {a b : Nat} (ha : a < 9) (hb : b < 9) (ab : a ≠ b) {u u' : V}
    (h1 : G.d u (g (18+a)) = 2) (h2 : G.d u (g (18+b)) = 4)
    (h1' : G.d u' (g (18+a)) = 2) (h2' : G.d u' (g (18+b)) = 4) : u = u' := by
  have d := tipDist N a b ha hb ab
  obtain ⟨r, hr⟩ := G.route (g (18+a)) (g (18+b))
  have e1 := reuse hr (by omega) (z := u) (by rw [G.symDist (g (18+a)) u]; omega)
  have e2 := reuse hr (by omega) (z := u') (by rw [G.symDist (g (18+a)) u']; omega)
  rw [G.symDist, h1] at e1
  rw [G.symDist, h1'] at e2
  rw [← e1, e2]

omit N in
theorem offSym {a b : Nat} (h : off a b) : off b a := ⟨Ne.symm h.1, Ne.symm h.2⟩

/-- Without a centred transversal the 81-point configuration exists. -/
theorem dirsExist (nc : ¬ Centred G g) : ∃ F H T, Dirs G g F H T := by
  have ex (q : Nat × Nat) : ∃ r : V × Nat, q.1 < 9 → q.2 < 9 → off q.1 q.2 →
      r.2 < 9 ∧ off q.1 r.2 ∧ r.2 ≠ q.2 ∧
      (∀ z, z < 9 → G.d r.1 (g (18+z)) =
        if z = q.1 then 2 else if z = q.2 then 4 else if z = r.2 then 6 else 8) ∧
      ∃ v, G.Full (g (18+q.1)) r.1 v ∧ G.d v (g (18+q.1)) = 2 ∧ G.d v (g (18+r.2)) = 4 := by
    by_cases h : q.1 < 9 ∧ q.2 < 9 ∧ off q.1 q.2
    · obtain ⟨u, v, c, hc, oc, cb, full, hu, hv⟩ := mate N nc h.1 h.2.1 h.2.2
      refine ⟨(u, c), fun _ _ _ => ⟨hc, oc, cb, hu, v, full, ?_, ?_⟩⟩
      · have := hv q.1 h.1; rwa [if_pos rfl] at this
      · have := hv c hc
        rwa [if_neg (fun (e : c = q.1) => oc.1 (by rw [e])), if_pos rfl] at this
    · exact ⟨(g 0, 0), fun h1 h2 h3 => absurd ⟨h1, h2, h3⟩ h⟩
  obtain ⟨R, hR⟩ := Classical.axiomOfChoice ex
  let F (a b : Nat) : V := (R (a, b)).1
  let T (a b : Nat) : Nat := (R (a, b)).2
  have hv (a b) (ha : a < 9) (hb : b < 9) (o : off a b) := (hR (a, b) ha hb o).2.2.2.1
  have lt (a b) (ha : a < 9) (hb : b < 9) (o : off a b) : T a b < 9 ∧ off a (T a b) ∧ T a b ≠ b :=
    ⟨(hR (a, b) ha hb o).1, (hR (a, b) ha hb o).2.1, (hR (a, b) ha hb o).2.2.1⟩
  have two (a b) (ha : a < 9) (hb : b < 9) (o : off a b) :
      G.d (F a b) (g (18+a)) = 2 ∧ G.d (F a b) (g (18+b)) = 4 := by
    have h1 := hv a b ha hb o a ha
    have h2 := hv a b ha hb o b hb
    rw [if_pos rfl] at h1
    rw [if_neg (fun (e : b = a) => o.1 (by rw [e])), if_pos rfl] at h2
    exact ⟨h1, h2⟩
  have side (a b) (ha : a < 9) (hb : b < 9) (o : off a b) :
      G.Full (g (18+a)) (F a b) (F a (T a b)) := by
    obtain ⟨hc, oc, _, _, v, full, v1, v2⟩ := hR (a, b) ha hb o
    have t := two a (T a b) ha hc oc
    have e : v = F a (T a b) := firstUnique N ha hc (fun e => oc.1 (by rw [← e])) v1 v2 t.1 t.2
    rw [← e]; exact full
  have fp (a b) (ha : a < 9) (hb : b < 9) (o : off a b) : G.point (F a b) = true := by
    obtain ⟨L, l, pr⟩ := side a b ha hb o
    exact pointsOf l (pr.mem_iff.mpr (by simp))
  have midEx (q : Nat × Nat) : ∃ h : V, q.1 < 9 → q.2 < 9 → off q.1 q.2 →
      G.Full (F q.1 q.2) (F q.2 q.1) h := by
    by_cases h : q.1 < 9 ∧ q.2 < 9 ∧ off q.1 q.2
    · obtain ⟨ha, hb, o⟩ := h
      have t := two _ _ ha hb o
      have t' := two _ _ hb ha (offSym o)
      have d := tipDist N q.1 q.2 ha hb (fun e => o.1 (by rw [e]))
      obtain ⟨r, hr⟩ := G.route (g (18+q.1)) (g (18+q.2))
      have e1 := reuse hr (by omega) (z := F q.1 q.2) (by rw [G.symDist (g (18+q.1)) (F q.1 q.2)]; omega)
      have e2 := reuse hr (by omega) (z := F q.2 q.1) (by rw [G.symDist (g (18+q.1)) (F q.2 q.1)]; omega)
      rw [G.symDist, t.1] at e1
      rw [G.symDist, t'.2] at e2
      have sg := segment hr (i := 2) (j := 4) (by omega) (by omega)
      rw [e1, e2] at sg
      obtain ⟨h, full⟩ := joinLine (fp _ _ ha hb o) sg
      exact ⟨h, fun _ _ _ => full⟩
    · exact ⟨g 0, fun h1 h2 h3 => absurd ⟨h1, h2, h3⟩ h⟩
  obtain ⟨K, hK⟩ := Classical.axiomOfChoice midEx
  refine ⟨F, fun a b => K (a, b), T, lt, ?_, side, fun a b ha hb o => hK (a, b) ha hb o, hv⟩
  -- the mate relation is an involution
  intro a b ha hb o
  obtain ⟨hc, oc, cb⟩ := lt a b ha hb o
  obtain ⟨hd, od, _⟩ := lt a (T a b) ha hc oc
  have da := tipDist N a b ha hb (fun e => o.1 (by rw [e]))
  have full := side a b ha hb o
  have six : G.d (F a (T a b)) (g (18+b)) = 6 :=
    spareDistance full (tipPoint N b hb) da (two a b ha hb o).2 (n := 3) (by decide)
  have v := hv a (T a b) ha hc oc b hb
  change G.d (F a (T a b)) (g (18+b)) = if b = a then 2 else if b = T a b then 4 else
    if b = T a (T a b) then 6 else 8 at v
  rw [if_neg (fun (e : b = a) => o.1 (by rw [e])), if_neg (Ne.symm cb), six] at v
  by_cases e : b = T a (T a b)
  · exact e.symm
  · rw [if_neg e] at v; omega
end

/-- What the local certificate gives for the grid step. -/
theorem gridOfCertificate (G : Geometry V) (cert : G.LocalCertificate) :
    ∃ g, Nine G g ∧ (Centred G g ∨ ∃ F H T, Dirs G g F H T) := by
  obtain ⟨s, A, B, w, M, bs, _, lM, cen⟩ := G.centerOfCertificate cert
  obtain ⟨g, N⟩ := gridExists bs lM cen
  refine ⟨g, N, ?_⟩
  by_cases c : Centred G g
  · exact Or.inl c
  · exact Or.inr (dirsExist N c)

end GO24.Geometry
#print axioms GO24.Geometry.mate
#print axioms GO24.Geometry.dirsExist
#print axioms GO24.Geometry.gridOfCertificate
