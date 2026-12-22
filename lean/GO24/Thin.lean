import GO24.Transversals
import GO24.ThinData

/-! A centred nine-tip grid completes to a full thin suboctagon of order (2,1).

Labels: `0..41` the grid, `42+a` the second line through tip `a`, `51+a` and `60+a` its points
on the even and odd centre, `69+k` the centre of transversal `k`. -/
namespace GO24.Thin
open Geometry

def isLine (l : Nat) : Bool := decide ((27 ≤ l ∧ l < 51) ∨ (69 ≤ l ∧ l < 75))
/-- The three points of a line label. -/
def pts (l : Nat) : Check.Tri :=
  if l < 42 then Ni.ln (l-27)
  else if l < 51 then (18+(l-42), 51+(l-42), 60+(l-42))
  else let k := l-69
    let b := if k < 3 then 51 else 60
    (b + tr k 0, b + tr k 1, b + tr k 2)

def on (l u : Nat) : Bool := isLine l && ((pts l).1 == u || (pts l).2.1 == u || (pts l).2.2 == u)
def lineLabels : List Nat := (List.range 24).map (27 + ·) ++ (List.range 6).map (69 + ·)
/-- The two lines through each point label. -/
def two (u : Nat) : Nat × Nat :=
  if u < 9 then (27+u/3, 33+u)
  else if u < 18 then (30+(u-9)%3, 33+(u-9))
  else if u < 27 then (33+(u-18), 42+(u-18))
  else if u < 60 then (42+(u-51), 69+ev (u-51))
  else (42+(u-60), 69+od (u-60))
def isPt (u : Nat) : Bool := decide (u < 27 ∨ (51 ≤ u ∧ u < 69))

def M (u v : Nat) : Nat := (distN >>> (4*(75*u+v))) % 16
def cyc (c k : Nat) : Nat := (cyclesN >>> (7*(16*c + k % 16))) % 128
def cert (u v : Nat) : Nat := (certN >>> (15*(75*u+v))) % 32768

def adjB (u v : Nat) : Bool := on u v || on v u
/-- Certified distinct pairs: two points of one line, or the two lines of one point. -/
def neB (u v : Nat) : Bool :=
  (u != v && lineLabels.any fun l => on l u && on l v) ||
  ((List.range 69).any fun p => isPt p && ((two p).1 == u && (two p).2 == v || (two p).1 == v && (two p).2 == u))

theorem cycOK : ((List.range 90).all fun c => isPt (cyc c 0) && (List.range 16).all fun k =>
    adjB (cyc c k) (cyc c (k+1)) && neB (cyc c k) (cyc c (k+2))) = true := by decide +kernel

theorem certOK : ((List.range 75).all fun u => (List.range 75).all fun v =>
    let e := cert u v
    let c := e/256
    let a := e/16%16
    let b := e%16
    decide (c < 90) && cyc c a == u && cyc c b == v && M u v == cycd a b) = true := by decide +kernel

variable {V : Type} {G : Geometry V}

/-- A vertex map with the incidences of the 75-vertex configuration. -/
structure Conf (G : Geometry V) (h : Nat → V) : Prop where
  line : ∀ l, isLine l = true → G.point (h l) = false
  perm : ∀ l, isLine l = true → (G.near (h l)).Perm [h (pts l).1, h (pts l).2.1, h (pts l).2.2]
  ne : ∀ p, p < 69 → isPt p = true → h (two p).1 ≠ h (two p).2

section
variable {h : Nat → V} (K : Conf G h)
include K

theorem Conf.inc {l u : Nat} (o : on l u = true) : h u ∈ G.near (h l) := by
  unfold on at o
  simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at o
  apply (K.perm l o.1).mem_iff.mpr
  rcases o.2 with (e|e)|e <;> simp [e]

theorem Conf.adj {u v : Nat} (o : adjB u v = true) : h v ∈ G.near (h u) := by
  unfold adjB at o
  rw [Bool.or_eq_true] at o
  rcases o with o | o
  · exact K.inc o
  · exact G.undirected _ _ (K.inc o)

theorem Conf.neq {u v : Nat} (o : neB u v = true) : h u ≠ h v := by
  unfold neB at o
  simp only [Bool.or_eq_true, List.any_eq_true, List.mem_range, Bool.and_eq_true, beq_iff_eq,
    bne_iff_ne] at o
  rcases o with ⟨n, l, _, a, b⟩ | ⟨p, hp, ip, ⟨a, b⟩ | ⟨a, b⟩⟩
  · unfold on at a b
    simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at a b
    have nd := (K.perm l a.1).nodup_iff.mp (G.distinct _)
    simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
    obtain ⟨⟨n1, n2⟩, n3, _⟩ := nd
    rcases a.2 with (a|a)|a <;> rcases b.2 with (b|b)|b <;> rw [← a, ← b] at n ⊢
    · exact absurd rfl n
    · exact n1
    · exact n2
    · exact Ne.symm n1
    · exact absurd rfl n
    · exact n3
    · exact Ne.symm n2
    · exact Ne.symm n3
    · exact absurd rfl n
  · rw [← a, ← b]; exact K.ne p hp ip
  · rw [← a, ← b]; exact (K.ne p hp ip).symm

theorem Conf.point (p : Nat) (hp : p < 69) (ip : isPt p = true) : G.point (h p) = true := by
  have fact : ((List.range 69).all fun p => !isPt p || on (two p).1 p) = true := by decide +kernel
  have f := List.all_eq_true.mp fact p (List.mem_range.mpr hp)
  rw [ip] at f
  have o : on (two p).1 p = true := by simpa using f
  have l : isLine (two p).1 = true := by unfold on at o; exact (Bool.and_eq_true _ _ ▸ o).1
  exact pointsOf (K.line _ l) (K.inc o)

/-- All 5625 distances are forced. -/
theorem Conf.dist (u v : Nat) (hu : u < 75) (hv : v < 75) : G.d (h u) (h v) = M u v := by
  have c := certOK
  simp only [List.all_eq_true, List.mem_range, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at c
  obtain ⟨⟨⟨hc, ea⟩, eb⟩, em⟩ := c u hu v hv
  generalize cert u v / 256 = c at *
  generalize ha' : cert u v / 16 % 16 = a at *
  generalize hb' : cert u v % 16 = b at *
  have ha : a < 16 := by omega
  have hb : b < 16 := by omega
  have ok := cycOK
  simp only [List.all_eq_true, List.mem_range, Bool.and_eq_true] at ok
  obtain ⟨p0, ok⟩ := ok c hc
  have md (k : Nat) : cyc c (k % 16) = cyc c k := by unfold cyc; rw [Nat.mod_mod]
  let R : G.Ring true := {
    atV := fun k => h (cyc c k.val)
    color := by
      apply K.point _ _ p0
      have := of_decide_eq_true p0; show cyc c 0 < 69; omega
    edge := fun k => by
      have e := finVal k 1
      rw [show (1 : Fin 16) = ⟨1 % 16, by decide⟩ from rfl, e, md]
      exact K.adj (ok k.val k.isLt).1
    nb := fun k => by
      have e := finVal k 2
      rw [show (2 : Fin 16) = ⟨2 % 16, by decide⟩ from rfl, e, md]
      exact K.neq (ok k.val k.isLt).2 }
  have r := ringCyc R a b ha hb
  have at' (k : Nat) : ringV R k = h (cyc c k) := by
    show h (cyc c (k % 16)) = _
    rw [md]
  rw [at', at', ea, eb] at r
  rw [r, em]
end

/-! ### Thin suboctagons -/

/-- A full suboctagon of order (2,1): a set of vertices containing every point of its lines,
with exactly two of its lines through each of its points, closed under geodesic steps (so its
own distances are those of `G`), and containing an opposite pair. -/
structure ThinSub (G : Geometry V) (S : V → Prop) : Prop where
  full : ∀ L, S L → G.point L = false → ∀ x ∈ G.near L, S x
  order : ∀ x, S x → G.point x = true → ∃ L L', L ≠ L' ∧ L ∈ G.near x ∧ L' ∈ G.near x ∧ S L ∧ S L' ∧
    ∀ K ∈ G.near x, S K → K = L ∨ K = L'
  geodesic : ∀ x y, S x → S y → x ≠ y → ∃ z ∈ G.near x, S z ∧ G.d z y + 1 = G.d x y
  opposite : ∃ x y, S x ∧ S y ∧ G.d x y = 8

theorem conf_thin {h : Nat → V} (K : Conf G h) : ThinSub G (fun x => ∃ u, u < 75 ∧ h u = x) := by
  have split : ∀ u, u < 75 → isLine u = true ∨ (u < 69 ∧ isPt u = true) := by decide
  have ptsLt : ∀ l, l < 75 → isLine l = true → (pts l).1 < 75 ∧ (pts l).2.1 < 75 ∧ (pts l).2.2 < 75 := by
    decide +kernel
  have zeroFact : ((List.range 75).all fun u => M u u == 0) = true := by decide +kernel
  refine ⟨?_, ?_, ?_, ?_⟩
  · rintro _ ⟨l, hl, rfl⟩ lL x hx
    rcases split l hl with il | ⟨h1, h2⟩
    · obtain ⟨a, b, c⟩ := ptsLt l hl il
      have m := (K.perm l il).mem_iff.mp hx
      simp only [List.mem_cons, List.not_mem_nil, or_false] at m
      rcases m with rfl|rfl|rfl
      · exact ⟨_, a, rfl⟩
      · exact ⟨_, b, rfl⟩
      · exact ⟨_, c, rfl⟩
    · rw [K.point l h1 h2] at lL; cases lL
  · rintro _ ⟨p, hp, rfl⟩ pp
    rcases split p hp with il | ⟨h1, h2⟩
    · rw [K.line p il] at pp; cases pp
    have fact : ((List.range 69).all fun p => !isPt p || (decide ((two p).1 < 75 ∧ (two p).2 < 75) &&
        on (two p).1 p && on (two p).2 p && (List.range 75).all fun w =>
          M p w != 1 || w == (two p).1 || w == (two p).2)) = true := by decide +kernel
    have f := List.all_eq_true.mp fact p (List.mem_range.mpr h1)
    rw [h2] at f
    simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true,
      List.mem_range, Bool.or_eq_true, bne_iff_ne, beq_iff_eq] at f
    obtain ⟨⟨⟨⟨l1, l2⟩, o1⟩, o2⟩, only⟩ := f
    refine ⟨_, _, K.ne p h1 h2, G.undirected _ _ (K.inc o1), G.undirected _ _ (K.inc o2),
      ⟨_, l1, rfl⟩, ⟨_, l2, rfl⟩, ?_⟩
    rintro _ near ⟨w, hw, rfl⟩
    have d1 : G.d (h p) (h w) = 1 := by rw [G.symDist]; exact G.firstDist near
    rw [K.dist p w hp hw] at d1
    rcases only w hw with (e|e)|e
    · exact absurd d1 e
    · left; rw [e]
    · right; rw [e]
  · rintro _ _ ⟨u, hu, rfl⟩ ⟨v, hv, rfl⟩ ne
    have fact : ((List.range 75).all fun u => (List.range 75).all fun v => u == v ||
        (List.range 75).any fun w => adjB u w && M w v + 1 == M u v) = true := by decide +kernel
    simp only [List.all_eq_true, List.mem_range, Bool.or_eq_true, beq_iff_eq, List.any_eq_true,
      Bool.and_eq_true] at fact
    rcases fact u hu v hv with e | ⟨w, hw, a, e⟩
    · exact absurd (congrArg h e) ne
    · exact ⟨h w, K.adj a, ⟨w, hw, rfl⟩, by rw [K.dist w v hw hv, K.dist u v hu hv]; exact e⟩
  · have fact : ∃ u, u < 75 ∧ ∃ v, v < 75 ∧ M u v = 8 := ⟨0, by omega, 4, by omega, by decide +kernel⟩
    obtain ⟨u, hu, v, hv, e⟩ := fact
    exact ⟨h u, h v, ⟨u, hu, rfl⟩, ⟨v, hv, rfl⟩, by rw [K.dist u v hu hv]; exact e⟩

/-! ### The configuration exists -/

def lab (g E u v C : Nat → V) (n : Nat) : V :=
  if n < 42 then g n else if n < 51 then E (n-42) else if n < 60 then u (n-51)
  else if n < 69 then v (n-60) else C (n-69)

theorem confExists {g : Nat → V} (N : Nine G g) (cen : Centred G g) : ∃ h, Conf G h := by
  obtain ⟨C, hC⟩ := allCentred N cen
  have trLt : ∀ k, k < 6 → ∀ i, i < 3 → tr k i < 9 ∧ (k < 3 → ev (tr k i) = k) ∧ (3 ≤ k → od (tr k i) = k) := by
    decide
  have trNe : ∀ k, k < 6 → ∀ i, i < 3 → ∀ j, j < 3 → i ≠ j → tr k i ≠ tr k j := by decide
  have ex (a : Nat) : ∃ w : V × V × V, a < 9 → G.point w.1 = false ∧
      (G.near w.1).Perm [g (18+a), w.2.1, w.2.2] ∧ w.1 ≠ g (33+a) ∧ w.2.1 ∈ G.near (C (ev a)) ∧
      w.2.2 ∈ G.near (C (od a)) ∧ G.d w.2.1 (g (18+a)) = 2 ∧ G.d w.2.2 (g (18+a)) = 2 := by
    by_cases ha : a < 9
    · obtain ⟨e1, o1, o2, _, _⟩ := trFact a ha
      obtain ⟨E, u, v, M', a1, a2, a3, a4, a5, a6, a7, a8⟩ :=
        crossAt N ha (Or.inl ⟨rfl, rfl⟩) (hC (ev a) (by omega))
      have c := hC (od a) o2
      have eq : M' = C (od a) := centreUnique N (trLt _ o2 0 (by omega)).1 (trLt _ o2 1 (by omega)).1
        (trNe _ o2 0 (by omega) 1 (by omega) (by omega)) (a8 0 (by omega)) (a8 1 (by omega))
        (c 0 (by omega)) (c 1 (by omega))
      exact ⟨(E, u, v), fun _ => ⟨a1, a2, a3, a4, eq ▸ a5, a6, a7⟩⟩
    · exact ⟨(g 0, g 0, g 0), fun h => absurd h ha⟩
  obtain ⟨w, hw⟩ := Classical.axiomOfChoice ex
  let E (a : Nat) := (w a).1
  let u (a : Nat) := (w a).2.1
  let v (a : Nat) := (w a).2.2
  have lC (k) (hk : k < 6) : G.point (C k) = false := by
    have d := hC k hk 0 (by omega)
    have t := tipPoint N _ (trLt k hk 0 (by omega)).1
    have e := G.parity (C k) (g (18 + tr k 0))
    rw [d, t] at e
    cases h : G.point (C k)
    · rfl
    · exact absurd (e.mpr h) (by omega)
  have lg (n) (h : n < 42) : lab g E u v C n = g n := by unfold lab; rw [if_pos h]
  have lE (a) (h : a < 9) : lab g E u v C (42+a) = E a := by
    unfold lab; rw [if_neg (by omega), if_pos (by omega), show 42+a-42 = a by omega]
  have lu (a) (h : a < 9) : lab g E u v C (51+a) = u a := by
    unfold lab; rw [if_neg (by omega), if_neg (by omega), if_pos (by omega), show 51+a-51 = a by omega]
  have lv (a) (h : a < 9) : lab g E u v C (60+a) = v a := by
    unfold lab; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_pos (by omega),
      show 60+a-60 = a by omega]
  have lc (k) : lab g E u v C (69+k) = C k := by
    unfold lab; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega),
      show 69+k-69 = k by omega]
  have cls (l) (h : isLine l = true) : (∃ j, j < 15 ∧ l = 27+j) ∨ (∃ a, a < 9 ∧ l = 42+a) ∨
      ∃ k, k < 6 ∧ l = 69+k := by
    have h := of_decide_eq_true h
    by_cases h1 : l < 42
    · exact Or.inl ⟨l-27, by omega, by omega⟩
    by_cases h2 : l < 51
    · exact Or.inr (Or.inl ⟨l-42, by omega, by omega⟩)
    · exact Or.inr (Or.inr ⟨l-69, by omega, by omega⟩)
  -- distinct tips give distinct neighbours
  have apart (f : Nat → V) (hf : ∀ a, a < 9 → G.d (f a) (g (18+a)) = 2) (a b) (ha : a < 9) (hb : b < 9)
      (n : a ≠ b) : f a ≠ f b := by
    intro e
    have t := G.triangle (g (18+a)) (f a) (g (18+b))
    have s := G.symDist (g (18+a)) (f a)
    have h1 := hf a ha
    have h2 := hf b hb
    rw [← e] at h2
    have := tipDist N a b ha hb n
    omega
  have two3 (f : Nat → V) (hf : ∀ a, a < 9 → G.d (f a) (g (18+a)) = 2) (k) (hk : k < 6)
      (inc : ∀ i, i < 3 → f (tr k i) ∈ G.near (C k)) :
      (G.near (C k)).Perm [f (tr k 0), f (tr k 1), f (tr k 2)] := by
    have t (i) (hi : i < 3) := (trLt k hk i hi).1
    exact perm3 (lC k hk) (inc 0 (by omega)) (inc 1 (by omega)) (inc 2 (by omega))
      (apart f hf _ _ (t 0 (by omega)) (t 1 (by omega)) (trNe k hk 0 (by omega) 1 (by omega) (by omega)))
      (apart f hf _ _ (t 0 (by omega)) (t 2 (by omega)) (trNe k hk 0 (by omega) 2 (by omega) (by omega)))
      (apart f hf _ _ (t 1 (by omega)) (t 2 (by omega)) (trNe k hk 1 (by omega) 2 (by omega) (by omega)))
  refine ⟨lab g E u v C, ?_, ?_, ?_⟩
  · intro l il
    rcases cls l il with ⟨j, hj, rfl⟩ | ⟨a, ha, rfl⟩ | ⟨k, hk, rfl⟩
    · rw [lg _ (by omega)]; exact N.line j hj
    · rw [lE a ha]; exact (hw a ha).1
    · rw [lc]; exact lC k hk
  · intro l il
    rcases cls l il with ⟨j, hj, rfl⟩ | ⟨a, ha, rfl⟩ | ⟨k, hk, rfl⟩
    · have b : ∀ j, j < 15 → (Ni.ln j).1 < 27 ∧ (Ni.ln j).2.1 < 27 ∧ (Ni.ln j).2.2 < 27 := by decide
      obtain ⟨b1, b2, b3⟩ := b j hj
      rw [show pts (27+j) = Ni.ln j by unfold pts; rw [if_pos (by omega), show 27+j-27 = j by omega],
        lg _ (by omega), lg _ (by omega), lg _ (by omega), lg _ (by omega)]
      exact N.perm j hj
    · rw [show pts (42+a) = (18+a, 51+a, 60+a) by
        unfold pts; rw [if_neg (by omega), if_pos (by omega), show 42+a-42 = a by omega]]
      simp only
      rw [lE a ha, lg _ (by omega), lu a ha, lv a ha]
      exact (hw a ha).2.1
    · have t (i) (hi : i < 3) := trLt k hk i hi
      by_cases l3 : k < 3
      · rw [show pts (69+k) = (51+tr k 0, 51+tr k 1, 51+tr k 2) by
          unfold pts; rw [if_neg (by omega), if_neg (by omega), show 69+k-69 = k by omega]
          simp only [if_pos l3]]
        simp only
        rw [lc, lu _ (t 0 (by omega)).1, lu _ (t 1 (by omega)).1, lu _ (t 2 (by omega)).1]
        apply two3 u (fun a ha => (hw a ha).2.2.2.2.2.1) k hk
        intro i hi
        have := (hw _ (t i hi).1).2.2.2.1
        rwa [(t i hi).2.1 l3] at this
      · rw [show pts (69+k) = (60+tr k 0, 60+tr k 1, 60+tr k 2) by
          unfold pts; rw [if_neg (by omega), if_neg (by omega), show 69+k-69 = k by omega]
          simp only [if_neg l3]]
        simp only
        rw [lc, lv _ (t 0 (by omega)).1, lv _ (t 1 (by omega)).1, lv _ (t 2 (by omega)).1]
        apply two3 v (fun a ha => (hw a ha).2.2.2.2.2.2) k hk
        intro i hi
        have := (hw _ (t i hi).1).2.2.2.2.1
        rwa [(t i hi).2.2 (by omega)] at this
  · intro p hp ip
    have ip := of_decide_eq_true ip
    -- a second tip line is not a centre
    have eC (a k) (ha : a < 9) (hk : k < 6) (i) (hi : i < 3) (e : tr k i = a) : E a ≠ C k := by
      intro h
      have c := hC k hk i hi
      rw [e, ← h] at c
      have m := (hw a ha).2.1.mem_iff.mpr (show g (18+a) ∈ _ by simp)
      have := G.firstDist m
      have := G.symDist (E a) (g (18+a))
      change G.d (g (18+a)) (E a) = 1 at *
      omega
    unfold two
    by_cases h1 : p < 9
    · rw [if_pos h1]; simp only
      rw [lg _ (by omega), lg _ (by omega)]; exact (N.neRow p h1).symm
    rw [if_neg h1]
    by_cases h2 : p < 18
    · rw [if_pos h2]; simp only
      rw [lg _ (by omega), lg _ (by omega)]; exact (N.neCol (p-9) (by omega)).symm
    rw [if_neg h2]
    by_cases h3 : p < 27
    · rw [if_pos h3]; simp only
      rw [lg _ (by omega), lE _ (by omega)]; exact (hw (p-18) (by omega)).2.2.1.symm
    rw [if_neg h3]
    by_cases h4 : p < 60
    · rw [if_pos h4]; simp only
      have f := trFact (p-51) (by omega)
      rw [lE _ (by omega), lc]
      exact eC _ _ (by omega) (by omega) ((p-51)/3) (by omega) f.2.2.2.1
    · rw [if_neg h4]; simp only
      have f := trFact (p-60) (by omega)
      rw [lE _ (by omega), lc]
      exact eC _ _ (by omega) f.2.2.1 ((p-60)/3) (by omega) f.2.2.2.2

/-- Item 6: a centred nine-tip grid lies in a full suboctagon of order (2,1). -/
theorem thinOf {g : Nat → V} (N : Nine G g) (cen : Centred G g) : ∃ S, ThinSub G S := by
  obtain ⟨h, K⟩ := confExists N cen
  exact ⟨_, conf_thin K⟩

end GO24.Thin
#print axioms GO24.Thin.thinOf
