import GO24.Score
import GO24.PointSys
import GO24.LineSys
import GO24.Certificate

/-! Item 3: the checker's score of a real observer triple is `ps` / `ls`. -/
namespace GO24.Geometry
open Check
variable {V : Type} {G : Geometry V}

section sums
open Classical
variable {A B : Type}

theorem totalFlat (f : B → Int) (g : A → List B) : ∀ l : List A,
    total f (l.flatMap g) = total (fun a => total f (g a)) l
  | [] => rfl
  | a :: l => by rw [List.flatMap_cons, appendTotal, totalFlat f g l]; rfl

theorem totalMap (f : B → Int) (g : A → B) : ∀ l : List A,
    total f (l.map g) = total (fun a => f (g a)) l
  | [] => rfl
  | a :: l => by rw [List.map_cons, total, totalMap f g l]; rfl

theorem depositEq (xs : List A) (nd : xs.Nodup) (f : A → Int) (y : A) :
    deposit xs f y = if y ∈ xs then f y else 0 := by
  unfold deposit
  split
  · next h =>
    rw [← delta xs nd y h (f y)]
    exact agree _ _ _ fun x _ => by
      by_cases e : x = y
      · subst e; simp
      · rw [if_neg e, if_neg (Ne.symm e)]
  · next h =>
    rw [agree _ _ (fun _ => 0) fun x hx => if_neg fun (e : x = y) => h (e ▸ hx), constant]; simp

/-- A sum over `xs` supported on the duplicate-free sublist `L`. -/
theorem totalSupport (xs L : List A) (nx : xs.Nodup) (nl : L.Nodup) (all : ∀ x, x ∈ xs)
    (P : A → Prop) [DecidablePred P] (iff : ∀ x, P x ↔ x ∈ L) (f : A → Int) :
    total (fun x => if P x then f x else 0) xs = total f L := by
  rw [← collect nx L (fun x _ => all x) f]
  exact agree _ _ _ fun x _ => by
    rw [depositEq L nl]; by_cases h : x ∈ L <;> simp [h, iff]
end sums

section sys
variable {W : Array Word} {lines : Array Tri} {n0 : Nat} {f : Nat → V} {wd : V → Word}

/-- Real contribution of point `z` on line `H`. -/
noncomputable def realLoc (G : Geometry V) (N : Nat) (f : Nat → V) (v : V → Nat → Int) (H z : V) : Int :=
  total (fun y => if 0 < G.d z (f y) ∧ G.d z (f y) < 8 then
    contribution G z (f y) (v z y) H else 0) (List.range N)

open Classical in
/-- The correction terms attached to a word system. -/
theorem termsExist (G : Geometry V) (N : Nat) (f : Nat → V) (v : V → Nat → Int) :
    ∃ ts : List (Term G), ∀ H a b c, G.point H = false → (G.near H).Perm [a, b, c] →
      correction ts H = realLoc G N f v H a + (realLoc G N f v H b + realLoc G N f v H c) := by
  obtain ⟨U, nd, all⟩ := G.finite
  let one (z : V) (y : Nat) : List (Term G) :=
    if h : G.point z = true ∧ 0 < G.d z (f y) ∧ G.d z (f y) < 8 then
      [⟨z, f y, v z y, h.1, h.2.1, h.2.2⟩] else []
  refine ⟨U.flatMap fun z => (List.range N).flatMap (one z), ?_⟩
  intro H a b c line ord
  have ndl : [a, b, c].Nodup := ord.nodup_iff.mp (G.distinct H)
  have iff (z : V) : H ∈ G.near z ↔ z ∈ [a, b, c] :=
    ⟨fun h => ord.mem_iff.mp (G.undirected _ _ h), fun h => G.undirected _ _ (ord.mem_iff.mpr h)⟩
  have key : correction (U.flatMap fun z => (List.range N).flatMap (one z)) H =
      total (realLoc G N f v H) [a, b, c] := by
    unfold correction
    rw [totalFlat, ← totalSupport U [a, b, c] nd ndl all (fun z => H ∈ G.near z) iff]
    apply agree
    intro z _
    rw [totalFlat]
    by_cases hz : H ∈ G.near z
    · rw [if_pos hz]
      have pz := pointsOf line (G.undirected _ _ hz)
      apply agree
      intro y _
      by_cases act : 0 < G.d z (f y) ∧ G.d z (f y) < 8
      · simp only [one, dif_pos (And.intro pz act), if_pos act, total]
        rw [depositEq _ (G.distinct z), if_pos hz]; omega
      · have : ¬ (G.point z = true ∧ 0 < G.d z (f y) ∧ G.d z (f y) < 8) := fun h => act h.2
        simp only [one, dif_neg this, if_neg act, total]
    · rw [if_neg hz, agree _ _ (fun _ => 0), constant]; · simp
      intro y _
      simp only [one]
      split
      · simp only [total]; rw [depositEq _ (G.distinct z), if_neg hz]; rfl
      · rfl
  rw [key]; simp only [total]; omega

variable (S : WordSys W lines n0 f wd G)
include S

theorem locReal (tab : Std.HashMap Word (Array Int)) {H z : V} (line : G.point H = false)
    (hz : z ∈ G.near H) :
    loc (n0 + lines.size) (heights (wd z) lines) (look tab (wd z)) (realMaskW lines n0 f G z H) =
      realLoc G (n0 + lines.size) f (fun z y => (look tab (wd z))[y]!) H z := by
  have pz := pointsOf line hz
  unfold loc realLoc
  apply agree
  intro y hy
  have hy := List.mem_range.mp hy
  rw [S.hgt z pz y hy, G.symDist (f y) z]
  by_cases act : 0 < G.d z (f y) ∧ G.d z (f y) < 8
  · rw [if_pos act, if_pos act]
    have bit : (realMaskW lines n0 f G z H).testBit y = decide (G.d H (f y) < G.d z (f y)) := by
      rw [realMaskW, foldMask, G.symDist (f y) z]
      simp [hy, act.2]
    rw [bit]; unfold contribution
    by_cases c : G.d H (f y) < G.d z (f y) <;> simp [c]
  · rw [if_neg act, if_neg act]

/-- Generic alignment: a verified certificate bounds the real score of every line. -/
theorem boundReal (A K B : Int) (tab : Std.HashMap Word (Array Int))
    (pats : Std.HashMap (Nat × Nat × Nat) Int) (cyc : List (List Nat))
    (ok : certOK W lines (n0 + lines.size) A K B tab pats cyc = true) {H : V}
    (line : G.point H = false) :
    ∃ a b c, (G.near H).Perm [a, b, c] ∧
      (anc A (wd a) + realLoc G (n0 + lines.size) f (fun z y => (look tab (wd z))[y]!) H a) +
      (anc A (wd b) + realLoc G (n0 + lines.size) f (fun z y => (look tab (wd z))[y]!) H b) +
      (anc A (wd c) + realLoc G (n0 + lines.size) f (fun z y => (look tab (wd z))[y]!) H c) +
      K * total (fun q => weightOf pats ([a, b, c].map fun z => q.map fun i => (wd z)[i]!)) cyc ≤ B := by
  obtain ⟨a, b, c, ord, _, mem⟩ := everyLineW S line
  refine ⟨a, b, c, ord, ?_⟩
  have ha : a ∈ G.near H := ord.mem_iff.mpr (by simp)
  have hb : b ∈ G.near H := ord.mem_iff.mpr (by simp)
  have hc : c ∈ G.near H := ord.mem_iff.mpr (by simp)
  obtain ⟨_, la, wa⟩ := canonW_spec S a (pointsOf line ha)
  obtain ⟨_, lb, wb⟩ := canonW_spec S b (pointsOf line hb)
  obtain ⟨_, lc, wc⟩ := canonW_spec S c (pointsOf line hc)
  have h := List.all_eq_true.mp ok _ (Array.mem_toList.mpr mem)
  have h := of_decide_eq_true h
  obtain ⟨i0, i1, i2⟩ := realObsW_idx W lines wd a b c
  obtain ⟨k0, k1, k2⟩ := realObsW_mask W lines wd a b c
  have i0 : (realObsW W lines wd a b c).i = canonW W wd a := i0
  have i1 : (realObsW W lines wd a b c).j = canonW W wd b := i1
  have i2 : (realObsW W lines wd a b c).k = canonW W wd c := i2
  unfold scoreO at h
  rw [i0, i1, i2, k0, k1, k2, maskRealW S line ord (by simp), maskRealW S line ord (by simp),
    maskRealW S line ord (by simp)] at h
  simp only [mapGet W _ _ la, mapGet W _ _ lb, mapGet W _ _ lc, wa, wb, wc] at h
  rw [locReal S tab line ha, locReal S tab line hb, locReal S tab line hc] at h
  have rows : total (fun q => weightOf pats ([a, b, c].map fun z => q.map fun i => (wd z)[i]!)) cyc =
      total (fun q => patOf pats (srt (rowOf cyc (wd a))[q]! (rowOf cyc (wd b))[q]! (rowOf cyc (wd c))[q]!))
        (List.range cyc.length) := by
    have idx : (List.range cyc.length).map (fun q => cyc[q]!) = cyc := by
      apply List.ext_getElem (by simp)
      intro i h1 h2; simp [getElem!_pos, h2]
    conv => lhs; rw [← idx]
    rw [totalMap]
    apply agree
    intro q hq
    have hq := List.mem_range.mp hq
    have r (w : Word) : (rowOf cyc w)[q]! = enc (cyc[q]!.map fun i => w[i]!) := by
      unfold rowOf
      rw [getElem!_pos _ q (by simpa using hq), getElem!_pos cyc q hq]; simp
    rw [r, r, r]; rfl
  rw [rows]; exact h

end sys

/-! ### Sums over marked apartments are sums over ordered pairs of arms -/

theorem armPairs_mem (n r s : Nat) : (r, s) ∈ armPairs n ↔ r < n ∧ s < n ∧ r ≠ s := by
  simp [armPairs]

theorem markExt {b : Bool} {m m' : G.Mark b} (h1 : m.x = m'.x) (h2 : m.t = m'.t) (h3 : m.u = m'.u)
    (h4 : m.v = m'.v) : m = m' := by cases m; cases m'; simp_all

open Classical in
theorem blockArms {b b' : Bool} {n : Nat} {x t : V} {p : Nat → Nat → V}
    (rt : ∀ r, r < n → G.Route x t (p r)) (opp : G.d x t = 8) (px : G.point x = b)
    (diff : ∀ r s, r < n → s < n → r ≠ s → p r 1 ≠ p s 1)
    (cover : ∀ u ∈ G.near x, ∃ r, r < n ∧ p r 1 = u) (nd : (armPairs n).Nodup)
    (M : List (G.Mark b')) (nM : M.Nodup) (aM : ∀ m, m ∈ M)
    (φ : G.Mark b' → G.Mark b) (ψ : G.Mark b → G.Mark b') (l : ∀ m, ψ (φ m) = m) (r : ∀ m, φ (ψ m) = m)
    (g : G.Mark b → Int) (gg : Nat → Nat → Int)
    (h : ∀ i j (hi : i < n) (hj : j < n) (ne : i ≠ j),
      g (readMark (mkRing (rt i hi) (rt j hj) opp (diff i j hi hj ne) px)) = gg i j) :
    total (fun m => if key (φ m) = (x, t) then g (φ m) else 0) M =
      total (fun q => gg q.1 q.2) (armPairs n) := by
  have pm (q : {q // q ∈ armPairs n}) := (armPairs_mem n q.1.1 q.1.2).mp q.2
  let mk (q : {q // q ∈ armPairs n}) : G.Mark b :=
    readMark (mkRing (rt q.1.1 (pm q).1) (rt q.1.2 (pm q).2.1) opp
      (diff q.1.1 q.1.2 (pm q).1 (pm q).2.1 (pm q).2.2) px)
  have fx (q : {q // q ∈ armPairs n}) : (mk q).x = x := by
    show pairV (p q.1.1) (p q.1.2) 0 = x
    rw [pairLo _ _ 0 (by omega)]
    exact (rt _ ((armPairs_mem n q.1.1 q.1.2).mp q.2).1).start
  have ft (q : {q // q ∈ armPairs n}) : (mk q).t = t := by
    show pairV (p q.1.1) (p q.1.2) 8 = t
    rw [pairLo _ _ 8 (by omega)]
    exact routeEnd (rt _ ((armPairs_mem n q.1.1 q.1.2).mp q.2).1) opp
  have fu (q : {q // q ∈ armPairs n}) : (mk q).u = p q.1.1 1 := by
    show pairV (p q.1.1) (p q.1.2) 1 = _
    exact pairLo _ _ 1 (by omega)
  have fv (q : {q // q ∈ armPairs n}) : (mk q).v = p q.1.2 1 := by
    show pairV (p q.1.1) (p q.1.2) 15 = _
    exact pairHi _ _ 15 (by omega) (by omega)
  have inj1 (i j : Nat) (hi : i < n) (hj : j < n) (e : p i 1 = p j 1) : i = j :=
    Classical.byContradiction fun ne => diff i j hi hj ne e
  have nL : ((armPairs n).attach.map mk).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    have na : (armPairs n).attach.Nodup := by
      have := nd; rw [← List.attach_map_subtype_val (armPairs n)] at this
      exact (List.pairwise_map.mp this).imp fun h e => h (congrArg _ e)
    apply na.imp
    intro q q' ne e
    have hq := (armPairs_mem n q.1.1 q.1.2).mp q.2
    have hq' := (armPairs_mem n q'.1.1 q'.1.2).mp q'.2
    have e1 := congrArg Mark.u e
    have e2 := congrArg Mark.v e
    rw [fu, fu] at e1; rw [fv, fv] at e2
    exact ne (Subtype.ext (Prod.ext (inj1 _ _ hq.1 hq'.1 e1) (inj1 _ _ hq.2.1 hq'.2.1 e2)))
  have nφ : (M.map φ).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    exact nM.imp fun h e => h ((l _).symm.trans ((congrArg ψ e).trans (l _)))
  have iff (m : G.Mark b) : key m = (x, t) ↔ m ∈ (armPairs n).attach.map mk := by
    constructor
    · intro e
      have ex : m.x = x := congrArg Prod.fst e
      have et : m.t = t := congrArg Prod.snd e
      obtain ⟨i, hi, ei⟩ := cover m.u (ex ▸ m.left)
      obtain ⟨j, hj, ej⟩ := cover m.v (ex ▸ m.right)
      have ne : i ≠ j := fun e => m.diff (by rw [← ei, ← ej, e])
      refine List.mem_map.mpr ⟨⟨(i, j), (armPairs_mem n i j).mpr ⟨hi, hj, ne⟩⟩, List.mem_attach _ _, ?_⟩
      exact markExt (by rw [fx, ex]) (by rw [ft, et]) (by rw [fu, ei]) (by rw [fv, ej])
    · intro hm
      obtain ⟨q, _, rfl⟩ := List.mem_map.mp hm
      exact Prod.ext (fx q) (ft q)
  rw [← totalMap (fun m => if key m = (x, t) then g m else 0) φ M,
    totalSupport (M.map φ) _ nφ nL (fun m => List.mem_map.mpr ⟨ψ m, aM _, r m⟩) _ iff g, totalMap]
  conv => rhs; rw [← List.attach_map_subtype_val (armPairs n)]
  rw [totalMap]
  apply agree
  intro q _
  have hq := (armPairs_mem n q.1.1 q.1.2).mp q.2
  exact h _ _ hq.1 hq.2.1 hq.2.2

/-- Routes from `x` to `t` through every neighbour of `x`. -/
theorem allArms {x t : V} (opp : G.d x t = 8) :
    ∃ p : Nat → Nat → V, (∀ r, r < (G.near x).length → G.Route x t (p r)) ∧
      (∀ r s, r < (G.near x).length → s < (G.near x).length → r ≠ s → p r 1 ≠ p s 1) ∧
      (∀ u ∈ G.near x, ∃ r, r < (G.near x).length ∧ p r 1 = u) := by
  have ex (r : Nat) : ∃ q : Nat → V, ∀ h : r < (G.near x).length, G.Route x t q ∧ q 1 = (G.near x)[r] := by
    by_cases h : r < (G.near x).length
    · obtain ⟨q, a, e⟩ := G.oppositeStart opp (List.getElem_mem h)
      exact ⟨q, fun _ => ⟨a, e⟩⟩
    · exact ⟨fun _ => x, fun h' => absurd h' h⟩
  obtain ⟨p, hp⟩ := Classical.axiomOfChoice ex
  refine ⟨p, fun r h => (hp r h).1, ?_, ?_⟩
  · intro r s hr hs ne e
    rw [(hp r hr).2, (hp s hs).2] at e
    rcases Nat.lt_or_gt_of_ne ne with lt | lt
    · exact (List.pairwise_iff_getElem.mp (G.distinct x)) r s hr hs lt e
    · exact (List.pairwise_iff_getElem.mp (G.distinct x)) s r hs hr lt e.symm
  · intro u hu
    obtain ⟨r, h, e⟩ := List.mem_iff_getElem.mp hu
    exact ⟨r, h, (hp r h).2.trans e⟩

/-- The three words of a ring, in the order `[a, b, c]` of the points of `H`. -/
theorem weightTrace (pats : Std.HashMap (Nat × Nat × Nat) Int) {H a b c : V} (line : G.point H = false)
    (ord : (G.near H).Perm [a, b, c]) (R : G.Ring true) (w : V → List Nat)
    (hw : ∀ z, [0,2,4,6,8,10,12,14].map (fun i : Fin 16 => G.d z (R.atV i) / 2) = w z) :
    weightOf pats (traceWords R H) = weightOf pats ([a, b, c].map w) := by
  have e : w = fun z => [0,2,4,6,8,10,12,14].map (fun i : Fin 16 => G.d z (R.atV i) / 2) :=
    funext fun z => (hw z).symm
  rw [e]
  apply weightOf_perm pats (ord.map _)
  rw [List.length_map, G.degree, line]; rfl

theorem realWordGet (f : Nat → V) (z : V) (n i : Nat) (h : i < n) :
    (realWord G f z n)[i]! = G.d (f i) z / 2 := by
  rw [getElem!_pos _ i (by simp [realWord]; omega)]; simp [realWord]

attribute [local irreducible] Check.pointWords Check.lineWords Check.patterns Check.weightTable

open Classical in
/-- Item 3, point side. -/
theorem pointBound (ok : pointOK () = true) (M : List (G.Mark true)) (nM : M.Nodup) (aM : ∀ m, m ∈ M)
    (d : V × V) (px : G.point d.1 = true) (opp : G.d d.1 d.2 = 8) :
    ∃ ts : List (Term G), ∀ H, G.point H = false →
      ps M (weightOf patterns) (fun _ => ts) d H ≤ 3288 := by
  obtain ⟨x, t⟩ := d
  simp only at px opp
  obtain ⟨p, rt, diff, cover⟩ := allArms opp
  have len : (G.near x).length = 5 := by rw [G.degree, px]; rfl
  rw [len] at rt diff cover
  have S := pointSys rt opp px diff
  obtain ⟨ts, hts⟩ := termsExist G 57 (fanV G x t p)
    (fun z y => (look (weightTable true).1 (fullWord G x t z p))[y]!)
  refine ⟨ts, fun H line => ?_⟩
  have sz : 37 + (fan 5).size = 57 := by rw [fanSize]
  have B := boundReal S 600000000 600 3288 (weightTable true).1 patterns pointCyc (by rw [sz]; exact ok) line
  rw [sz] at B
  obtain ⟨a, b, c, ord, B⟩ := B
  have ndl : [a, b, c].Nodup := ord.nodup_iff.mp (G.distinct H)
  have an (z : V) (pz : G.point z = true) :
      anc 600000000 (fullWord G x t z p) = if x = z then 600000000 else 0 := by
    unfold anc
    rw [← fanWord, realWordGet _ _ _ _ (by omega)]
    show (if G.d x z / 2 = 0 then _ else _) = _
    by_cases e : x = z
    · subst e; rw [(G.zero _ _).mpr rfl, if_pos rfl, if_pos rfl]
    · have := (G.parity x z).mpr (by rw [px, pz])
      have : G.d x z ≠ 0 := fun h => e ((G.zero _ _).mp h)
      rw [if_neg e, if_neg (by omega)]
  have pp (z : V) (h : z ∈ [a, b, c]) : G.point z = true := pointsOf line (ord.mem_iff.mpr h)
  rw [an a (pp a (by simp)), an b (pp b (by simp)), an c (pp c (by simp))] at B
  have dep : deposit (G.near x) (fun _ => (600000000 : Int)) H =
      total (fun z => if x = z then (600000000 : Int) else 0) [a, b, c] := by
    rw [depositEq _ (G.distinct x)]
    by_cases hH : H ∈ G.near x
    · rw [if_pos hH, delta _ ndl x (ord.mem_iff.mp (G.undirected _ _ hH))]
    · rw [if_neg hH, agree _ _ (fun _ => 0), constant]; · simp
      intro z hz
      exact if_neg fun (e : x = z) => hH (G.undirected _ _ (e ▸ ord.mem_iff.mpr hz))
  have fw (z : V) (k : Nat) (hk : k < 37) : (fullWord G x t z p)[k]! = G.d z (fanV G x t p k) / 2 := by
    rw [← fanWord, realWordGet _ _ _ _ hk, G.symDist]
  have blk : block M key (fun m => weightOf patterns (pointWords m H)) (x, t) =
      total (fun q => weightOf patterns ([a, b, c].map fun z => q.map fun i => (fullWord G x t z p)[i]!))
        pointCyc := by
    unfold block pointCyc
    rw [totalMap]
    refine Eq.trans ?_ (blockArms rt opp px diff cover (by decide) M nM aM id id (fun _ => rfl)
      (fun _ => rfl) (fun m => weightOf patterns (pointWords m H))
      (fun r s => weightOf patterns ([a, b, c].map fun z =>
        [0, 7*r+2, 7*r+3, 7*r+4, 1, 7*s+4, 7*s+3, 7*s+2].map fun i => (fullWord G x t z p)[i]!)) ?_)
    · apply agree; intro m _; by_cases e : key m = (x, t) <;> simp [e]
    intro i j hi hj ne
    show weightOf patterns (traceWords (buildRing (readMark _)) H) = _
    rw [buildRead]
    apply weightTrace patterns line ord
    intro z
    have f0 : fanV G x t p 0 = x := by simp [fanV]
    have f1 : fanV G x t p 1 = t := by simp [fanV]
    have fa (r k : Nat) (hr : r < 5) (hk : k < 3) : fanV G x t p (7*r+2+k) = p r (2*k+2) := by
      rw [show 7*r+2+k = 2+7*r+k by omega, fanArm rt opp px r k hr (by omega), if_pos hk]
    have s0 := pairLo (p i) (p j) 0 (by omega)
    rw [(rt i hi).start] at s0
    have s8 := pairLo (p i) (p j) 8 (by omega)
    rw [routeEnd (rt i hi) opp] at s8
    show [G.d z (pairV (p i) (p j) 0) / 2, G.d z (pairV (p i) (p j) 2) / 2,
      G.d z (pairV (p i) (p j) 4) / 2, G.d z (pairV (p i) (p j) 6) / 2,
      G.d z (pairV (p i) (p j) 8) / 2, G.d z (pairV (p i) (p j) 10) / 2,
      G.d z (pairV (p i) (p j) 12) / 2, G.d z (pairV (p i) (p j) 14) / 2] = _
    simp only [List.map_cons, List.map_nil]
    rw [fw z 0 (by omega), fw z 1 (by omega), fw z (7*i+2) (by omega), fw z (7*i+3) (by omega),
      fw z (7*i+4) (by omega), fw z (7*j+2) (by omega), fw z (7*j+3) (by omega), fw z (7*j+4) (by omega),
      f0, f1, fa i 0 hi (by omega), fa i 1 hi (by omega), fa i 2 hi (by omega), fa j 0 hj (by omega),
      fa j 1 hj (by omega), fa j 2 hj (by omega), s0, s8, pairLo _ _ 2 (by omega), pairLo _ _ 4 (by omega),
      pairLo _ _ 6 (by omega), pairHi _ _ 10 (by omega) (by omega), pairHi _ _ 12 (by omega) (by omega),
      pairHi _ _ 14 (by omega) (by omega)]
  unfold ps
  rw [hts H a b c line ord, dep, blk]
  simp only [total]
  omega

/-- The reversed route. -/
theorem routeRev {X Y : V} {p : Nat → V} (rt : G.Route X Y p) (opp : G.d X Y = 8) :
    G.Route Y X (fun i => p (8 - i)) := by
  have o : G.d Y X = 8 := by rw [G.symDist]; exact opp
  refine ⟨routeEnd rt opp, ?_, ?_⟩
  · intro i hi
    rw [o] at hi ⊢
    have := routeSeg rt opp 0 (8 - i) (by omega) (by omega)
    rw [if_pos (by omega), rt.start, G.symDist] at this
    show G.d (p (8 - i)) X + i = 8
    omega
  · intro i hi
    rw [o] at hi
    have := G.undirected _ _ (routeEdge rt opp (7 - i) (by omega))
    rwa [show 7 - i + 1 = 8 - i by omega, show 7 - i = 8 - (i + 1) by omega] at this

theorem add2 {a b c d : Int} (h : a = b) (k : c = d) : a + c = b + d := by rw [h, k]

theorem thIndex : ∀ r, r < 3 → ∀ k, k < 4 →
    Th.spare (7*r+k) = false ∧ Th.armOf (7*r+k) = r ∧ Th.posOf (7*r+k) = 2*k+1 := by decide

set_option maxHeartbeats 2000000 in
open Classical in
/-- Item 3, line side, for three fixed routes with no seventh point. -/
theorem lineBound (ok : lineOK () = true) (M : List (G.Mark true)) (nM : M.Nodup) (aM : ∀ m, m ∈ M)
    {X Y : V} (lx : G.point X = false) (opp : G.d X Y = 8) (P : Nat → Nat → V)
    (rt : ∀ r, r < 3 → G.Route X Y (P r)) (diff : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 1 ≠ P s 1)
    (cover : ∀ u ∈ G.near X, ∃ r, r < 3 ∧ P r 1 = u)
    (noSev : ∀ z, G.point z = true →
      ¬ ∀ r, r < 3 → G.d (thSp G P r 0) z = 6 ∧ G.d (thSp G P r 2) z = 6) :
    ∃ ts : List (Term G), ∀ H, G.point H = false →
      ls M (weightOf patterns) (fun _ => ts) (X, Y) H ≤ 3720 := by
  have S := lineSys rt opp lx diff noSev
  obtain ⟨ts, hts⟩ := termsExist G 21 (thV G P)
    (fun z y => (look (weightTable false).1 (realWord G (thV G P) z 21))[y]!)
  refine ⟨ts, fun H line => ?_⟩
  obtain ⟨a, b, c, ord, B⟩ := boundReal S 0 (-1000) 3720 (weightTable false).1 patterns lineCyc ok line
  have an (w : Word) : anc 0 w = 0 := by unfold anc; split <;> rfl
  rw [an, an, an] at B
  have fw (z : V) (r k : Nat) (hr : r < 3) (hk : k < 4) :
      (realWord G (thV G P) z 21)[7*r+k]! = G.d z (P r (2*k+1)) / 2 := by
    obtain ⟨e1, e2, e3⟩ := thIndex r hr k hk
    rw [realWordGet _ _ _ _ (by omega), G.symDist]
    unfold thV; rw [e1, e2, e3]; rfl
  -- one block, for routes `Q` from `X'` to `Y'`
  have one {X' Y' : V} (Q : Nat → Nat → V) (lx' : G.point X' = false) (opp' : G.d X' Y' = 8)
      (rt' : ∀ r, r < 3 → G.Route X' Y' (Q r)) (diff' : ∀ r s, r < 3 → s < 3 → r ≠ s → Q r 1 ≠ Q s 1)
      (cover' : ∀ u ∈ G.near X', ∃ r, r < 3 ∧ Q r 1 = u) :
      total (fun m => if key (toLine m) = (X', Y') then weightOf patterns (lineWords (toLine m) H) else 0) M =
        total (fun q => weightOf patterns ([a, b, c].map fun z =>
          [G.d z (Q q.1 1) / 2, G.d z (Q q.1 3) / 2, G.d z (Q q.1 5) / 2, G.d z (Q q.1 7) / 2,
           G.d z (Q q.2 7) / 2, G.d z (Q q.2 5) / 2, G.d z (Q q.2 3) / 2, G.d z (Q q.2 1) / 2]))
          (armPairs 3) := by
    apply blockArms rt' opp' lx' diff' cover' (by decide) M nM aM toLine toPoint pointRound lineRound
      (fun m => weightOf patterns (lineWords m H))
      (fun r s => weightOf patterns ([a, b, c].map fun z =>
          [G.d z (Q r 1) / 2, G.d z (Q r 3) / 2, G.d z (Q r 5) / 2, G.d z (Q r 7) / 2,
           G.d z (Q s 7) / 2, G.d z (Q s 5) / 2, G.d z (Q s 3) / 2, G.d z (Q s 1) / 2]))
    intro i j hi hj ne
    show weightOf patterns (traceWords (forward (buildRing (readMark _))) H) = _
    rw [buildRead]
    apply weightTrace patterns line ord
    intro z
    show [G.d z (pairV (Q i) (Q j) 1) / 2, G.d z (pairV (Q i) (Q j) 3) / 2,
      G.d z (pairV (Q i) (Q j) 5) / 2, G.d z (pairV (Q i) (Q j) 7) / 2,
      G.d z (pairV (Q i) (Q j) 9) / 2, G.d z (pairV (Q i) (Q j) 11) / 2,
      G.d z (pairV (Q i) (Q j) 13) / 2, G.d z (pairV (Q i) (Q j) 15) / 2] = _
    rw [pairLo _ _ 1 (by omega), pairLo _ _ 3 (by omega), pairLo _ _ 5 (by omega), pairLo _ _ 7 (by omega),
      pairHi _ _ 9 (by omega) (by omega), pairHi _ _ 11 (by omega) (by omega),
      pairHi _ _ 13 (by omega) (by omega), pairHi _ _ 15 (by omega) (by omega)]
  have oppR : G.d Y X = 8 := by rw [G.symDist]; exact opp
  have ly : G.point Y = false := by
    rw [← routeEnd (rt 0 (by omega)) opp, routeColorB (rt 0 (by omega)) opp 8 (by omega), if_pos (by omega), lx]
  have d7 : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 7 ≠ P s 7 := by
    intro r s hr hs ne e
    have := (G.apartment (rt r hr) (rt s hs) opp (diff r s hr hs ne)).meet 7 7 (by omega) (by omega) e
    omega
  have cov7 : ∀ u ∈ G.near Y, ∃ r, r < 3 ∧ P r 7 = u := by
    have m (r : Nat) (hr : r < 3) : P r 7 ∈ G.near Y := by
      have := G.undirected _ _ (routeEdge (rt r hr) opp 7 (by omega))
      rwa [routeEnd (rt r hr) opp] at this
    have pm := perm3 ly (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
      (d7 0 1 (by omega) (by omega) (by omega)) (d7 0 2 (by omega) (by omega) (by omega))
      (d7 1 2 (by omega) (by omega) (by omega))
    intro u hu
    have := pm.mem_iff.mp hu
    simp only [List.mem_cons, List.not_mem_nil, or_false] at this
    rcases this with e | e | e
    · exact ⟨0, by omega, e.symm⟩
    · exact ⟨1, by omega, e.symm⟩
    · exact ⟨2, by omega, e.symm⟩
  have b1 := one P lx opp rt diff cover
  have b2 := one (fun r i => P r (8 - i)) ly oppR (fun r hr => routeRev (rt r hr) opp) d7 cov7
  have cyc : total (fun q => weightOf patterns ([a, b, c].map fun z =>
      q.map fun i => (realWord G (thV G P) z 21)[i]!)) lineCyc =
      block M (fun m => key (toLine m)) (fun m => weightOf patterns (lineWords (toLine m) H)) (X, Y) +
      block M (fun m => (key (toLine m)).swap) (fun m => weightOf patterns (lineWords (toLine m) H)) (X, Y) := by
    unfold lineCyc block
    rw [appendTotal, totalMap, totalMap, b1]
    have sw : total (fun m => if (key (toLine m)).swap = (X, Y) then
          weightOf patterns (lineWords (toLine m) H) else 0) M =
        total (fun m => if key (toLine m) = (Y, X) then weightOf patterns (lineWords (toLine m) H) else 0) M := by
      apply agree
      intro m _
      have : (key (toLine m)).swap = (X, Y) ↔ key (toLine m) = (Y, X) := by
        rcases key (toLine m) with ⟨u, v⟩
        simp only [Prod.swap_prod_mk, Prod.mk.injEq]; exact And.comm
      by_cases e : key (toLine m) = (Y, X)
      · rw [if_pos e, if_pos (this.mpr e)]
      · rw [if_neg e, if_neg (fun h => e (this.mp h))]
    rw [sw, b2]
    have words (r s : Nat) (hr : r < 3) (hs : s < 3) (z : V) :
        ([7*r, 7*r+1, 7*r+2, 7*r+3, 7*s+3, 7*s+2, 7*s+1, 7*s].map fun i => (realWord G (thV G P) z 21)[i]!) =
          [G.d z (P r 1) / 2, G.d z (P r 3) / 2, G.d z (P r 5) / 2, G.d z (P r 7) / 2,
           G.d z (P s 7) / 2, G.d z (P s 5) / 2, G.d z (P s 3) / 2, G.d z (P s 1) / 2] ∧
        ([7*r+3, 7*r+2, 7*r+1, 7*r, 7*s, 7*s+1, 7*s+2, 7*s+3].map fun i => (realWord G (thV G P) z 21)[i]!) =
          [G.d z (P r 7) / 2, G.d z (P r 5) / 2, G.d z (P r 3) / 2, G.d z (P r 1) / 2,
           G.d z (P s 1) / 2, G.d z (P s 3) / 2, G.d z (P s 5) / 2, G.d z (P s 7) / 2] := by
      have r0 := fw z r 0 hr (by omega)
      have s0 := fw z s 0 hs (by omega)
      simp only [Nat.add_zero, Nat.mul_zero, Nat.zero_add] at r0 s0
      simp only [List.map_cons, List.map_nil, r0, s0, fw z r 1 hr (by omega), fw z r 2 hr (by omega),
        fw z r 3 hr (by omega), fw z s 1 hs (by omega), fw z s 2 hs (by omega), fw z s 3 hs (by omega)]
      exact ⟨trivial, trivial⟩
    refine add2 ?_ ?_
    · apply agree
      intro ⟨r, s⟩ hq
      obtain ⟨hr, hs, _⟩ := (armPairs_mem 3 r s).mp hq
      refine congrArg (weightOf patterns) (List.map_congr_left ?_)
      intro z _; exact (words r s hr hs z).1
    · apply agree
      intro ⟨r, s⟩ hq
      obtain ⟨hr, hs, _⟩ := (armPairs_mem 3 r s).mp hq
      refine congrArg (weightOf patterns) (List.map_congr_left ?_)
      intro z _; exact (words r s hr hs z).2
  unfold ls
  rw [hts H a b c line ord, ← cyc]
  have e21 : 21 + (#[] : Array Tri).size = 21 := rfl
  rw [e21] at B
  omega

/-- A seventh point of the three routes is a seventh point of a based seed. -/
theorem seedOf {X Y : V} (lx : G.point X = false) (opp : G.d X Y = 8) (P : Nat → Nat → V)
    (rt : ∀ r, r < 3 → G.Route X Y (P r)) (diff : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 1 ≠ P s 1)
    (z : V) (pz : G.point z = true)
    (sev : ∀ r, r < 3 → G.d (thSp G P r 0) z = 6 ∧ G.d (thSp G P r 2) z = 6) :
    ∃ s : G.Seed, Based s X Y ∧ Seventh s z := by
  have q0 (r : Nat) (hr : r < 3) : P r 0 = X := (rt r hr).start
  have q8 (r : Nat) (hr : r < 3) : P r 8 = Y := routeEnd (rt r hr) opp
  have full (r k : Nat) (hr : r < 3) (hk : k < 3) :
      G.Full (P r (2*k+1)) (P r (2*k+3)) (thSp G P r k) :=
    ⟨P r (2*k+2), thLine rt opp lx r k hr hk, routeArmPerm rt opp lx r k hr hk⟩
  let arm (i : I) : G.Arm := ⟨P i.val 1, P i.val 7, P i.val 3, P i.val 5, thSp G P i.val 0,
    thSp G P i.val 1, thSp G P i.val 2, full _ 0 i.isLt (by omega), full _ 1 i.isLt (by omega),
    full _ 2 i.isLt (by omega)⟩
  have on (i : I) : G.OnArm X Y (arm i) (P i.val) := ⟨rt _ i.isLt, rfl, rfl, rfl, rfl⟩
  have ne (i j : I) (h : i ≠ j) : P i.val 1 ≠ P j.val 1 :=
    diff _ _ i.isLt j.isLt fun e => h (Fin.ext e)
  have E := thEmbeds rt opp lx diff
  have shape : ∀ j, j < 23 - 21 → True := fun _ _ => trivial
  have core (i : Nat) (h : Th.spare i = false) : thV G P i = P (Th.armOf i) (Th.posOf i) := by
    unfold thV; rw [h]; rfl
  obtain ⟨x0, x7, x14, x3, x10, x17, x21, x22, a0, p0, a7, p7, a14, p14, a3, p3, a10, p10, a17,
    p17, a21, p21, a22, p22⟩ := Th.factXY
  obtain ⟨l0, l1, _⟩ := Th.factLn
  have e0 := E.perm 0 (by omega)
  have e1 := E.perm 1 (by omega)
  rw [l0] at e0; rw [l1] at e1
  simp only [Nat.add_zero] at e0
  rw [core _ x21, core _ x0, core _ x7, core _ x14, a21, p21, a0, p0, a7, p7, a14, p14] at e0
  rw [core _ x22, core _ x3, core _ x10, core _ x17, a22, p22, a3, p3, a10, p10, a17, p17] at e1
  have ly : G.point (P 0 8) = false := by
    rw [routeColorB (rt 0 (by omega)) opp 8 (by omega), if_pos (by omega), lx]
  refine ⟨⟨arm, ⟨_, by rw [q0 0 (by omega)]; exact lx, e0⟩, ⟨_, ly, e1⟩,
    fun i j h => tipApart (on i) (on j) opp (ne i j h)⟩, ⟨lx, opp, fun i => ⟨_, on i⟩, ne⟩,
    pz, fun i => sev _ i.isLt⟩

/-- `LocalCertificate` follows from the two finite evaluations. -/
theorem localCertificate (hp : pointOK () = true) (hl : lineOK () = true) : G.LocalCertificate := by
  refine ⟨weightOf patterns, fun M nM aM => ⟨fun d px opp => pointBound hp M nM aM d px opp, ?_⟩⟩
  intro ⟨X, Y⟩ lx opp no
  simp only at lx opp no
  obtain ⟨P, rt, diff, cover⟩ := allArms opp
  have len : (G.near X).length = 3 := by rw [G.degree, lx]; rfl
  rw [len] at rt diff cover
  exact lineBound hl M nM aM lx opp P rt diff cover fun z pz sev => by
    obtain ⟨s, bs, sv⟩ := seedOf lx opp P rt diff z pz sev
    exact no s bs z sv

end GO24.Geometry
#print axioms GO24.Geometry.pointBound
#print axioms GO24.Geometry.lineBound
#print axioms GO24.Geometry.localCertificate
#print axioms GO24.Geometry.boundReal
#print axioms GO24.Geometry.termsExist
