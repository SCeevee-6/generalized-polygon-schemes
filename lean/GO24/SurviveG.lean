import GO24.Words
import GO24.Bits

/-! Real observer triples are found by `triplesL` and survive `prune`, for any word
system satisfying `WordSys` (the point and the line diagrams are instances). -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}
open Check


theorem obsGood_eq (x y w : Nat) : obsGood x y w = (decide (dOf x y w ≤ 8) &&
    ((if x < dOf x y w then 1 else 0) + (if y < dOf x y w then 1 else 0) +
      (if w < dOf x y w then 1 else 0) == needOf (dOf x y w))) := rfl

/-! ### The index map -/

theorem indexMap_spec (words : Array Word) :
    (∀ w k, (indexMap words).get? w = some k → k < words.size ∧ words[k]! = w) ∧
    (∀ i, i < words.size → ∃ k, (indexMap words).get? words[i]! = some k) := by
  unfold indexMap
  suffices h : ∀ m, m ≤ words.size →
      (∀ w k, ((List.range m).foldl (fun (mp : Std.HashMap Word Nat) i => mp.insert words[i]! i) ({} : Std.HashMap Word Nat)).get? w = some k →
        k < m ∧ words[k]! = w) ∧
      (∀ i, i < m → ∃ k, ((List.range m).foldl (fun (mp : Std.HashMap Word Nat) i => mp.insert words[i]! i) ({} : Std.HashMap Word Nat)).get? words[i]! = some k) by
    obtain ⟨a, b⟩ := h words.size (by omega)
    exact ⟨fun w k e => a w k e, b⟩
  intro m
  induction m with
  | zero => intro _; simp [Std.HashMap.get?_eq_getElem?, Std.HashMap.getElem?_empty]
  | succ m ih =>
    intro hm
    obtain ⟨a, b⟩ := ih (by omega)
    rw [show List.range (m+1) = List.range m ++ [m] from List.range_succ, List.foldl_append,
      List.foldl_cons, List.foldl_nil]
    constructor
    · intro w k e
      rw [Std.HashMap.get?_eq_getElem?, Std.HashMap.getElem?_insert] at e
      split at e
      · next h => simp at e; subst e; exact ⟨by omega, by simpa using h⟩
      · rw [← Std.HashMap.get?_eq_getElem?] at e
        have := a w k e; exact ⟨by omega, this.2⟩
    · intro i hi
      rw [Std.HashMap.get?_eq_getElem?, Std.HashMap.getElem?_insert]
      split
      · exact ⟨m, rfl⟩
      · rw [← Std.HashMap.get?_eq_getElem?]
        by_cases e : i = m
        · subst e; simp_all
        · exact b i (by omega)

/-! ### The observer test on a real target line -/

theorem twoOnLine {H u v : V} (line : G.point H = false) (hu : u ∈ G.near H) (hv : v ∈ G.near H)
    (ne : u ≠ v) : G.d u v = 2 := by
  have a := G.firstDist hu
  have b := G.firstDist hv
  have t := G.triangle u H v
  have s := G.symDist u H
  have pu : G.point u = true := by
    have := G.bipartite _ _ hu; rw [line] at this; cases h : G.point u <;> simp_all
  have pv : G.point v = true := by
    have := G.bipartite _ _ hv; rw [line] at this; cases h : G.point v <;> simp_all
  have ev := (G.parity u v).mpr (by rw [pu, pv])
  have nz : G.d u v ≠ 0 := fun h => ne ((G.zero _ _).mp h)
  have s2 := G.symDist H v
  omega

/-- On a real line `H` with points `u, v, w`, the checker's distance from the line
is the true one, and the observer test passes. -/
theorem obsReal {H u v w y : V} (line : G.point H = false) (ord : (G.near H).Perm [u, v, w]) :
    dOf (G.d y u) (G.d y v) (G.d y w) = G.d H y ∧ obsGood (G.d y u) (G.d y v) (G.d y w) = true := by
  have hu : u ∈ G.near H := ord.mem_iff.mpr (by simp)
  have hv : v ∈ G.near H := ord.mem_iff.mpr (by simp)
  have hw : w ∈ G.near H := ord.mem_iff.mpr (by simp)
  have nd := ord.nodup_iff.mp (G.distinct H)
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
  obtain ⟨⟨uv, uw⟩, vw, _⟩ := nd
  have su := G.symDist y u
  have sv := G.symDist y v
  have sw := G.symDist y w
  have dia := G.diameter H y
  by_cases yH : y = H
  · subst yH
    have a := G.firstDist hu
    have b := G.firstDist hv
    have c := G.firstDist hw
    rw [su, sv, sw, a, b, c, (G.zero _ _).mpr rfl]
    simp [dOf, obsGood, needOf]
  have lm := lineMin ord (Ne.symm yH)
  have notAll : ¬ (G.d y u = 1 ∧ G.d y v = 1 ∧ G.d y w = 1) := by
    intro ⟨a, b, _⟩
    have e1 : u ∈ G.near y := nearOfDist1 a
    have e2 := G.undirected _ _ e1
    have duv := twoOnLine line hu hv uv
    have f1 := G.firstDist hv
    have f2 : G.d y v = 1 := b
    have eq := G.uniqueDown (x := u) (t := v) (by omega) (G.undirected _ _ hu) e2
      (by rw [G.symDist H v]; omega) (by omega)
    exact yH eq.symm
  have dEq : dOf (G.d y u) (G.d y v) (G.d y w) = G.d H y := by
    unfold dOf
    rw [if_neg (by simp only [Bool.and_eq_true, beq_iff_eq]; exact fun h => notAll ⟨h.1.1, h.1.2, h.2⟩),
      lm, su, sv, sw]
    omega
  refine ⟨dEq, ?_⟩
  rw [obsGood_eq, dEq]
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq]
  refine ⟨dia, ?_⟩
  have pos : 0 < G.d H y := Nat.pos_of_ne_zero (fun h => yH ((G.zero H y).mp h).symm)
  by_cases e8 : G.d H y = 8
  · have a := G.step H u y hu
    have b := G.step H v y hv
    have c := G.step H w y hw
    have := G.diameter u y
    have := G.diameter v y
    have := G.diameter w y
    rw [e8] at a b c
    have a7 : G.d u y = 7 := by omega
    have b7 : G.d v y = 7 := by omega
    have c7 : G.d w y = 7 := by omega
    rw [e8, su, sv, sw, a7, b7, c7]
    decide
  have pr := G.projection (t := y) line pos (by omega)
  have q := (ord.symm.map (fun y' => (G.d y' y : Int))).trans pr
  simp only [List.map_cons, List.map_nil] at q
  have ea := q.mem_iff.mp (show (G.d u y : Int) ∈ [(G.d u y : Int), (G.d v y : Int), (G.d w y : Int)] by simp)
  have eb := q.mem_iff.mp (show (G.d v y : Int) ∈ [(G.d u y : Int), (G.d v y : Int), (G.d w y : Int)] by simp)
  have ec := q.mem_iff.mp (show (G.d w y : Int) ∈ [(G.d u y : Int), (G.d v y : Int), (G.d w y : Int)] by simp)
  have sum := permTotal (fun (n : Int) => n) q
  simp only [List.mem_cons, List.not_mem_nil, or_false, total] at ea eb ec sum
  rw [su, sv, sw]
  have nd : needOf (G.d H y) = 1 := by
    unfold needOf; rw [if_neg (by simp; omega), if_neg (by simp; omega)]
  rw [nd]
  repeat' split
  all_goals omega

theorem completeL_map (L : List Nat) (f g h : Nat → Nat)
    (hyp : ∀ i ∈ L, Check.third (f i) (g i) = some (h i)) :
    completeL (L.map f) (L.map g) = some (L.map h) := by
  induction L with
  | nil => rfl
  | cons a L ih =>
    simp only [List.map_cons, completeL, hyp a (by simp), ih (fun i hi => hyp i (by simp [hi]))]
    rfl

theorem heights_size (w : Word) (lines : Array Tri) : (heights w lines).size = w.size + lines.size := by
  simp [heights]

theorem pointsOf {H a : V} (line : G.point H = false) (ha : a ∈ G.near H) : G.point a = true := by
  have := G.bipartite _ _ ha; rw [line] at this; cases h : G.point a <;> simp_all


theorem mapGet {α β : Type} [Inhabited α] [Inhabited β] (W : Array α) (f : α → β) (i : Nat)
    (hi : i < W.size) : (W.map f)[i]! = f W[i]! := by
  rw [getElem!_pos (W.map f) i (by simpa using hi), Array.getElem_map, getElem!_pos W i hi]

theorem triplesL_mem (W : Array Word) (lines : Array Tri) (i j k : Nat) (z : List Nat)
    (hi : i < W.size) (hij : i ≤ j) (hj : j < W.size)
    (hc : completeL W[i]!.toList W[j]!.toList = some z)
    (hk : (indexMap W).get? z.toArray = some k) (hjk : j ≤ k) (O : Observer)
    (ho : observe (W.map fun w => heights w lines) i j k = some O) : O ∈ triplesL W lines := by
  unfold triplesL
  simp only [List.mem_flatMap, List.mem_range, List.mem_filterMap]
  refine ⟨i, hi, j - i, by omega, ?_⟩
  rw [show i + (j - i) = j by omega, mapGet W Array.toList i hi, mapGet W Array.toList j hj, hc]
  simp only [hk, if_pos hjk, ho]

/-! ### Sorting three points by canonical index -/

theorem sort3 (f : V → Nat) (a b c : V) :
    ∃ a' b' c', [a', b', c'].Perm [a, b, c] ∧ f a' ≤ f b' ∧ f b' ≤ f c' := by
  have p1 : [b, a, c].Perm [a, b, c] := List.Perm.swap a b [c]
  have p2 : [a, c, b].Perm [a, b, c] := List.Perm.cons a (List.Perm.swap b c [])
  have p3 : [b, c, a].Perm [a, b, c] := (List.Perm.cons b (List.Perm.swap a c [])).trans p1
  have p4 : [c, a, b].Perm [a, b, c] := (List.Perm.swap a c [b]).trans p2
  have p5 : [c, b, a].Perm [a, b, c] := (List.Perm.cons c (List.Perm.swap a b [])).trans p4
  by_cases h1 : f a ≤ f b <;> by_cases h2 : f b ≤ f c <;> by_cases h3 : f a ≤ f c
  · exact ⟨a, b, c, List.Perm.refl _, h1, h2⟩
  · exact ⟨a, b, c, List.Perm.refl _, h1, h2⟩
  · exact ⟨a, c, b, p2, h3, by omega⟩
  · exact ⟨c, a, b, p4, by omega, h1⟩
  · exact ⟨b, a, c, p1, by omega, h3⟩
  · exact ⟨b, c, a, p3, h2, by omega⟩
  · exact ⟨b, a, c, p1, by omega, h3⟩
  · exact ⟨c, b, a, p5, by omega, by omega⟩

theorem prune_fst (W : Array Word) (lines : Array Tri) (all : Array Observer) :
    (prune W lines all).1 = (pruneL (W.map fun w => activeOf (heights w lines)) W.size 200 all.toList).toArray :=
  rfl

theorem triples_fst (W : Array Word) (lines : Array Tri) :
    (triples W lines).1 = (triplesL W lines).toArray := rfl

theorem lit3 (A B C : Nat) : (#[A, B, C] : Array Nat)[0]! = A ∧ (#[A, B, C] : Array Nat)[1]! = B ∧
    (#[A, B, C] : Array Nat)[2]! = C := ⟨rfl, rfl, rfl⟩


/-! ### A word system -/

section sys
variable (W : Array Word) (lines : Array Tri) (n0 : Nat) (f : Nat → V) (wd : V → Word)

structure WordSys (G : Geometry V) : Prop where
  mem : ∀ z, G.point z = true → wd z ∈ W
  list : ∀ z, (wd z).toList = (List.range n0).map fun i => G.d (f i) z / 2
  hgt : ∀ z, G.point z = true → ∀ a, a < n0 + lines.size → (heights (wd z) lines)[a]! = G.d (f a) z
  size : ∀ z, (wd z).size = n0
  pts : ∀ i, i < n0 → G.point (f i) = true

open Classical in
noncomputable def canonW (z : V) : Nat :=
  if h : ∃ k, (indexMap W).get? (wd z) = some k then Classical.choose h else 0

abbrev hsW : Array (Array Nat) := W.map fun w => heights w lines

/-- The real mask of point `z` on its line `L`. -/
noncomputable def realMaskW (G : Geometry V) (z L : V) : Nat :=
  (List.range (n0 + lines.size)).foldl (fun acc y =>
    if decide (G.d L (f y) < G.d (f y) z) && decide (G.d (f y) z < 8) then acc ||| 2 ^ y else acc) 0

noncomputable def realObsW (a b c : V) : Observer :=
  let ca := canonW W wd a
  let cb := canonW W wd b
  let cc := canonW W wd c
  let h := hsW W lines
  ⟨ca, cb, cc, #[maskOf h[ca]! h[ca]! h[cb]! h[cc]!, maskOf h[cb]! h[ca]! h[cb]! h[cc]!,
    maskOf h[cc]! h[ca]! h[cb]! h[cc]!]⟩

def RealSetW (G : Geometry V) (O : Observer) : Prop :=
  ∃ H a b c, G.point H = false ∧ (G.near H).Perm [a, b, c] ∧
    canonW W wd a ≤ canonW W wd b ∧ canonW W wd b ≤ canonW W wd c ∧ O = realObsW W lines wd a b c

def idxAt (O : Observer) (r : Nat) : Nat := if r = 0 then O.i else if r = 1 then O.j else O.k

theorem realObsW_idx (a b c : V) :
    idxAt (realObsW W lines wd a b c) 0 = canonW W wd a ∧ idxAt (realObsW W lines wd a b c) 1 = canonW W wd b ∧
    idxAt (realObsW W lines wd a b c) 2 = canonW W wd c := ⟨rfl, rfl, rfl⟩

theorem realObsW_mask (a b c : V) :
    (realObsW W lines wd a b c).inward[0]! = maskOf (hsW W lines)[canonW W wd a]! (hsW W lines)[canonW W wd a]!
      (hsW W lines)[canonW W wd b]! (hsW W lines)[canonW W wd c]! ∧
    (realObsW W lines wd a b c).inward[1]! = maskOf (hsW W lines)[canonW W wd b]! (hsW W lines)[canonW W wd a]!
      (hsW W lines)[canonW W wd b]! (hsW W lines)[canonW W wd c]! ∧
    (realObsW W lines wd a b c).inward[2]! = maskOf (hsW W lines)[canonW W wd c]! (hsW W lines)[canonW W wd a]!
      (hsW W lines)[canonW W wd b]! (hsW W lines)[canonW W wd c]! := lit3 _ _ _

variable {W lines n0 f wd}
variable (S : WordSys W lines n0 f wd G)
include S

theorem canonW_spec (z : V) (pz : G.point z = true) :
    (indexMap W).get? (wd z) = some (canonW W wd z) ∧ canonW W wd z < W.size ∧ W[canonW W wd z]! = wd z := by
  have ex : ∃ k, (indexMap W).get? (wd z) = some k := by
    obtain ⟨i, hi, e⟩ := Array.mem_iff_getElem.mp (S.mem z pz)
    obtain ⟨k, hk⟩ := (indexMap_spec W).2 i hi
    refine ⟨k, ?_⟩
    rw [getElem!_pos _ i hi, e] at hk; exact hk
  have e : (indexMap W).get? (wd z) = some (canonW W wd z) := by
    unfold canonW; rw [dif_pos ex]; exact Classical.choose_spec ex
  obtain ⟨lt, w⟩ := (indexMap_spec W).1 _ _ e
  exact ⟨e, lt, w⟩

theorem hsW_get (z : V) (pz : G.point z = true) : (hsW W lines)[canonW W wd z]! = heights (wd z) lines := by
  obtain ⟨_, lt, w⟩ := canonW_spec S z pz
  rw [mapGet _ _ _ lt, w]

theorem hsW_size (z : V) (pz : G.point z = true) : (hsW W lines)[canonW W wd z]!.size = n0 + lines.size := by
  rw [hsW_get S z pz, heights_size, S.size]

theorem hsW_at (z : V) (pz : G.point z = true) (a : Nat) (ha : a < n0 + lines.size) :
    (hsW W lines)[canonW W wd z]![a]! = G.d (f a) z := by
  rw [hsW_get S z pz]; exact S.hgt z pz a ha

theorem maskRealW {L a b c z : V} (line : G.point L = false) (ord : (G.near L).Perm [a, b, c])
    (hz : z ∈ [a, b, c]) :
    maskOf (hsW W lines)[canonW W wd z]! (hsW W lines)[canonW W wd a]! (hsW W lines)[canonW W wd b]!
      (hsW W lines)[canonW W wd c]! = realMaskW lines n0 f G z L := by
  have pa := pointsOf line (ord.mem_iff.mpr (show a ∈ [a, b, c] by simp))
  have pb := pointsOf line (ord.mem_iff.mpr (show b ∈ [a, b, c] by simp))
  have pc := pointsOf line (ord.mem_iff.mpr (show c ∈ [a, b, c] by simp))
  have pz := pointsOf line (ord.mem_iff.mpr hz)
  apply Nat.eq_of_testBit_eq
  intro y
  rw [maskOf_bit, realMaskW, foldMask, hsW_size S a pa]
  by_cases hy : y < n0 + lines.size
  · rw [hsW_at S a pa y hy, hsW_at S b pb y hy, hsW_at S c pc y hy, hsW_at S z pz y hy, (obsReal line ord).1]
  · simp [hy]

theorem foundRealW {H a b c : V} (line : G.point H = false) (ord : (G.near H).Perm [a, b, c])
    (s1 : canonW W wd a ≤ canonW W wd b) (s2 : canonW W wd b ≤ canonW W wd c) :
    realObsW W lines wd a b c ∈ triplesL W lines := by
  have pa := pointsOf line (ord.mem_iff.mpr (show a ∈ [a, b, c] by simp))
  have pb := pointsOf line (ord.mem_iff.mpr (show b ∈ [a, b, c] by simp))
  have pc := pointsOf line (ord.mem_iff.mpr (show c ∈ [a, b, c] by simp))
  obtain ⟨ea, la, wa⟩ := canonW_spec S a pa
  obtain ⟨eb, lb, wb⟩ := canonW_spec S b pb
  obtain ⟨ec, lc, wc⟩ := canonW_spec S c pc
  have comp : completeL (wd a).toList (wd b).toList = some (wd c).toList := by
    rw [S.list, S.list, S.list]
    apply completeL_map
    intro i hi
    have hi := List.mem_range.mp hi
    rw [third_eq, G.symDist (f i) a, G.symDist (f i) b, G.symDist (f i) c]
    exact G.triple line ord (S.pts i hi)
  have obs : observe (hsW W lines) (canonW W wd a) (canonW W wd b) (canonW W wd c) =
      some (realObsW W lines wd a b c) := by
    unfold observe
    rw [if_pos]
    · rfl
    · rw [List.all_eq_true]
      intro y hy
      rw [hsW_size S a pa] at hy
      have hy := List.mem_range.mp hy
      rw [hsW_at S a pa y hy, hsW_at S b pb y hy, hsW_at S c pc y hy]
      exact (obsReal line ord).2
  rw [← wa, ← wb] at comp
  exact triplesL_mem W lines _ _ _ _ la s1 lb comp (by rw [Array.toArray_toList]; exact ec) s2 _ obs

theorem lineHasObsW {L z : V} (line : G.point L = false) (hz : z ∈ G.near L) :
    ∃ O, RealSetW W lines wd G O ∧ ∃ r, r < 3 ∧ idxAt O r = canonW W wd z ∧
      O.inward[r]! = realMaskW lines n0 f G z L := by
  classical
  have len := G.degree L
  rw [line] at len; simp only [Bool.false_eq_true, if_false] at len
  have pe := List.perm_cons_erase hz
  have le : ((G.near L).erase z).length = 2 := by rw [List.length_erase_of_mem hz, len]
  obtain ⟨u, v, huv⟩ : ∃ u v, (G.near L).erase z = [u, v] := by
    match h : (G.near L).erase z, le with
    | [u, v], _ => exact ⟨u, v, rfl⟩
  rw [huv] at pe
  obtain ⟨a, b, c, pr, s1, s2⟩ := sort3 (canonW W wd) z u v
  have ord : (G.near L).Perm [a, b, c] := pe.trans pr.symm
  have mz : z ∈ [a, b, c] := pr.mem_iff.mpr (by simp)
  refine ⟨realObsW W lines wd a b c, ⟨L, a, b, c, line, ord, s1, s2, rfl⟩, ?_⟩
  have mk := maskRealW S line ord mz
  obtain ⟨i0, i1, i2⟩ := realObsW_idx W lines wd a b c
  obtain ⟨k0, k1, k2⟩ := realObsW_mask W lines wd a b c
  simp only [List.mem_cons, List.not_mem_nil, or_false] at mz
  rcases mz with rfl | rfl | rfl
  · exact ⟨0, by omega, i0, k0.trans mk⟩
  · exact ⟨1, by omega, i1, k1.trans mk⟩
  · exact ⟨2, by omega, i2, k2.trans mk⟩

theorem realObsW_lt {O : Observer} (hO : RealSetW W lines wd G O) :
    O.i < W.size ∧ O.j < W.size ∧ O.k < W.size := by
  obtain ⟨H, a, b, c, line, ord, _, _, rfl⟩ := hO
  exact ⟨(canonW_spec S a (pointsOf line (ord.mem_iff.mpr (show a ∈ [a, b, c] by simp)))).2.1,
    (canonW_spec S b (pointsOf line (ord.mem_iff.mpr (show b ∈ [a, b, c] by simp)))).2.1,
    (canonW_spec S c (pointsOf line (ord.mem_iff.mpr (show c ∈ [a, b, c] by simp)))).2.1⟩

theorem notBadW (all : List Observer) (hall : ∀ O, RealSetW W lines wd G O → O ∈ all) (z : V)
    (pz : G.point z = true) :
    badOf (W.map fun w => activeOf (heights w lines)) (choicesOf W.size all) (canonW W wd z) = false := by
  obtain ⟨_, lz, wz⟩ := canonW_spec S z pz
  let parts := (G.near z).map (realMaskW lines n0 f G z)
  have sub : ∀ s ∈ parts, s ∈ dedup (choicesOf W.size all)[canonW W wd z]! := by
    intro s hs
    simp only [parts, List.mem_map] at hs
    obtain ⟨L, hL, rfl⟩ := hs
    have line : G.point L = false := by
      have := G.bipartite _ _ hL; rw [pz] at this; cases h : G.point L <;> simp_all
    obtain ⟨O, hO, r, hr, hidx, hm⟩ := lineHasObsW S line (G.undirected _ _ hL)
    obtain ⟨li, lj, lk⟩ := realObsW_lt S hO
    obtain ⟨m0, m1, m2⟩ := choices_mem _ all O (hall O hO) li lj lk
    rw [dedup_mem, ← hm, ← hidx]
    have : r = 0 ∨ r = 1 ∨ r = 2 := by omega
    rcases this with rfl | rfl | rfl
    · exact m0
    · exact m1
    · exact m2
  have len : parts.length = 5 := by simp only [parts, List.length_map, G.degree, pz]; rfl
  have disj : parts.Pairwise Check.Disjoint := by
    simp only [parts]
    rw [List.pairwise_map]
    apply (G.distinct z).imp_of_mem
    intro L L' hL hL' ne y ⟨b1, b2⟩
    rw [realMaskW, foldMask] at b1 b2
    simp only [Bool.and_eq_true, decide_eq_true_eq] at b1 b2
    obtain ⟨_, d1, d2⟩ := b1
    obtain ⟨_, d1', _⟩ := b2
    have sy := G.symDist (f y) z
    have s1 := G.step z L (f y) hL
    have s2 := G.step z L' (f y) hL'
    exact ne (G.uniqueDown (t := f y) (by omega) hL hL' (by omega) (by omega))
  have cov := cover_complete (dedup (choicesOf W.size all)[canonW W wd z]!) 6 parts
    sub (by rw [len]; decide) disj
  have union : unionOf parts = (W.map fun w => activeOf (heights w lines))[canonW W wd z]! := by
    rw [mapGet _ _ _ lz, wz]
    apply Nat.eq_of_testBit_eq
    intro y
    rw [unionOf_bit, activeOf_bit, heights_size, S.size]
    apply Bool.eq_iff_iff.mpr
    simp only [parts, List.any_map, List.any_eq_true, Function.comp_apply, Bool.and_eq_true,
      decide_eq_true_eq]
    constructor
    · intro ⟨L, hL, b⟩
      rw [realMaskW, foldMask] at b
      simp only [Bool.and_eq_true, decide_eq_true_eq] at b
      obtain ⟨hy, d1, d2⟩ := b
      rw [S.hgt z pz y hy]
      exact ⟨hy, by omega, d2⟩
    · intro ⟨hy, d1, d2⟩
      rw [S.hgt z pz y hy] at d1 d2
      have sy := G.symDist (f y) z
      have pos : 0 < G.d z (f y) := by omega
      obtain ⟨L, hL, dL⟩ := G.down z (f y) pos
      refine ⟨L, hL, ?_⟩
      rw [realMaskW, foldMask]
      simp only [Bool.and_eq_true, decide_eq_true_eq]
      exact ⟨hy, by omega, d2⟩
  rw [union, len] at cov
  unfold badOf
  rw [cov]; rfl

theorem pruneStep_keepW (all : List Observer) (hall : ∀ O, RealSetW W lines wd G O → O ∈ all) :
    ∀ O, RealSetW W lines wd G O → O ∈ pruneStep (W.map fun w => activeOf (heights w lines)) W.size all := by
  intro O hO
  unfold pruneStep
  rw [List.mem_filter]
  refine ⟨hall O hO, ?_⟩
  obtain ⟨li, lj, lk⟩ := realObsW_lt S hO
  have get (g : Nat → Bool) (i : Nat) (hi : i < W.size) : ((Array.range W.size).map g)[i]! = g i := by
    rw [getElem!_pos _ i (by simpa using hi)]; simp
  simp only [get _ _ li, get _ _ lj, get _ _ lk]
  obtain ⟨H, a, b, c, line, ord, _, _, rfl⟩ := hO
  have pa := pointsOf line (ord.mem_iff.mpr (show a ∈ [a, b, c] by simp))
  have pb := pointsOf line (ord.mem_iff.mpr (show b ∈ [a, b, c] by simp))
  have pc := pointsOf line (ord.mem_iff.mpr (show c ∈ [a, b, c] by simp))
  show (!(badOf _ _ (canonW W wd a) || badOf _ _ (canonW W wd b) || badOf _ _ (canonW W wd c))) = true
  rw [notBadW S all hall a pa, notBadW S all hall b pb, notBadW S all hall c pc]
  rfl

theorem pruneL_keepW : ∀ (k : Nat) (all : List Observer), (∀ O, RealSetW W lines wd G O → O ∈ all) →
    ∀ O, RealSetW W lines wd G O → O ∈ pruneL (W.map fun w => activeOf (heights w lines)) W.size k all
  | 0, all, hall => hall
  | k+1, all, hall => by
    intro O hO
    unfold pruneL
    simp only
    split
    · exact hall O hO
    · exact pruneL_keepW k _ (pruneStep_keepW S all hall) O hO

/-- Every real observer triple is produced by `triples` and survives `prune`. -/
theorem survivesW (O : Observer) (hO : RealSetW W lines wd G O) :
    O ∈ (prune W lines (triples W lines).1).1 := by
  rw [prune_fst, triples_fst, Array.mem_toArray, List.toList_toArray]
  apply pruneL_keepW S 200 _ _ O hO
  intro O' hO'
  obtain ⟨H, a, b, c, line, ord, s1, s2, rfl⟩ := hO'
  exact foundRealW S line ord s1 s2

theorem everyLineW {H : V} (line : G.point H = false) :
    ∃ a b c, (G.near H).Perm [a, b, c] ∧ RealSetW W lines wd G (realObsW W lines wd a b c) ∧
      realObsW W lines wd a b c ∈ (prune W lines (triples W lines).1).1 := by
  have len := G.degree H
  rw [line] at len; simp only [Bool.false_eq_true, if_false] at len
  obtain ⟨u, v, w, huvw⟩ : ∃ u v w, G.near H = [u, v, w] := by
    match h : G.near H, len with
    | [u, v, w], _ => exact ⟨u, v, w, rfl⟩
  obtain ⟨a, b, c, pr, s1, s2⟩ := sort3 (canonW W wd) u v w
  have ord : (G.near H).Perm [a, b, c] := by rw [huvw]; exact pr.symm
  have hO : RealSetW W lines wd G (realObsW W lines wd a b c) := ⟨H, a, b, c, line, ord, s1, s2, rfl⟩
  exact ⟨a, b, c, ord, hO, survivesW S _ hO⟩

end sys
end GO24.Geometry
#print axioms GO24.Geometry.survivesW
