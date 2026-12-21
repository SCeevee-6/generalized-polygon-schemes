import GO24.SurviveG

/-! Point side of item 2: the five-arm word system of an opposite point pair. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}
open Check

attribute [local irreducible] Check.pointWords

/-! ### The five-arm diagram of an opposite point pair -/

/-- Vertex `i` of the checker's point diagram `fan 5`. -/
noncomputable def fanV (G : Geometry V) (x t : V) (p : Nat → Nat → V) (i : Nat) : V :=
  if i = 0 then x else if i = 1 then t
  else if i < 37 then
    (let r := (i - 2) / 7; let q := (i - 2) % 7
     if q < 3 then p r (2 * q + 2)
     else thirdOf G (p r (2 * (q - 3) + 1)) (p r (2 * (q - 3))) (p r (2 * (q - 3) + 2)))
  else p ((i - 37) / 4) (2 * ((i - 37) % 4) + 1)

set_option maxRecDepth 100000 in
theorem fanWord (x t z : V) (p : Nat → Nat → V) :
    realWord G (fanV G x t p) z 37 = fullWord G x t z p := rfl

set_option maxRecDepth 100000 in
theorem fanTable : ∀ j, j < 20 →
    (fan 5)[j]! = (if j % 4 = 0 then (0, 2 + 7 * (j / 4), 5 + 7 * (j / 4))
      else if j % 4 = 1 then (2 + 7 * (j / 4), 3 + 7 * (j / 4), 6 + 7 * (j / 4))
      else if j % 4 = 2 then (3 + 7 * (j / 4), 4 + 7 * (j / 4), 7 + 7 * (j / 4))
      else (4 + 7 * (j / 4), 1, 8 + 7 * (j / 4))) := by decide +kernel

theorem fanSize : (fan 5).size = 20 := by decide

section fan
variable {x t : V} {p : Nat → Nat → V} (rt : ∀ r, r < 5 → G.Route x t (p r))
  (opp : G.d x t = 8) (px : G.point x = true)
include rt opp px

theorem fanArm (r q : Nat) (hr : r < 5) (hq : q < 7) :
    fanV G x t p (2 + 7 * r + q) = if q < 3 then p r (2 * q + 2)
      else thirdOf G (p r (2 * (q - 3) + 1)) (p r (2 * (q - 3))) (p r (2 * (q - 3) + 2)) := by
  unfold fanV
  rw [if_neg (by omega), if_neg (by omega), if_pos (by omega)]
  simp only
  rw [show (2 + 7 * r + q - 2) / 7 = r by omega, show (2 + 7 * r + q - 2) % 7 = q by omega]

theorem fanLine (j : Nat) (hj : j < 20) :
    fanV G x t p (37 + j) = p (j / 4) (2 * (j % 4) + 1) := by
  unfold fanV
  rw [if_neg (by omega), if_neg (by omega), if_neg (by omega)]
  rw [show 37 + j - 37 = j by omega]

theorem fanPerm (j : Nat) (hj : j < 20) :
    (G.near (fanV G x t p (20 - 20 + 37 + j))).Perm
      [fanV G x t p (fan 5)[j]!.1, fanV G x t p (fan 5)[j]!.2.1, fanV G x t p (fan 5)[j]!.2.2] := by
  rw [show 20 - 20 + 37 + j = 37 + j by omega, fanLine rt opp px j hj, fanTable j hj]
  have r5 : j / 4 < 5 := by omega
  have q0 : fanV G x t p 0 = x := by simp [fanV]
  have q1 : fanV G x t p 1 = t := by simp [fanV]
  have hp0 := (rt _ r5).start
  have hp8 := routeEnd (rt _ r5) opp
  have k := routePerm (rt _ r5) opp px (j % 4) (by omega)
  by_cases a : j % 4 = 0
  · rw [if_pos a]; simp only
    rw [q0, show 2 + 7 * (j / 4) = 2 + 7 * (j / 4) + 0 by rfl, fanArm rt opp px _ _ r5 (by omega),
      show 5 + 7 * (j / 4) = 2 + 7 * (j / 4) + 3 by omega, fanArm rt opp px _ _ r5 (by omega)]
    simp only [a] at k ⊢
    simpa [hp0] using k
  by_cases b : j % 4 = 1
  · rw [if_neg a, if_pos b]; simp only
    rw [show 2 + 7 * (j / 4) = 2 + 7 * (j / 4) + 0 by rfl, fanArm rt opp px _ _ r5 (by omega),
      show 3 + 7 * (j / 4) = 2 + 7 * (j / 4) + 1 by omega, fanArm rt opp px _ _ r5 (by omega),
      show 6 + 7 * (j / 4) = 2 + 7 * (j / 4) + 4 by omega, fanArm rt opp px _ _ r5 (by omega)]
    simp only [b] at k ⊢
    simpa using k
  by_cases c : j % 4 = 2
  · rw [if_neg a, if_neg b, if_pos c]; simp only
    rw [show 3 + 7 * (j / 4) = 2 + 7 * (j / 4) + 1 by omega, fanArm rt opp px _ _ r5 (by omega),
      show 4 + 7 * (j / 4) = 2 + 7 * (j / 4) + 2 by omega, fanArm rt opp px _ _ r5 (by omega),
      show 7 + 7 * (j / 4) = 2 + 7 * (j / 4) + 5 by omega, fanArm rt opp px _ _ r5 (by omega)]
    simp only [c] at k ⊢
    simpa using k
  · rw [if_neg a, if_neg b, if_neg c]; simp only
    have d : j % 4 = 3 := by omega
    rw [show 4 + 7 * (j / 4) = 2 + 7 * (j / 4) + 2 by omega, fanArm rt opp px _ _ r5 (by omega),
      q1, show 8 + 7 * (j / 4) = 2 + 7 * (j / 4) + 6 by omega, fanArm rt opp px _ _ r5 (by omega)]
    simp only [d] at k ⊢
    simpa [hp8] using k

theorem fanPoint (i : Nat) (hi : i < 37) : G.point (fanV G x t p i) = true := by
  have pt : G.point t = true := by
    have := (G.parity x t).mp (by omega); rw [← this, px]
  by_cases i0 : i = 0
  · subst i0; simpa [fanV] using px
  by_cases i1 : i = 1
  · subst i1; simpa [fanV] using pt
  obtain ⟨r, q, hr, hq, rfl⟩ : ∃ r q, r < 5 ∧ q < 7 ∧ i = 2 + 7 * r + q :=
    ⟨(i - 2) / 7, (i - 2) % 7, by omega, by omega, by omega⟩
  rw [fanArm rt opp px r q hr hq]
  split
  · rw [routeColor (rt r hr) opp px _ (by omega)]; simp only [decide_eq_true_eq]; omega
  · have k := routePerm (rt r hr) opp px (q - 3) (by omega)
    have e := k.mem_iff.mpr (show thirdOf G (p r (2 * (q - 3) + 1)) (p r (2 * (q - 3))) (p r (2 * (q - 3) + 2)) ∈ _ by simp)
    have bp := G.bipartite _ _ e
    rw [routeColor (rt r hr) opp px _ (by omega)] at bp
    simp at bp
    cases h : G.point (thirdOf G (p r (2 * (q - 3) + 1)) (p r (2 * (q - 3))) (p r (2 * (q - 3) + 2))) <;>
      simp_all <;> omega

theorem fanLineColor (j : Nat) (hj : j < 20) : G.point (fanV G x t p (37 + j)) = false := by
  rw [fanLine rt opp px j hj, routeColor (rt _ (by omega)) opp px _ (by omega)]
  simp only [decide_eq_false_iff_not]; omega

/-- Heights computed from the real 37-letter word are the real distances. -/
theorem fanHeights (z : V) (pz : G.point z = true) (a : Nat) (ha : a < 57) :
    (heights (fullWord G x t z p) (fan 5))[a]! = G.d (fanV G x t p a) z := by
  rw [← fanWord]
  apply heights_real G (fan 5) 37 (fanV G x t p) z pz (fanPoint rt opp px)
  · intro j hj
    rw [fanSize] at hj
    have e := fanTable j hj
    refine ⟨fanLineColor rt opp px j hj, ?_, ?_, ?_, ?_⟩
    · rw [e]; repeat' split
      all_goals simp only; omega
    · rw [e]; repeat' split
      all_goals simp only; omega
    · rw [e]; repeat' split
      all_goals simp only; omega
    · have := fanPerm rt opp px j hj
      rwa [show 20 - 20 + 37 + j = 37 + j by omega] at this
  · rw [fanSize]; exact ha

end fan
theorem fullWord_toList (x t z : V) (p : Nat → Nat → V) :
    (fullWord G x t z p).toList = (List.range 37).map fun i => G.d (fanV G x t p i) z / 2 := by
  rw [← fanWord]; simp [realWord, Array.toList_map, Array.toList_range]

theorem fullWord_size (x t z : V) (p : Nat → Nat → V) : (fullWord G x t z p).size = 37 := by
  rw [← fanWord]; simp [realWord]


section inst
variable {x t : V} {p : Nat → Nat → V} (rt : ∀ r, r < 5 → G.Route x t (p r))
  (opp : G.d x t = 8) (px : G.point x = true)
  (diff : ∀ r s, r < 5 → s < 5 → r ≠ s → p r 1 ≠ p s 1)
include rt opp px diff

theorem pointSys : WordSys Check.pointWords (fan 5) 37 (fanV G x t p) (fun z => fullWord G x t z p) G where
  mem z pz := wordComplete opp px pz p rt diff
  list z := fullWord_toList x t z p
  hgt z pz a ha := fanHeights rt opp px z pz a (by rw [fanSize] at ha; exact ha)
  size z := fullWord_size x t z p
  pts := fanPoint rt opp px

/-- Item 2, point side: for every line, its real observer triple is produced by
`triples` and survives `prune`. -/
theorem pointSurvives {H : V} (line : G.point H = false) :
    ∃ a b c, (G.near H).Perm [a, b, c] ∧
      RealSetW Check.pointWords (fan 5) (fun z => fullWord G x t z p) G
        (realObsW Check.pointWords (fan 5) (fun z => fullWord G x t z p) a b c) ∧
      realObsW Check.pointWords (fan 5) (fun z => fullWord G x t z p) a b c ∈
        (prune Check.pointWords (fan 5) (triples Check.pointWords (fan 5)).1).1 :=
  everyLineW (pointSys rt opp px diff) line

end inst
end GO24.Geometry
#print axioms GO24.Geometry.pointSurvives
