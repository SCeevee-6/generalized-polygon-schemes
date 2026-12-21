import GO24.SurviveG
import GO24.Theta

/-! Line side of item 2: the three-arm word system of an opposite line pair. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}
open Check

attribute [local irreducible] Check.lineWords

section inst
variable {X Y : V} {P : Nat → Nat → V} (rt : ∀ r, r < 3 → G.Route X Y (P r))
  (opp : G.d X Y = 8) (lx : G.point X = false)
  (diff : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 1 ≠ P s 1)
  (noSev : ∀ z, G.point z = true → ¬ ∀ r, r < 3 → G.d (thSp G P r 0) z = 6 ∧ G.d (thSp G P r 2) z = 6)
include rt opp lx diff noSev

theorem lineSys : WordSys Check.lineWords #[] 21 (thV G P) (fun z => realWord G (thV G P) z 21) G where
  mem z pz := lineWordComplete rt opp lx diff z pz (noSev z pz)
  list z := by simp [realWord, Array.toList_map, Array.toList_range]
  hgt z pz a ha := by
    apply heights_real G #[] 21 (thV G P) z pz (thEmbeds rt opp lx diff).pts
    · intro j hj; simp at hj
    · exact ha
  size z := by simp [realWord]
  pts := (thEmbeds rt opp lx diff).pts

/-- Item 2, line side: when no point marks a seventh point, every line's real
observer triple is produced by `triples` and survives `prune`. -/
theorem lineSurvives {H : V} (line : G.point H = false) :
    ∃ a b c, (G.near H).Perm [a, b, c] ∧
      RealSetW Check.lineWords #[] (fun z => realWord G (thV G P) z 21) G
        (realObsW Check.lineWords #[] (fun z => realWord G (thV G P) z 21) a b c) ∧
      realObsW Check.lineWords #[] (fun z => realWord G (thV G P) z 21) a b c ∈
        (prune Check.lineWords #[] (triples Check.lineWords #[]).1).1 :=
  everyLineW (lineSys rt opp lx diff noSev) line

end inst
end GO24.Geometry
#print axioms GO24.Geometry.lineSurvives
