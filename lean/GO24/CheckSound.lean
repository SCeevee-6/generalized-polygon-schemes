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

end GO24.Check
#print axioms GO24.Check.third_eq
#print axioms GO24.Check.treeTest
