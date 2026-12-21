import Std
import GO24.Geometry
import GO24.Layers
import GO24.Marking

/-! Weighted apartment count, following thin/apartment_direct.md at fa0ac97.
Each row represents one diagram and one observer line. An ordered opposite
point pair gives 20 markings. An unordered opposite line pair gives 12.
All hypotheses are explicit. No external program is trusted by Lean. -/
namespace GO24

def total {α : Type} (f : α → Int) : List α → Int
  | [] => 0
  | a :: xs => f a + total f xs

theorem appendTotal {α : Type} (f : α → Int) (xs ys : List α) :
    total f (xs ++ ys) = total f xs + total f ys := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp only [List.cons_append, total, ih]; omega

theorem permTotal {α : Type} (f : α → Int) {xs ys : List α}
    (p : xs.Perm ys) : total f xs = total f ys := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [total, ih]
  | swap => simp only [total]; omega
  | trans _ _ h k => exact h.trans k

-- One unique first line and four other lines, for a weighted target.
def pencil (w : Int) : List Int := [4*w, -w, -w, -w, -w]

theorem pencilZero (ws : List Int) : total id (ws.flatMap pencil) = 0 := by
  induction ws with
  | nil => rfl
  | cons w ws ih =>
    rw [List.flatMap_cons, appendTotal, ih]
    simp only [pencil, total, id_eq]
    omega

structure Row (α : Type) where
  inward : List Int
  anchors : List Unit
  marks : List α

variable {α : Type}

def score (f : α → Int) (k : Int) (r : Row α) : Int :=
  total id r.inward + 600000000 * (r.anchors.length : Int) + k * total f r.marks

theorem aggregate (f : α → Int) (k : Int) (rs : List (Row α)) :
    total (score f k) rs = total id (rs.flatMap Row.inward) +
    600000000 * ((rs.flatMap Row.anchors).length : Int) +
    k * total f (rs.flatMap Row.marks) := by
  induction rs with
  | nil => simp [total]
  | cons r rs ih =>
    rw [total, ih]
    simp only [score, List.flatMap_cons, appendTotal, List.length_append,
      Int.natCast_add, Int.mul_add]
    omega

theorem bounded (f : α → Int) (xs : List α) (b : Int)
    (h : ∀ x ∈ xs, f x ≤ b) : total f xs ≤ b * (xs.length : Int) := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    rw [total, List.length_cons, Int.natCast_add, Int.natCast_one, Int.mul_add, Int.mul_one]
    omega

-- Impossible data under the no-seventh-point hypothesis.
-- The two bounds are the remaining finite certificate obligations.
theorem incompatible (f : α → Int) (P L : List (Row α)) (u v : List Int)
    (np : P.length = 1755 * 1024 * 2925)
    (nl : L.length = (2925 * 2048 / 2) * 2925)
    (ap : (P.flatMap Row.anchors).length = 1755 * 1024 * 5)
    (al : (L.flatMap Row.anchors).length = 0)
    (ip : (P.flatMap Row.inward).Perm (u.flatMap pencil))
    (il : (L.flatMap Row.inward).Perm (v.flatMap pencil))
    (marking : (P.flatMap Row.marks).Perm (L.flatMap Row.marks))
    (bp : ∀ r ∈ P, score f 600 r ≤ 3288)
    (bl : ∀ r ∈ L, score f (-1000) r ≤ 3720) : False := by
  have hp := bounded _ _ _ bp
  have hl := bounded _ _ _ bl
  rw [aggregate, permTotal id ip, pencilZero, ap, np, permTotal f marking] at hp
  rw [aggregate, permTotal id il, pencilZero, al, nl] at hl
  omega

#print axioms incompatible
end GO24

namespace GO24

-- §6. Distances of the seventh point to the three middle tips.
def gram : Nat → Int
  | 0 => 16
  | 1 => -8
  | 2 => 4
  | 3 => -2
  | _ => 1

theorem seventhDistances (a b c : Nat)
    (ha : a ≤ 4) (hb : b ≤ 4) (hc : c ≤ 4)
    (hab : 3 ≤ a+b) (hbc : 3 ≤ b+c) (hac : 3 ≤ a+c)
    (pairing : gram a + gram b + gram c = -12) :
    (a = 1 ∧ b = 3 ∧ c = 3) ∨ (a = 3 ∧ b = 1 ∧ c = 3) ∨
    (a = 3 ∧ b = 3 ∧ c = 1) := by
  unfold gram at pairing
  split at pairing <;> split at pairing <;> split at pairing <;> omega

-- Counts of the other eight tips at distances two, three and four
-- from one neighbor. The ninth (base) tip contributes -8.
theorem balanced (a b c : Nat) (count : a+b+c = 8)
    (pairing : -8 + 4*(a : Int) - 2*(b : Int) + (c : Int) = 0) :
    a = b := by omega

-- With four remaining targets and two balanced directions per line,
-- no centered transversal leaves precisely two used lines out of four.
theorem twoLines (a b c d : Nat) (ha : a ≤ 1) (hb : b ≤ 1)
    (hc : c ≤ 1) (hd : d ≤ 1) (targets : 2*a+2*b+2*c+2*d = 4) :
    a+b+c+d = 2 ∧ a*b+a*c+a*d+b*c+b*d+c*d = 1 := by
  have step (x : Nat) (h : x ≤ 1) : x = 0 ∨ x = 1 := by omega
  rcases step a ha with rfl|rfl <;> rcases step b hb with rfl|rfl <;>
    rcases step c hc with rfl|rfl <;> rcases step d hd with rfl|rfl <;>
    simp_all

#print axioms seventhDistances
#print axioms balanced
#print axioms twoLines
end GO24

namespace GO24
variable {V : Type} (G : Geometry V)

def contribution (x t : V) (w : Int) (y : V) : Int :=
  if G.d y t < G.d x t then 4*w else -w

theorem pencilPerm {x t : V} (pt : G.point x = true)
    (pos : 0 < G.d x t) (short : G.d x t < 8) (w : Int) :
    ((G.near x).map (contribution G x t w)).Perm (pencil w) := by
  have h := G.neighbors pos short (contribution G x t w) (4*w) (-w)
    (fun y _ e => by simp [contribution, show G.d y t < G.d x t by omega])
    (fun y _ e => by simp [contribution, show ¬ G.d y t < G.d x t by omega])
  rw [G.degree, pt] at h
  exact h

theorem incidentZero {x t : V} (pt : G.point x = true)
    (pos : 0 < G.d x t) (short : G.d x t < 8) (w : Int) :
    total id ((G.near x).map (contribution G x t w)) = 0 := by
  rw [permTotal id (pencilPerm G pt pos short w)]
  simpa using pencilZero [w]

#print axioms Geometry.lineRule
#print axioms Geometry.routeUnique
#print axioms Geometry.oppositeStart
#print axioms incidentZero
end GO24
#print axioms GO24.Geometry.apartment
