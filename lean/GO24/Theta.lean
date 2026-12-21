import GO24.Realize

/-! Completeness of the checker's line-word enumeration (three arms between
opposite lines). -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

namespace Th
open Check

def lit : Diagram := ⟨21, theta, #[#[0, 2, 4, 6, 2, 4, 6, 2, 4, 6, 8, 4, 6, 8, 2, 4, 6, 8, 4, 6, 8, 1, 7, 1, 3, 5, 3, 5, 7, 3, 5, 7], #[2, 0, 2, 4, 2, 2, 4, 4, 6, 8, 6, 6, 8, 8, 4, 6, 8, 6, 6, 8, 8, 3, 5, 1, 1, 3, 5, 7, 7, 5, 7, 7], #[4, 2, 0, 2, 4, 2, 2, 6, 8, 6, 4, 8, 8, 6, 6, 8, 6, 4, 8, 8, 6, 5, 3, 3, 1, 1, 7, 7, 5, 7, 7, 5], #[6, 4, 2, 0, 6, 4, 2, 8, 6, 4, 2, 8, 6, 4, 8, 6, 4, 2, 8, 6, 4, 7, 1, 5, 3, 1, 7, 5, 3, 7, 5, 3], #[2, 2, 4, 6, 0, 4, 6, 4, 6, 8, 8, 6, 8, 6, 4, 6, 8, 8, 6, 8, 6, 3, 7, 1, 3, 5, 5, 7, 7, 5, 7, 7], #[4, 2, 2, 4, 4, 0, 4, 6, 8, 8, 6, 8, 6, 8, 6, 8, 8, 6, 8, 6, 8, 5, 5, 3, 1, 3, 7, 7, 7, 7, 7, 7], #[6, 4, 2, 2, 6, 4, 0, 8, 8, 6, 4, 6, 8, 6, 8, 8, 6, 4, 6, 8, 6, 7, 3, 5, 3, 1, 7, 7, 5, 7, 7, 5], #[2, 4, 6, 8, 4, 6, 8, 0, 2, 4, 6, 2, 4, 6, 2, 4, 6, 8, 4, 6, 8, 1, 7, 3, 5, 7, 1, 3, 5, 3, 5, 7], #[4, 6, 8, 6, 6, 8, 8, 2, 0, 2, 4, 2, 2, 4, 4, 6, 8, 6, 6, 8, 8, 3, 5, 5, 7, 7, 1, 1, 3, 5, 7, 7], #[6, 8, 6, 4, 8, 8, 6, 4, 2, 0, 2, 4, 2, 2, 6, 8, 6, 4, 8, 8, 6, 5, 3, 7, 7, 5, 3, 1, 1, 7, 7, 5], #[8, 6, 4, 2, 8, 6, 4, 6, 4, 2, 0, 6, 4, 2, 8, 6, 4, 2, 8, 6, 4, 7, 1, 7, 5, 3, 5, 3, 1, 7, 5, 3], #[4, 6, 8, 8, 6, 8, 6, 2, 2, 4, 6, 0, 4, 6, 4, 6, 8, 8, 6, 8, 6, 3, 7, 5, 7, 7, 1, 3, 5, 5, 7, 7], #[6, 8, 8, 6, 8, 6, 8, 4, 2, 2, 4, 4, 0, 4, 6, 8, 8, 6, 8, 6, 8, 5, 5, 7, 7, 7, 3, 1, 3, 7, 7, 7], #[8, 8, 6, 4, 6, 8, 6, 6, 4, 2, 2, 6, 4, 0, 8, 8, 6, 4, 6, 8, 6, 7, 3, 7, 7, 5, 5, 3, 1, 7, 7, 5], #[2, 4, 6, 8, 4, 6, 8, 2, 4, 6, 8, 4, 6, 8, 0, 2, 4, 6, 2, 4, 6, 1, 7, 3, 5, 7, 3, 5, 7, 1, 3, 5], #[4, 6, 8, 6, 6, 8, 8, 4, 6, 8, 6, 6, 8, 8, 2, 0, 2, 4, 2, 2, 4, 3, 5, 5, 7, 7, 5, 7, 7, 1, 1, 3], #[6, 8, 6, 4, 8, 8, 6, 6, 8, 6, 4, 8, 8, 6, 4, 2, 0, 2, 4, 2, 2, 5, 3, 7, 7, 5, 7, 7, 5, 3, 1, 1], #[8, 6, 4, 2, 8, 6, 4, 8, 6, 4, 2, 8, 6, 4, 6, 4, 2, 0, 6, 4, 2, 7, 1, 7, 5, 3, 7, 5, 3, 5, 3, 1], #[4, 6, 8, 8, 6, 8, 6, 4, 6, 8, 8, 6, 8, 6, 2, 2, 4, 6, 0, 4, 6, 3, 7, 5, 7, 7, 5, 7, 7, 1, 3, 5], #[6, 8, 8, 6, 8, 6, 8, 6, 8, 8, 6, 8, 6, 8, 4, 2, 2, 4, 4, 0, 4, 5, 5, 7, 7, 7, 7, 7, 7, 3, 1, 3], #[8, 8, 6, 4, 6, 8, 6, 8, 8, 6, 4, 6, 8, 6, 6, 4, 2, 2, 6, 4, 0, 7, 3, 7, 7, 5, 7, 7, 5, 5, 3, 1], #[1, 3, 5, 7, 3, 5, 7, 1, 3, 5, 7, 3, 5, 7, 1, 3, 5, 7, 3, 5, 7, 0, 8, 2, 4, 6, 2, 4, 6, 2, 4, 6], #[7, 5, 3, 1, 7, 5, 3, 7, 5, 3, 1, 7, 5, 3, 7, 5, 3, 1, 7, 5, 3, 8, 0, 6, 4, 2, 6, 4, 2, 6, 4, 2], #[1, 1, 3, 5, 1, 3, 5, 3, 5, 7, 7, 5, 7, 7, 3, 5, 7, 7, 5, 7, 7, 2, 6, 0, 2, 4, 4, 6, 8, 4, 6, 8], #[3, 1, 1, 3, 3, 1, 3, 5, 7, 7, 5, 7, 7, 7, 5, 7, 7, 5, 7, 7, 7, 4, 4, 2, 0, 2, 6, 8, 6, 6, 8, 6], #[5, 3, 1, 1, 5, 3, 1, 7, 7, 5, 3, 7, 7, 5, 7, 7, 5, 3, 7, 7, 5, 6, 2, 4, 2, 0, 8, 6, 4, 8, 6, 4], #[3, 5, 7, 7, 5, 7, 7, 1, 1, 3, 5, 1, 3, 5, 3, 5, 7, 7, 5, 7, 7, 2, 6, 4, 6, 8, 0, 2, 4, 4, 6, 8], #[5, 7, 7, 5, 7, 7, 7, 3, 1, 1, 3, 3, 1, 3, 5, 7, 7, 5, 7, 7, 7, 4, 4, 6, 8, 6, 2, 0, 2, 6, 8, 6], #[7, 7, 5, 3, 7, 7, 5, 5, 3, 1, 1, 5, 3, 1, 7, 7, 5, 3, 7, 7, 5, 6, 2, 8, 6, 4, 4, 2, 0, 8, 6, 4], #[3, 5, 7, 7, 5, 7, 7, 3, 5, 7, 7, 5, 7, 7, 1, 1, 3, 5, 1, 3, 5, 2, 6, 4, 6, 8, 4, 6, 8, 0, 2, 4], #[5, 7, 7, 5, 7, 7, 7, 5, 7, 7, 5, 7, 7, 7, 3, 1, 1, 3, 3, 1, 3, 4, 4, 6, 8, 6, 6, 8, 6, 2, 0, 2], #[7, 7, 5, 3, 7, 7, 5, 7, 7, 5, 3, 7, 7, 5, 5, 3, 1, 1, 5, 3, 1, 6, 2, 8, 6, 4, 8, 6, 4, 4, 2, 0]], true⟩

set_option maxRecDepth 100000 in
theorem thetaEq : mkDiagram 21 theta 2 = lit := by decide +kernel

def spare (i : Nat) : Bool := [4, 5, 6, 11, 12, 13, 18, 19, 20].contains i
def lineOf (c : Nat) : Nat := 2 + 3 * (c / 7) + (c % 7 - 4)
def M (i j : Nat) : Nat := lit.d[i]![j]!
def ln (j : Nat) : Tri := theta[j]!

/-- Arm and route position of each non-spare vertex. -/
def armOf (i : Nat) : Nat := if i < 21 then i / 7 else if i < 23 then 0 else (i - 23) / 3
def posOf (i : Nat) : Nat :=
  if i < 21 then 2 * (i % 7) + 1 else if i = 21 then 0 else if i = 22 then 8 else 2 * ((i - 23) % 3) + 2

def tdist (r k s l : Nat) : Nat :=
  if r = s then (if k ≤ l then l - k else k - l) else min (k + l) (16 - (k + l))

theorem tables : Tables 21 11 M ln spare lineOf := by
  constructor <;> decide +kernel

theorem factCore : ∀ i, i < 32 → ∀ j, j < 32 → spare i = false → spare j = false →
    M i j = tdist (armOf i) (posOf i) (armOf j) (posOf j) := by decide +kernel

theorem factShape : ∀ i, i < 32 → spare i = false →
    armOf i < 3 ∧ posOf i ≤ 8 ∧ (posOf i % 2 = 1 ↔ i < 21) := by decide +kernel

theorem factLn : ln 0 = (0, 7, 14) ∧ ln 1 = (3, 10, 17) ∧
    ∀ j, j < 9 → (ln (2 + j)).1 = 7 * (j / 3) + j % 3 ∧
      (ln (2 + j)).2.1 = 7 * (j / 3) + j % 3 + 1 ∧
      (ln (2 + j)).2.2 = 7 * (j / 3) + j % 3 + 4 := by decide +kernel

theorem litShape : lit.n = 21 ∧ lit.lines = theta ∧ theta.size = 11 := by decide

theorem factArm : ∀ m, m < 9 →
    spare (ln (2 + m)).1 = false ∧ armOf (ln (2 + m)).1 = m / 3 ∧ posOf (ln (2 + m)).1 = 2 * (m % 3) + 1 ∧
    spare (ln (2 + m)).2.1 = false ∧ armOf (ln (2 + m)).2.1 = m / 3 ∧
      posOf (ln (2 + m)).2.1 = 2 * (m % 3) + 3 ∧
    spare (ln (2 + m)).2.2 = true ∧ (ln (2 + m)).2.2 / 7 = m / 3 ∧ (ln (2 + m)).2.2 % 7 - 4 = m % 3 ∧
    spare (21 + (2 + m)) = false ∧ armOf (21 + (2 + m)) = m / 3 ∧
      posOf (21 + (2 + m)) = 2 * (m % 3) + 2 := by decide +kernel

theorem factXY : spare 0 = false ∧ spare 7 = false ∧ spare 14 = false ∧ spare 3 = false ∧
    spare 10 = false ∧ spare 17 = false ∧ spare 21 = false ∧ spare 22 = false ∧
    armOf 0 = 0 ∧ posOf 0 = 1 ∧ armOf 7 = 1 ∧ posOf 7 = 1 ∧ armOf 14 = 2 ∧ posOf 14 = 1 ∧
    armOf 3 = 0 ∧ posOf 3 = 7 ∧ armOf 10 = 1 ∧ posOf 10 = 7 ∧ armOf 17 = 2 ∧ posOf 17 = 7 ∧
    armOf 21 = 0 ∧ posOf 21 = 0 ∧ armOf 22 = 0 ∧ posOf 22 = 8 := by decide

end Th
/-! ### Geometry of three routes between opposite lines -/

theorem routeUpper {x t : V} {p : Nat → V} (rt : G.Route x t p) (opp : G.d x t = 8)
    (k m : Nat) (h : k + m ≤ 8) : G.d (p k) (p (k + m)) ≤ m := by
  induction m with
  | zero => simp [(G.zero _ _).mpr rfl]
  | succ m ih =>
    have tr := G.triangle (p k) (p (k + m)) (p (k + m + 1))
    have f := G.firstDist (routeEdge rt opp (k + m) (by omega))
    have s := G.symDist (p (k + m)) (p (k + m + 1))
    have := ih (by omega)
    rw [show k + (m + 1) = k + m + 1 by omega]
    omega

theorem routeSeg {x t : V} {p : Nat → V} (rt : G.Route x t p) (opp : G.d x t = 8)
    (k l : Nat) (hk : k ≤ 8) (hl : l ≤ 8) :
    G.d (p k) (p l) = if k ≤ l then l - k else k - l := by
  have geo (a b : Nat) (ab : a ≤ b) (hb : b ≤ 8) : G.d (p a) (p b) = b - a := by
    have u := routeUpper rt opp a (b - a) (by omega)
    rw [show a + (b - a) = b by omega] at u
    have la := routeLevel rt opp a (by omega)
    have lb := routeLevel rt opp b hb
    have tr := G.triangle (p a) (p b) t
    omega
  by_cases kl : k ≤ l
  · rw [if_pos kl]; exact geo k l kl hl
  · rw [if_neg kl, G.symDist]; exact geo l k (by omega) hk

theorem routeColorB {x t : V} {p : Nat → V} (rt : G.Route x t p) (opp : G.d x t = 8)
    (i : Nat) (hi : i ≤ 8) : G.point (p i) = if i % 2 = 0 then G.point x else !G.point x := by
  have xt := (G.parity x t).mp (by omega)
  have par := G.parity (p i) t
  rw [routeLevel rt opp i hi, ← xt] at par
  by_cases e : i % 2 = 0
  · rw [if_pos e]; exact par.mp (by omega)
  · rw [if_neg e]
    cases h : G.point (p i) <;> cases hx : G.point x <;> simp_all <;> omega

section theta
variable {X Y : V} {P : Nat → Nat → V} (rt : ∀ r, r < 3 → G.Route X Y (P r))
  (opp : G.d X Y = 8) (lx : G.point X = false)
  (diff : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 1 ≠ P s 1)

include rt opp diff in
theorem routesDist (r s k l : Nat) (hr : r < 3) (hs : s < 3) (hk : k ≤ 8) (hl : l ≤ 8) :
    G.d (P r k) (P s l) = Th.tdist r k s l := by
  unfold Th.tdist
  by_cases e : r = s
  · subst e; rw [if_pos rfl]; exact routeSeg (rt r hr) opp k l hk hl
  rw [if_neg e]
  have R := mkRing (rt r hr) (rt s hs) opp (diff r s hr hs e) (b := G.point X) rfl
  have v := mkRingV (rt r hr) (rt s hs) opp (diff r s hr hs e) (b := G.point X) rfl
  have c := ringCyc (mkRing (rt r hr) (rt s hs) opp (diff r s hr hs e) (b := G.point X) rfl)
    k ((16 - l) % 16) (by omega) (Nat.mod_lt _ (by decide))
  rw [v, v, pairLo _ _ k hk] at c
  have q0 : P s 0 = P r 0 := (rt s hs).start.trans (rt r hr).start.symm
  have q8 : P s 8 = P r 8 := (routeEnd (rt s hs) opp).trans (routeEnd (rt r hr) opp).symm
  have side : pairV (P r) (P s) ((16 - l) % 16) = P s l := by
    by_cases l0 : l = 0
    · subst l0; rw [show (16 - 0) % 16 = 0 by rfl, pairLo _ _ 0 (by omega), q0]
    by_cases l8 : l = 8
    · subst l8; rw [show (16 - 8) % 16 = 8 by rfl, pairLo _ _ 8 (by omega), q8]
    rw [Nat.mod_eq_of_lt (by omega), pairHi _ _ (16 - l) (by omega) (by omega),
      show 16 - (16 - l) = l by omega]
  rw [side] at c
  rw [c]
  dsimp only [cycd]
  repeat' split
  all_goals omega

/-- The diagram vertex map for three routes between opposite lines. -/
noncomputable def thV (G : Geometry V) (P : Nat → Nat → V) (i : Nat) : V :=
  if Th.spare i then
    thirdOf G (P (i / 7) (2 * (i % 7 - 4) + 2)) (P (i / 7) (2 * (i % 7 - 4) + 1))
      (P (i / 7) (2 * (i % 7 - 4) + 3))
  else P (Th.armOf i) (Th.posOf i)

include rt opp lx in
theorem routeArmPerm (r k : Nat) (hr : r < 3) (hk : k < 3) :
    (G.near (P r (2 * k + 2))).Perm
      [P r (2 * k + 1), P r (2 * k + 3), thirdOf G (P r (2 * k + 2)) (P r (2 * k + 1)) (P r (2 * k + 3))] := by
  have e1 := G.undirected _ _ (routeEdge (rt r hr) opp (2 * k + 1) (by omega))
  have e2 := routeEdge (rt r hr) opp (2 * k + 2) (by omega)
  have ne : P r (2 * k + 1) ≠ P r (2 * k + 3) := by
    intro e
    have a := routeLevel (rt r hr) opp (2 * k + 1) (by omega)
    have b := routeLevel (rt r hr) opp (2 * k + 3) (by omega)
    rw [e] at a; omega
  have line : G.point (P r (2 * k + 2)) = false := by
    rw [routeColorB (rt r hr) opp _ (by omega), if_pos (by omega), lx]
  obtain ⟨c, h⟩ := thirdExists e1 e2 ne line
  rw [thirdOf_eq h]; exact h

/-- Three distinct neighbours of a line are all of them. -/
theorem perm3 {L a b c : V} (line : G.point L = false) (ha : a ∈ G.near L) (hb : b ∈ G.near L)
    (hc : c ∈ G.near L) (ab : a ≠ b) (ac : a ≠ c) (bc : b ≠ c) : (G.near L).Perm [a, b, c] := by
  obtain ⟨c', h⟩ := thirdExists ha hb ab line
  have m := h.mem_iff.mp hc
  simp only [List.mem_cons, List.not_mem_nil, or_false] at m
  rcases m with e | e | e
  · exact absurd e.symm ac
  · exact absurd e.symm bc
  · rw [e]; exact h

include rt opp lx diff in
theorem thEmbeds : Embeds 21 11 Th.M Th.ln Th.spare (thV G P) G := by
  have T := Th.tables
  have core (i : Nat) (h : Th.spare i = false) : thV G P i = P (Th.armOf i) (Th.posOf i) := by
    unfold thV; rw [h]; rfl
  have q0 (r : Nat) (hr : r < 3) : P r 0 = X := (rt r hr).start
  have q8 (r : Nat) (hr : r < 3) : P r 8 = Y := routeEnd (rt r hr) opp
  have permArm (m : Nat) (hm : m < 9) :
      (G.near (thV G P (21 + (2 + m)))).Perm
        [thV G P (Th.ln (2 + m)).1, thV G P (Th.ln (2 + m)).2.1, thV G P (Th.ln (2 + m)).2.2] := by
    obtain ⟨s1, a1, p1, s2, a2, p2, s3, d3, m3, s4, a4, p4⟩ := Th.factArm m hm
    rw [core _ s1, core _ s2, core _ s4, a1, p1, a2, p2, a4, p4]
    have sp : thV G P (Th.ln (2 + m)).2.2 = thirdOf G (P (m / 3) (2 * (m % 3) + 2))
        (P (m / 3) (2 * (m % 3) + 1)) (P (m / 3) (2 * (m % 3) + 3)) := by
      unfold thV; rw [s3, if_pos rfl, d3, m3]
    rw [sp]
    exact routeArmPerm rt opp lx (m / 3) (m % 3) (by omega) (by omega)
  obtain ⟨x0, x7, x14, x3, x10, x17, x21, x22, a0, p0, a7, p7, a14, p14, a3, p3, a10, p10, a17,
    p17, a21, p21, a22, p22⟩ := Th.factXY
  obtain ⟨l0, l1, _⟩ := Th.factLn
  have lineX : (G.near (thV G P 21)).Perm [thV G P 0, thV G P 7, thV G P 14] := by
    rw [core _ x21, core _ x0, core _ x7, core _ x14, a21, p21, a0, p0, a7, p7, a14, p14, q0 0 (by omega)]
    have m (r : Nat) (hr : r < 3) : P r 1 ∈ G.near X := by
      have := routeEdge (rt r hr) opp 0 (by omega); rwa [q0 r hr] at this
    exact perm3 lx (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
      (diff 0 1 (by omega) (by omega) (by omega)) (diff 0 2 (by omega) (by omega) (by omega))
      (diff 1 2 (by omega) (by omega) (by omega))
  have ly : G.point Y = false := by
    rw [← q8 0 (by omega), routeColorB (rt 0 (by omega)) opp 8 (by omega), if_pos (by omega), lx]
  have lineY : (G.near (thV G P 22)).Perm [thV G P 3, thV G P 10, thV G P 17] := by
    rw [core _ x22, core _ x3, core _ x10, core _ x17, a22, p22, a3, p3, a10, p10, a17, p17, q8 0 (by omega)]
    have m (r : Nat) (hr : r < 3) : P r 7 ∈ G.near Y := by
      have := G.undirected _ _ (routeEdge (rt r hr) opp 7 (by omega)); rwa [q8 r hr] at this
    have d7 (r s : Nat) (hr : r < 3) (hs : s < 3) (ne : r ≠ s) : P r 7 ≠ P s 7 := by
      intro e
      have ap := G.apartment (rt r hr) (rt s hs) opp (diff r s hr hs ne)
      have := ap.meet 7 7 (by omega) (by omega) e; omega
    exact perm3 ly (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
      (d7 0 1 (by omega) (by omega) (by omega)) (d7 0 2 (by omega) (by omega) (by omega))
      (d7 1 2 (by omega) (by omega) (by omega))
  have perm : ∀ j, j < 11 → (G.near (thV G P (21 + j))).Perm
      [thV G P (Th.ln j).1, thV G P (Th.ln j).2.1, thV G P (Th.ln j).2.2] := by
    intro j hj
    by_cases j0 : j = 0
    · subst j0; rw [l0]; exact lineX
    by_cases j1 : j = 1
    · subst j1; rw [l1]; exact lineY
    obtain ⟨m, rfl⟩ : ∃ m, j = 2 + m := ⟨j - 2, by omega⟩
    exact permArm m (by omega)
  have lns : ∀ j, j < 11 → G.point (thV G P (21 + j)) = false := by
    intro j hj
    have nsp : Th.spare (21 + j) = false := by
      cases h : Th.spare (21 + j)
      · rfl
      · have := T.spareLt (21 + j) (by omega) h; omega
    obtain ⟨ar, po, od⟩ := Th.factShape (21 + j) (by omega) nsp
    rw [core _ nsp, routeColorB (rt _ ar) opp _ po, lx]
    have : Th.posOf (21 + j) % 2 = 0 := by
      have : ¬ Th.posOf (21 + j) % 2 = 1 := fun h => absurd (od.mp h) (by omega)
      omega
    simp [this]
  refine ⟨?_, lns, perm, ?_⟩
  · intro i hi
    cases s : Th.spare i
    · obtain ⟨ar, po, od⟩ := Th.factShape i (by omega) s
      rw [core _ s, routeColorB (rt _ ar) opp _ po, lx]
      have : Th.posOf i % 2 = 1 := od.mpr hi
      simp [show ¬ Th.posOf i % 2 = 0 by omega]
    · obtain ⟨lt, cc, _, _⟩ := T.spareLine i hi s
      have m : thV G P i ∈ [thV G P (Th.ln (Th.lineOf i)).1, thV G P (Th.ln (Th.lineOf i)).2.1,
          thV G P (Th.ln (Th.lineOf i)).2.2] := by rw [cc]; simp
      have e := (perm _ lt).mem_iff.mpr m
      have := G.bipartite _ _ e
      rw [lns _ lt] at this
      cases h : G.point (thV G P i) <;> simp_all
  · intro i j hi hj si sj
    obtain ⟨ai, pi, _⟩ := Th.factShape i hi si
    obtain ⟨aj, pj, _⟩ := Th.factShape j hj sj
    rw [core _ si, core _ sj, routesDist rt opp diff _ _ _ _ ai aj pi pj, Th.factCore i hi j hj si sj]

end theta

/-- The spare point of the `k`-th inner line of arm `r`. -/
noncomputable def thSp (G : Geometry V) (P : Nat → Nat → V) (r k : Nat) : V :=
  thirdOf G (P r (2 * k + 2)) (P r (2 * k + 1)) (P r (2 * k + 3))

/-- The seven distances an observer reads on one arm between the lines. -/
noncomputable def lineArm (G : Geometry V) (P : Nat → Nat → V) (r : Nat) (z : V) : Check.Word :=
  #[G.d (P r 1) z / 2, G.d (P r 3) z / 2, G.d (P r 5) z / 2, G.d (P r 7) z / 2,
    G.d (thSp G P r 0) z / 2, G.d (thSp G P r 1) z / 2, G.d (thSp G P r 2) z / 2]

theorem thWord (P : Nat → Nat → V) (z : V) :
    Check.realWord G (thV G P) z 21 = lineArm G P 0 z ++ lineArm G P 1 z ++ lineArm G P 2 z := rfl

theorem ends3 {v0 v1 v2 h : Nat} (hh : h ≤ 3) (q : [v0, v1, v2].Perm [h, h+1, h+1]) :
    #[v0, v1, v2] ∈ Check.lineEnds := by
  have m0 := q.mem_iff.mp (show v0 ∈ [v0, v1, v2] by simp)
  have m1 := q.mem_iff.mp (show v1 ∈ [v0, v1, v2] by simp)
  have m2 := q.mem_iff.mp (show v2 ∈ [v0, v1, v2] by simp)
  have sum := permTotal (fun (n : Nat) => (n : Int)) q
  simp only [List.mem_cons, List.not_mem_nil, or_false, or_self, total] at m0 m1 m2 sum
  simp only [Check.lineEnds, List.mem_flatMap, List.mem_map, List.mem_range]
  refine ⟨h, by omega, ?_⟩
  rcases m0 with e0 | e0 <;> rcases m1 with e1 | e1 <;> rcases m2 with e2 | e2 <;>
    (try omega) <;> subst e0 e1 e2
  all_goals first
    | exact ⟨0, by omega, rfl⟩
    | exact ⟨1, by omega, rfl⟩
    | exact ⟨2, by omega, rfl⟩

section theta2
variable {X Y : V} {P : Nat → Nat → V} (rt : ∀ r, r < 3 → G.Route X Y (P r))
  (opp : G.d X Y = 8) (lx : G.point X = false)
  (diff : ∀ r s, r < 3 → s < 3 → r ≠ s → P r 1 ≠ P s 1)
include rt opp lx

theorem thLine (r k : Nat) (hr : r < 3) (hk : k < 3) : G.point (P r (2 * k + 2)) = false := by
  rw [routeColorB (rt r hr) opp _ (by omega), if_pos (by omega), lx]

theorem thSpPoint (r k : Nat) (hr : r < 3) (hk : k < 3) : G.point (thSp G P r k) = true := by
  have e := (routeArmPerm rt opp lx r k hr hk).mem_iff.mpr (show thSp G P r k ∈ _ by simp [thSp])
  have := G.bipartite _ _ e
  rw [thLine rt opp lx r k hr hk] at this
  cases h : G.point (thSp G P r k) <;> simp_all

theorem lineArmMem (r : Nat) (hr : r < 3) (z : V) (pz : G.point z = true) :
    lineArm G P r z ∈ Check.armsL (G.d (P r 1) z / 2) (G.d (P r 7) z / 2) false := by
  have tri (k : Nat) (hk : k < 3) :
      Check.third (G.d (P r (2*k+1)) z / 2) (G.d (P r (2*k+3)) z / 2) =
        some (G.d (thSp G P r k) z / 2) := by
    rw [Check.third_eq]
    exact G.triple (thLine rt opp lx r k hr hk) (routeArmPerm rt opp lx r k hr hk) pz
  have h0 := tri 0 (by decide)
  have h1 := tri 1 (by decide)
  have h2 := tri 2 (by decide)
  simp only [Nat.mul_zero, Nat.zero_add, Nat.mul_one] at h0 h1 h2
  have bd (v : V) : G.d v z / 2 < 5 := by have := G.diameter v z; omega
  unfold Check.armsL
  simp only [List.mem_flatMap, List.mem_range, List.mem_filterMap, Bool.false_eq_true, if_false]
  refine ⟨_, bd (P r 3), _, bd (P r 5), 0, by decide, ?_⟩
  simp only [Check.chain, h0, h1, h2]
  rfl

set_option maxHeartbeats 4000000 in
include diff in
/-- Completeness of the line-word enumeration: for three routes between
opposite lines through the three points of `X`, and any observer point `z`
whose spare distances do not mark a seventh point, the word `z` reads is one
of `Check.lineWords`. -/
theorem lineWordComplete (z : V) (pz : G.point z = true)
    (noSev : ¬ ∀ r, r < 3 → G.d (thSp G P r 0) z = 6 ∧ G.d (thSp G P r 2) z = 6) :
    Check.realWord G (thV G P) z 21 ∈ Check.lineWords := by
  have q0 (r : Nat) (hr : r < 3) : P r 0 = X := (rt r hr).start
  have q8 (r : Nat) (hr : r < 3) : P r 8 = Y := routeEnd (rt r hr) opp
  have ly : G.point Y = false := by
    rw [← q8 0 (by omega), routeColorB (rt 0 (by omega)) opp 8 (by omega), if_pos (by omega), lx]
  -- the observer's distances to the points of X and of Y
  have endX : #[G.d (P 0 1) z / 2, G.d (P 1 1) z / 2, G.d (P 2 1) z / 2] ∈ Check.lineEnds := by
    have m (r : Nat) (hr : r < 3) : P r 1 ∈ G.near X := by
      have := routeEdge (rt r hr) opp 0 (by omega); rwa [q0 r hr] at this
    have pm := perm3 lx (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
      (diff 0 1 (by omega) (by omega) (by omega)) (diff 0 2 (by omega) (by omega) (by omega))
      (diff 1 2 (by omega) (by omega) (by omega))
    obtain ⟨h, hh, q⟩ := G.lineRule lx pz
    exact ends3 hh ((pm.symm.map (fun y => G.d y z / 2)).trans q)
  have endY : #[G.d (P 0 7) z / 2, G.d (P 1 7) z / 2, G.d (P 2 7) z / 2] ∈ Check.lineEnds := by
    have m (r : Nat) (hr : r < 3) : P r 7 ∈ G.near Y := by
      have := G.undirected _ _ (routeEdge (rt r hr) opp 7 (by omega)); rwa [q8 r hr] at this
    have d7 (r s : Nat) (hr : r < 3) (hs : s < 3) (ne : r ≠ s) : P r 7 ≠ P s 7 := by
      intro e
      have ap := G.apartment (rt r hr) (rt s hs) opp (diff r s hr hs ne)
      have := ap.meet 7 7 (by omega) (by omega) e; omega
    have pm := perm3 ly (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
      (d7 0 1 (by omega) (by omega) (by omega)) (d7 0 2 (by omega) (by omega) (by omega))
      (d7 1 2 (by omega) (by omega) (by omega))
    obtain ⟨h, hh, q⟩ := G.lineRule ly pz
    exact ends3 hh ((pm.symm.map (fun y => G.d y z / 2)).trans q)
  have poss : Check.possible (Check.mkDiagram 21 Check.theta 2) (Check.realWord G (thV G P) z 21) = true := by
    rw [Th.thetaEq]
    obtain ⟨hn, hl, hs⟩ := Th.litShape
    exact realPossible Th.lit hn (by rw [hl, hs]) (fun _ _ => rfl) (fun _ => by rw [hl]; rfl)
      Th.tables (thEmbeds rt opp lx diff) z pz
  have sev : Check.seventh (Check.realWord G (thV G P) z 21) = false := by
    cases h : Check.seventh (Check.realWord G (thV G P) z 21)
    · rfl
    · exfalso
      apply noSev
      unfold Check.seventh at h
      rw [thWord] at h
      have flat : lineArm G P 0 z ++ lineArm G P 1 z ++ lineArm G P 2 z =
          #[G.d (P 0 1) z / 2, G.d (P 0 3) z / 2, G.d (P 0 5) z / 2, G.d (P 0 7) z / 2,
            G.d (thSp G P 0 0) z / 2, G.d (thSp G P 0 1) z / 2, G.d (thSp G P 0 2) z / 2,
            G.d (P 1 1) z / 2, G.d (P 1 3) z / 2, G.d (P 1 5) z / 2, G.d (P 1 7) z / 2,
            G.d (thSp G P 1 0) z / 2, G.d (thSp G P 1 1) z / 2, G.d (thSp G P 1 2) z / 2,
            G.d (P 2 1) z / 2, G.d (P 2 3) z / 2, G.d (P 2 5) z / 2, G.d (P 2 7) z / 2,
            G.d (thSp G P 2 0) z / 2, G.d (thSp G P 2 1) z / 2, G.d (thSp G P 2 2) z / 2] := rfl
      rw [flat] at h
      simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true, beq_iff_eq] at h
      obtain ⟨a, b, c, d, e, f⟩ := h
      have ev (r k : Nat) (hr : r < 3) (hk : k < 3) : G.d (thSp G P r k) z % 2 = 0 :=
        (G.parity _ _).mpr (by rw [thSpPoint rt opp lx r k hr hk, pz])
      try simp only [getElem!_pos, List.getElem_toArray, List.getElem_cons_succ, List.getElem_cons_zero,
        Nat.lt_irrefl, Nat.zero_lt_succ, Nat.succ_lt_succ_iff, List.size_toArray, List.length_cons,
        List.length_nil] at a b c d e f
      intro r hr
      have e00 := ev 0 0 (by omega) (by omega)
      have e02 := ev 0 2 (by omega) (by omega)
      have e10 := ev 1 0 (by omega) (by omega)
      have e12 := ev 1 2 (by omega) (by omega)
      have e20 := ev 2 0 (by omega) (by omega)
      have e22 := ev 2 2 (by omega) (by omega)
      have : r = 0 ∨ r = 1 ∨ r = 2 := by omega
      rcases this with rfl | rfl | rfl <;> constructor <;> omega
  rw [thWord] at poss sev ⊢
  unfold Check.lineWords
  simp only [Array.mem_toArray, List.mem_flatMap]
  refine ⟨_, endX, _, endY, ?_⟩
  unfold Check.lineWordsAt
  simp only [List.mem_flatMap, List.mem_filterMap]
  refine ⟨lineArm G P 0 z, lineArmMem rt opp lx 0 (by omega) z pz,
    lineArm G P 1 z, lineArmMem rt opp lx 1 (by omega) z pz,
    lineArm G P 2 z, lineArmMem rt opp lx 2 (by omega) z pz, ?_⟩
  simp only [sev, poss, Bool.not_false, Bool.and_self, if_true]

end theta2

end GO24.Geometry
#print axioms GO24.Geometry.lineWordComplete
