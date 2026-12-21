import GO24.Theta
import GO24.Construction

/-! The nine-tip grid: three rows, three columns, nine joining lines. Vertices
are numbered `p i j = 3i+j`, `q i j = 9+3i+j`, tips `x i j = 18+3i+j`, rows
`27+i`, columns `30+j`, joining lines `33+3i+j`. No compiled evaluation. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

namespace Ni
open Check

def lit : Array (Array Nat) := #[#[0, 2, 2, 6, 8, 8, 6, 8, 8, 2, 4, 4, 4, 6, 6, 4, 6, 6, 2, 4, 4, 6, 8, 8, 6, 8, 8, 1, 7, 7, 3, 5, 5, 1, 3, 3, 5, 7, 7, 5, 7, 7],
  #[2, 0, 2, 8, 6, 8, 8, 6, 8, 4, 2, 4, 6, 4, 6, 6, 4, 6, 4, 2, 4, 8, 6, 8, 8, 6, 8, 1, 7, 7, 5, 3, 5, 3, 1, 3, 7, 5, 7, 7, 5, 7],
  #[2, 2, 0, 8, 8, 6, 8, 8, 6, 4, 4, 2, 6, 6, 4, 6, 6, 4, 4, 4, 2, 8, 8, 6, 8, 8, 6, 1, 7, 7, 5, 5, 3, 3, 3, 1, 7, 7, 5, 7, 7, 5],
  #[6, 8, 8, 0, 2, 2, 6, 8, 8, 4, 6, 6, 2, 4, 4, 4, 6, 6, 6, 8, 8, 2, 4, 4, 6, 8, 8, 7, 1, 7, 3, 5, 5, 5, 7, 7, 1, 3, 3, 5, 7, 7],
  #[8, 6, 8, 2, 0, 2, 8, 6, 8, 6, 4, 6, 4, 2, 4, 6, 4, 6, 8, 6, 8, 4, 2, 4, 8, 6, 8, 7, 1, 7, 5, 3, 5, 7, 5, 7, 3, 1, 3, 7, 5, 7],
  #[8, 8, 6, 2, 2, 0, 8, 8, 6, 6, 6, 4, 4, 4, 2, 6, 6, 4, 8, 8, 6, 4, 4, 2, 8, 8, 6, 7, 1, 7, 5, 5, 3, 7, 7, 5, 3, 3, 1, 7, 7, 5],
  #[6, 8, 8, 6, 8, 8, 0, 2, 2, 4, 6, 6, 4, 6, 6, 2, 4, 4, 6, 8, 8, 6, 8, 8, 2, 4, 4, 7, 7, 1, 3, 5, 5, 5, 7, 7, 5, 7, 7, 1, 3, 3],
  #[8, 6, 8, 8, 6, 8, 2, 0, 2, 6, 4, 6, 6, 4, 6, 4, 2, 4, 8, 6, 8, 8, 6, 8, 4, 2, 4, 7, 7, 1, 5, 3, 5, 7, 5, 7, 7, 5, 7, 3, 1, 3],
  #[8, 8, 6, 8, 8, 6, 2, 2, 0, 6, 6, 4, 6, 6, 4, 4, 4, 2, 8, 8, 6, 8, 8, 6, 4, 4, 2, 7, 7, 1, 5, 5, 3, 7, 7, 5, 7, 7, 5, 3, 3, 1],
  #[2, 4, 4, 4, 6, 6, 4, 6, 6, 0, 6, 6, 2, 8, 8, 2, 8, 8, 2, 6, 6, 4, 8, 8, 4, 8, 8, 3, 5, 5, 1, 7, 7, 1, 5, 5, 3, 7, 7, 3, 7, 7],
  #[4, 2, 4, 6, 4, 6, 6, 4, 6, 6, 0, 6, 8, 2, 8, 8, 2, 8, 6, 2, 6, 8, 4, 8, 8, 4, 8, 3, 5, 5, 7, 1, 7, 5, 1, 5, 7, 3, 7, 7, 3, 7],
  #[4, 4, 2, 6, 6, 4, 6, 6, 4, 6, 6, 0, 8, 8, 2, 8, 8, 2, 6, 6, 2, 8, 8, 4, 8, 8, 4, 3, 5, 5, 7, 7, 1, 5, 5, 1, 7, 7, 3, 7, 7, 3],
  #[4, 6, 6, 2, 4, 4, 4, 6, 6, 2, 8, 8, 0, 6, 6, 2, 8, 8, 4, 8, 8, 2, 6, 6, 4, 8, 8, 5, 3, 5, 1, 7, 7, 3, 7, 7, 1, 5, 5, 3, 7, 7],
  #[6, 4, 6, 4, 2, 4, 6, 4, 6, 8, 2, 8, 6, 0, 6, 8, 2, 8, 8, 4, 8, 6, 2, 6, 8, 4, 8, 5, 3, 5, 7, 1, 7, 7, 3, 7, 5, 1, 5, 7, 3, 7],
  #[6, 6, 4, 4, 4, 2, 6, 6, 4, 8, 8, 2, 6, 6, 0, 8, 8, 2, 8, 8, 4, 6, 6, 2, 8, 8, 4, 5, 3, 5, 7, 7, 1, 7, 7, 3, 5, 5, 1, 7, 7, 3],
  #[4, 6, 6, 4, 6, 6, 2, 4, 4, 2, 8, 8, 2, 8, 8, 0, 6, 6, 4, 8, 8, 4, 8, 8, 2, 6, 6, 5, 5, 3, 1, 7, 7, 3, 7, 7, 3, 7, 7, 1, 5, 5],
  #[6, 4, 6, 6, 4, 6, 4, 2, 4, 8, 2, 8, 8, 2, 8, 6, 0, 6, 8, 4, 8, 8, 4, 8, 6, 2, 6, 5, 5, 3, 7, 1, 7, 7, 3, 7, 7, 3, 7, 5, 1, 5],
  #[6, 6, 4, 6, 6, 4, 4, 4, 2, 8, 8, 2, 8, 8, 2, 6, 6, 0, 8, 8, 4, 8, 8, 4, 6, 6, 2, 5, 5, 3, 7, 7, 1, 7, 7, 3, 7, 7, 3, 5, 5, 1],
  #[2, 4, 4, 6, 8, 8, 6, 8, 8, 2, 6, 6, 4, 8, 8, 4, 8, 8, 0, 6, 6, 6, 6, 6, 6, 6, 6, 3, 7, 7, 3, 7, 7, 1, 5, 5, 5, 7, 7, 5, 7, 7],
  #[4, 2, 4, 8, 6, 8, 8, 6, 8, 6, 2, 6, 8, 4, 8, 8, 4, 8, 6, 0, 6, 6, 6, 6, 6, 6, 6, 3, 7, 7, 7, 3, 7, 5, 1, 5, 7, 5, 7, 7, 5, 7],
  #[4, 4, 2, 8, 8, 6, 8, 8, 6, 6, 6, 2, 8, 8, 4, 8, 8, 4, 6, 6, 0, 6, 6, 6, 6, 6, 6, 3, 7, 7, 7, 7, 3, 5, 5, 1, 7, 7, 5, 7, 7, 5],
  #[6, 8, 8, 2, 4, 4, 6, 8, 8, 4, 8, 8, 2, 6, 6, 4, 8, 8, 6, 6, 6, 0, 6, 6, 6, 6, 6, 7, 3, 7, 3, 7, 7, 5, 7, 7, 1, 5, 5, 5, 7, 7],
  #[8, 6, 8, 4, 2, 4, 8, 6, 8, 8, 4, 8, 6, 2, 6, 8, 4, 8, 6, 6, 6, 6, 0, 6, 6, 6, 6, 7, 3, 7, 7, 3, 7, 7, 5, 7, 5, 1, 5, 7, 5, 7],
  #[8, 8, 6, 4, 4, 2, 8, 8, 6, 8, 8, 4, 6, 6, 2, 8, 8, 4, 6, 6, 6, 6, 6, 0, 6, 6, 6, 7, 3, 7, 7, 7, 3, 7, 7, 5, 5, 5, 1, 7, 7, 5],
  #[6, 8, 8, 6, 8, 8, 2, 4, 4, 4, 8, 8, 4, 8, 8, 2, 6, 6, 6, 6, 6, 6, 6, 6, 0, 6, 6, 7, 7, 3, 3, 7, 7, 5, 7, 7, 5, 7, 7, 1, 5, 5],
  #[8, 6, 8, 8, 6, 8, 4, 2, 4, 8, 4, 8, 8, 4, 8, 6, 2, 6, 6, 6, 6, 6, 6, 6, 6, 0, 6, 7, 7, 3, 7, 3, 7, 7, 5, 7, 7, 5, 7, 5, 1, 5],
  #[8, 8, 6, 8, 8, 6, 4, 4, 2, 8, 8, 4, 8, 8, 4, 6, 6, 2, 6, 6, 6, 6, 6, 6, 6, 6, 0, 7, 7, 3, 7, 7, 3, 7, 7, 5, 7, 7, 5, 5, 5, 1],
  #[1, 1, 1, 7, 7, 7, 7, 7, 7, 3, 3, 3, 5, 5, 5, 5, 5, 5, 3, 3, 3, 7, 7, 7, 7, 7, 7, 0, 8, 8, 4, 4, 4, 2, 2, 2, 6, 6, 6, 6, 6, 6],
  #[7, 7, 7, 1, 1, 1, 7, 7, 7, 5, 5, 5, 3, 3, 3, 5, 5, 5, 7, 7, 7, 3, 3, 3, 7, 7, 7, 8, 0, 8, 4, 4, 4, 6, 6, 6, 2, 2, 2, 6, 6, 6],
  #[7, 7, 7, 7, 7, 7, 1, 1, 1, 5, 5, 5, 5, 5, 5, 3, 3, 3, 7, 7, 7, 7, 7, 7, 3, 3, 3, 8, 8, 0, 4, 4, 4, 6, 6, 6, 6, 6, 6, 2, 2, 2],
  #[3, 5, 5, 3, 5, 5, 3, 5, 5, 1, 7, 7, 1, 7, 7, 1, 7, 7, 3, 7, 7, 3, 7, 7, 3, 7, 7, 4, 4, 4, 0, 8, 8, 2, 6, 6, 2, 6, 6, 2, 6, 6],
  #[5, 3, 5, 5, 3, 5, 5, 3, 5, 7, 1, 7, 7, 1, 7, 7, 1, 7, 7, 3, 7, 7, 3, 7, 7, 3, 7, 4, 4, 4, 8, 0, 8, 6, 2, 6, 6, 2, 6, 6, 2, 6],
  #[5, 5, 3, 5, 5, 3, 5, 5, 3, 7, 7, 1, 7, 7, 1, 7, 7, 1, 7, 7, 3, 7, 7, 3, 7, 7, 3, 4, 4, 4, 8, 8, 0, 6, 6, 2, 6, 6, 2, 6, 6, 2],
  #[1, 3, 3, 5, 7, 7, 5, 7, 7, 1, 5, 5, 3, 7, 7, 3, 7, 7, 1, 5, 5, 5, 7, 7, 5, 7, 7, 2, 6, 6, 2, 6, 6, 0, 4, 4, 4, 8, 8, 4, 8, 8],
  #[3, 1, 3, 7, 5, 7, 7, 5, 7, 5, 1, 5, 7, 3, 7, 7, 3, 7, 5, 1, 5, 7, 5, 7, 7, 5, 7, 2, 6, 6, 6, 2, 6, 4, 0, 4, 8, 4, 8, 8, 4, 8],
  #[3, 3, 1, 7, 7, 5, 7, 7, 5, 5, 5, 1, 7, 7, 3, 7, 7, 3, 5, 5, 1, 7, 7, 5, 7, 7, 5, 2, 6, 6, 6, 6, 2, 4, 4, 0, 8, 8, 4, 8, 8, 4],
  #[5, 7, 7, 1, 3, 3, 5, 7, 7, 3, 7, 7, 1, 5, 5, 3, 7, 7, 5, 7, 7, 1, 5, 5, 5, 7, 7, 6, 2, 6, 2, 6, 6, 4, 8, 8, 0, 4, 4, 4, 8, 8],
  #[7, 5, 7, 3, 1, 3, 7, 5, 7, 7, 3, 7, 5, 1, 5, 7, 3, 7, 7, 5, 7, 5, 1, 5, 7, 5, 7, 6, 2, 6, 6, 2, 6, 8, 4, 8, 4, 0, 4, 8, 4, 8],
  #[7, 7, 5, 3, 3, 1, 7, 7, 5, 7, 7, 3, 5, 5, 1, 7, 7, 3, 7, 7, 5, 5, 5, 1, 7, 7, 5, 6, 2, 6, 6, 6, 2, 8, 8, 4, 4, 4, 0, 8, 8, 4],
  #[5, 7, 7, 5, 7, 7, 1, 3, 3, 3, 7, 7, 3, 7, 7, 1, 5, 5, 5, 7, 7, 5, 7, 7, 1, 5, 5, 6, 6, 2, 2, 6, 6, 4, 8, 8, 4, 8, 8, 0, 4, 4],
  #[7, 5, 7, 7, 5, 7, 3, 1, 3, 7, 3, 7, 7, 3, 7, 5, 1, 5, 7, 5, 7, 7, 5, 7, 5, 1, 5, 6, 6, 2, 6, 2, 6, 8, 4, 8, 8, 4, 8, 4, 0, 4],
  #[7, 7, 5, 7, 7, 5, 3, 3, 1, 7, 7, 3, 7, 7, 3, 5, 5, 1, 7, 7, 5, 7, 7, 5, 5, 5, 1, 6, 6, 2, 6, 6, 2, 8, 8, 4, 8, 8, 4, 4, 4, 0]]

def M (i j : Nat) : Nat := lit[i]![j]!
def ln (j : Nat) : Tri :=
  if j < 3 then (3*j, 3*j+1, 3*j+2)
  else if j < 6 then (9+(j-3), 12+(j-3), 15+(j-3))
  else (j-6, 9+(j-6), 18+(j-6))
def spare (i : Nat) : Bool := decide (18 ≤ i ∧ i < 27)
def lineOf (c : Nat) : Nat := c - 18 + 6

set_option maxRecDepth 100000 in
theorem tables : Tables 27 15 M ln spare lineOf := by constructor <;> decide +kernel

/-- The 16-cycle through rows `i,i'` and columns `j,j'`. -/
def cyc (i i' j j' k : Nat) : Nat :=
  [3*i+j, 33+3*i+j, 9+3*i+j, 30+j, 9+3*i'+j, 33+3*i'+j, 3*i'+j, 27+i',
   3*i'+j', 33+3*i'+j', 9+3*i'+j', 30+j', 9+3*i+j', 33+3*i+j', 3*i+j', 27+i].getD (k % 16) 0

def on (l u : Nat) : Bool := (ln l).1 == u || (ln l).2.1 == u || (ln l).2.2 == u
def adjB (u v : Nat) : Bool :=
  (decide (27 ≤ u ∧ u < 42) && on (u-27) v) || (decide (27 ≤ v ∧ v < 42) && on (v-27) u)
/-- Pairs whose distinctness is part of the hypotheses. -/
def neB (u v : Nat) : Bool :=
  ((List.range 15).any fun l => on l u && on l v && u != v) ||
  ((List.range 9).any fun k => (u == 33+k && (v == 27+k/3 || v == 30+k%3)) ||
    (v == 33+k && (u == 27+k/3 || u == 30+k%3)))

theorem cycAll : ((List.range 3).all fun i => (List.range 3).all fun i' => (List.range 3).all fun j =>
    (List.range 3).all fun j' => (List.range 16).all fun k => i == i' || j == j' ||
      (adjB (cyc i i' j j' k) (cyc i i' j j' (k+1)) && neB (cyc i i' j j' k) (cyc i i' j j' (k+2)))) =
    true := by decide +kernel

theorem cycOK (i) (hi : i < 3) (i') (hi' : i' < 3) (j) (hj : j < 3) (j') (hj' : j' < 3) (k) (hk : k < 16)
    (h : i ≠ i' ∧ j ≠ j') : adjB (cyc i i' j j' k) (cyc i i' j j' (k+1)) = true ∧
      neB (cyc i i' j j' k) (cyc i i' j j' (k+2)) = true := by
  have a := cycAll
  simp only [List.all_eq_true, List.mem_range, Bool.or_eq_true, beq_iff_eq, Bool.and_eq_true] at a
  rcases a i hi i' hi' j hj j' hj' k hk with (e|e)|e
  · exact absurd e h.1
  · exact absurd e h.2
  · exact e

/-- Two core vertices lie on a common 16-cycle. -/
def common (u v : Nat) : Bool :=
  (List.range 3).any fun i => (List.range 3).any fun i' => (List.range 3).any fun j =>
    (List.range 3).any fun j' => (i != i' && j != j') &&
      (List.range 16).any fun a => cyc i i' j j' a == u && (List.range 16).any fun b =>
        cyc i i' j j' b == v && M u v == cycd a b

theorem commonOK : ∀ u, u < 42 → ∀ v, v < 42 → spare u = false → spare v = false →
    common u v = true := by decide +kernel
end Ni

theorem cycMod (i i' j j' k : Nat) : Ni.cyc i i' j j' (k % 16) = Ni.cyc i i' j j' k := by
  unfold Ni.cyc; rw [Nat.mod_mod]

/-- A nine-tip grid, given by its vertex map. -/
structure Nine (G : Geometry V) (g : Nat → V) : Prop where
  line : ∀ j, j < 15 → G.point (g (27+j)) = false
  perm : ∀ j, j < 15 → (G.near (g (27+j))).Perm [g (Ni.ln j).1, g (Ni.ln j).2.1, g (Ni.ln j).2.2]
  neRow : ∀ k, k < 9 → g (33+k) ≠ g (27+k/3)
  neCol : ∀ k, k < 9 → g (33+k) ≠ g (30+k%3)

section
variable {g : Nat → V} (N : Nine G g)
include N

theorem Nine.inc {l u : Nat} (hl : l < 15) (h : Ni.on l u = true) : g u ∈ G.near (g (27+l)) := by
  apply (N.perm l hl).mem_iff.mpr
  unfold Ni.on at h
  simp only [Bool.or_eq_true, beq_iff_eq] at h
  rcases h with (e|e)|e <;> simp [e]

theorem Nine.adj {u v : Nat} (h : Ni.adjB u v = true) : g v ∈ G.near (g u) := by
  unfold Ni.adjB at h
  simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with ⟨⟨a, b⟩, o⟩ | ⟨⟨a, b⟩, o⟩
  · have := N.inc (l := u-27) (by omega) o
    rwa [show 27 + (u-27) = u by omega] at this
  · have := N.inc (l := v-27) (by omega) o
    rw [show 27 + (v-27) = v by omega] at this
    exact G.undirected _ _ this

theorem Nine.ne {u v : Nat} (h : Ni.neB u v = true) : g u ≠ g v := by
  unfold Ni.neB at h
  simp only [Bool.or_eq_true, List.any_eq_true, List.mem_range, Bool.and_eq_true, beq_iff_eq,
    bne_iff_ne] at h
  rcases h with ⟨l, hl, ⟨a, b⟩, ne⟩ | ⟨k, hk, ⟨a, b⟩ | ⟨a, b⟩⟩
  · have nd := (N.perm l hl).nodup_iff.mp (G.distinct _)
    simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
    obtain ⟨⟨n1, n2⟩, n3, _⟩ := nd
    unfold Ni.on at a b
    simp only [Bool.or_eq_true, beq_iff_eq] at a b
    rcases a with (a|a)|a <;> rcases b with (b|b)|b <;> rw [← a, ← b] at ne ⊢
    · exact absurd rfl ne
    · exact n1
    · exact n2
    · exact Ne.symm n1
    · exact absurd rfl ne
    · exact n3
    · exact Ne.symm n2
    · exact Ne.symm n3
    · exact absurd rfl ne
  · subst a; rcases b with b|b <;> subst b
    · exact N.neRow k hk
    · exact N.neCol k hk
  · subst a; rcases b with b|b <;> subst b
    · exact (N.neRow k hk).symm
    · exact (N.neCol k hk).symm

theorem Nine.pts (i : Nat) (hi : i < 27) : G.point (g i) = true := by
  have ex : ∀ i, i < 27 → ∃ l, l < 15 ∧ Ni.on l i = true := by decide +kernel
  obtain ⟨l, hl, o⟩ := ex i hi
  have b := G.bipartite _ _ (N.inc hl o)
  rw [N.line l hl] at b
  simpa using b

noncomputable def Nine.ring (i i' j j' : Nat) (hi : i < 3) (hi' : i' < 3) (n : i ≠ i') (hj : j < 3)
    (hj' : j' < 3) (m : j ≠ j') : G.Ring true where
  atV k := g (Ni.cyc i i' j j' k.val)
  color := N.pts _ (by show 3*i+j < 27; omega)
  edge k := by
    have h := finVal k 1
    rw [show (1 : Fin 16) = ⟨1 % 16, by decide⟩ from rfl, h, cycMod]
    exact N.adj (Ni.cycOK i hi i' hi' j hj j' hj' k.val k.isLt ⟨n, m⟩).1
  nb k := by
    have h := finVal k 2
    rw [show (2 : Fin 16) = ⟨2 % 16, by decide⟩ from rfl, h, cycMod]
    exact N.ne (Ni.cycOK i hi i' hi' j hj j' hj' k.val k.isLt ⟨n, m⟩).2

theorem Nine.embeds : Embeds 27 15 Ni.M Ni.ln Ni.spare g G where
  pts := N.pts
  lns := N.line
  perm := N.perm
  core u v hu hv su sv := by
    have h := Ni.commonOK u hu v hv su sv
    unfold Ni.common at h
    simp only [List.any_eq_true, List.mem_range, Bool.and_eq_true, beq_iff_eq, bne_iff_ne] at h
    obtain ⟨i, hi, i', hi', j, hj, j', hj', ⟨n, m⟩, a, ha, ea, b, hb, eb, e⟩ := h
    have c := ringCyc (N.ring i i' j j' hi hi' n hj hj' m) a b ha hb
    have at' (k : Nat) : ringV (N.ring i i' j j' hi hi' n hj hj' m) k = g (Ni.cyc i i' j j' k) := by
      show g (Ni.cyc i i' j j' (k % 16)) = _
      rw [cycMod]
    rw [at', at', ea, eb] at c
    rw [c, e]

/-- Every distance in the grid is forced. -/
theorem Nine.dist (i j : Nat) (hi : i < 42) (hj : j < 42) : G.d (g i) (g j) = Ni.M i j :=
  realizeAll Ni.tables N.embeds i j hi hj
end

/-! ### The grid exists -/

/-- Assemble a vertex map from its six families. -/
def nineV (p q x D : Nat → Nat → V) (R C : Nat → V) (n : Nat) : V :=
  if n < 9 then p (n/3) (n%3) else if n < 18 then q ((n-9)/3) ((n-9)%3)
  else if n < 27 then x ((n-18)/3) ((n-18)%3) else if n < 30 then R (n-27)
  else if n < 33 then C (n-30) else D ((n-33)/3) ((n-33)%3)

theorem nineMk (p q x D : Nat → Nat → V) (R C : Nat → V)
    (lR : ∀ i, i < 3 → G.point (R i) = false) (lC : ∀ j, j < 3 → G.point (C j) = false)
    (lD : ∀ i j, i < 3 → j < 3 → G.point (D i j) = false)
    (pR : ∀ i, i < 3 → (G.near (R i)).Perm [p i 0, p i 1, p i 2])
    (pC : ∀ j, j < 3 → (G.near (C j)).Perm [q 0 j, q 1 j, q 2 j])
    (pD : ∀ i j, i < 3 → j < 3 → (G.near (D i j)).Perm [p i j, q i j, x i j])
    (nR : ∀ i j, i < 3 → j < 3 → D i j ≠ R i) (nC : ∀ i j, i < 3 → j < 3 → D i j ≠ C j) :
    Nine G (nineV p q x D R C) := by
  have vp (i j) (hi : i < 3) (hj : j < 3) : nineV p q x D R C (3*i+j) = p i j := by
    unfold nineV; rw [if_pos (by omega), show (3*i+j)/3 = i by omega, show (3*i+j)%3 = j by omega]
  have vq (i j) (hi : i < 3) (hj : j < 3) : nineV p q x D R C (9+3*i+j) = q i j := by
    unfold nineV; rw [if_neg (by omega), if_pos (by omega), show (9+3*i+j-9)/3 = i by omega,
      show (9+3*i+j-9)%3 = j by omega]
  have vx (i j) (hi : i < 3) (hj : j < 3) : nineV p q x D R C (18+3*i+j) = x i j := by
    unfold nineV; rw [if_neg (by omega), if_neg (by omega), if_pos (by omega),
      show (18+3*i+j-18)/3 = i by omega, show (18+3*i+j-18)%3 = j by omega]
  have vR (i) (hi : i < 3) : nineV p q x D R C (27+i) = R i := by
    unfold nineV; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_pos (by omega),
      show 27+i-27 = i by omega]
  have vC (j) (hj : j < 3) : nineV p q x D R C (30+j) = C j := by
    unfold nineV; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega),
      if_pos (by omega), show 30+j-30 = j by omega]
  have vD (i j) (hi : i < 3) (hj : j < 3) : nineV p q x D R C (33+3*i+j) = D i j := by
    unfold nineV; rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega),
      if_neg (by omega), show (33+3*i+j-33)/3 = i by omega, show (33+3*i+j-33)%3 = j by omega]
  have split (j) (hj : j < 15) : (∃ i, i < 3 ∧ j = i) ∨ (∃ c, c < 3 ∧ j = 3+c) ∨
      ∃ i c, i < 3 ∧ c < 3 ∧ j = 6+3*i+c := by
    by_cases a : j < 3
    · exact Or.inl ⟨j, a, rfl⟩
    by_cases b : j < 6
    · exact Or.inr (Or.inl ⟨j-3, by omega, by omega⟩)
    · exact Or.inr (Or.inr ⟨(j-6)/3, (j-6)%3, by omega, by omega, by omega⟩)
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro j hj
    rcases split j hj with ⟨i, hi, rfl⟩ | ⟨c, hc, rfl⟩ | ⟨i, c, hi, hc, rfl⟩
    · rw [vR _ hi]; exact lR _ hi
    · rw [show 27+(3+c) = 30+c by omega, vC c hc]; exact lC c hc
    · rw [show 27+(6+3*i+c) = 33+3*i+c by omega, vD i c hi hc]; exact lD i c hi hc
  · intro j hj
    rcases split j hj with ⟨i, hi, rfl⟩ | ⟨c, hc, rfl⟩ | ⟨i, c, hi, hc, rfl⟩
    · rw [show Ni.ln j = (3*j+0, 3*j+1, 3*j+2) by unfold Ni.ln; rw [if_pos hi]; rfl, vR _ hi]
      simp only [vp j 0 hi (by omega), vp j 1 hi (by omega), vp j 2 hi (by omega)]
      exact pR j hi
    · rw [show Ni.ln (3+c) = (9+3*0+c, 9+3*1+c, 9+3*2+c) by
        unfold Ni.ln; rw [if_neg (by omega), if_pos (by omega)]; simp only [Prod.mk.injEq]; omega,
        show 27+(3+c) = 30+c by omega, vC c hc]
      simp only [vq 0 c (by omega) hc, vq 1 c (by omega) hc, vq 2 c (by omega) hc]
      exact pC c hc
    · rw [show Ni.ln (6+3*i+c) = (3*i+c, 9+3*i+c, 18+3*i+c) by
        unfold Ni.ln; rw [if_neg (by omega), if_neg (by omega)]; simp only [Prod.mk.injEq]; omega,
        show 27+(6+3*i+c) = 33+3*i+c by omega, vD i c hi hc]
      simp only [vp i c hi hc, vq i c hi hc, vx i c hi hc]
      exact pD i c hi hc
  · intro k hk
    rw [show 33+k = 33+3*(k/3)+k%3 by omega, vD _ _ (by omega) (by omega), vR _ (by omega)]
    exact nR _ _ (by omega) (by omega)
  · intro k hk
    rw [show 33+k = 33+3*(k/3)+k%3 by omega, vD _ _ (by omega) (by omega), vC _ (by omega)]
    exact nC _ _ (by omega) (by omega)

/-- A line at distance 3 from the three middle tips of a based seed completes the grid. -/
theorem gridExists {s : G.Seed} {A B M : V} (bs : Based s A B) (lM : G.point M = false)
    (cen : ∀ i, G.d M (s.arm i).t = 3) : ∃ g, Nine G g := by
  obtain ⟨lA, opp, on, ne⟩ := bs
  obtain ⟨P', hP'⟩ := Classical.axiomOfChoice on
  let P (r : Nat) : Nat → V := if h : r < 3 then P' ⟨r, h⟩ else P' 0
  have Pe (r) (h : r < 3) : P r = P' ⟨r, h⟩ := by simp only [P, dif_pos h]
  have rt (r) (h : r < 3) : G.Route A B (P r) := by rw [Pe r h]; exact (hP' _).path
  have diff (r s') (hr : r < 3) (hs : s' < 3) (n : r ≠ s') : P r 1 ≠ P s' 1 := by
    rw [Pe r hr, Pe s' hs, ← (hP' _).first, ← (hP' _).first]
    exact ne _ _ fun e => n (congrArg Fin.val e)
  have q0 (r) (h : r < 3) : P r 0 = A := (rt r h).start
  have q8 (r) (h : r < 3) : P r 8 = B := routeEnd (rt r h) opp
  have lin (r k) (h : r < 3) (hk : k ≤ 4) : G.point (P r (2*k)) = false := by
    rw [routeColorB (rt r h) opp _ (by omega), if_pos (by omega), lA]
  have lB : G.point B = false := by rw [← q8 0 (by omega)]; exact lin 0 4 (by omega) (by omega)
  have lev (r k l) (h : r < 3) (hk : k ≤ 8) (hl : l ≤ 8) (n : k ≠ l) : P r k ≠ P r l := by
    intro e
    have a := routeLevel (rt r h) opp k hk
    have b := routeLevel (rt r h) opp l hl
    rw [e] at a; omega
  have arm (r k) (h : r < 3) (hk : k < 3) := routeArmPerm rt opp lA r k h hk
  -- the middle tip of the seed is the spare point of the middle line
  let t (r : Nat) := thSp G P r 1
  have tc (r) (h : r < 3) : G.d (t r) M = 3 := by
    have c := cen ⟨r, h⟩
    obtain ⟨L, lL, pL⟩ := (s.arm ⟨r, h⟩).mid
    rw [(hP' _).left, (hP' _).right, ← Pe r h] at pL
    have a1 : L ∈ G.near (P r 3) := G.undirected _ _ (pL.mem_iff.mpr (by simp))
    have a2 := routeEdge (rt r h) opp 3 (by omega)
    have b1 := G.firstDist (G.undirected _ _ (pL.mem_iff.mpr (show P r 5 ∈ _ by simp)))
    have b2 : G.d (P r 4) (P r 5) = 1 := G.firstDist (G.undirected _ _ (routeEdge (rt r h) opp 4 (by omega)))
    have sg := routeSeg (rt r h) opp 3 5 (by omega) (by omega)
    rw [if_pos (by omega)] at sg
    have b1' := G.firstDist (pL.mem_iff.mpr (show P r 5 ∈ _ by simp))
    have b2' := G.firstDist (routeEdge (rt r h) opp 4 (by omega))
    have eq : L = P r 4 := G.uniqueDown (x := P r 3) (t := P r 5) (by omega) a1 a2
      (by omega) (by omega)
    rw [eq] at pL
    have : t r = (s.arm ⟨r, h⟩).t := thirdOf_eq pL
    rw [this, G.symDist]; exact c
  have pt (r) (h : r < 3) : G.point (t r) = true := thSpPoint rt opp lA r 1 h (by omega)
  have real := realizeAll Th.tables (thEmbeds rt opp lA diff)
  have tv (r) (h : r < 3) : thV G P (7*r+5) = t r := by
    have : r = 0 ∨ r = 1 ∨ r = 2 := by omega
    rcases this with rfl|rfl|rfl <;> rfl
  have lv (r k) (h : r < 3) (hk : k < 4) : thV G P (7*r+k) = P r (2*k+1) := by
    have fact : ∀ r, r < 3 → ∀ k, k < 4 → Th.spare (7*r+k) = false ∧ Th.armOf (7*r+k) = r ∧
      Th.posOf (7*r+k) = 2*k+1 := by decide
    obtain ⟨a, b, c⟩ := fact r h k hk
    unfold thV; rw [a, b, c]; rfl
  have tt (r r') (h : r < 3) (h' : r' < 3) (n : r ≠ r') : G.d (t r) (t r') = 6 := by
    have fact : ∀ r, r < 3 → ∀ r', r' < 3 → r ≠ r' → Th.M (7*r+5) (7*r'+5) = 6 := by decide +kernel
    rw [← tv r h, ← tv r' h', real _ _ (by omega) (by omega), fact r h r' h' n]
  have lt8 (r r' k) (h : r < 3) (h' : r' < 3) (n : r ≠ r') (hk : k = 1 ∨ k = 2) :
      G.d (P r (2*k+1)) (t r') = 8 := by
    have fact : ∀ r, r < 3 → ∀ r', r' < 3 → r ≠ r' → Th.M (7*r+1) (7*r'+5) = 8 ∧
      Th.M (7*r+2) (7*r'+5) = 8 := by decide +kernel
    rw [← lv r k h (by omega), ← tv r' h', real _ _ (by omega) (by omega)]
    rcases hk with rfl|rfl
    · exact (fact r h r' h' n).1
    · exact (fact r h r' h' n).2
  -- the joining line from each middle tip to `M`
  have join (r : Nat) : ∃ w : V × V × V, ∀ h : r < 3, G.point w.1 = false ∧ G.d w.1 M = 2 ∧
      w.2.1 ∈ G.near M ∧ G.d w.2.1 (t r) = 2 ∧ (G.near w.1).Perm [w.2.1, t r, w.2.2] := by
    by_cases h : r < 3
    · obtain ⟨L, eL, dL⟩ := G.down (t r) M (by rw [tc r h]; omega)
      rw [tc r h] at dL
      have lL : G.point L = false := by
        have := G.bipartite _ _ eL; rw [pt r h] at this; simpa using this.symm
      obtain ⟨u, eu, du⟩ := G.down L M (by omega)
      have nu : u ≠ t r := by intro e; rw [e, tc r h] at du; omega
      have hu : u ∈ G.near M := G.undirected u M (nearOfDist1 (by omega))
      have ht := G.undirected _ _ eL
      obtain ⟨c, pc⟩ := thirdExists eu ht nu lL
      refine ⟨(L, u, c), fun _ => ⟨lL, by show G.d L M = 2; omega, hu, ?_, pc⟩⟩
      have a := G.firstDist eu
      have b := G.firstDist ht
      have tr := G.triangle u L (t r)
      have s := G.symDist L (t r)
      have ev := (G.parity u (t r)).mpr (by
        have := G.bipartite _ _ eu; rw [lL] at this; rw [pt r h]; simpa using this)
      have nz : G.d u (t r) ≠ 0 := fun e => nu ((G.zero _ _).mp e)
      show G.d u (t r) = 2
      omega
    · exact ⟨(A, A, A), fun h' => absurd h' h⟩
  obtain ⟨w, hw⟩ := Classical.axiomOfChoice join
  have pn (r r') (h : r < 3) (h' : r' < 3) (n : r ≠ r') : (w r).2.1 ≠ (w r').2.1 := by
    intro e
    have a := (hw r h).2.2.2.1
    have b := (hw r' h').2.2.2.1
    rw [← e] at b
    have := G.triangle (t r) (w r).2.1 (t r')
    have := G.symDist (t r) (w r).2.1
    have := tt r r' h h' n
    omega
  let p (i j : Nat) : V := if i = 0 then P j 1 else if i = 1 then P j 7 else (w j).2.1
  let q (i j : Nat) : V := if i = 0 then P j 3 else if i = 1 then P j 5 else t j
  let x (i j : Nat) : V := if i = 0 then thSp G P j 0 else if i = 1 then thSp G P j 2 else (w j).2.2
  let D (i j : Nat) : V := if i = 0 then P j 2 else if i = 1 then P j 6 else (w j).1
  let R (i : Nat) : V := if i = 0 then A else if i = 1 then B else M
  let C (j : Nat) : V := P j 4
  have c3 (i) (h : i < 3) : i = 0 ∨ i = 1 ∨ i = 2 := by omega
  refine ⟨nineV p q x D R C, nineMk p q x D R C ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_⟩
  · intro i hi; rcases c3 i hi with rfl|rfl|rfl
    · exact lA
    · exact lB
    · exact lM
  · intro j hj; exact lin j 2 hj (by omega)
  · intro i j hi hj; rcases c3 i hi with rfl|rfl|rfl
    · exact lin j 1 hj (by omega)
    · exact lin j 3 hj (by omega)
    · exact (hw j hj).1
  · intro i hi; rcases c3 i hi with rfl|rfl|rfl
    · have m (r) (h : r < 3) : P r 1 ∈ G.near A := by
        have := routeEdge (rt r h) opp 0 (by omega); rwa [q0 r h] at this
      exact perm3 lA (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
        (diff 0 1 (by omega) (by omega) (by omega)) (diff 0 2 (by omega) (by omega) (by omega))
        (diff 1 2 (by omega) (by omega) (by omega))
    · have m (r) (h : r < 3) : P r 7 ∈ G.near B := by
        have := G.undirected _ _ (routeEdge (rt r h) opp 7 (by omega)); rwa [q8 r h] at this
      have d7 (r r') (h : r < 3) (h' : r' < 3) (n : r ≠ r') : P r 7 ≠ P r' 7 := by
        intro e
        have := (G.apartment (rt r h) (rt r' h') opp (diff r r' h h' n)).meet 7 7 (by omega) (by omega) e
        omega
      exact perm3 lB (m 0 (by omega)) (m 1 (by omega)) (m 2 (by omega))
        (d7 0 1 (by omega) (by omega) (by omega)) (d7 0 2 (by omega) (by omega) (by omega))
        (d7 1 2 (by omega) (by omega) (by omega))
    · exact perm3 lM (hw 0 (by omega)).2.2.1 (hw 1 (by omega)).2.2.1 (hw 2 (by omega)).2.2.1
        (pn 0 1 (by omega) (by omega) (by omega)) (pn 0 2 (by omega) (by omega) (by omega))
        (pn 1 2 (by omega) (by omega) (by omega))
  · intro j hj; exact arm j 1 hj (by omega)
  · intro i j hi hj; rcases c3 i hi with rfl|rfl|rfl
    · exact arm j 0 hj (by omega)
    · exact (arm j 2 hj (by omega)).trans (List.Perm.swap _ _ _)
    · exact (hw j hj).2.2.2.2
  · intro i j hi hj; rcases c3 i hi with rfl|rfl|rfl
    · show P j 2 ≠ A; rw [← q0 j hj]; exact lev j 2 0 hj (by omega) (by omega) (by omega)
    · show P j 6 ≠ B; rw [← q8 j hj]; exact lev j 6 8 hj (by omega) (by omega) (by omega)
    · show (w j).1 ≠ M
      intro e; have := (hw j hj).2.1; rw [e, (G.zero _ _).mpr rfl] at this; omega
  · intro i j hi hj; rcases c3 i hi with rfl|rfl|rfl
    · exact lev j 2 4 hj (by omega) (by omega) (by omega)
    · exact lev j 6 4 hj (by omega) (by omega) (by omega)
    · show (w j).1 ≠ P j 4
      intro e
      obtain ⟨_, _, hu, du, pu⟩ := hw j hj
      have m := pu.mem_iff.mpr (show (w j).2.1 ∈ _ by simp)
      rw [e] at m
      have m := (arm j 1 hj (by omega)).mem_iff.mp m
      obtain ⟨r', h', n⟩ : ∃ r', r' < 3 ∧ j ≠ r' := ⟨if j = 0 then 1 else 0, by split <;> omega, by split <;> omega⟩
      have far : G.d (w j).2.1 (t r') ≤ 4 := by
        have a := G.triangle (w j).2.1 M (t r')
        have b := G.firstDist hu
        have c := G.symDist M (t r')
        have := tc r' h'
        omega
      simp only [List.mem_cons, List.not_mem_nil, or_false] at m
      rcases m with m|m|m
      · have := lt8 j r' 1 hj h' n (Or.inl rfl); rw [m] at far
        change G.d (P j 3) (t r') ≤ 4 at far; change G.d (P j 3) (t r') = 8 at this; omega
      · have := lt8 j r' 2 hj h' n (Or.inr rfl); rw [m] at far
        change G.d (P j 5) (t r') ≤ 4 at far; change G.d (P j 5) (t r') = 8 at this; omega
      · have e' : (w j).2.1 = t j := m
        rw [e', (G.zero _ _).mpr rfl] at du; omega

end GO24.Geometry
#print axioms GO24.Geometry.Nine.dist
#print axioms GO24.Geometry.gridExists
