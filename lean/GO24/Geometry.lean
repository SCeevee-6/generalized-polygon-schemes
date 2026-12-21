import Std
namespace GO24

/-- Two simple paths of length n with common ends and disjoint interiors.
Only indices 0 through n are used. -/
structure Circuit {V : Type} (adj : V → V → Prop) (n : Nat)
    (p q : Nat → V) : Prop where
  long : 2 ≤ n
  start : p 0 = q 0
  finish : p n = q n
  left : ∀ i, i < n → adj (p i) (p (i+1))
  right : ∀ i, i < n → adj (q i) (q (i+1))
  simpleL : ∀ i j, i ≤ n → j ≤ n → p i = p j → i = j
  simpleR : ∀ i j, i ≤ n → j ≤ n → q i = q j → i = j
  meet : ∀ i j, i ≤ n → j ≤ n → p i = q j → i = 0 ∨ i = n

/-- A bipartite incidence graph with certified distance data.
The edge and descent laws characterize shortest-path distance. -/
structure Geometry (V : Type) where
  point : V → Bool
  near : V → List V
  distinct : ∀ x, (near x).Nodup
  degree : ∀ x, (near x).length = if point x then 5 else 3
  undirected : ∀ x y, y ∈ near x → x ∈ near y
  bipartite : ∀ x y, y ∈ near x → point x ≠ point y
  d : V → V → Nat
  zero : ∀ x t, d x t = 0 ↔ x = t
  diameter : ∀ x t, d x t ≤ 8
  opposite : ∃ x t, d x t = 8
  step : ∀ x y t, y ∈ near x → d y t + 1 = d x t ∨ d x t + 1 = d y t
  down : ∀ x t, 0 < d x t → ∃ y ∈ near x, d y t + 1 = d x t
  girth : ∀ n p q, Circuit (fun x y => y ∈ near x) n p q → 16 ≤ 2*n

namespace Geometry
variable {V : Type} (G : Geometry V)

structure Route (x t : V) (p : Nat → V) : Prop where
  start : p 0 = x
  level : ∀ i, i ≤ G.d x t → G.d (p i) t + i = G.d x t
  edge : ∀ i, i < G.d x t → p (i+1) ∈ G.near (p i)

theorem prepend {x y t : V} {p : Nat → V} (h : G.Route y t p)
    (e : y ∈ G.near x) (d : G.d y t + 1 = G.d x t) :
    G.Route x t (fun i => match i with | 0 => x | j+1 => p j) := by
  constructor
  · rfl
  · intro i hi
    cases i with
    | zero => rfl
    | succ j =>
      change G.d (p j) t + (j+1) = _
      have := h.level j (by omega)
      omega
  · intro i hi
    cases i with
    | zero => exact show p 0 ∈ G.near x from h.start.symm ▸ e
    | succ j => exact h.edge j (by omega)

theorem route (x t : V) : ∃ p, G.Route x t p := by
  by_cases z : G.d x t = 0
  · exact ⟨fun _ => x, rfl, fun i hi => by simp [show i = 0 by omega],
      fun i hi => by omega⟩
  obtain ⟨y,e,d⟩ := G.down x t (by omega)
  obtain ⟨p,h⟩ := route y t
  exact ⟨_, G.prepend h e d⟩
termination_by G.d x t
decreasing_by omega

private theorem firstMeet (p q : Nat → V) (n : Nat) (hn : 0 < n)
    (h : p n = q n) : ∃ m, 0 < m ∧ m ≤ n ∧ p m = q m ∧
      ∀ i, 0 < i → i < m → p i ≠ q i := by
  classical
  by_cases earlier : ∃ k, 0 < k ∧ k < n ∧ p k = q k
  · obtain ⟨k,hk,lt,eq⟩ := earlier
    obtain ⟨m,a,b,c,d⟩ := firstMeet p q k hk eq
    exact ⟨m,a,by omega,c,d⟩
  exact ⟨n,hn,(Nat.le_refl _),h,fun i a b c => earlier ⟨i,a,b,c⟩⟩
termination_by n

theorem firstEdge {x t : V} {p q : Nat → V} (a : G.Route x t p)
    (b : G.Route x t q) (pos : 0 < G.d x t) (short : G.d x t < 8) :
    p 1 = q 1 := by
  have endAt (r : Nat → V) (hr : G.Route x t r) : r (G.d x t) = t := by
    apply (G.zero _ _).mp
    have := hr.level (G.d x t) (Nat.le_refl _)
    omega
  obtain ⟨m,hm,le,eq,early⟩ := firstMeet p q _ pos ((endAt p a).trans (endAt q b).symm)
  by_cases one : m = 1
  · exact one ▸ eq
  have inject (r : Nat → V) (hr : G.Route x t r) (i j : Nat)
      (hi : i ≤ m) (hj : j ≤ m) (e : r i = r j) : i = j := by
    have u := hr.level i (by omega)
    have v := hr.level j (by omega)
    rw [e] at u
    omega
  have c : Circuit (fun x y => y ∈ G.near x) m p q := by
    refine ⟨by omega, a.start.trans b.start.symm, eq, fun i hi => a.edge i (by omega),
      fun i hi => b.edge i (by omega), inject p a, inject q b, ?_⟩
    intro i j hi hj e
    have u := a.level i (by omega)
    have v := b.level j (by omega)
    rw [e] at u
    have same : i = j := by omega
    subst j
    by_cases z : i = 0
    · exact Or.inl z
    exact Or.inr (by apply Classical.byContradiction; intro ne; exact early i (by omega) (by omega) e)
  have := G.girth m p q c
  omega

theorem uniqueDown {x t y z : V} (short : G.d x t < 8)
    (ey : y ∈ G.near x) (ez : z ∈ G.near x)
    (dy : G.d y t + 1 = G.d x t) (dz : G.d z t + 1 = G.d x t) : y = z := by
  obtain ⟨p,a⟩ := G.route y t
  obtain ⟨q,b⟩ := G.route z t
  have h : p 0 = q 0 := G.firstEdge (G.prepend a ey dy) (G.prepend b ez dz)
    (by omega) short
  exact a.start.symm.trans (h.trans b.start)

theorem neighbors {x t : V} (pos : 0 < G.d x t) (short : G.d x t < 8)
    (f : V → Int) (a b : Int)
    (inward : ∀ y ∈ G.near x, G.d y t + 1 = G.d x t → f y = a)
    (outward : ∀ y ∈ G.near x, G.d x t + 1 = G.d y t → f y = b) :
    ((G.near x).map f).Perm (a :: List.replicate ((G.near x).length - 1) b) := by
  classical
  obtain ⟨y,e,d⟩ := G.down x t pos
  have rest : ((G.near x).erase y).map f =
      List.replicate ((G.near x).erase y).length b := by
    apply List.map_eq_replicate_iff.mpr
    intro z hz
    have ez := List.mem_of_mem_erase hz
    rcases G.step x z t ez with dz|dz
    · have eq := G.uniqueDown short e ez d dz
      subst z
      exact False.elim ((G.distinct x).not_mem_erase hz)
    exact outward z ez dz
  have h := (List.perm_cons_erase e).map f
  rw [List.map_cons, inward y e d, rest, List.length_erase_of_mem e] at h
  exact h

theorem projection {x t : V} (line : G.point x = false)
    (pos : 0 < G.d x t) (short : G.d x t < 8) :
    ((G.near x).map (fun y => (G.d y t : Int))).Perm
      [(G.d x t : Int)-1, (G.d x t : Int)+1, (G.d x t : Int)+1] := by
  have h := G.neighbors pos short (fun y => (G.d y t : Int))
    ((G.d x t : Int)-1) ((G.d x t : Int)+1)
    (fun y _ e => by dsimp; omega) (fun y _ e => by dsimp; omega)
  rw [G.degree, line] at h
  exact h

theorem parity (x t : V) : G.d x t % 2 = 0 ↔ G.point x = G.point t := by
  by_cases z : G.d x t = 0
  · have e := (G.zero x t).mp z
    rw [z,e]
    simp
  obtain ⟨y,ey,dy⟩ := G.down x t (by omega)
  have ih := parity y t
  have neq := G.bipartite x y ey
  cases hx : G.point x <;> cases hy : G.point y <;> cases ht : G.point t <;>
    simp_all <;> omega
termination_by G.d x t
decreasing_by omega

theorem lineRule {x t : V} (line : G.point x = false) (pt : G.point t = true) :
    ∃ h : Nat, h ≤ 3 ∧ ((G.near x).map (fun y => G.d y t / 2)).Perm [h,h+1,h+1] := by
  have odd := G.parity x t
  simp [line,pt] at odd
  have dia := G.diameter x t
  have h := G.projection (t := t) line (by omega) (by omega)
  have m := h.map (fun d : Int => d.toNat / 2)
  simp only [List.map_map, Function.comp_def, Int.toNat_ofNat, List.map_cons,
    List.map_nil] at m
  refine ⟨G.d x t / 2, by omega, ?_⟩
  rw [show ((G.d x t : Int)-1).toNat / 2 = G.d x t / 2 by omega,
      show ((G.d x t : Int)+1).toNat / 2 = G.d x t / 2 + 1 by omega] at m
  exact m

theorem routeUnique {x t : V} {p q : Nat → V} (a : G.Route x t p)
    (b : G.Route x t q) (short : G.d x t < 8) (i : Nat) (hi : i ≤ G.d x t) :
    p i = q i := by
  induction i with
  | zero => exact a.start.trans b.start.symm
  | succ i ih =>
    have same := ih (by omega)
    have e := b.edge i hi
    rw [← same] at e
    have u := a.level i (by omega)
    have v := a.level (i+1) hi
    have w := b.level (i+1) hi
    exact G.uniqueDown (t := t) (by omega) (a.edge i hi) e (by omega) (by omega)

theorem oppositeStart {x t y : V} (opp : G.d x t = 8) (e : y ∈ G.near x) :
    ∃ p, G.Route x t p ∧ p 1 = y := by
  obtain ⟨p,h⟩ := G.route y t
  have := G.diameter y t
  have := G.step x y t e
  exact ⟨_, G.prepend h e (by omega), h.start⟩

/-- Two distinct arms between opposite vertices form an apartment. -/
theorem apartment {x t : V} {p q : Nat → V} (a : G.Route x t p)
    (b : G.Route x t q) (opp : G.d x t = 8) (diff : p 1 ≠ q 1) :
    Circuit (fun x y => y ∈ G.near x) 8 p q := by
  have ends (r : Nat → V) (h : G.Route x t r) : r 8 = t := by
    have := h.level 8 (by omega)
    exact (G.zero _ _).mp (by omega)
  obtain ⟨m,hm,le,eq,early⟩ := firstMeet p q 8 (by decide)
    ((ends p a).trans (ends q b).symm)
  have two : 2 ≤ m := by
    by_cases one : m = 1
    · rw [one] at eq
      exact False.elim (diff eq)
    omega
  have inject (r : Nat → V) (hr : G.Route x t r) (i j : Nat)
      (hi : i ≤ m) (hj : j ≤ m) (e : r i = r j) : i = j := by
    have u := hr.level i (by omega)
    have v := hr.level j (by omega)
    rw [e] at u
    omega
  have c : Circuit (fun x y => y ∈ G.near x) m p q := by
    refine ⟨two, a.start.trans b.start.symm, eq, fun i hi => a.edge i (by omega),
      fun i hi => b.edge i (by omega), inject p a, inject q b, ?_⟩
    intro i j hi hj e
    have u := a.level i (by omega)
    have v := b.level j (by omega)
    rw [e] at u
    have same : i = j := by omega
    subst j
    by_cases z : i = 0
    · exact Or.inl z
    by_cases last : i = m
    · exact Or.inr last
    exact False.elim (early i (by omega) (by omega) e)
  have := G.girth m p q c
  have eight : m = 8 := by omega
  exact eight ▸ c

end Geometry
end GO24
