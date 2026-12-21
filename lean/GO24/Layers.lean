import GO24.Geometry
namespace GO24.Geometry
variable {V : Type}

theorem clean (xs : List V) : ∃ ys : List V, ys.Nodup ∧ ∀ x, x ∈ ys ↔ x ∈ xs := by
  classical
  induction xs with
  | nil => exact ⟨[], by simp⟩
  | cons a xs ih =>
    obtain ⟨ys,h,e⟩ := ih
    by_cases ha : a ∈ ys
    · refine ⟨ys,h,fun x => ?_⟩
      rw [List.mem_cons, ← e]
      exact ⟨Or.inr, fun k => k.elim (fun eq => eq.symm ▸ ha) id⟩
    exact ⟨a::ys,by simp [ha,h],fun x => by simp [e]⟩

variable (G : Geometry V)

include G in
theorem finite : ∃ U : List V, U.Nodup ∧ ∀ x, x ∈ U := by
  obtain ⟨t,_,_⟩ := G.opposite
  have ball (n : Nat) : ∃ l : List V, ∀ x, G.d x t ≤ n → x ∈ l := by
    induction n with
    | zero =>
      exact ⟨[t],fun x h => by simp [(G.zero x t).mp (by omega)]⟩
    | succ n ih =>
      obtain ⟨l,h⟩ := ih
      refine ⟨l ++ l.flatMap G.near,fun x hx => ?_⟩
      by_cases b : G.d x t ≤ n
      · exact List.mem_append_left _ (h x b)
      obtain ⟨y,e,d⟩ := G.down x t (by omega)
      exact List.mem_append_right _ (List.mem_flatMap.mpr ⟨y,h y (by omega),G.undirected x y e⟩)
  obtain ⟨l,h⟩ := ball 8
  obtain ⟨u,nd,e⟩ := clean l
  exact ⟨u,nd,fun x => (e x).mpr (h x (G.diameter x t))⟩

private theorem sizeEq {a b : List V} (ha : a.Nodup) (hb : b.Nodup)
    (e : ∀ x, x ∈ a ↔ x ∈ b) : a.length = b.length := by
  classical
  induction a generalizing b with
  | nil =>
    have : b = [] := List.eq_nil_of_subset_nil (fun {x} h => (e x).mpr h)
    simp [this]
  | cons x a ih =>
    have hx := (e x).mp (by simp)
    obtain ⟨na,da⟩ := List.nodup_cons.mp ha
    have sub := ih da (hb.sublist (List.erase_sublist (a:=x))) (by
      intro y
      rw [hb.erase_eq_filter, List.mem_filter, ← e, List.mem_cons]
      by_cases eq : y = x
      · subst y; simp [na]
      simp [eq])
    have := (List.perm_cons_erase hx).length_eq
    simp only [List.length_cons] at *
    omega

private def nsum (l : List V) (f : V → Nat) := (l.map f).sum

private theorem addSum (l : List V) (f g : V → Nat) :
    nsum l (fun x => f x + g x) = nsum l f + nsum l g := by
  unfold nsum
  induction l with
  | nil => rfl
  | cons x l ih => simp only [List.map_cons,List.sum_cons]; omega

private theorem swapSum (a b : List V) (f : V → V → Nat) :
    nsum a (fun x => nsum b (f x)) = nsum b (fun y => nsum a (fun x => f x y)) := by
  induction a with
  | nil =>
    have z (l : List V) : nsum l (fun _ => 0) = 0 := by
      induction l <;> simp_all [nsum]
    exact (z b).symm
  | cons x a ih =>
    have cons (g : V → Nat) : nsum (x::a) g = g x + nsum a g := by simp [nsum]
    simp only [cons, addSum, ih]

private theorem regular (a b : List V) (f : V → V → Bool) (k : Nat)
    (h : ∀ x ∈ a, (b.filter (f x)).length = k) :
    nsum a (fun x => nsum b (fun y => if f x y then 1 else 0)) = a.length * k := by
  have cnt (x : V) : nsum b (fun y => if f x y then 1 else 0) = (b.filter (f x)).length := by
    clear h
    induction b with
    | nil => rfl
    | cons y b ih => cases e : f x y <;> simp_all [nsum,Nat.add_comm]
  simp only [cnt]
  unfold nsum
  induction a with
  | nil => simp
  | cons x a ih =>
    rw [List.map_cons,List.sum_cons,h x (by simp),ih (fun y hy => h y (by simp [hy]))]
    simp [Nat.add_mul,Nat.add_comm]

def layer (U : List V) (t : V) (n : Nat) := U.filter fun x => G.d x t == n

variable {U : List V} {t : V}

private theorem localSize [DecidableEq V] (nd : U.Nodup) (all : ∀ x, x ∈ U) (x t : V) (n : Nat) :
    ((G.layer U t n).filter (fun y => decide (y ∈ G.near x))).length =
    (G.layer (G.near x) t n).length := by
  apply sizeEq (nd.sublist ((List.filter_sublist).trans List.filter_sublist))
    ((G.distinct x).sublist List.filter_sublist)
  intro y
  simp [layer,all,and_comm]

private theorem splitCount (l : List V) (p q : V → Bool)
    (h : ∀ x ∈ l, p x = !(q x)) :
    (l.filter p).length + (l.filter q).length = l.length := by
  induction l with
  | nil => rfl
  | cons x l ih =>
    have e := h x (by simp)
    have i := ih (fun y hy => h y (by simp [hy]))
    cases eq : q x <;> simp [e,eq] <;> omega

theorem inwardCount (x t : V) (n : Nat) (d : G.d x t = n+1) :
    (G.layer (G.near x) t n).length = if n = 7 then (G.near x).length else 1 := by
  have := G.diameter x t
  split
  · unfold layer
    rw [List.filter_eq_self.mpr (by
      intro y e
      have := G.diameter y t
      have := G.step x y t e
      simp; omega)]
  obtain ⟨y,e,dy⟩ := G.down x t (by omega)
  change _ = [y].length
  apply sizeEq ((G.distinct x).sublist List.filter_sublist) (by simp)
  intro z
  simp only [layer,List.mem_filter,beq_iff_eq,List.mem_singleton]
  constructor
  · rintro ⟨ez,dz⟩
    exact G.uniqueDown (t:=t) (by omega) ez e (by omega) dy
  · rintro rfl; exact ⟨e,by omega⟩

theorem outwardCount (x t : V) (n : Nat) (d : G.d x t = n) (lt : n < 8) :
    (G.layer (G.near x) t (n+1)).length = (G.near x).length - (if n = 0 then 0 else 1) := by
  cases n with
  | zero =>
    unfold layer
    rw [List.filter_eq_self.mpr (by
      intro y e
      have := G.step x y t e
      simp; omega)]
    simp
  | succ n =>
    have h : (G.layer (G.near x) t (n+1+1)).length +
        (G.layer (G.near x) t n).length = (G.near x).length := by
      apply splitCount
      intro y e
      rcases G.step x y t e with a|a
      · simp [show G.d y t = n by omega]; omega
      · simp [show G.d y t = n+1+1 by omega]; omega
    rw [G.inwardCount x t n d, if_neg (by omega : n ≠ 7)] at h
    simp; omega

def valency (b : Bool) (n : Nat) : Nat :=
  if (n % 2 == 0) == b then 5 else 3

theorem layerDegree (x t : V) (n : Nat) (d : G.d x t = n) :
    (G.near x).length = valency (G.point t) n := by
  rw [G.degree]
  have e := G.parity x t
  rw [d] at e
  cases a : G.point x <;> cases b : G.point t <;> simp_all [valency]

theorem balance (nd : U.Nodup) (all : ∀ x, x ∈ U) (t : V) (n : Nat) (lt : n < 8) :
    (G.layer U t n).length * (valency (G.point t) n - (if n = 0 then 0 else 1)) =
    (G.layer U t (n+1)).length * (if n = 7 then valency (G.point t) (n+1) else 1) := by
  classical
  let f := fun x y => decide (y ∈ G.near x)
  have sym (x y : V) : f x y = f y x := by
    simp only [f,decide_eq_decide]
    exact ⟨G.undirected x y,G.undirected y x⟩
  rw [← regular (G.layer U t n) (G.layer U t (n+1)) f _ (by
    intro x hx
    have d := beq_iff_eq.mp (List.mem_filter.mp hx).2
    rw [G.localSize nd all, G.outwardCount x t n d lt, G.layerDegree x t n d])]
  rw [← regular (G.layer U t (n+1)) (G.layer U t n) (fun y x => f x y) _ (by
    intro y hy
    have d := beq_iff_eq.mp (List.mem_filter.mp hy).2
    dsimp only
    rw [show (fun x => f x y) = f y from funext (fun x => sym x y)]
    rw [G.localSize nd all, G.inwardCount y t n d, G.layerDegree y t (n+1) d])]
  exact swapSum _ _ (fun x y => if f x y then 1 else 0)

theorem sizes (nd : U.Nodup) (all : ∀ x, x ∈ U) (t : V) :
    (List.range 9).map (fun n => (G.layer U t n).length) =
      if G.point t then [1,5,10,40,80,320,640,2560,1024]
      else [1,3,12,24,96,192,768,1536,2048] := by
  have z : (G.layer U t 0).length = [t].length := by
    apply sizeEq (nd.sublist List.filter_sublist) (by simp)
    intro x
    simp [layer,all,G.zero]
  have h := G.balance nd all t
  have e0 := h 0 (by decide)
  have e1 := h 1 (by decide)
  have e2 := h 2 (by decide)
  have e3 := h 3 (by decide)
  have e4 := h 4 (by decide)
  have e5 := h 5 (by decide)
  have e6 := h 6 (by decide)
  have e7 := h 7 (by decide)
  rw [show List.range 9 = [0,1,2,3,4,5,6,7,8] by decide]
  cases b : G.point t <;> simp [b,valency] at z e0 e1 e2 e3 e4 e5 e6 e7 ⊢ <;> omega

private theorem partition (l : List V) (t : V) (b : Bool) :
    (l.filter (fun x => G.point x == b)).length =
    (if G.point t == b then
      (G.layer l t 0).length + (G.layer l t 2).length + (G.layer l t 4).length +
      (G.layer l t 6).length + (G.layer l t 8).length
    else (G.layer l t 1).length + (G.layer l t 3).length +
      (G.layer l t 5).length + (G.layer l t 7).length) := by
  induction l with
  | nil => simp [layer]
  | cons x l ih =>
    have e := G.parity x t
    have bound := G.diameter x t
    have step (p : V → Bool) : ((x::l).filter p).length =
        (l.filter p).length + (if p x then 1 else 0) := by
      cases a : p x <;> simp [a]
    unfold layer at *
    simp only [step,beq_iff_eq] at *
    have neq : G.point t ≠ b → (G.point x = b ↔ G.point x ≠ G.point t) := by
      cases G.point t <;> cases b <;> cases G.point x <;> decide
    by_cases same : G.point t = b
    · subst b
      simp only [if_true, ← e] at *
      split <;> split <;> split <;> split <;> split <;> split <;> omega
    · have ne : G.point x ≠ G.point t ↔ G.d x t % 2 ≠ 0 := not_congr e.symm
      simp only [if_neg same,neq same,ne] at *
      split <;> split <;> split <;> split <;> split <;> omega

theorem counts (nd : U.Nodup) (all : ∀ x, x ∈ U) (t : V) :
    (U.filter G.point).length = 1755 ∧
    (U.filter (fun x => !(G.point x))).length = 2925 ∧ U.length = 4680 := by
  have h := G.sizes nd all t
  rw [show List.range 9 = [0,1,2,3,4,5,6,7,8] by decide] at h
  have p := G.partition U t true
  have l := G.partition U t false
  have s := splitCount U G.point (fun x => !(G.point x)) (by simp)
  cases b : G.point t <;> simp [b] at h p l <;> (change (U.filter G.point).length = _ at p) <;> omega

def oppositePairs (U : List V) (b : Bool) : List (V × V) :=
  (U.filter (fun x => G.point x == b)).flatMap fun x =>
    (G.layer U x 8).map fun y => (x,y)

private theorem flatSize {W : Type} (l : List V) (f : V → List W) (k : Nat)
    (h : ∀ x ∈ l, (f x).length = k) : (l.flatMap f).length = l.length * k := by
  induction l with
  | nil => simp
  | cons x l ih =>
    rw [List.flatMap_cons,List.length_append,h x (by simp),ih (fun y hy => h y (by simp [hy]))]
    simp [Nat.add_mul,Nat.add_comm]

theorem pairCounts (nd : U.Nodup) (all : ∀ x, x ∈ U) (b : Bool) :
    (G.oppositePairs U b).length = if b then 1797120 else 5990400 := by
  obtain ⟨t,_,_⟩ := G.opposite
  obtain ⟨p,l,_⟩ := G.counts nd all t
  unfold oppositePairs
  rw [flatSize _ _ (if b then 1024 else 2048) (by
    intro x hx
    have e := beq_iff_eq.mp (List.mem_filter.mp hx).2
    have h := G.sizes nd all x
    rw [show List.range 9 = [0,1,2,3,4,5,6,7,8] by decide] at h
    cases b <;> simp [e] at h ⊢ <;> omega)]
  cases b
  · simp [l]
  · simp
    change (U.filter G.point).length * 1024 = _
    rw [p]

theorem markedTotals (nd : U.Nodup) (all : ∀ x, x ∈ U) :
    (G.oppositePairs U true).length * 20 = 35942400 ∧
    (G.oppositePairs U false).length * 6 = 35942400 := by
  rw [G.pairCounts nd all, G.pairCounts nd all]
  decide

#print axioms finite
#print axioms counts
#print axioms sizes
#print axioms markedTotals
end GO24.Geometry
