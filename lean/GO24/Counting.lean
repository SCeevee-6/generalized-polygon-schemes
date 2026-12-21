import GO24.Base

namespace GO24
open Classical
variable {A B V : Type}

theorem linear (xs : List A) (f g : A → Int) :
    total (fun x => f x + g x) xs = total f xs + total g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [total,ih]; omega

theorem scale (xs : List A) (k : Int) (f : A → Int) :
    total (fun x => k * f x) xs = k * total f xs := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp only [total,ih,Int.mul_add]

theorem exchange (a : List A) (b : List B) (f : A → B → Int) :
    total (fun x => total (f x) b) a = total (fun y => total (fun x => f x y) a) b := by
  induction a with
  | nil =>
    have z : total (fun _ => (0:Int)) b = 0 := by
      induction b <;> simp_all [total]
    exact z.symm
  | cons x a ih => simp only [total,linear,ih]

theorem agree (xs : List A) (f g : A → Int) (h : ∀ x ∈ xs, f x = g x) :
    total f xs = total g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [total,total,h x (by simp),ih (fun y hy => h y (by simp [hy]))]

theorem constant (xs : List A) (k : Int) : total (fun _ => k) xs = k * xs.length := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    simp only [total,ih,List.length_cons,Int.natCast_add,Int.natCast_one,Int.mul_add,
      Int.mul_one]; omega

theorem delta [DecidableEq A] (xs : List A) (nd : xs.Nodup) (x : A) (mem : x ∈ xs) (w : Int) :
    total (fun y => if x = y then w else 0) xs = w := by
  rw [permTotal _ (List.perm_cons_erase mem),total,if_pos rfl]
  rw [agree _ _ (fun _ => 0) (by
    intro y hy
    exact if_neg (fun h => nd.not_mem_erase (h.symm ▸ hy))),constant]
  simp

namespace Geometry
variable (G : Geometry V)

theorem pairND {U : List V} (nd : U.Nodup) (b : Bool) :
    (G.oppositePairs U b).Nodup := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro x _
    apply List.pairwise_map.mpr
    exact (nd.filter _).imp (fun h e => h (congrArg Prod.snd e))
  · apply (nd.filter _).imp
    intro x y ne i hi j hj
    obtain ⟨u,_,rfl⟩ := List.mem_map.mp hi
    obtain ⟨v,_,rfl⟩ := List.mem_map.mp hj
    exact fun e => ne (congrArg Prod.fst e)

theorem symDist (x t : V) : G.d x t = G.d t x := by
  have le (y z : V) : G.d z y ≤ G.d y z := by
    obtain ⟨p,h⟩ := G.route y z
    have bound (n : Nat) (hn : n ≤ G.d y z) : G.d (p n) y ≤ n := by
      induction n with
      | zero => rw [h.start,(G.zero _ _).mpr rfl]; omega
      | succ n ih =>
        have := ih (by omega)
        have := G.step _ _ y (h.edge n hn)
        omega
    have e : p (G.d y z) = z := by
      apply (G.zero _ _).mp
      have := h.level (G.d y z) (Nat.le_refl _)
      omega
    simpa [e] using bound (G.d y z) (Nat.le_refl _)
  exact Nat.le_antisymm (le t x) (le x t)

variable {G} {b : Bool} {U : List V}

def key (m : G.Mark b) : V × V := (m.x,m.t)

theorem keyMem (all : ∀ x, x ∈ U) (m : G.Mark b) :
    key m ∈ G.oppositePairs U b ∧ (key m).swap ∈ G.oppositePairs U b := by
  have e := (G.parity m.x m.t).mp (by rw [m.opp])
  have d := (G.symDist m.t m.x).trans m.opp
  simp [key,oppositePairs,layer,all,← e,m.color,m.opp,d]

/-- An enumeration can be obtained without materializing a table of cycles. -/
theorem markFinite (G : Geometry V) (b : Bool) :
    ∃ M : List (G.Mark b), M.Nodup ∧ ∀ m, m ∈ M := by
  obtain ⟨u,_,all⟩ := G.finite
  let encode := fun m : G.Mark b => (m.x,m.t,m.u,m.v)
  let q := u.flatMap fun x => u.flatMap fun t => u.flatMap fun y =>
    u.map fun z => (x,t,y,z)
  let get := fun a : V × V × V × V =>
    if h : ∃ m, encode m = a then [h.choose] else []
  obtain ⟨l,nd,eq⟩ := clean (q.flatMap get)
  refine ⟨l,nd,fun m => (eq m).mpr ?_⟩
  apply List.mem_flatMap.mpr
  refine ⟨encode m,by simp [q,encode,all],?_⟩
  have h : ∃ n, encode n = encode m := ⟨m,rfl⟩
  simp only [get,dif_pos h,List.mem_singleton]
  have inj (i j : G.Mark b) (e : encode i = encode j) : i = j := by
    cases i; cases j; simp_all [encode]
  exact (inj _ _ h.choose_spec).symm

noncomputable def deposit (xs : List A) (f : A → Int) (y : A) :=
  total (fun x => if x = y then f x else 0) xs

theorem collect {ys : List A} (nd : ys.Nodup) (xs : List A)
    (sub : ∀ x ∈ xs, x ∈ ys) (f : A → Int) :
    total (deposit xs f) ys = total f xs := by
  unfold deposit
  rw [exchange ys xs (fun y x => if x = y then f x else 0)]
  exact agree _ _ _ (fun x h => delta ys nd x (sub x h) _)

def lines (G : Geometry V) (U : List V) := U.filter (fun x => !(G.point x))

theorem inLines (all : ∀ x, x ∈ U) {x : V} (pt : G.point x = true) :
    ∀ y ∈ G.near x, y ∈ G.lines U := by
  intro y e
  have := G.bipartite x y e
  rw [pt] at this
  simp [lines,all,show G.point y = false by cases h : G.point y <;> simp_all]

structure Term (G : Geometry V) where
  z : V
  t : V
  w : Int
  pt : G.point z = true
  pos : 0 < G.d z t
  short : G.d z t < 8

noncomputable def correction (ts : List (Term G)) (H : V) :=
  total (fun a => deposit (G.near a.z) (contribution G a.z a.t a.w) H) ts

theorem cancel (nd : U.Nodup) (all : ∀ x, x ∈ U) (ts : List (Term G)) :
    total (correction ts) (G.lines U) = 0 := by
  unfold correction
  rw [exchange (G.lines U) ts (fun H a =>
    deposit (G.near a.z) (contribution G a.z a.t a.w) H)]
  rw [agree _ _ (fun _ => 0) (by
    intro a _
    have dn : (G.lines U).Nodup := nd.filter _
    exact (collect dn _ (inLines all a.pt) (contribution G a.z a.t a.w)).trans (by
    have h := incidentZero G a.pt a.pos a.short a.w
    generalize contribution G a.z a.t a.w = f at *
    generalize G.near a.z = l at *

    have e : total id (l.map f) = total f l := by
      clear h
      induction l <;> simp_all [total]
    exact e.symm.trans h)),constant]
  simp

noncomputable def block (M : List A) (k : A → V × V) (f : A → Int) (d : V × V) :=
  total (fun m => if k m = d then f m else 0) M

theorem blocks (D : List (V × V)) (nd : D.Nodup) (M : List A)
    (k : A → V × V) (mem : ∀ m, k m ∈ D) (f : A → Int) :
    total (block M k f) D = total f M := by
  unfold block
  rw [exchange D M (fun d m => if k m = d then f m else 0)]
  exact agree _ _ _ (fun m _ => delta D nd _ (mem m) _)

abbrev Weight := List (List Nat) → Int

noncomputable def ps (M : List (G.Mark true)) (F : Weight)
    (T : V × V → List (Term G)) (d : V × V) (H : V) :=
  correction (T d) H + deposit (G.near d.1) (fun _ => 600000000) H +
    600 * block M key (fun m => F (pointWords m H)) d

noncomputable def ls (M : List (G.Mark true)) (F : Weight)
    (T : V × V → List (Term G)) (d : V × V) (H : V) :=
  correction (T d) H + (-1000) *
    (block M (fun m => key (toLine m)) (fun m => F (lineWords (toLine m) H)) d +
     block M (fun m => (key (toLine m)).swap) (fun m => F (lineWords (toLine m) H)) d)

variable (nd : U.Nodup) (all : ∀ x, x ∈ U)
  (M : List (G.Mark true)) (F : Weight) (T : V × V → List (Term G))

noncomputable def mass (U : List V) (M : List (G.Mark true)) (F : Weight) :=
  total (fun H => total (fun m => F (pointWords m H)) M) (G.lines U)

include nd all

omit all in
theorem blockMass (k : G.Mark true → V × V) (c : Bool)
    (mem : ∀ m, k m ∈ G.oppositePairs U c) :
    total (fun d => total (fun H => block M k (fun m => F (pointWords m H)) d)
      (G.lines U)) (G.oppositePairs U c) = mass U M F := by
  rw [exchange]
  exact agree _ _ _ (fun H _ => blocks _ (G.pairND nd c) M k mem _)

theorem pointSum :
    total (fun d => total (ps M F T d) (G.lines U)) (G.oppositePairs U true) =
      3000000000 * 1797120 + 600 * mass U M F := by
  let f := fun d => total (fun H => block M key (fun m => F (pointWords m H)) d) (G.lines U)
  rw [agree _ _ (fun d => 3000000000 + 600 * f d) (by
    intro d hd
    have pt : G.point d.1 = true := by
      obtain ⟨x,hx,e⟩ := List.mem_flatMap.mp hd
      obtain ⟨y,_,rfl⟩ := List.mem_map.mp e
      exact beq_iff_eq.mp (List.mem_filter.mp hx).2
    have a := collect (show (G.lines U).Nodup from nd.filter _) _ (inLines all pt)
      (fun _ => 600000000)
    rw [constant,G.degree,pt] at a
    unfold ps
    rw [linear,linear,cancel nd all,scale]
    change 0 + total (deposit _ _) _ + _ = _
    rw [a]; rfl)]
  rw [linear,constant,scale,G.pairCounts nd all]
  have h : total f (G.oppositePairs U true) = mass U M F :=
    blockMass nd M F key true (fun m => (keyMem all m).1)
  rw [h]; rfl

theorem lineSum :
    total (fun d => total (ls M F T d) (G.lines U)) (G.oppositePairs U false) =
      -2000 * mass U M F := by
  let k := fun m : G.Mark true => key (toLine m)
  let j := fun m : G.Mark true => (k m).swap
  let f := fun (l : G.Mark true → V × V) d =>
    total (fun H => block M l (fun m => F (pointWords m H)) d) (G.lines U)
  have h : total (f k) (G.oppositePairs U false) = mass U M F :=
    blockMass nd M F k false (fun m => (keyMem all (toLine m)).1)
  have g : total (f j) (G.oppositePairs U false) = mass U M F :=
    blockMass nd M F j false (fun m => (keyMem all (toLine m)).2)
  rw [agree _ _ (fun d => (-1000) * (f k d + f j d)) (by
    intro d _
    unfold ls
    simp only [sameWords]
    rw [linear,cancel nd all,scale,linear,Int.zero_add]
    )]
  rw [scale,linear,h,g]
  omega

theorem impossibleBounds (S : V × V → List (Term G))
    (p : ∀ d ∈ G.oppositePairs U true, ∀ H ∈ G.lines U, ps M F T d H ≤ 3288)
    (l : ∀ d ∈ G.oppositePairs U false, ∀ H ∈ G.lines U, ls M F S d H ≤ 3720) :
    False := by
  obtain ⟨x,_,_⟩ := G.opposite
  have n : (G.lines U).length = 2925 := (G.counts nd all x).2.1
  have hp := bounded (fun d => total (ps M F T d) (G.lines U)) (G.oppositePairs U true)
    (3288 * (G.lines U).length) (fun d hd => bounded _ _ _ (p d hd))
  have hl := bounded (fun d => total (ls M F S d) (G.lines U)) (G.oppositePairs U false)
    (3720 * (G.lines U).length) (fun d hd => bounded _ _ _ (l d hd))
  rw [pointSum nd all, G.pairCounts nd all,n] at hp
  rw [lineSum nd all, G.pairCounts nd all,n] at hl
  simp only [Bool.false_eq_true,if_false,if_true] at hp hl
  omega

omit nd all in
theorem force (G : Geometry V) (goal : Prop)
    (cert : ¬goal → ∀ U : List V, U.Nodup → (∀ x, x ∈ U) →
      ∀ M : List (G.Mark true), M.Nodup → (∀ m, m ∈ M) →
      ∃ (F : Weight) (T S : V × V → List (Term G)),
        (∀ d ∈ G.oppositePairs U true, ∀ H ∈ G.lines U, ps M F T d H ≤ 3288) ∧
        (∀ d ∈ G.oppositePairs U false, ∀ H ∈ G.lines U, ls M F S d H ≤ 3720)) :
    goal := by
  apply Classical.byContradiction
  intro neg
  obtain ⟨u,h,a⟩ := G.finite
  obtain ⟨m,j,e⟩ := G.markFinite true
  obtain ⟨f,t,s,p,l⟩ := cert neg u h a m j e
  exact impossibleBounds h a m f t s p l

#print axioms force
end Geometry
end GO24
