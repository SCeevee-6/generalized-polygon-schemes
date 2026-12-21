import GO24.Squares
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

abbrev Slot := Option I
def vertex (a : G.Face) : Slot → V
  | none => a.L
  | some i => a.p i

def low (f : I → Nat) := 1 + min (f 0) (min (f 1) (f 2))

theorem height (a : G.Face) (z : V) (pt : G.point z = true) :
    G.d a.L z = low (fun i => G.d (a.p i) z) := by
  have h := G.parity a.L z
  simp [a.line,pt] at h
  obtain ⟨x,e,d⟩ := G.down a.L z (by omega)
  obtain ⟨i,rfl⟩ := a.onto x e
  have s := G.step _ _ z (a.inc 0)
  have t := G.step _ _ z (a.inc 1)
  have u := G.step _ _ z (a.inc 2)
  have k : i = 0 ∨ i = 1 ∨ i = 2 := (by decide : ∀ j : I, j=0 ∨ j=1 ∨ j=2) i
  dsimp only [low]
  rcases k with rfl|rfl|rfl <;> omega

def distance (p : Param) : Slot → Slot → Nat
  | none,none => p.1
  | some i,some j => cell p i j
  | none,some j => low (fun i => cell p i j)
  | some i,none => low (cell p i)

def Fits (a b : G.Face) (p : Param) :=
  ∀ i j, distance p i j = G.d (vertex a i) (vertex b j)

theorem fullSquare (a b : G.Face) : ∃ p ∈ domains, Fits a b p := by
  obtain ⟨p,h,d,c⟩ := square a b
  refine ⟨p,h,?_⟩
  intro i j
  cases i <;> cases j
  · exact d.symm
  · simp only [distance,vertex,height a _ (pColor b _),c]
  · rename_i i
    simp only [distance,vertex]
    rw [G.symDist, height b _ (pColor a i)]
    unfold low
    simp only [← c,G.symDist (b.p _) (a.p i)]
  · exact (c _ _).symm

def selfD : Slot → Slot → Nat
  | none,none => 0
  | some i,some j => bump i j
  | _,_ => 1

theorem within (a : G.Face) (i j : Slot) :
    selfD i j = G.d (vertex a i) (vertex a j) := by
  cases i <;> cases j
  · exact ((G.zero _ _).mpr rfl).symm
  · exact (G.firstDist (G.undirected _ _ (a.inc _))).symm
  · exact (G.firstDist (a.inc _)).symm
  · rename_i i j
    simp only [selfD,vertex,bump]
    split
    · subst j; exact ((G.zero _ _).mpr rfl).symm
    · have n : G.d (a.p i) (a.p j) ≠ 0 := fun h =>
        ‹i ≠ j› (a.inj i j ((G.zero _ _).mp h))
      have := G.firstDist (G.undirected _ _ (a.inc j))
      have := G.step _ _ (a.p j) (a.inc i)
      omega

abbrev Label := I × Slot

def matrix (p q r : Param) (x y : Label) :=
  let (i,s) := x
  let (j,t) := y
  if i = j then selfD s t else
  let k := if i.val+j.val = 1 then p else if i.val+j.val = 3 then q else r
  if i < j then distance k s t else distance k t s

def actual (a b c : G.Face) (x : Label) :=
  vertex (if x.1 = 0 then a else if x.1 = 1 then b else c) x.2

theorem matrixReal {a b c : G.Face} {p q r : Param}
    (hp : Fits a b p) (hq : Fits b c q) (hr : Fits a c r) (x y : Label) :
    matrix p q r x y = G.d (actual a b c x) (actual a b c y) := by
  obtain ⟨i,s⟩ := x
  obtain ⟨j,t⟩ := y
  have cases3 : ∀ k : I, k=0 ∨ k=1 ∨ k=2 := by decide
  rcases cases3 i with rfl|rfl|rfl <;> rcases cases3 j with rfl|rfl|rfl
  · exact within a s t
  · exact hp s t
  · exact hr s t
  · exact (hp t s).trans (G.symDist _ _)
  · exact within b s t
  · exact hq s t
  · exact (hr t s).trans (G.symDist _ _)
  · exact (hq t s).trans (G.symDist _ _)
  · exact within c s t

def labels : List Label := ix.flatMap fun i => [none,some 0,some 1,some 2].map (Prod.mk i)

def tourOK (u v w : Nat) : Bool :=
  decide ((u+v < 16 ∨ v+w < 16 ∨ w+u < 16) →
    ((u ≤ v ∨ u ≤ w) ∧ (v ≤ u ∨ v ≤ w) ∧ (w ≤ u ∨ w ≤ v)))

def compatible (p q r : Param) : Bool :=
  let d := matrix p q r
  labels.all fun x => labels.all fun y => labels.all fun z =>
    decide (d x z ≤ d x y + d y z) &&
    labels.all fun t => tourOK (d x t + d y z) (d y t + d x z) (d z t + d x y)

theorem accepts {a b c : G.Face} {p q r : Param}
    (hp : Fits a b p) (hq : Fits b c q) (hr : Fits a c r) :
    compatible p q r = true := by
  simp only [compatible,List.all_eq_true,Bool.and_eq_true,decide_eq_true_eq,
    matrixReal hp hq hr]
  intro x _ y _ z _
  refine ⟨G.triangle _ _ _,?_⟩
  intro t _
  unfold tourOK
  apply decide_eq_true
  exact G.four _ _ _ _

variable {J : Type}
abbrev Table (J : Type) := J → J → List Param

/-- Synchronous support pruning. allowed also permits partial point constraints. -/
def prune (js : List J) (allowed : J → J → Param → Bool) (D : Table J) : Table J :=
  fun x z => (D x z).filter fun r =>
    allowed x z r && js.all fun y =>
      (D x y).any fun p => (D y z).any fun q => compatible p q r

def rounds (js : List J) (allowed : J → J → Param → Bool) : Nat → Table J
  | 0 => fun _ _ => domains
  | n+1 => prune js allowed (rounds js allowed n)

theorem survives (A : J → G.Face) (js : List J) (allowed : J → J → Param → Bool)
    (sound : ∀ x z r, Fits (A x) (A z) r → allowed x z r = true)
    (n : Nat) (x z : J) : ∃ r ∈ rounds js allowed n x z, Fits (A x) (A z) r := by
  induction n generalizing x z with
  | zero => exact fullSquare (A x) (A z)
  | succ n ih =>
    obtain ⟨r,mem,hr⟩ := ih x z
    refine ⟨r,List.mem_filter.mpr ⟨mem,?_⟩,hr⟩
    rw [Bool.and_eq_true]
    refine ⟨sound x z r hr,List.all_eq_true.mpr ?_⟩
    intro y _
    obtain ⟨p,mp,hp⟩ := ih x y
    obtain ⟨q,mq,hq⟩ := ih y z
    exact List.any_eq_true.mpr ⟨p,mp,List.any_eq_true.mpr ⟨q,mq,accepts hp hq hr⟩⟩

theorem reject (js : List J) (allowed : J → J → Param → Bool) (n : Nat) (x z : J)
    (empty : rounds js allowed n x z = []) (A : J → G.Face)
    (sound : ∀ i j r, Fits (A i) (A j) r → allowed i j r = true) : False := by
  obtain ⟨r,h,_⟩ := survives A js allowed sound n x z
  rw [empty] at h
  contradiction

#print axioms reject
end GO24.Geometry
