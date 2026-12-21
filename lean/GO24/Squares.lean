import GO24.Metric
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

/-- A line with an arbitrary indexing of its three incident points. -/
structure Face (G : Geometry V) where
  L : V
  line : G.point L = false
  p : Fin 3 → V
  inc : ∀ i, p i ∈ G.near L
  onto : ∀ x ∈ G.near L, ∃ i, p i = x
  inj : ∀ i j, p i = p j → i = j

theorem faceExists (G : Geometry V) (L : V) (line : G.point L = false) :
    ∃ a : G.Face, a.L = L := by
  have len := G.degree L
  rw [line] at len
  change (G.near L).length = 3 at len
  let p := fun i : Fin 3 => (G.near L)[i.val]'(by omega)
  refine ⟨⟨L,line,p,fun i => List.getElem_mem _,?_,?_⟩,rfl⟩
  · intro x hx
    obtain ⟨i,h,e⟩ := List.mem_iff_getElem.mp hx
    exact ⟨⟨i,by omega⟩,e⟩
  · intro i j e
    have ne := List.pairwise_iff_getElem.mp (G.distinct L)
    rcases Nat.lt_trichotomy i.val j.val with h|h|h
    · exact False.elim (ne i.val j.val (by omega) (by omega) h e)
    · exact Fin.ext h
    · exact False.elim (ne j.val i.val (by omega) (by omega) h e.symm)

variable (a b : G.Face)

theorem pColor (i : Fin 3) : G.point (a.p i) = true := by
  have e := G.bipartite _ _ (a.inc i)
  rw [a.line] at e
  simpa using e

theorem cross (i j : Fin 3) (pos : 0 < G.d a.L b.L) (lt : G.d a.L b.L < 8) :
    G.d (a.p i) (b.p j) + G.d a.L b.L =
      G.d (a.p i) b.L + G.d a.L (b.p j) := by
  have e := G.step _ _ b.L (a.inc i)
  have f := G.step _ _ a.L (b.inc j)
  have g := G.step _ _ (b.p j) (a.inc i)
  have h := G.firstDist (a.inc i)
  have k := G.firstDist (b.inc j)
  have even := (G.parity a.L b.L).mpr (a.line.trans b.line.symm)
  have s := G.symDist b.L a.L
  have t := G.symDist (b.p j) a.L
  have u := G.symDist b.L (b.p j)
  by_cases tour : G.d (a.p i) (b.p j) + G.d a.L b.L + 2 < 16 ∨
      G.d (a.p i) b.L + G.d a.L (b.p j) + 2 < 16
  · have tree := G.four a.L (a.p i) b.L (b.p j) (by dsimp; omega)
    unfold Tree at tree
    omega
  omega

def bump (i j : Fin 3) : Nat := if i = j then 0 else 2

theorem indexDown (t : V) (pos : 0 < G.d a.L t) (lt : G.d a.L t < 8) :
    ∃ k, ∀ i, G.d (a.p i) t = G.d a.L t - 1 + bump i k := by
  obtain ⟨x,h,d⟩ := G.down _ _ pos
  obtain ⟨k,rfl⟩ := a.onto x h
  refine ⟨k,fun i => ?_⟩
  unfold bump
  split
  · subst i; omega
  · rcases G.step _ _ t (a.inc i) with l|l
    · have := a.inj i k (G.uniqueDown lt (a.inc i) h l d)
      contradiction
    omega

theorem middle (pos : 0 < G.d a.L b.L) (lt : G.d a.L b.L < 8) :
    ∃ k l, (∀ i, G.d (a.p i) b.L = G.d a.L b.L - 1 + bump i k) ∧
      (∀ j, G.d a.L (b.p j) = G.d a.L b.L - 1 + bump j l) ∧
      ∀ i j, G.d (a.p i) (b.p j) = G.d a.L b.L - 2 + bump i k + bump j l := by
  have s := G.symDist b.L a.L
  obtain ⟨k,h⟩ := indexDown a b.L pos lt
  obtain ⟨l,g⟩ := indexDown b a.L (by omega) (by omega)
  have f (j) : G.d a.L (b.p j) = G.d a.L b.L - 1 + bump j l := by
    rw [G.symDist,g,s]
  refine ⟨k,l,h,f,fun i j => ?_⟩
  have := (G.parity a.L b.L).mpr (a.line.trans b.line.symm)
  have e := cross a b i j pos lt
  rw [h,f] at e
  omega

theorem endDist (extreme : G.d a.L b.L = 0 ∨ G.d a.L b.L = 8) (i : Fin 3) :
    G.d (a.p i) b.L = if G.d a.L b.L = 0 then 1 else 7 := by
  have := G.step _ _ b.L (a.inc i)
  have := G.diameter (a.p i) b.L
  split <;> omega

theorem ends (extreme : G.d a.L b.L = 0 ∨ G.d a.L b.L = 8) :
    ∃ π : Fin 3 → Fin 3, (∀ i j, π i = π j → i = j) ∧
    ∀ i j, G.d (a.p i) (b.p j) = (if G.d a.L b.L = 0 then 0 else 6) + bump j (π i) := by
  have row (i : Fin 3) : ∃ k, ∀ j, G.d (a.p i) (b.p j) =
      (if G.d a.L b.L = 0 then 0 else 6) + bump j k := by
    have d := endDist a b extreme i
    rw [G.symDist (a.p i) b.L] at d
    obtain ⟨k,h⟩ := indexDown b (a.p i) (by split at d <;> omega) (by split at d <;> omega)
    refine ⟨k,fun j => ?_⟩
    rw [G.symDist,h,d]
    split <;> rfl
  obtain ⟨π,h⟩ := Classical.axiomOfChoice row
  refine ⟨π,?_,h⟩
  intro i j eq
  have s := G.symDist b.L a.L
  have d := endDist b a (by omega) (π j)
  rw [G.symDist (b.p (π j)) a.L,s] at d
  have x := h i (π j)
  have y := h j (π j)
  simp [eq,bump] at x y
  apply a.inj
  apply G.uniqueDown (t:= b.p (π j)) _ (a.inc i) (a.inc j)
  all_goals split at d <;> simp_all <;> omega

/-- Parameter list of the two extreme families and the three interior ones. -/
abbrev I := Fin 3
abbrev Param := Nat × I × I × I
def ix : List I := [0,1,2]
def perms : List (I × I × I) :=
  [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
def domains : List Param :=
  ([0,8].flatMap fun h => perms.map fun p => (h,p)) ++
  ([2,4,6].flatMap fun h => ix.flatMap fun i => ix.map fun j => (h,i,j,0))

theorem domainSize : domains.length = 39 ∧ domains.Nodup := by decide

def cell (p : Param) (i j : I) : Nat :=
  let (d,k,l,m) := p
  if d = 0 ∨ d = 8 then
    (if d = 0 then 0 else 6) + bump j (if i = 0 then k else if i = 1 then l else m)
  else d - 2 + bump i k + bump j l

theorem square :
    ∃ p ∈ domains, G.d a.L b.L = p.1 ∧ ∀ i j, G.d (a.p i) (b.p j) = cell p i j := by
  let d := G.d a.L b.L
  have even : d % 2 = 0 := (G.parity _ _).mpr (a.line.trans b.line.symm)
  have le : d ≤ 8 := G.diameter _ _
  have mem (i : I) : i ∈ ix := (by decide : ∀ j : I, j ∈ ix) i
  by_cases edge : d = 0 ∨ d = 8
  · obtain ⟨π,inj,h⟩ := ends a b edge
    have good : (π 0,π 1,π 2) ∈ perms :=
      (by decide : ∀ i j k : I, i ≠ j → i ≠ k → j ≠ k → (i,j,k) ∈ perms) _ _ _
        (fun e => (by decide : (0:I) ≠ 1) (inj _ _ e))
        (fun e => (by decide : (0:I) ≠ 2) (inj _ _ e))
        (fun e => (by decide : (1:I) ≠ 2) (inj _ _ e))
    refine ⟨(d,π 0,π 1,π 2),List.mem_append_left _ (List.mem_flatMap.mpr
      ⟨d,by simp [edge],List.mem_map.mpr ⟨_,good,rfl⟩⟩),rfl,?_⟩
    intro i j
    have z : i=0 ∨ i=1 ∨ i=2 := (by decide : ∀ u : I, u=0 ∨ u=1 ∨ u=2) i
    rw [h]
    rcases z with rfl|rfl|rfl <;> simp [cell,edge,d] at *
  obtain ⟨k,l,_,_,h⟩ := middle a b (by change 0 < d; omega) (by change d < 8; omega)
  refine ⟨(d,k,l,0),List.mem_append_right _ (List.mem_flatMap.mpr
    ⟨d,by simp; omega,List.mem_flatMap.mpr ⟨k,mem k,List.mem_map.mpr ⟨l,mem l,rfl⟩⟩⟩),rfl,?_⟩
  intro i j
  rw [h]
  simp only [cell,if_neg edge]
  rfl

#print axioms square
end GO24.Geometry
