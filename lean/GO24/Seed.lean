import GO24.Grid
namespace GO24.Geometry
variable {V : Type} (G : Geometry V)

def Full (a b c : V) := ∃ L, G.point L = false ∧ (G.near L).Perm [a,b,c]

def weight (w x : V) := gram (G.d x w / 2)

theorem lineZero {a b c w : V} (f : G.Full a b c) (pt : G.point w = true) :
    G.weight w a + G.weight w b + G.weight w c = 0 := by
  obtain ⟨L,line,p⟩ := f
  obtain ⟨h,le,q⟩ := G.lineRule line pt
  have e := permTotal gram ((p.symm.map (fun x => G.d x w / 2)).trans q)
  have z : gram h + (gram (h+1) + gram (h+1)) = 0 := by
    have hh : h=0 ∨ h=1 ∨ h=2 ∨ h=3 := by omega
    rcases hh with rfl|rfl|rfl|rfl <;> decide
  simp only [List.map_cons,List.map_nil,total,Int.add_zero] at e
  unfold weight
  omega

structure Arm (G : Geometry V) where
  a : V
  b : V
  l : V
  r : V
  u : V
  t : V
  w : V
  first : G.Full a l u
  mid : G.Full l r t
  last : G.Full r b w

structure Seed (G : Geometry V) where
  arm : I → G.Arm
  start : G.Full (arm 0).a (arm 1).a (arm 2).a
  finish : G.Full (arm 0).b (arm 1).b (arm 2).b
  apart : ∀ i j, i ≠ j → G.d (arm i).t (arm j).t = 6

variable {G}

def Seventh (s : G.Seed) (z : V) :=
  G.point z = true ∧ ∀ i, G.d (s.arm i).u z = 6 ∧ G.d (s.arm i).w z = 6

theorem armWeight (a : G.Arm) {z : V} (pt : G.point z = true)
    (hu : G.d a.u z = 6) (hw : G.d a.w z = 6) :
    G.weight z a.t = G.weight z a.a + G.weight z a.b - 4 := by
  have u : G.weight z a.u = -2 := by unfold weight; rw [hu]; rfl
  have w : G.weight z a.w = -2 := by unfold weight; rw [hw]; rfl
  have := G.lineZero a.first pt
  have := G.lineZero a.mid pt
  have := G.lineZero a.last pt
  omega

theorem tipColor (a : G.Arm) : G.point a.t = true := by
  obtain ⟨L,line,p⟩ := a.mid
  have e := G.bipartite L a.t (p.mem_iff.mpr (by simp))
  rw [line] at e
  simpa using e

theorem tipCases (s : G.Seed) {z : V} (h : Seventh s z) :
    let d := fun i => G.d (s.arm i).t z
    (d 0 = 2 ∧ d 1 = 6 ∧ d 2 = 6) ∨ (d 0 = 6 ∧ d 1 = 2 ∧ d 2 = 6) ∨
    (d 0 = 6 ∧ d 1 = 6 ∧ d 2 = 2) := by
  let d := fun i => G.d (s.arm i).t z
  have sum : gram (d 0 / 2) + gram (d 1 / 2) + gram (d 2 / 2) = -12 := by
    have w (i) := armWeight (s.arm i) h.1 (h.2 i).1 (h.2 i).2
    have := w 0
    have := w 1
    have := w 2
    have := G.lineZero s.start h.1
    have := G.lineZero s.finish h.1
    change G.weight z (s.arm 0).t + G.weight z (s.arm 1).t + G.weight z (s.arm 2).t = _
    omega
  have even (i) : d i % 2 = 0 := (G.parity _ _).mpr ((tipColor _).trans h.1.symm)
  have le (i) : d i / 2 ≤ 4 := by
    have b : d i ≤ 8 := G.diameter _ _
    omega
  have tri (i j : I) (ne : i ≠ j) : 3 ≤ d i / 2 + d j / 2 := by
    have b : 6 ≤ d i + d j := by
      have e := G.triangle (s.arm i).t z (s.arm j).t
      rw [s.apart i j ne,G.symDist z _] at e
      exact e
    have := even i
    have := even j
    omega
  have q := seventhDistances _ _ _ (le 0) (le 1) (le 2)
    (tri 0 1 (by decide)) (tri 1 2 (by decide)) (tri 0 2 (by decide)) sum
  have := even 0
  have := even 1
  have := even 2
  dsimp only
  unfold d at *
  omega

theorem joinLine {x y : V} (px : G.point x = true) (d : G.d x y = 2) :
    ∃ p, G.Full x y p := by
  classical
  obtain ⟨L,e,h⟩ := G.down x y (by omega)
  have line : G.point L = false := by
    have := G.bipartite _ _ e
    cases a : G.point L <;> simp_all
  have ey : y ∈ G.near L := by
    obtain ⟨w,f,k⟩ := G.down L y (by omega)
    rwa [← (G.zero w y).mp (by omega)]
  have ex := G.undirected _ _ e
  have p := List.perm_cons_erase ex
  have ne : y ≠ x := by
    intro eq; subst y; rw [(G.zero _ _).mpr rfl] at d; contradiction
  have my : y ∈ (G.near L).erase x := by
    rw [(G.distinct L).erase_eq_filter]
    simp [ey,ne]
  have q := p.trans (List.Perm.cons x (List.perm_cons_erase my))
  have len := q.length_eq
  rw [G.degree,line] at len
  generalize ((G.near L).erase x).erase y = l at len q
  cases l with
  | nil => simp at len
  | cons z l =>
    have hl : l = [] := by simp at len; exact len
    subst l
    exact ⟨z,L,line,q⟩

theorem middleStep {p y z M : V} (py : G.d p y = 4) (pz : G.d p z = 4)
    (yz : G.d y z = 6) (e : M ∈ G.near p) (my : G.d M y = 3) :
    G.d M z = 3 := by
  have step := G.step _ _ z e
  have f := G.firstDist e
  have sy := G.symDist y p
  have sz := G.symDist z p
  have uy := G.symDist y M
  have uz := G.symDist z M
  have tree := G.four p M y z (by dsimp; omega)
  unfold Tree at tree
  omega

theorem centerFromOne {x y z w : V} (px : G.point x = true) (py : G.point y = true)
    (pz : G.point z = true) (xy : G.d x y = 6) (xz : G.d x z = 6)
    (yz : G.d y z = 6) (xw : G.d x w = 2) (yw : G.d y w = 6) (zw : G.d z w = 6) :
    ∃ M, G.point M = false ∧ G.d M x = 3 ∧ G.d M y = 3 ∧ G.d M z = 3 := by
  obtain ⟨p,L,line,ord⟩ := joinLine px xw
  have aux (t : V) (pt : G.point t = true) (xt : G.d x t = 6) (tw : G.d t w = 6) :
      G.d p t = 4 := by
    have q := G.triple line ord pt
    rw [xt,G.symDist w t,tw] at q
    have e : 2 = G.d p t / 2 := Option.some.inj q
    have a := G.bipartite L p (ord.mem_iff.mpr (by simp))
    simp [line] at a
    have b := (G.parity p t).mpr (a.trans pt.symm)
    omega
  have yp := aux y py xy yw
  have zp := aux z pz xz zw
  obtain ⟨M,e,h⟩ := G.down p y (by omega)
  have my : G.d M y = 3 := by omega
  have mz := middleStep yp zp yz e my
  have pp := G.bipartite L p (ord.mem_iff.mpr (by simp))
  have ml := G.bipartite p M e
  have cl : G.point M = false := by simp [line] at pp; simp [pp] at ml; exact ml
  refine ⟨M,cl,?_,my,mz⟩
  have a := G.triangle x M y
  rw [G.symDist x M] at a
  have b := G.triangle M p x
  have c := G.triangle p L x
  rw [G.firstDist e] at b
  rw [G.firstDist (show p ∈ G.near L from ord.mem_iff.mpr (by simp)),
    G.firstDist (G.undirected L x (ord.mem_iff.mpr (by simp)))] at c
  omega

theorem centered (s : G.Seed) {w : V} (h : Seventh s w) :
    ∃ M, G.point M = false ∧ ∀ i, G.d M (s.arm i).t = 3 := by
  have e (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k)
      (a : G.d (s.arm i).t w = 2) (b : G.d (s.arm j).t w = 6)
      (c : G.d (s.arm k).t w = 6) :=
    centerFromOne (tipColor _) (tipColor _) (tipColor _) (s.apart i j ij)
      (s.apart i k ik) (s.apart j k jk) a b c
  have enum : ∀ i : I, i=0 ∨ i=1 ∨ i=2 := by decide
  rcases tipCases s h with ⟨a,b,c⟩|⟨a,b,c⟩|⟨a,b,c⟩
  · obtain ⟨m,l,x,y,z⟩ := e 0 1 2 (by decide) (by decide) (by decide) a b c
    exact ⟨m,l,fun i => by rcases enum i with rfl|rfl|rfl <;> assumption⟩
  · obtain ⟨m,l,x,y,z⟩ := e 1 0 2 (by decide) (by decide) (by decide) b a c
    exact ⟨m,l,fun i => by rcases enum i with rfl|rfl|rfl <;> assumption⟩
  · obtain ⟨m,l,x,y,z⟩ := e 2 0 1 (by decide) (by decide) (by decide) c a b
    exact ⟨m,l,fun i => by rcases enum i with rfl|rfl|rfl <;> assumption⟩

#print axioms centered

/-- The first grid exclusion. Three mutually distance-three tips cannot
all be at point distance two from the same observer. -/
theorem noThree {p x y z : V} (pt : G.point p = true)
    (px : G.d p x = 4) (py : G.d p y = 4) (pz : G.d p z = 4)
    (xy : G.d x y = 6) (xz : G.d x z = 6) (yz : G.d y z = 6) : False := by
  obtain ⟨M,e,h⟩ := G.down p x (by omega)
  have mx : G.d M x = 3 := by omega
  have my := middleStep px py xy e mx
  have mz := middleStep px pz xz e mx
  have line := G.bipartite _ _ e
  simp [pt] at line
  obtain ⟨a,rfl⟩ := faceExists G M line
  obtain ⟨i,hi⟩ := a.onto p (G.undirected _ _ e)
  obtain ⟨j,hj⟩ := indexDown a x (by omega) (by omega)
  obtain ⟨k,hk⟩ := indexDown a y (by omega) (by omega)
  obtain ⟨l,hl⟩ := indexDown a z (by omega) (by omega)
  have u : G.d (a.p j) x = 2 := by rw [hj,mx]; simp [bump]
  have v : G.d (a.p k) y = 2 := by rw [hk,my]; simp [bump]
  have w : G.d (a.p l) z = 2 := by rw [hl,mz]; simp [bump]
  have ne (s t : V) (m n : I) (ms : G.d (a.p m) s = 2)
      (nt : G.d (a.p n) t = 2) (st : G.d s t = 6) : m ≠ n := by
    intro eq; subst n
    have tr := G.triangle s (a.p m) t
    rw [G.symDist s (a.p m)] at tr
    omega
  have four : ∀ i j k l : Fin 3, i ≠ j → i ≠ k → i ≠ l → j ≠ k → j ≠ l → k ≠ l → False :=
    by
      intro i j k l h1 h2 h3 h4 h5 h6
      have diff {a b : Fin 3} (e : a ≠ b) : a.val ≠ b.val := fun he => e (Fin.ext he)
      have := diff h1
      have := diff h2
      have := diff h3
      have := diff h4
      have := diff h5
      have := diff h6
      omega
  apply four i j k l _ _ _ (ne x y _ _ u v xy) (ne x z _ _ u w xz) (ne y z _ _ v w yz)
  all_goals intro eq; subst i; simp_all

/-- Complementary forced distances identify an existing label on the path. -/
theorem reuse {x y z : V} {p : Nat → V} (r : G.Route x y p)
    (lt : G.d x y < 8) (eq : G.d x z + G.d z y = G.d x y) :
    p (G.d x z) = z := by
  have step (i : Nat) (hi : i ≤ G.d x z) : G.d (p i) z + i = G.d x z := by
    induction i with
    | zero => rw [r.start,Nat.add_zero]
    | succ i ih =>
      have ih' := ih (by omega)
      have a := r.level i (by omega)
      have b := r.level (i+1) (by omega)
      obtain ⟨w,e,h⟩ := G.down (p i) z (by omega)
      have tr := G.triangle w z y
      have := G.step _ _ y e
      have same := G.uniqueDown (t:=y) (by omega) (r.edge i (by omega)) e
        (by omega) (by omega)
      rw [same]
      omega
  apply (G.zero _ _).mp
  have := step (G.d x z) (Nat.le_refl _)
  omega

theorem segment {x y : V} {p : Nat → V} (r : G.Route x y p)
    {i j : Nat} (ij : i ≤ j) (le : j ≤ G.d x y) : G.d (p i) (p j) = j-i := by
  have lower := G.triangle (p i) (p j) y
  have := r.level i (by omega)
  have := r.level j le
  have upper (k : Nat) (h : i+k ≤ G.d x y) : G.d (p (i+k)) (p i) ≤ k := by
    induction k with
    | zero => simp [(G.zero _ _).mpr rfl]
    | succ k ih =>
      have := ih (by omega)
      have := G.step _ _ (p i) (r.edge (i+k) h)
      rw [← Nat.add_assoc]
      omega
  have u := upper (j-i) (by omega)
  rw [show i+(j-i) = j by omega,G.symDist] at u
  omega

#print axioms noThree
#print axioms reuse
#print axioms segment
end GO24.Geometry
