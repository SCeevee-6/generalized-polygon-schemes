import GO24.Layers
namespace GO24.Geometry
variable {V : Type} (G : Geometry V)

/-- One step further out on a nonbacktracking walk. -/
theorem extend {t x y z : V} {i : Nat} (a : G.d x t = i)
    (b : G.d y t = i+1) (e : y ∈ G.near x) (f : z ∈ G.near y)
    (ne : x ≠ z) (lt : i < 7) : G.d z t = i+2 := by
  rcases G.step y z t f with h|h
  · exact False.elim (ne (G.uniqueDown (t:=t) (by omega) (G.undirected x y e) f
      (by omega) h))
  omega

theorem firstDist {x y : V} (e : y ∈ G.near x) : G.d y x = 1 := by
  have := (G.zero x x).mpr rfl
  have := G.step x y x e
  omega

structure Mark (b : Bool) where
  x : V
  t : V
  u : V
  v : V
  color : G.point x = b
  opp : G.d x t = 8
  left : u ∈ G.near x
  right : v ∈ G.near x
  diff : u ≠ v

/-- Positions 0,2,...,14 are the marked points. The line pair is 15,7. -/
structure Ring (b : Bool) where
  atV : Fin 16 → V
  color : G.point (atV 0) = b
  edge : ∀ i, atV (i+1) ∈ G.near (atV i)
  nb : ∀ i, atV i ≠ atV (i+2)

variable {G} {b : Bool}

theorem around (r : G.Ring b) (a : Fin 16) : G.d (r.atV a) (r.atV (a+8)) = 8 := by
  have e8 : (r.atV (a+7)) ∈ G.near (r.atV (a+8)) := by
    have e := r.edge (a+7)
    rw [show a+7+1 = a+8 from (by decide : ∀ j : Fin 16, j+7+1=j+8) a] at e
    simpa using G.undirected _ _ e
  have d7 := G.firstDist e8
  have e7 : (r.atV (a+6)) ∈ G.near (r.atV (a+7)) := by
    have e := r.edge (a+6)
    rw [show a+6+1 = a+7 from (by decide : ∀ j : Fin 16, j+6+1=j+7) a] at e
    simpa using G.undirected _ _ e
  have n7 : (r.atV (a+8)) ≠ (r.atV (a+6)) := by
    have e := r.nb (a+6)
    rw [show a+6+2 = a+8 from (by decide : ∀ j : Fin 16, j+6+2=j+8) a] at e
    simpa using Ne.symm e
  have d6 := G.extend (i:=0) ((G.zero _ _).mpr rfl) d7 e8 e7 n7 (by decide)
  have e6 : (r.atV (a+5)) ∈ G.near (r.atV (a+6)) := by
    have e := r.edge (a+5)
    rw [show a+5+1 = a+6 from (by decide : ∀ j : Fin 16, j+5+1=j+6) a] at e
    simpa using G.undirected _ _ e
  have n6 : (r.atV (a+7)) ≠ (r.atV (a+5)) := by
    have e := r.nb (a+5)
    rw [show a+5+2 = a+7 from (by decide : ∀ j : Fin 16, j+5+2=j+7) a] at e
    simpa using Ne.symm e
  have d5 := G.extend (i:=1) d7 d6 e7 e6 n6 (by decide)
  have e5 : (r.atV (a+4)) ∈ G.near (r.atV (a+5)) := by
    have e := r.edge (a+4)
    rw [show a+4+1 = a+5 from (by decide : ∀ j : Fin 16, j+4+1=j+5) a] at e
    simpa using G.undirected _ _ e
  have n5 : (r.atV (a+6)) ≠ (r.atV (a+4)) := by
    have e := r.nb (a+4)
    rw [show a+4+2 = a+6 from (by decide : ∀ j : Fin 16, j+4+2=j+6) a] at e
    simpa using Ne.symm e
  have d4 := G.extend (i:=2) d6 d5 e6 e5 n5 (by decide)
  have e4 : (r.atV (a+3)) ∈ G.near (r.atV (a+4)) := by
    have e := r.edge (a+3)
    rw [show a+3+1 = a+4 from (by decide : ∀ j : Fin 16, j+3+1=j+4) a] at e
    simpa using G.undirected _ _ e
  have n4 : (r.atV (a+5)) ≠ (r.atV (a+3)) := by
    have e := r.nb (a+3)
    rw [show a+3+2 = a+5 from (by decide : ∀ j : Fin 16, j+3+2=j+5) a] at e
    simpa using Ne.symm e
  have d3 := G.extend (i:=3) d5 d4 e5 e4 n4 (by decide)
  have e3 : (r.atV (a+2)) ∈ G.near (r.atV (a+3)) := by
    have e := r.edge (a+2)
    rw [show a+2+1 = a+3 from (by decide : ∀ j : Fin 16, j+2+1=j+3) a] at e
    simpa using G.undirected _ _ e
  have n3 : (r.atV (a+4)) ≠ (r.atV (a+2)) := by
    have e := r.nb (a+2)
    rw [show a+2+2 = a+4 from (by decide : ∀ j : Fin 16, j+2+2=j+4) a] at e
    simpa using Ne.symm e
  have d2 := G.extend (i:=4) d4 d3 e4 e3 n3 (by decide)
  have e2 : (r.atV (a+1)) ∈ G.near (r.atV (a+2)) := by
    have e := r.edge (a+1)
    rw [show a+1+1 = a+2 from (by decide : ∀ j : Fin 16, j+1+1=j+2) a] at e
    simpa using G.undirected _ _ e
  have n2 : (r.atV (a+3)) ≠ (r.atV (a+1)) := by
    have e := r.nb (a+1)
    rw [show a+1+2 = a+3 from (by decide : ∀ j : Fin 16, j+1+2=j+3) a] at e
    simpa using Ne.symm e
  have d1 := G.extend (i:=5) d3 d2 e3 e2 n2 (by decide)
  have e1 : (r.atV a) ∈ G.near (r.atV (a+1)) := by
    have e := r.edge (a+0)
    rw [show a+0+1 = a+1 from (by decide : ∀ j : Fin 16, j+0+1=j+1) a] at e
    simpa using G.undirected _ _ e
  have n1 : (r.atV (a+2)) ≠ (r.atV a) := by
    have e := r.nb (a+0)
    rw [show a+0+2 = a+2 from (by decide : ∀ j : Fin 16, j+0+2=j+2) a] at e
    simpa using Ne.symm e
  have d0 := G.extend (i:=6) d2 d1 e2 e1 n1 (by decide)
  exact d0

def readMark (r : G.Ring b) : G.Mark b :=
  ⟨r.atV 0,r.atV 8,r.atV 1,r.atV 15,r.color,around r 0,r.edge 0,
    G.undirected _ _ (r.edge 15),Ne.symm (r.nb 15)⟩

theorem indices (i : Fin 16) : i=0 ∨ i=1 ∨ i=2 ∨ i=3 ∨ i=4 ∨ i=5 ∨ i=6 ∨ i=7 ∨
    i=8 ∨ i=9 ∨ i=10 ∨ i=11 ∨ i=12 ∨ i=13 ∨ i=14 ∨ i=15 :=
  (by decide : ∀ j : Fin 16, j=0 ∨ j=1 ∨ j=2 ∨ j=3 ∨ j=4 ∨ j=5 ∨ j=6 ∨ j=7 ∨
    j=8 ∨ j=9 ∨ j=10 ∨ j=11 ∨ j=12 ∨ j=13 ∨ j=14 ∨ j=15) i

set_option maxHeartbeats 2000000 in
theorem realize (m : G.Mark b) : ∃ r : G.Ring b, readMark r = m := by
  obtain ⟨p,hp,u⟩ := G.oppositeStart m.opp m.left
  obtain ⟨q,hq,v⟩ := G.oppositeStart m.opp m.right
  have c := G.apartment hp hq m.opp (by rw [u,v]; exact m.diff)
  let w : Fin 16 → V := fun i => if i.val ≤ 8 then p i.val else q (16-i.val)
  have a : w 0 = m.x := hp.start
  have t : w 8 = m.t := by
    change p 8 = _
    apply (G.zero _ _).mp
    have := hp.level 8 (by rw [m.opp]; decide)
    have := m.opp
    omega
  have e : ∀ i, w (i+1) ∈ G.near (w i) := by
    intro i
    rcases indices i with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
    · exact c.left 0 (by decide)
    · exact c.left 1 (by decide)
    · exact c.left 2 (by decide)
    · exact c.left 3 (by decide)
    · exact c.left 4 (by decide)
    · exact c.left 5 (by decide)
    · exact c.left 6 (by decide)
    · exact c.left 7 (by decide)
    · have h := G.undirected _ _ (c.right 7 (by decide))
      change q 7 ∈ G.near (p 8)
      rw [c.finish]
      exact h
    · have h := G.undirected _ _ (c.right 6 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 5 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 4 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 3 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 2 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 1 (by decide))
      exact h
    · have h := G.undirected _ _ (c.right 0 (by decide))
      change p 0 ∈ G.near (q 1)
      rw [c.start]
      exact h
  have n : ∀ i, w i ≠ w (i+2) := by
    intro i h
    rcases indices i with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
    · have := c.simpleL 0 2 (by decide) (by decide) h; omega
    · have := c.simpleL 1 3 (by decide) (by decide) h; omega
    · have := c.simpleL 2 4 (by decide) (by decide) h; omega
    · have := c.simpleL 3 5 (by decide) (by decide) h; omega
    · have := c.simpleL 4 6 (by decide) (by decide) h; omega
    · have := c.simpleL 5 7 (by decide) (by decide) h; omega
    · have := c.simpleL 6 8 (by decide) (by decide) h; omega
    · have := c.meet 7 7 (by decide) (by decide) h; omega
    · change p 8 = q 6 at h
      rw [c.finish] at h
      have := c.simpleR 8 6 (by decide) (by decide) h; omega
    · change q 7 = q 5 at h
      have := c.simpleR 7 5 (by decide) (by decide) h; omega
    · change q 6 = q 4 at h
      have := c.simpleR 6 4 (by decide) (by decide) h; omega
    · change q 5 = q 3 at h
      have := c.simpleR 5 3 (by decide) (by decide) h; omega
    · change q 4 = q 2 at h
      have := c.simpleR 4 2 (by decide) (by decide) h; omega
    · change q 3 = q 1 at h
      have := c.simpleR 3 1 (by decide) (by decide) h; omega
    · change q 2 = p 0 at h
      rw [c.start] at h
      have := c.simpleR 2 0 (by decide) (by decide) h; omega
    · have := c.meet 1 1 (by decide) (by decide) (Eq.symm h); omega
  refine ⟨⟨w,by rw [a,m.color],e,n⟩,?_⟩
  have hu : w 1 = m.u := u
  have hv : w 15 = m.v := v
  simp only [readMark,a,t,hu,hv]

theorem fromWalk (p : Nat → V) (opp : G.d (p 0) (p 8) = 8)
    (e : ∀ i, i < 8 → p (i+1) ∈ G.near (p i)) :
    G.Route (p 0) (p 8) p := by
  have bound (i n : Nat) (h : i+n = 8) : G.d (p i) (p 8) ≤ n := by
    induction n generalizing i with
    | zero =>
      have hi : i = 8 := by omega
      rw [hi,(G.zero _ _).mpr rfl]; omega
    | succ n ih =>
      have := ih (i+1) (by omega)
      have := G.step _ _ (p 8) (e i (by omega))
      omega
  refine ⟨rfl,?_,by rw [opp]; exact e⟩
  rw [opp]
  intro i hi
  induction i with
  | zero => exact opp
  | succ i ih =>
    have := ih (by omega)
    have := G.step _ _ (p 8) (e i hi)
    have := bound (i+1) (7-i) (by omega)
    omega

theorem walkEq (p q : Nat → V) (a : G.Route (p 0) (p 8) p)
    (c : G.Route (q 0) (q 8) q) (opp : G.d (p 0) (p 8) = 8)
    (start : p 0 = q 0) (first : p 1 = q 1) (last : p 8 = q 8)
    (i : Nat) (le : i ≤ 8) : p i = q i := by
  have d : G.d (q 0) (q 8) = 8 := by rw [← start,← last,opp]
  induction i with
  | zero => exact start
  | succ i ih =>
    by_cases z : i = 0
    · subst i; exact first
    have h := ih (by omega)
    have e := c.edge i (by omega)
    rw [← h] at e
    have l := a.level i (by omega)
    have u := a.level (i+1) (by omega)
    have v := c.level (i+1) (by omega)
    rw [d, ← last] at v
    exact G.uniqueDown (t:=p 8) (by omega) (a.edge i (by omega)) e (by omega) (by omega)

def arm (r : G.Ring b) (rev : Bool) (i : Nat) :=
  r.atV (if rev then ⟨(16-i)%16, Nat.mod_lt _ (by decide)⟩ else ⟨i%16, Nat.mod_lt _ (by decide)⟩)

theorem armRoute (r : G.Ring b) (rev : Bool) :
    G.Route (arm r rev 0) (arm r rev 8) (arm r rev) := by
  apply fromWalk
  · cases rev <;> exact around r 0
  intro i hi
  have h : i=0 ∨ i=1 ∨ i=2 ∨ i=3 ∨ i=4 ∨ i=5 ∨ i=6 ∨ i=7 := by omega
  cases rev <;> rcases h with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact r.edge 0
  · exact r.edge 1
  · exact r.edge 2
  · exact r.edge 3
  · exact r.edge 4
  · exact r.edge 5
  · exact r.edge 6
  · exact r.edge 7
  · exact G.undirected _ _ (r.edge 15)
  · exact G.undirected _ _ (r.edge 14)
  · exact G.undirected _ _ (r.edge 13)
  · exact G.undirected _ _ (r.edge 12)
  · exact G.undirected _ _ (r.edge 11)
  · exact G.undirected _ _ (r.edge 10)
  · exact G.undirected _ _ (r.edge 9)
  · exact G.undirected _ _ (r.edge 8)
theorem readInject {r s : G.Ring b} (h : readMark r = readMark s) : r = s := by
  have eq (rev : Bool) (i : Nat) (hi : i ≤ 8) : arm r rev i = arm s rev i := by
    apply walkEq _ _ (armRoute r rev) (armRoute s rev) _ _ _ _ i hi
    · cases rev <;> exact around r 0
    · cases rev <;> exact congrArg Mark.x h
    · cases rev
      · exact congrArg Mark.u h
      · exact congrArg Mark.v h
    · cases rev <;> exact congrArg Mark.t h
  have same : r.atV = s.atV := by
    funext i
    rcases indices i with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
    · exact eq false 0 (by decide)
    · exact eq false 1 (by decide)
    · exact eq false 2 (by decide)
    · exact eq false 3 (by decide)
    · exact eq false 4 (by decide)
    · exact eq false 5 (by decide)
    · exact eq false 6 (by decide)
    · exact eq false 7 (by decide)
    · exact eq false 8 (by decide)
    · exact eq true 7 (by decide)
    · exact eq true 6 (by decide)
    · exact eq true 5 (by decide)
    · exact eq true 4 (by decide)
    · exact eq true 3 (by decide)
    · exact eq true 2 (by decide)
    · exact eq true 1 (by decide)
  cases r; cases s; simp_all

noncomputable def buildRing (m : G.Mark b) := Classical.choose (realize m)

@[simp] theorem readBuild (m : G.Mark b) : readMark (buildRing m) = m :=
  Classical.choose_spec (realize m)

@[simp] theorem buildRead (r : G.Ring b) : buildRing (readMark r) = r :=
  readInject (readBuild _)

def rotate (r : G.Ring b) (k : Fin 16) (c : Bool) (h : G.point (r.atV k) = c) :
    G.Ring c where
  atV i := r.atV (k+i)
  color := by simpa using h
  edge i := by rw [show k+(i+1) = k+i+1 from
    (by decide : ∀ x y : Fin 16, x+(y+1)=x+y+1) k i]; exact r.edge _
  nb i := by rw [show k+(i+2) = k+i+2 from
    (by decide : ∀ x y : Fin 16, x+(y+2)=x+y+2) k i]; exact r.nb _

def back (r : G.Ring true) : G.Ring false :=
  rotate r 15 false (by
    have e : G.point (r.atV 15) ≠ G.point (r.atV 0) := G.bipartite _ _ (r.edge 15)
    rw [r.color] at e
    simpa using e)

def forward (r : G.Ring false) : G.Ring true :=
  rotate r 1 true (by
    have e : G.point (r.atV 0) ≠ G.point (r.atV 1) := G.bipartite _ _ (r.edge 0)
    rw [r.color] at e
    simpa using e)

@[simp] theorem fb (r : G.Ring true) : forward (back r) = r := by
  have e : (forward (back r)).atV = r.atV := by
    funext i
    exact congrArg r.atV ((by decide : ∀ j : Fin 16, 15+(1+j)=j) i)
  cases h : forward (back r) with
  | mk w _ _ => rw [h] at e; cases r; simp_all

@[simp] theorem bf (r : G.Ring false) : back (forward r) = r := by
  have e : (back (forward r)).atV = r.atV := by
    funext i
    exact congrArg r.atV ((by decide : ∀ j : Fin 16, 1+(15+j)=j) i)
  cases h : back (forward r) with
  | mk w _ _ => rw [h] at e; cases r; simp_all

noncomputable def toLine (m : G.Mark true) := readMark (back (buildRing m))
noncomputable def toPoint (m : G.Mark false) := readMark (forward (buildRing m))

@[simp] theorem pointRound (m : G.Mark true) : toPoint (toLine m) = m := by
  simp [toPoint,toLine]
@[simp] theorem lineRound (m : G.Mark false) : toLine (toPoint m) = m := by
  simp [toPoint,toLine]

/-- All point words of the observer, in its fixed neighbor order. -/
def traceWords (r : G.Ring true) (H : V) : List (List Nat) :=
  (G.near H).map fun z => [0,2,4,6,8,10,12,14].map fun i => G.d z (r.atV i) / 2

noncomputable def pointWords (m : G.Mark true) := traceWords (buildRing m)
noncomputable def lineWords (m : G.Mark false) := traceWords (forward (buildRing m))

theorem sameWords (m : G.Mark true) (H : V) :
    lineWords (toLine m) H = pointWords m H := by
  simp [lineWords,toLine,pointWords]

#print axioms pointRound
#print axioms lineRound
#print axioms sameWords
end GO24.Geometry
