import GO24.Counting
namespace GO24.Geometry
variable {V : Type} (G : Geometry V)

theorem triangle (a b c : V) : G.d a c ≤ G.d a b + G.d b c := by
  by_cases h : G.d a b = 0
  · rw [(G.zero _ _).mp h]; omega
  obtain ⟨x,e,d⟩ := G.down a b (by omega)
  have := triangle x b c
  have := G.step a x c e
  omega
termination_by G.d a b
decreasing_by omega

/-- In a short triangle the deepest endpoint moves toward both other vertices. -/
theorem deep {r x y z : V} (small : G.d x r + G.d y r + G.d x y < 16)
    (far : G.d y r ≤ G.d x r) (ne : x ≠ y)
    (edge : z ∈ G.near x) (down : G.d z r + 1 = G.d x r) :
    G.d z y + 1 = G.d x y := by
  have tr := G.triangle x y r
  have pos : G.d x y ≠ 0 := fun e => ne ((G.zero _ _).mp e)
  obtain ⟨w,h,d⟩ := G.down x y (by omega)
  rcases G.step x w r h with e|e
  · have eq := G.uniqueDown (t:=r) (by omega) edge h down e
    rw [eq,d]
  · have wn : w ≠ y := by intro eq; subst w; omega
    have bad := deep (r:=r) (x:=w) (y:=y) (z:=x) (by omega) (by omega)
      wn (G.undirected x w h) e
    omega
termination_by G.d x y
decreasing_by omega

/-- No pairing is a strict maximum in a metric tree. -/
def Tree (a b c : Nat) := (a ≤ b ∨ a ≤ c) ∧ (b ≤ a ∨ b ≤ c) ∧ (c ≤ a ∨ c ≤ b)

set_option maxHeartbeats 1500000 in
theorem treeTriple (r x y z : V)
    (xy : G.d x r + G.d y r + G.d x y < 16)
    (xz : G.d x r + G.d z r + G.d x z < 16)
    (yz : G.d y r + G.d z r + G.d y z < 16) :
    Tree (G.d x r + G.d y z) (G.d y r + G.d x z) (G.d z r + G.d x y) := by
  have tx := G.triangle x r y
  have ty := G.triangle y r z
  have tz := G.triangle x r z
  rw [G.symDist r y] at tx
  rw [G.symDist r z] at ty tz
  have rx := G.triangle z x r
  have ry := G.triangle y x r
  have rz := G.triangle x y r
  rw [G.symDist z x] at rx
  rw [G.symDist y x] at ry
  by_cases a : x = y
  · subst y
    rw [(G.zero x x).mpr rfl]
    unfold Tree; omega
  by_cases b : x = z
  · subst z
    rw [(G.zero x x).mpr rfl,G.symDist y x]
    unfold Tree; omega
  by_cases c : y = z
  · subst z
    rw [(G.zero y y).mpr rfl]
    unfold Tree; omega
  have px : G.d x y ≠ 0 := fun e => a ((G.zero _ _).mp e)
  have py : G.d y z ≠ 0 := fun e => c ((G.zero _ _).mp e)
  have yx := G.symDist y x
  have zx := G.symDist z x
  have zy := G.symDist z y
  by_cases far : G.d y r ≤ G.d x r ∧ G.d z r ≤ G.d x r
  · obtain ⟨w,e,h⟩ := G.down x r (by omega)
    have u := G.deep xy far.1 a e h
    have v := G.deep xz far.2 b e h
    have ih := treeTriple r w y z (by omega) (by omega) yz
    unfold Tree at *; omega
  by_cases mid : G.d z r ≤ G.d y r
  · obtain ⟨w,e,h⟩ := G.down y r (by omega)
    have u := G.deep (y:=x) (by omega) (by omega) (Ne.symm a) e h
    have v := G.deep yz mid c e h
    have := G.symDist x w
    have ih := treeTriple r x w z (by omega) xz (by omega)
    unfold Tree at *; omega
  obtain ⟨w,e,h⟩ := G.down z r (by omega)
  have u := G.deep (y:=x) (by omega) (by omega) (Ne.symm b) e h
  have v := G.deep (y:=y) (by omega) (by omega) (Ne.symm c) e h
  have := G.symDist x w
  have := G.symDist y w
  have ih := treeTriple r x y w xy (by omega) (by omega)
  unfold Tree at *; omega
termination_by G.d x r + G.d y r + G.d z r
decreasing_by all_goals omega

/-- Each disjunct is a closed tour of length below the girth. -/
theorem four (r x y z : V)
    (tour : let a := G.d x r + G.d y z
            let b := G.d y r + G.d x z
            let c := G.d z r + G.d x y
            a+b < 16 ∨ b+c < 16 ∨ c+a < 16) :
    Tree (G.d x r + G.d y z) (G.d y r + G.d x z) (G.d z r + G.d x y) := by
  dsimp only at tour
  have h1 := G.triangle x y r
  have h2 := G.triangle x z r
  have h3 := G.triangle y x r
  have h4 := G.triangle y z r
  have h5 := G.triangle z x r
  have h6 := G.triangle z y r
  have h7 := G.triangle x r y
  have h8 := G.triangle x z y
  have h9 := G.triangle x r z
  have h10 := G.triangle x y z
  have h11 := G.triangle y r z
  have h12 := G.triangle y x z
  have := G.symDist y x
  have := G.symDist z x
  have := G.symDist z y
  have := G.symDist r y
  have := G.symDist r z
  apply G.treeTriple <;> omega

/-- The invalid pair (0,0) is excluded as well as differences above one. -/
def third (x y : Nat) : Option Nat :=
  if x = y then (if x = 0 then none else some (x-1))
  else if x+1 = y then some y else if y+1 = x then some x else none

theorem triple {L x y z t : V} (line : G.point L = false)
    (ord : (G.near L).Perm [x,y,z]) (pt : G.point t = true) :
    third (G.d x t / 2) (G.d y t / 2) = some (G.d z t / 2) := by
  obtain ⟨h,_,p⟩ := G.lineRule line pt
  have q := (ord.symm.map (fun a => G.d a t / 2)).trans p
  simp only [List.map_cons,List.map_nil] at q
  have ea := q.mem_iff.mp (List.mem_cons_self : G.d x t / 2 ∈ [G.d x t / 2,G.d y t / 2,G.d z t / 2])
  have eb := q.mem_iff.mp (show G.d y t / 2 ∈ _ by simp)
  have ec := q.mem_iff.mp (show G.d z t / 2 ∈ _ by simp)
  have sum := permTotal (fun (n : Nat) => (n:Int)) q
  simp only [List.mem_cons,List.not_mem_nil,or_false,or_self,total] at ea eb ec sum
  unfold third
  split <;> split <;> try split
  all_goals first | omega | (congr 1; omega)

def word (G : Geometry V) (x : V) (ts : List V) := ts.map (fun t => G.d x t / 2)

def complete : List Nat → List Nat → Option (List Nat)
  | [],[] => some []
  | a::as',b::bs => do
    let c ← third a b
    let cs ← complete as' bs
    pure (c::cs)
  | _,_ => none

theorem completeProfile {L x y z : V} (line : G.point L = false)
    (ord : (G.near L).Perm [x,y,z]) (ts : List V) (pts : ∀ t ∈ ts, G.point t = true) :
    complete (G.word x ts) (G.word y ts) = some (G.word z ts) := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    have a := G.triple line ord (pts t (by simp))
    have b := ih (fun u hu => pts u (by simp [hu]))
    simp [word,complete,a,word] at b ⊢
    rw [b]; rfl

#print axioms four
#print axioms completeProfile
end GO24.Geometry
