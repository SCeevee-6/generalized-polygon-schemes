import GO24.Seed
namespace GO24.Geometry
variable {V : Type} {G : Geometry V} {A B : V} {p q : Nat → V}

theorem along (h : G.Route A B p) (d : G.d A B = 8) (i : Nat) (le : i ≤ 8) :
    G.d A (p i) = i := by
  have := segment h (i:=0) (j:=i) (by omega) (by omega)
  simpa [h.start] using this

theorem armCross (h : G.Route A B p) (k : G.Route A B q) (d : G.d A B = 8)
    (ne : p 1 ≠ q 1) (i j : Nat) (u : 0 < i) (v : 0 < j) (le : i+j ≤ 8) :
    G.d (p i) (q j) = i+j := by
  have ix := along h d i (by omega)
  have jy := along k d j (by omega)
  have az := along h d 1 (by decide)
  have yi := G.symDist (q j) A
  have xi := G.symDist (p i) A
  have zi := G.symDist (p 1) A
  have xz := segment h (i:=1) (j:=i) (by omega) (by omega)
  have sxz := G.symDist (p i) (p 1)
  have e : p 1 ∈ G.near A := by simpa [h.start] using h.edge 0 (by omega)
  have zy : G.d (p 1) (q j) = j+1 := by
    rcases G.step A (p 1) (q j) e with a|a
    · have f : q 1 ∈ G.near A := by simpa [k.start] using k.edge 0 (by omega)
      have z := segment k (i:=1) (j:=j) (by omega) (by omega)
      exact False.elim (ne (G.uniqueDown (t:=q j) (by omega) e f a (by omega)))
    omega
  have syz := G.symDist (q j) (p 1)
  have tr := G.triangle (p i) A (q j)
  by_cases small : G.d (p i) (q j) < i+j
  · have t := G.four A (p i) (q j) (p 1) (by dsimp; omega)
    unfold Tree at t
    omega
  omega

theorem revRoute (h : G.Route A B p) (d : G.d A B = 8) :
    G.Route B A (fun i => p (8-i)) := by
  have s := G.symDist B A
  constructor
  · apply (G.zero _ _).mp
    have := h.level 8 (by omega)
    simp; omega
  · intro i hi
    rw [G.symDist,along h d _ (by omega)]
    omega
  · intro i hi
    have e := G.undirected _ _ (h.edge (8-(i+1)) (by omega))
    rw [show 8-(i+1)+1 = 8-i by omega] at e
    exact e

theorem spareDistance {x y z t : V} (l : G.Full x y z) (pt : G.point t = true)
    {i j n : Nat} (a : G.d x t = i) (b : G.d y t = j)
    (val : third (i/2) (j/2) = some n) : G.d z t = 2*n := by
  obtain ⟨L,line,ord⟩ := l
  have q := G.triple line ord pt
  rw [a,b,val] at q
  have := Option.some.inj q
  have e := G.bipartite L z (ord.mem_iff.mpr (by simp))
  simp [line] at e
  have := (G.parity z t).mpr (e.trans pt.symm)
  omega

structure OnArm (G : Geometry V) (A B : V) (a : G.Arm) (p : Nat → V) : Prop where
  path : G.Route A B p
  first : a.a = p 1
  left : a.l = p 3
  right : a.r = p 5
  last : a.b = p 7

theorem tipApart {a b : G.Arm} (h : G.OnArm A B a p) (k : G.OnArm A B b q)
    (d : G.d A B = 8) (ne : p 1 ≠ q 1) : G.d a.t b.t = 6 := by
  have c := G.apartment h.path k.path d ne
  have last : p 7 ≠ q 7 := by
    intro e; have := c.meet 7 7 (by decide) (by decide) e; omega
  have ll : G.d a.l b.l = 6 := by rw [h.left,k.left]; exact armCross h.path k.path d ne 3 3 (by decide) (by decide) (by decide)
  have lr : G.d a.l b.r = 8 := by rw [h.left,k.right]; exact armCross h.path k.path d ne 3 5 (by decide) (by decide) (by decide)
  have rl : G.d a.r b.l = 8 := by rw [h.right,k.left]; exact armCross h.path k.path d ne 5 3 (by decide) (by decide) (by decide)
  have rr : G.d a.r b.r = 6 := by
    rw [h.right,k.right]
    exact armCross (revRoute h.path d) (revRoute k.path d) ((G.symDist B A).trans d)
      last 3 3 (by decide) (by decide) (by decide)
  have colors : G.point b.l = true ∧ G.point b.r = true := by
    obtain ⟨L,line,ord⟩ := b.mid
    have f (x) (hx : x ∈ [b.l,b.r,b.t]) : G.point x = true := by
      have := G.bipartite L x (ord.mem_iff.mpr hx)
      simpa [line] using this
    exact ⟨f _ (by simp),f _ (by simp)⟩
  have tl := spareDistance a.mid colors.1 ll rl (n:=4) (by decide)
  have tr := spareDistance a.mid colors.2 lr rr (n:=4) (by decide)
  rw [G.symDist] at tl tr ⊢
  exact spareDistance b.mid (tipColor a) tl tr (n:=3) (by decide)

theorem makeArm (line : G.point A = false) (d : G.d A B = 8) (h : G.Route A B p) :
    ∃ a, G.OnArm A B a p := by
  have pt (i : Nat) (lt : i ≤ 8) (odd : i%2=1) : G.point (p i) = true := by
    have e := G.parity A (p i)
    rw [along h d i lt,line] at e
    cases z : G.point (p i) <;> simp [z,odd] at e ⊢
  obtain ⟨u,fu⟩ := joinLine (pt 1 (by decide) rfl)
    (segment h (i:=1) (j:=3) (by decide) (by omega))
  obtain ⟨t,ft⟩ := joinLine (pt 3 (by decide) rfl)
    (segment h (i:=3) (j:=5) (by decide) (by omega))
  obtain ⟨w,fw⟩ := joinLine (pt 5 (by decide) rfl)
    (segment h (i:=5) (j:=7) (by decide) (by omega))
  exact ⟨⟨_,_,_,_,_,_,_,fu,ft,fw⟩,h,rfl,rfl,rfl,rfl⟩

theorem fullOfThree {x y z : V} (line : G.point A = false)
    (hx : x ∈ G.near A) (hy : y ∈ G.near A) (hz : z ∈ G.near A)
    (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z) : G.Full x y z := by
  classical
  have p := List.perm_cons_erase hx
  have e : y ∈ (G.near A).erase x := by
    rw [(G.distinct A).erase_eq_filter]
    simp [hy,Ne.symm xy]
  have q := p.trans (List.Perm.cons x (List.perm_cons_erase e))
  have last : z ∈ ((G.near A).erase x).erase y := by
    have := q.mem_iff.mp hz
    simpa [Ne.symm xz,Ne.symm yz] using this
  have r := q.trans (List.Perm.cons x (List.Perm.cons y (List.perm_cons_erase last)))
  have len := r.length_eq
  rw [G.degree,line] at len
  generalize (((G.near A).erase x).erase y).erase z = rest at len r
  simp at len
  rw [len] at r
  exact ⟨A,line,r⟩

/-- Keep the original opposite lines and every geodesic in the witness. -/
def Based (s : G.Seed) (A B : V) :=
  G.point A = false ∧ G.d A B = 8 ∧
  (∀ i, ∃ p, G.OnArm A B (s.arm i) p) ∧
  (∀ i j, i ≠ j → (s.arm i).a ≠ (s.arm j).a)

theorem construct (line : G.point A = false) (d : G.d A B = 8) :
    ∃ s : G.Seed, Based s A B := by
  obtain ⟨f,rfl⟩ := faceExists G A line
  obtain ⟨r,hr⟩ := Classical.axiomOfChoice (fun i => G.oppositeStart d (f.inc i))
  obtain ⟨a,ha⟩ := Classical.axiomOfChoice (fun i => makeArm line d (hr i).1)
  have first (i) : (a i).a = f.p i := (ha i).first.trans (hr i).2
  have diff (i j) (ne : i ≠ j) : r i 1 ≠ r j 1 := by
    rw [(hr i).2,(hr j).2]
    exact fun e => ne (f.inj i j e)
  have diffA (i j) (ne : i ≠ j) : (a i).a ≠ (a j).a := by
    rw [(ha i).first,(ha j).first]; exact diff i j ne
  have diffB (i j) (ne : i ≠ j) : (a i).b ≠ (a j).b := by
    rw [(ha i).last,(ha j).last]
    intro e
    have c := G.apartment (hr i).1 (hr j).1 d (diff i j ne)
    have := c.meet 7 7 (by decide) (by decide) e
    omega
  have ma (i) : (a i).a ∈ G.near f.L := by rw [first]; exact f.inc i
  have mb (i) : (a i).b ∈ G.near B := by
    have h := (hr i).1
    have e := G.undirected _ _ (h.edge 7 (by omega))
    have fin : r i 8 = B := by
      apply (G.zero _ _).mp
      have := h.level 8 (by omega)
      omega
    rw [(ha i).last,← fin]
    exact e
  have endLine : G.point B = false :=
    ((G.parity f.L B).mp (by rw [d])).symm.trans line
  have start := fullOfThree line (ma 0) (ma 1) (ma 2)
    (diffA _ _ (by decide)) (diffA _ _ (by decide)) (diffA _ _ (by decide))
  have finish := fullOfThree endLine (mb 0) (mb 1) (mb 2)
    (diffB _ _ (by decide)) (diffB _ _ (by decide)) (diffB _ _ (by decide))
  exact ⟨⟨a,start,finish,fun i j e => tipApart (ha i) (ha j) d (diff i j e)⟩,
    line,d,fun i => ⟨r i,ha i⟩,diffA⟩

#print axioms construct
end GO24.Geometry
