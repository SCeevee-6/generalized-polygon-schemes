import GO24.Net
import GO24.Bits
import GO24.Directions

/-! Soundness of the direction-word search: a real configuration is never refuted. -/
namespace GO24.Net
open Geometry
variable {V : Type} {G : Geometry V}

/-! ### Loops and masks -/

theorem loop_inv {σ : Type} (P : σ → Prop) (f : Nat → σ → σ) :
    ∀ (n : Nat) (s : σ), (∀ i, i < n → ∀ s, P s → P (f i s)) → P s → P (loop n f s)
  | 0, _, _, h => h
  | n+1, s, st, h => loop_inv P f n (f n s) (fun i hi => st i (by omega)) (st n (by omega) s h)

/-- Entry `k` of `A` still allows the true value `r k`. -/
def Inv (A : Array Nat) (m : Nat) (r : Nat → Nat) : Prop :=
  A.size = m ∧ ∀ k, k < m → (A[k]!).testBit (r k) = true

theorem andAt_inv {A : Array Nat} {m : Nat} {r : Nat → Nat} (h : Inv A m r) (k mask : Nat)
    (hm : k < m → mask.testBit (r k) = true) : Inv (andAt A k mask) m r := by
  obtain ⟨sz, bits⟩ := h
  unfold andAt
  refine ⟨by simp [sz], fun i hi => ?_⟩
  have e2 : (A.set! k (A[k]! &&& mask))[i]! = if k = i then A[k]! &&& mask else A[i]! := by
    have hA : i < A.size := by omega
    show (A.setIfInBounds k (A[k]! &&& mask))[i]! = _
    rw [getElem!_pos _ i (by simpa using hA), Array.getElem_setIfInBounds, getElem!_pos A i hA]
  rw [e2]
  by_cases e : k = i
  · subst e
    rw [if_pos rfl, Nat.testBit_and, bits k hi, hm hi]; rfl
  · rw [if_neg e]; exact bits i hi

theorem inv_noZero {A : Array Nat} {m : Nat} {r : Nat → Nat} (h : Inv A m r) : A.contains 0 = false := by
  cases c : A.contains 0
  · rfl
  · exfalso
    have mem := Array.contains_iff_mem.mp c
    obtain ⟨i, hi, e⟩ := Array.mem_iff_getElem.mp mem
    have b := h.2 i (h.1 ▸ hi)
    rw [getElem!_pos A i hi, e, Nat.zero_testBit] at b
    cases b

theorem mapRange (n k : Nat) (f : Nat → Nat) (h : k < n) : ((Array.range n).map f)[k]! = f k := by
  rw [getElem!_pos _ k (by simpa using h)]; simp

theorem maskBits_bit (n b : Nat) (f : Nat → Bool) : (maskBits n f).testBit b = (decide (b < n) && f b) :=
  Check.foldMask f n b

theorem full_bit {r : Nat} (h : r < 39) : full.testBit r = true := by
  unfold full; rw [Nat.testBit_two_pow_sub_one]; simpa using h

theorem orBits_bit (f : Nat → Nat) (goal r : Nat) (hr : r < 39) (hg : goal.testBit r = true) :
    ∀ (fuel m acc : Nat), (acc.testBit r = true ∨ ∃ x, m.testBit x = true ∧ (f x).testBit r = true) →
      (orBits f goal fuel m acc).testBit r = true
  | 0, _, _, _ => full_bit hr
  | fuel+1, m, acc, h => by
    unfold orBits
    split
    · next e =>
      have := congrArg (·.testBit r) e
      simp only [Nat.testBit_and, hg, Bool.and_true] at this; exact this
    · split
      · next z =>
        rcases h with h | ⟨x, hx, _⟩
        · exact h
        · rw [z, Nat.zero_testBit] at hx; cases hx
      · apply orBits_bit f goal r hr hg fuel
        rcases h with h | ⟨x, hx, fx⟩
        · left; rw [Nat.testBit_or, h]; rfl
        · by_cases e : x = m.log2
          · left; subst e; rw [Nat.testBit_or, fx]; simp
          · right
            refine ⟨x, ?_, fx⟩
            rw [Nat.testBit_xor, hx, Nat.testBit_two_pow, decide_eq_false (Ne.symm e)]; rfl

/-! ### Tables -/

theorem compatFast_sound {a b c : G.Face} {p q r : Param}
    (hp : Fits a b p) (hq : Fits b c q) (hr : Fits a c r) : compatFast p q r = true := by
  unfold compatFast
  simp only [List.all_eq_true, List.mem_range, Bool.and_eq_true, decide_eq_true_eq]
  let X (i : Nat) := actual a b c (lab i)
  have T (i j : Nat) (hi : i < 12) (hj : j < 12) :
      ((Array.range 144).map fun k => matrix p q r (lab (k/12)) (lab (k%12)))[i*12+j]! = G.d (X i) (X j) := by
    rw [mapRange _ _ _ (by omega), show (i*12+j)/12 = i by omega, show (i*12+j)%12 = j by omega]
    exact matrixReal hp hq hr _ _
  intro i hi j hj k hk
  rw [T i j hi (by omega), T j k (by omega) (by omega), T i k hi (by omega)]
  have s1 := G.symDist (X i) (X j)
  have s2 := G.symDist (X j) (X k)
  have s3 := G.symDist (X i) (X k)
  have t1 := G.triangle (X i) (X k) (X j)
  have t2 := G.triangle (X j) (X i) (X k)
  have t3 := G.triangle (X i) (X j) (X k)
  refine ⟨by omega, fun l hl => ?_⟩
  rw [T i l hi (by omega), T j l (by omega) (by omega), T k l (by omega) (by omega)]
  simp only [Bool.or_eq_true, Bool.not_eq_true', Bool.or_eq_false_iff, decide_eq_false_iff_not,
    Bool.and_eq_true, decide_eq_true_eq]
  by_cases tour : (G.d (X i) (X l) + G.d (X j) (X k)) + (G.d (X j) (X l) + G.d (X i) (X k)) < 16 ∨
      (G.d (X j) (X l) + G.d (X i) (X k)) + (G.d (X k) (X l) + G.d (X i) (X j)) < 16 ∨
      (G.d (X k) (X l) + G.d (X i) (X j)) + (G.d (X i) (X l) + G.d (X j) (X k)) < 16
  · right
    obtain ⟨h1, h2, h3⟩ := G.four (X l) (X i) (X j) (X k) tour
    exact ⟨⟨h1, h2⟩, h3⟩
  · left; omega

theorem domsGet : ∀ p ∈ domains, ∃ c, c < 39 ∧ doms[c]! = p := by decide +kernel

theorem joined_bit {a b c : G.Face} {x y z : Nat} (hx : x < 39) (hy : y < 39) (hz : z < 39)
    (hp : Fits a b doms[x]!) (hq : Fits b c doms[y]!) (hr : Fits a c doms[z]!) :
    ((joined ())[x*39+y]!).testBit z = true := by
  unfold joined
  rw [mapRange _ _ _ (by omega)]
  simp only
  rw [maskBits_bit, show (x*39+y)/39 = x by omega, show (x*39+y)%39 = y by omega,
    compatFast_sound hp hq hr]
  simpa using hz

theorem cells_bit {a b : G.Face} {x : Nat} (hx : x < 39) (hp : Fits a b doms[x]!) (i j : Nat)
    (hi : i < 3) (hj : j < 3) :
    ((cells ())[(3*i+j)*5 + G.d (a.p (fin3 i)) (b.p (fin3 j)) / 2]!).testBit x = true := by
  have dia := G.diameter (a.p (fin3 i)) (b.p (fin3 j))
  have h := hp (some (fin3 i)) (some (fin3 j))
  simp only [distance, vertex] at h
  generalize G.d (a.p (fin3 i)) (b.p (fin3 j)) = d at *
  unfold cells
  rw [mapRange _ _ _ (by omega)]
  have e1 : ((3*i+j)*5 + d/2)/15 = i := by omega
  have e2 : fin3 (((3*i+j)*5 + d/2)/5) = fin3 j := by
    unfold fin3; apply Fin.ext; show _ % 3 = _ % 3; omega
  have e3 : ((3*i+j)*5 + d/2)%5 = d/2 := by omega
  rw [maskBits_bit, e1, e2, e3, h]
  simpa using hx

theorem allow_bit (C : Array Nat) (c dm e x : Nat) (he : e < 5) (h1 : dm.testBit e = true)
    (h2 : (C[c*5+e]!).testBit x = true) : (allow C c dm).testBit x = true := by
  unfold allow
  have : e = 0 ∨ e = 1 ∨ e = 2 ∨ e = 3 ∨ e = 4 := by omega
  rcases this with rfl|rfl|rfl|rfl|rfl <;>
    simp only [Nat.testBit_or, h1, if_true, Nat.add_zero] at * <;> simp [h2]

theorem keep_bit (C : Array Nat) (c m e x : Nat) (he : e < 5) (h1 : m.testBit x = true)
    (h2 : (C[c*5+e]!).testBit x = true) : (keep C c m).testBit e = true := by
  have nz : m &&& C[c*5+e]! ≠ 0 := by
    intro z
    have := congrArg (·.testBit x) z
    simp only [Nat.testBit_and, h1, h2, Bool.and_self, Nat.zero_testBit] at this
    cases this
  unfold keep
  have : e = 0 ∨ e = 1 ∨ e = 2 ∨ e = 3 ∨ e = 4 := by omega
  rcases this with rfl|rfl|rfl|rfl|rfl <;>
    simp only [Nat.testBit_or, Nat.add_zero] at * <;> rw [if_neg nz] <;>
    simp [show Nat.testBit 1 0 = true from rfl, show Nat.testBit 2 1 = true from rfl,
      show Nat.testBit 4 2 = true from rfl, show Nat.testBit 8 3 = true from rfl,
      show Nat.testBit 16 4 = true from rfl]

/-! ### Real networks -/

structure Real (G : Geometry V) (pt : Nat → V) (N : Net) : Prop where
  size : N.D.size = N.n * N.n
  pts : ∀ i, i < N.n → G.point (pt i) = true
  dist : ∀ i j, i < N.n → j < N.n → (N.at i j).testBit (G.d (pt i) (pt j) / 2) = true
  ls : ∀ l, l < N.ls.size → N.ls[l]!.1 < N.n ∧ N.ls[l]!.2.1 < N.n ∧ N.ls[l]!.2.2 < N.n ∧
    G.Full (pt N.ls[l]!.1) (pt N.ls[l]!.2.1) (pt N.ls[l]!.2.2)

theorem faceOf {x y z : V} (f : G.Full x y z) :
    ∃ a : G.Face, a.p 0 = x ∧ a.p 1 = y ∧ a.p 2 = z := by
  obtain ⟨L, l, pr⟩ := f
  have nd := pr.nodup_iff.mp (G.distinct L)
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
  obtain ⟨⟨n1, n2⟩, n3, _⟩ := nd
  let p (i : Fin 3) : V := if i = 0 then x else if i = 1 then y else z
  have c3 : ∀ i : Fin 3, i = 0 ∨ i = 1 ∨ i = 2 := by decide
  refine ⟨⟨L, l, p, ?_, ?_, ?_⟩, rfl, rfl, rfl⟩
  · intro i; apply pr.mem_iff.mpr
    rcases c3 i with rfl|rfl|rfl <;> simp [p]
  · intro w hw
    have := pr.mem_iff.mp hw
    simp only [List.mem_cons, List.not_mem_nil, or_false] at this
    rcases this with rfl|rfl|rfl
    · exact ⟨0, rfl⟩
    · exact ⟨1, rfl⟩
    · exact ⟨2, rfl⟩
  · intro i j e
    rcases c3 i with rfl|rfl|rfl <;> rcases c3 j with rfl|rfl|rfl
    · rfl
    · exact absurd e n1
    · exact absurd e n2
    · exact absurd e.symm n1
    · rfl
    · exact absurd e n3
    · exact absurd e.symm n2
    · exact absurd e.symm n3
    · rfl

theorem idxLt {a b L : Nat} (ha : a < L) (hb : b < L) : a*L+b < L*L ∧ (a*L+b)/L = a ∧ (a*L+b)%L = b := by
  have pos : 0 < L := by omega
  refine ⟨?_, ?_, ?_⟩
  · have := Nat.mul_le_mul_right L (show a+1 ≤ L from ha)
    rw [Nat.add_mul] at this; omega
  · rw [Nat.add_comm, Nat.add_mul_div_right _ _ pos, Nat.div_eq_of_lt hb]; omega
  · rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hb]

theorem close_sound {pt : Nat → V} {N : Net} (R : Real G pt N) :
    ∃ N', close (joined ()) (cells ()) N = some N' ∧ Real G pt N' := by
  obtain ⟨n, D, ls⟩ := N
  obtain ⟨sz, pts, dist, lsR⟩ := R
  simp only [Net.at] at sz pts dist lsR
  -- a face for every line
  have fEx (l : Nat) : ∃ a : Option G.Face, l < ls.size → ∃ f, a = some f ∧
      ∀ i, i < 3 → f.p (fin3 i) = pt (tget ls[l]! i) := by
    by_cases h : l < ls.size
    · obtain ⟨f, f0, f1, f2⟩ := faceOf (lsR l h).2.2.2
      refine ⟨some f, fun _ => ⟨f, rfl, fun i hi => ?_⟩⟩
      have : i = 0 ∨ i = 1 ∨ i = 2 := by omega
      rcases this with rfl|rfl|rfl
      · exact f0
      · exact f1
      · exact f2
    · exact ⟨none, fun h' => absurd h' h⟩
  obtain ⟨A, hA⟩ := Classical.axiomOfChoice fEx
  -- the true pattern of every pair of lines
  have kEx (q : Nat × Nat) : ∃ c, ∀ f f', A q.1 = some f → A q.2 = some f' → c < 39 ∧ Fits f f' doms[c]! := by
    cases h1 : A q.1 with
    | none => exact ⟨0, fun f _ e => by cases e⟩
    | some f => cases h2 : A q.2 with
      | none => exact ⟨0, fun _ f' _ e => by cases e⟩
      | some f' =>
        obtain ⟨p, hp, fit⟩ := fullSquare f f'
        obtain ⟨c, hc, e⟩ := domsGet p hp
        refine ⟨c, fun g g' e1 e2 => ?_⟩
        cases e1; cases e2; exact ⟨hc, e ▸ fit⟩
  obtain ⟨K, hK⟩ := Classical.axiomOfChoice kEx
  let L := ls.size
  let rM (k : Nat) : Nat := K (k / L, k % L)
  let rD (k : Nat) : Nat := G.d (pt (k / n)) (pt (k % n)) / 2
  have tl (l i : Nat) (hl : l < L) (hi : i < 3) : tget ls[l]! i < n := by
    obtain ⟨a, b, c, _⟩ := lsR l hl
    unfold tget; repeat' split
    all_goals assumption
  have rMe (a b) (ha : a < L) (hb : b < L) : rM (a*L+b) = K (a, b) := by
    show K ((a*L+b)/L, (a*L+b)%L) = _
    rw [(idxLt ha hb).2.1, (idxLt ha hb).2.2]
  have rDe (x y) (hx : x < n) (hy : y < n) : rD (x*n+y) = G.d (pt x) (pt y) / 2 := by
    show G.d (pt ((x*n+y)/n)) (pt ((x*n+y)%n)) / 2 = _
    rw [(idxLt hx hy).2.1, (idxLt hx hy).2.2]
  have cellK (a b i j) (ha : a < L) (hb : b < L) (hi : i < 3) (hj : j < 3) :
      ((cells ())[(3*i+j)*5 + G.d (pt (tget ls[a]! i)) (pt (tget ls[b]! j)) / 2]!).testBit (K (a,b)) = true := by
    obtain ⟨f, e, hf⟩ := hA a ha
    obtain ⟨f', e', hf'⟩ := hA b hb
    obtain ⟨lt, fit⟩ := hK (a,b) f f' e e'
    have := cells_bit lt fit i j hi hj
    rwa [hf i hi, hf' j hj] at this
  have d5 (x y : V) : G.d x y / 2 < 5 := by have := G.diameter x y; omega
  have pM (D M : Array Nat) (iD : Inv D (n*n) rD) (iM : Inv M (L*L) rM) :
      Inv (passM (cells ()) n ls D M) (L*L) rM := by
    unfold passM
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro a ha M iM
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro b hb M iM
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro i hi M iM
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro j hj M iM
    apply andAt_inv iM
    intro _
    have x1 := tl a i ha hi
    have x2 := tl b j hb hj
    rw [rMe a b ha hb]
    have bit := iD.2 _ (idxLt x1 x2).1
    rw [rDe _ _ x1 x2] at bit
    exact allow_bit _ _ _ _ _ (d5 _ _) bit (cellK a b i j ha hb hi hj)
  have pD (D M : Array Nat) (iD : Inv D (n*n) rD) (iM : Inv M (L*L) rM) :
      Inv (passD (cells ()) n ls M D) (n*n) rD := by
    unfold passD
    apply loop_inv (fun D => Inv D (n*n) rD) _ _ _ _ iD
    intro a ha D iD
    apply loop_inv (fun D => Inv D (n*n) rD) _ _ _ _ iD
    intro b hb D iD
    apply loop_inv (fun D => Inv D (n*n) rD) _ _ _ _ iD
    intro i hi D iD
    apply loop_inv (fun D => Inv D (n*n) rD) _ _ _ _ iD
    intro j hj D iD
    apply andAt_inv iD
    intro _
    have x1 := tl a i ha hi
    have x2 := tl b j hb hj
    rw [rDe _ _ x1 x2]
    have bit := iM.2 _ (idxLt ha hb).1
    rw [rMe a b ha hb] at bit
    exact keep_bit _ _ _ _ _ (d5 _ _) bit (cellK a b i j ha hb hi hj)
  have pT (P M : Array Nat) (iM : Inv M (L*L) rM) : Inv (passT (joined ()) L P M) (L*L) rM := by
    unfold passT
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro b hb M iM
    split
    · exact iM
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro a ha M iM
    have ab := iM.2 _ (idxLt ha hb).1
    rw [rMe a b ha hb] at ab
    apply loop_inv (fun M => Inv M (L*L) rM) _ _ _ _ iM
    intro c hc M iM
    simp only
    split
    · exact iM
    apply andAt_inv iM
    intro _
    have ac := iM.2 _ (idxLt ha hc).1
    have bc := iM.2 _ (idxLt hb hc).1
    rw [rMe _ _ ha hc] at ac ⊢
    rw [rMe _ _ hb hc] at bc
    obtain ⟨fa, ea, _⟩ := hA a ha
    obtain ⟨fb, eb, _⟩ := hA b hb
    obtain ⟨fc, ec, _⟩ := hA c hc
    obtain ⟨l1, t1⟩ := hK (a,b) _ _ ea eb
    obtain ⟨l2, t2⟩ := hK (b,c) _ _ eb ec
    obtain ⟨l3, t3⟩ := hK (a,c) _ _ ea ec
    apply orBits_bit _ _ _ l3 ac
    refine Or.inr ⟨_, ab, ?_⟩
    apply orBits_bit _ _ _ l3 ac
    exact Or.inr ⟨_, bc, joined_bit l1 l2 l3 t1 t2 t3⟩
  have rs : ∀ (f : Nat) (D P M : Array Nat), Inv D (n*n) rD → Inv M (L*L) rM →
      ∃ D', rounds (joined ()) (cells ()) n ls f D P M = some D' ∧ Inv D' (n*n) rD := by
    intro f
    induction f with
    | zero => intro D P M iD _; exact ⟨D, rfl, iD⟩
    | succ f ih =>
      intro D P M iD iM
      have h1 := pM D M iD iM
      have h2 := pD D _ iD h1
      have h3 := pT P _ h1
      unfold rounds
      simp only
      rw [if_neg (by rw [inv_noZero h1]; simp), if_neg (by rw [inv_noZero h2]; simp),
        if_neg (by rw [show ls.size = L from rfl, inv_noZero h3]; simp)]
      split
      · exact ⟨_, rfl, h2⟩
      · exact ih _ _ _ h2 h3
  have iD : Inv D (n*n) rD := by
    refine ⟨sz, fun k hk => ?_⟩
    have pos : 0 < n := by
      rcases Nat.eq_zero_or_pos n with e | e
      · subst e; simp at hk
      · exact e
    have := dist (k/n) (k%n) (Nat.div_lt_of_lt_mul hk) (Nat.mod_lt _ pos)
    rwa [Nat.mul_comm (k/n) n, Nat.div_add_mod] at this
  have iM : Inv (Array.replicate (L*L) full) (L*L) rM := by
    refine ⟨by simp, fun k hk => ?_⟩
    rw [getElem!_pos _ k (by simpa using hk), Array.getElem_replicate]
    have pos : 0 < L := by
      rcases Nat.eq_zero_or_pos L with e | e
      · rw [e] at hk; simp at hk
      · exact e
    obtain ⟨f, e, _⟩ := hA (k/L) (Nat.div_lt_of_lt_mul hk)
    obtain ⟨f', e', _⟩ := hA (k%L) (Nat.mod_lt _ pos)
    exact full_bit (hK (k/L, k%L) f f' e e').1
  obtain ⟨D', e, iD'⟩ := rs 60 D (Array.replicate (L*L) 0) _ iD iM
  refine ⟨⟨n, D', ls⟩, ?_, iD'.1, pts, ?_, lsR⟩
  · unfold close; simp only
    rw [show ls.size = L from rfl, e]; rfl
  · intro i j hi hj
    have := iD'.2 _ (idxLt hi hj).1
    rwa [rDe _ _ hi hj] at this

/-! ### Adding points -/

def upd (pt : Nat → V) (n : Nat) (z : V) (k : Nat) : V := if k = n then z else pt k

theorem upd_old (pt : Nat → V) {n k : Nat} (z : V) (h : k < n) : upd pt n z k = pt k := by
  unfold upd; rw [if_neg (by omega)]
theorem upd_new (pt : Nat → V) (n : Nat) (z : V) : upd pt n z n = z := by unfold upd; rw [if_pos rfl]

theorem addLabel_sound {pt : Nat → V} {N : Net} (R : Real G pt N) (row : Nat → Nat) {z : V}
    (pz : G.point z = true) (hr : ∀ j, j < N.n → (row j).testBit (G.d z (pt j) / 2) = true) :
    Real G (upd pt N.n z) (addLabel N row) := by
  refine ⟨by simp [addLabel], ?_, ?_, ?_⟩
  · intro i hi
    change i < N.n+1 at hi
    by_cases e : i = N.n
    · subst e; rw [upd_new]; exact pz
    · rw [upd_old _ _ (by omega)]; exact R.pts i (by omega)
  · intro i j hi hj
    change i < N.n+1 at hi
    change j < N.n+1 at hj
    have ix := idxLt hi hj
    unfold addLabel Net.at
    simp only
    rw [mapRange _ _ _ ix.1]
    simp only [ix.2.1, ix.2.2]
    by_cases ei : i < N.n <;> by_cases ej : j < N.n
    · rw [if_pos ei, if_pos ej, upd_old _ _ ei, upd_old _ _ ej]; exact R.dist i j ei ej
    · have : j = N.n := by omega
      subst this
      rw [if_pos ei, if_neg ej, upd_old _ _ ei, upd_new, G.symDist]; exact hr i ei
    · have : i = N.n := by omega
      subst this
      rw [if_neg ei, if_pos ej, upd_old _ _ ej, upd_new]; exact hr j ej
    · have h1 : i = N.n := by omega
      have h2 : j = N.n := by omega
      subst h1; subst h2
      rw [if_neg ei, if_neg ei, upd_new, (G.zero _ _).mpr rfl]; rfl
  · intro l hl
    obtain ⟨a, b, c, f⟩ := R.ls l hl
    refine ⟨Nat.lt_succ_of_lt a, Nat.lt_succ_of_lt b, Nat.lt_succ_of_lt c, ?_⟩
    show G.Full (upd pt N.n z N.ls[l]!.1) (upd pt N.n z N.ls[l]!.2.1) (upd pt N.n z N.ls[l]!.2.2)
    rw [upd_old _ _ a, upd_old _ _ b, upd_old _ _ c]; exact f

theorem bit31 {x y : V} : (31 : Nat).testBit (G.d x y / 2) = true := by
  have := G.diameter x y
  have : G.d x y / 2 < 5 := by omega
  revert this; generalize G.d x y / 2 = e; revert e; decide

/-- A power of two allows only its own exponent. -/
theorem forced {m e : Nat} (h : (2^m).testBit e = true) : e = m := by
  rw [Nat.testBit_two_pow] at h; exact (of_decide_eq_true h).symm

theorem mid_sound {pt : Nat → V} {N : Net} (R : Real G pt N) (a b : Nat) :
    ∃ pt', Real G pt' (mid N a b).1 := by
  have key (d : Nat) (hd : d = 2 ∨ d = 3) (ha : a < N.n) (hb : b < N.n) (e : N.at a b = 2^d) :
      Real G (upd pt N.n (pt a)) N ∧ ∃ pt', Real G pt'
        (addLabel N fun x => if x = a then 2 else if x = b then 2^(d-1) else 31) := by
    refine ⟨?_, ?_⟩
    · refine ⟨R.size, fun i hi => by rw [upd_old _ _ hi]; exact R.pts i hi, fun i j hi hj => by
        rw [upd_old _ _ hi, upd_old _ _ hj]; exact R.dist i j hi hj, fun l hl => ?_⟩
      obtain ⟨x, y, z, f⟩ := R.ls l hl
      exact ⟨x, y, z, by rw [upd_old _ _ x, upd_old _ _ y, upd_old _ _ z]; exact f⟩
    have bit := R.dist a b ha hb
    rw [e] at bit
    have half := forced bit
    have ev := (G.parity (pt a) (pt b)).mpr (by rw [R.pts a ha, R.pts b hb])
    obtain ⟨p, rt⟩ := G.route (pt a) (pt b)
    have l2 := rt.level 2 (by omega)
    have sg := segment rt (i := 0) (j := 2) (by omega) (by omega)
    rw [rt.start, G.symDist] at sg
    have pz : G.point (p 2) = true := by
      have := (G.parity (p 2) (pt a)).mp (by omega); rw [this, R.pts a ha]
    refine ⟨_, addLabel_sound R _ pz fun j hj => ?_⟩
    by_cases h1 : j = a
    · subst h1; rw [if_pos rfl, sg]; rfl
    rw [if_neg h1]
    by_cases h2 : j = b
    · subst h2
      rw [if_pos rfl, Nat.testBit_two_pow]; apply decide_eq_true; omega
    · rw [if_neg h2]; exact bit31
  unfold mid
  split
  · next h =>
    obtain ⟨ha, hb, _⟩ := h
    simp only
    split
    · next e =>
      split
      · exact ⟨pt, R⟩
      · exact (key 2 (by omega) ha hb e).2
    · split
      · next e =>
        split
        · exact ⟨pt, R⟩
        · exact (key 3 (by omega) ha hb e).2
      · exact ⟨pt, R⟩
  · exact ⟨pt, R⟩

theorem edge_sound {pt : Nat → V} {N : Net} (R : Real G pt N) (a b : Nat) :
    ∃ pt', Real G pt' (edge N a b) := by
  unfold edge
  split
  · next h =>
    obtain ⟨ha, hb, e⟩ := h
    split
    · exact ⟨pt, R⟩
    have bit := R.dist a b ha hb
    rw [e] at bit
    have half := forced (m := 1) bit
    have ev := (G.parity (pt a) (pt b)).mpr (by rw [R.pts a ha, R.pts b hb])
    obtain ⟨z, L, l, pr⟩ := joinLine (R.pts a ha) (show G.d (pt a) (pt b) = 2 by omega)
    have nd := pr.nodup_iff.mp (G.distinct L)
    simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
    obtain ⟨⟨_, n2⟩, n3, _⟩ := nd
    have mz := pr.mem_iff.mpr (show z ∈ _ by simp)
    have za := twoOnLine l mz (pr.mem_iff.mpr (by simp)) (Ne.symm n2)
    have zb := twoOnLine l mz (pr.mem_iff.mpr (show pt b ∈ _ by simp)) (Ne.symm n3)
    have R' := addLabel_sound R (fun x => if x = a ∨ x = b then 2 else 31) (pointsOf l mz) (by
      intro j hj
      dsimp only
      by_cases h : j = a ∨ j = b
      · rw [if_pos h]
        rcases h with rfl | rfl
        · rw [za]; rfl
        · rw [zb]; rfl
      · rw [if_neg h]; exact bit31)
    refine ⟨upd pt N.n z, R'.size, R'.pts, R'.dist, ?_⟩
    intro k hk
    change k < (N.ls.push (a, b, N.n)).size at hk
    show (N.ls.push (a, b, N.n))[k]!.1 < N.n+1 ∧ (N.ls.push (a, b, N.n))[k]!.2.1 < N.n+1 ∧
      (N.ls.push (a, b, N.n))[k]!.2.2 < N.n+1 ∧ G.Full (upd pt N.n z (N.ls.push (a, b, N.n))[k]!.1)
        (upd pt N.n z (N.ls.push (a, b, N.n))[k]!.2.1) (upd pt N.n z (N.ls.push (a, b, N.n))[k]!.2.2)
    rw [Array.size_push] at hk
    by_cases e : k = N.ls.size
    · have : (N.ls.push (a, b, N.n))[k]! = (a, b, N.n) := by
        rw [getElem!_pos _ k (by simp; omega)]; simp [e]
      rw [this]
      refine ⟨by simp only; omega, by simp only; omega, by simp only; omega, ?_⟩
      simp only
      rw [upd_old _ _ ha, upd_old _ _ hb, upd_new]; exact ⟨L, l, pr⟩
    · have : (N.ls.push (a, b, N.n))[k]! = N.ls[k]! := by
        rw [getElem!_pos _ k (by simp; omega), getElem!_pos _ k (by omega), Array.getElem_push_lt]
      rw [this]; exact R'.ls k (show k < N.ls.size by omega)
  · exact ⟨pt, R⟩

theorem path_sound {pt : Nat → V} {N : Net} (R : Real G pt N) (a b : Nat) :
    ∃ pt', Real G pt' (path N a b) := by
  unfold path
  simp only
  obtain ⟨p1, R1⟩ := mid_sound R a b
  obtain ⟨p2, R2⟩ := edge_sound R1 a (mid N a b).2
  split
  · obtain ⟨p3, R3⟩ := mid_sound R2 (mid N a b).2 b
    obtain ⟨p4, R4⟩ := edge_sound R3 (mid N a b).2 (mid (edge (mid N a b).1 a (mid N a b).2) (mid N a b).2 b).2
    exact edge_sound R4 _ b
  · exact edge_sound R2 _ b

theorem refute_sound : ∀ (bs : List (List (Nat × Nat))) (pt : Nat → V) (N : Net), Real G pt N →
    refute (joined ()) (cells ()) N bs = false
  | [], pt, N, R => by
    obtain ⟨N', e, _⟩ := close_sound R
    unfold refute; rw [e]
  | b :: rest, pt, N, R => by
    obtain ⟨N', e, R'⟩ := close_sound R
    have step : ∀ (l : List (Nat × Nat)) (pt : Nat → V) (N : Net), Real G pt N →
        ∃ pt', Real G pt' (l.foldl (fun N q => path N q.1 q.2) N) := by
      intro l
      induction l with
      | nil => intro pt N R; exact ⟨pt, R⟩
      | cons q l ih =>
        intro pt N R
        obtain ⟨p1, R1⟩ := path_sound R q.1 q.2
        exact ih p1 _ R1
    obtain ⟨pt', R''⟩ := step b pt N' R'
    unfold refute; rw [e]
    exact refute_sound rest pt' _ R''

end GO24.Net
#print axioms GO24.Net.refute_sound
