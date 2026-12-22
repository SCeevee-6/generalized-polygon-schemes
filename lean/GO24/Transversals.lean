import GO24.Directions

/-! One centred transversal forces all six. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V} {g : Nat → V}

/-- Tip in row `i` of transversal `k`; `k < 3` are the even ones. -/
def tr (k i : Nat) : Nat := 3*i + (if k < 3 then (i+k)%3 else (k-i)%3)
def ev (a : Nat) : Nat := (a%3 + 3 - a/3) % 3
def od (a : Nat) : Nat := 3 + (a%3 + a/3) % 3

section
variable (N : Nine G g)
include N

/-- The centre of two tips is unique. -/
theorem centreUnique {b c : Nat} (hb : b < 9) (hc : c < 9) (n : b ≠ c) {m m' : V}
    (h1 : G.d m (g (18+b)) = 3) (h2 : G.d m (g (18+c)) = 3)
    (h1' : G.d m' (g (18+b)) = 3) (h2' : G.d m' (g (18+c)) = 3) : m = m' := by
  have d := tipDist N b c hb hc n
  obtain ⟨r, hr⟩ := G.route (g (18+b)) (g (18+c))
  have e1 := reuse hr (by omega) (z := m) (by rw [G.symDist (g (18+b)) m]; omega)
  have e2 := reuse hr (by omega) (z := m') (by rw [G.symDist (g (18+b)) m']; omega)
  rw [G.symDist, h1] at e1
  rw [G.symDist, h1'] at e2
  rw [← e1, e2]

/-- At a tip `a` of a centred transversal `a,b,c`, one further line `E` leads to its
centre through `u` and to the centre of the other transversal `a,d,e` through `v`. -/
theorem crossTip {a b c d e : Nat} (ha : a < 9) (hb : b < 9) (hc : c < 9) (hd : d < 9) (he : e < 9)
    (ab : off a b) (ac : off a c) (ad : off a d) (ae : off a e) (de : d ≠ e)
    (rest : (restTips a b).Perm [c, d, e]) {M : V}
    (Ma : G.d M (g (18+a)) = 3) (Mb : G.d M (g (18+b)) = 3) (Mc : G.d M (g (18+c)) = 3) :
    ∃ E u v M', G.point E = false ∧ (G.near E).Perm [g (18+a), u, v] ∧ E ≠ g (33+a) ∧
      u ∈ G.near M ∧ v ∈ G.near M' ∧ G.d u (g (18+a)) = 2 ∧ G.d v (g (18+a)) = 2 ∧
      G.d M' (g (18+a)) = 3 ∧ G.d M' (g (18+d)) = 3 ∧ G.d M' (g (18+e)) = 3 := by
  have pa := tipPoint N a ha
  have ne' {z : Nat} (o : off a z) : a ≠ z := fun h => o.1 (by rw [h])
  have sMa := G.symDist M (g (18+a))
  obtain ⟨E, eE, dE⟩ := G.down (g (18+a)) M (by omega)
  have lE : G.point E = false := by
    have := G.bipartite _ _ eE; rw [pa] at this; simpa using this.symm
  obtain ⟨u, eu, du⟩ := G.down E M (by omega)
  have aE := G.undirected _ _ eE
  have uM : u ∈ G.near M := G.undirected u M (nearOfDist1 (by omega))
  have nu : g (18+a) ≠ u := by intro h; rw [← h] at du; omega
  have pu := pointsOf lE eu
  have ua : G.d u (g (18+a)) = 2 := twoOnLine lE eu aE (Ne.symm nu)
  have u4 (z) (hz : z < 9) (o : off a z) (h : G.d M (g (18+z)) = 3) : G.d u (g (18+z)) = 4 := by
    have t1 := G.triangle u M (g (18+z))
    have t2 := G.triangle (g (18+a)) u (g (18+z))
    have := G.symDist (g (18+a)) u
    have := tipDist N a z ha hz (ne' o)
    omega
  have ub := u4 b hb ab Mb
  have uc := u4 c hc ac Mc
  obtain ⟨v, pr⟩ := thirdExists aE eu nu lE
  have ev' : v ∈ G.near E := pr.mem_iff.mpr (by simp)
  have pv := pointsOf lE ev'
  have nd := pr.nodup_iff.mp (G.distinct E)
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or] at nd
  have va : G.d v (g (18+a)) = 2 := twoOnLine lE ev' aE (Ne.symm nd.1.2)
  have joinNe : E ≠ g (33+a) := by
    intro h
    have fact : ∀ a, a < 9 → ∀ b, b < 9 → off a b → Ni.M (33+a) (18+b) = 7 := by decide +kernel
    have f := fact a ha b hb ab
    rw [← N.dist _ _ (by omega) (by omega), ← h] at f
    have := G.triangle E u (g (18+b))
    have := G.symDist E u
    have := G.firstDist eu
    omega
  have near8 (z) (hz : z ∈ nearTips a) : G.d u (g (18+z)) = 8 := by
    obtain ⟨hz, za, no⟩ := nearMem hz
    have fact : ∀ a, a < 9 → ∀ z, z < 9 → z ≠ a → ¬ off a z → Ni.M (33+a) (18+z) = 5 := by decide +kernel
    have f := fact a ha z hz za no
    rw [← N.dist _ _ (by omega) (by omega)] at f
    have dz := tipDist N a z ha hz (Ne.symm za)
    have jn : g (33+a) ∈ G.near (g (18+a)) := by
      have on : ∀ a, a < 9 → Ni.on (6+a) (18+a) = true := by decide
      have := G.undirected _ _ (N.inc (l := 6+a) (by omega) (on a ha))
      rwa [show 27 + (6+a) = 33+a by omega] at this
    have L7 : G.d E (g (18+z)) = 7 := by
      rcases G.step _ E (g (18+z)) eE with h | h
      · exact absurd (G.uniqueDown (t := g (18+z)) (by omega) eE jn (by omega) (by omega)) joinNe
      · omega
    rcases G.step E u (g (18+z)) eu with h | h
    · exact absurd (G.uniqueDown (t := g (18+z)) (by omega) eu aE (by omega) (by omega)) (Ne.symm nu)
    · omega
  have wt (z) (hz : z < 9) (n : a ≠ z) : (G.d u (g (18+z)) = 4 ∧ G.weight u (g (18+z)) = 4) ∨
      (G.d u (g (18+z)) = 6 ∧ G.weight u (g (18+z)) = -2) ∨
      (G.d u (g (18+z)) = 8 ∧ G.weight u (g (18+z)) = 1) := by
    have t := G.triangle (g (18+a)) u (g (18+z))
    have s := G.symDist (g (18+a)) u
    have d := tipDist N a z ha hz n
    have e := (G.parity u (g (18+z))).mpr (by rw [pu, tipPoint N z hz])
    have := G.diameter u (g (18+z))
    have : G.d u (g (18+z)) = 4 ∨ G.d u (g (18+z)) = 6 ∨ G.d u (g (18+z)) = 8 := by omega
    rcases this with h|h|h
    · exact Or.inl ⟨h, by unfold weight; rw [G.symDist, h]; rfl⟩
    · exact Or.inr (Or.inl ⟨h, by unfold weight; rw [G.symDist, h]; rfl⟩)
    · exact Or.inr (Or.inr ⟨h, by unfold weight; rw [G.symDist, h]; rfl⟩)
  have sum := nineZero N u pu
  obtain ⟨split, l4, _⟩ := totalTips (fun k => G.weight u (g (18+k))) ha hb ab
  rw [split, permTotal _ rest] at sum
  have w1 : G.weight u (g (18+a)) = -8 := by unfold weight; rw [G.symDist, ua]; rfl
  have w3 : total (fun k => G.weight u (g (18+k))) (nearTips a) = 4 := by
    rw [agree _ _ (fun _ => 1) (fun z hz => by unfold weight; rw [G.symDist, near8 z hz]; rfl), constant, l4]
    rfl
  simp only [total] at sum
  rw [w1, w3] at sum
  have wb := wt b hb (ne' ab)
  have wc := wt c hc (ne' ac)
  have wd := wt d hd (ne' ad)
  have we := wt e he (ne' ae)
  have ud : G.d u (g (18+d)) = 6 := by omega
  have ue : G.d u (g (18+e)) = 6 := by omega
  have full : G.Full (g (18+a)) u v := ⟨E, lE, pr⟩
  have vd : G.d v (g (18+d)) = 4 :=
    spareDistance full (tipPoint N d hd) (tipDist N a d ha hd (ne' ad)) ud (n := 2) (by decide)
  have ve : G.d v (g (18+e)) = 4 :=
    spareDistance full (tipPoint N e he) (tipDist N a e ha he (ne' ae)) ue (n := 2) (by decide)
  obtain ⟨M', eM, dM⟩ := G.down v (g (18+d)) (by omega)
  have Md : G.d M' (g (18+d)) = 3 := by omega
  have Me := middleStep vd ve (tipDist N d e hd he de) eM Md
  refine ⟨E, u, v, M', lE, pr, joinNe, uM, G.undirected _ _ eM, ua, va, ?_, Md, Me⟩
  have t := G.triangle (g (18+a)) M' (g (18+d))
  have s := G.symDist (g (18+a)) M'
  have := tipDist N a d ha hd (ne' ad)
  have := G.step v M' (g (18+a)) eM
  omega

def IsCentre (G : Geometry V) (g : Nat → V) (k : Nat) (M : V) : Prop :=
  ∀ i, i < 3 → G.d M (g (18 + tr k i)) = 3

omit N in
/-- Finite facts on tips and transversals: for `a` in row `i`, the transversals `ev a`, `od a`
pass through `a`; the other rows are `i1, i2`. -/
theorem trFact : ∀ a, a < 9 → ev a < 3 ∧ 3 ≤ od a ∧ od a < 6 ∧ tr (ev a) (a/3) = a ∧ tr (od a) (a/3) = a := by
  decide

omit N in
theorem trRest : ((List.range 9).all fun a => [(ev a, od a), (od a, ev a)].all fun (k, k') =>
    let i1 := (a/3+1)%3
    let i2 := (a/3+2)%3
    decide (tr k i1 < 9 ∧ tr k i2 < 9 ∧ tr k' i1 < 9 ∧ tr k' i2 < 9 ∧ off a (tr k i1) ∧ off a (tr k i2) ∧
      off a (tr k' i1) ∧ off a (tr k' i2) ∧ tr k' i1 ≠ tr k' i2) &&
    (restTips a (tr k i1)).isPerm [tr k i2, tr k' i1, tr k' i2]) = true := by decide +kernel

omit N in
theorem rows (i j : Nat) (hi : i < 3) (hj : j < 3) : j = i ∨ j = (i+1)%3 ∨ j = (i+2)%3 := by omega

theorem crossAt {a k k' : Nat} (ha : a < 9) (hk : (k = ev a ∧ k' = od a) ∨ (k = od a ∧ k' = ev a)) {M : V}
    (hM : IsCentre G g k M) :
    ∃ E u v M', G.point E = false ∧ (G.near E).Perm [g (18+a), u, v] ∧ E ≠ g (33+a) ∧
      u ∈ G.near M ∧ v ∈ G.near M' ∧ G.d u (g (18+a)) = 2 ∧ G.d v (g (18+a)) = 2 ∧ IsCentre G g k' M' := by
  have f := trRest
  simp only [List.all_eq_true, List.mem_range] at f
  have f := f a ha (k, k') (by rcases hk with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> simp)
  simp only [Bool.and_eq_true, decide_eq_true_eq] at f
  obtain ⟨⟨h1, h2, h3, h4, o1, o2, o3, o4, n⟩, pr⟩ := f
  obtain ⟨_, _, _, t1, t2⟩ := trFact a ha
  have tk : tr k (a/3) = a := by rcases hk with ⟨rfl, _⟩ | ⟨rfl, _⟩ <;> assumption
  have tk' : tr k' (a/3) = a := by rcases hk with ⟨_, rfl⟩ | ⟨_, rfl⟩ <;> assumption
  have m0 := hM (a/3) (by omega)
  rw [tk] at m0
  obtain ⟨E, u, v, M', a1, a2, a3, a4, a5, a6, a7, b1, b2, b3⟩ :=
    crossTip N ha h1 h2 h3 h4 o1 o2 o3 o4 n (List.isPerm_iff.mp pr) m0
      (hM _ (by omega)) (hM _ (by omega))
  refine ⟨E, u, v, M', a1, a2, a3, a4, a5, a6, a7, fun j hj => ?_⟩
  rcases rows (a/3) j (by omega) hj with h | h | h
  · rw [h, tk']; exact b1
  · rw [h]; exact b2
  · rw [h]; exact b3

/-- All six transversals are centred. -/
theorem allCentred (cen : Centred G g) : ∃ C : Nat → V, ∀ k, k < 6 → IsCentre G g k (C k) := by
  have start : ∃ k, k < 6 ∧ ∃ M, IsCentre G g k M := by
    obtain ⟨a, b, c, ha, hb, hc, ab, ac, bc, M, Ma, Mb, Mc⟩ := cen
    have fact : ((List.range 9).all fun a => (List.range 9).all fun b => (List.range 9).all fun c =>
        !decide (off a b ∧ off a c ∧ off b c) || (List.range 6).any fun k => (List.range 3).all fun i =>
          tr k i == a || tr k i == b || tr k i == c) = true := by decide +kernel
    simp only [List.all_eq_true, List.mem_range, Bool.or_eq_true, Bool.not_eq_true',
      decide_eq_false_iff_not, List.any_eq_true, beq_iff_eq] at fact
    rcases fact a ha b hb c hc with h | ⟨k, hk, h⟩
    · exact absurd ⟨ab, ac, bc⟩ h
    · refine ⟨k, hk, M, fun i hi => ?_⟩
      rcases h i hi with (e|e)|e <;> rw [e] <;> assumption
  have shared : ∀ k, k < 3 → ∀ k', k' < 3 → ∃ a, a < 9 ∧ ev a = k ∧ od a = 3+k' := by decide
  have toOdd (k) (hk : k < 3) (h : ∃ M, IsCentre G g k M) (k') (hk' : k' < 3) : ∃ M, IsCentre G g (3+k') M := by
    obtain ⟨M, hM⟩ := h
    obtain ⟨a, ha, e1, e2⟩ := shared k hk k' hk'
    obtain ⟨_, _, _, M', _, _, _, _, _, _, _, r⟩ := crossAt N ha (Or.inl ⟨e1.symm, e2.symm⟩) hM
    exact ⟨M', r⟩
  have toEven (k) (hk : k < 3) (h : ∃ M, IsCentre G g (3+k) M) (k') (hk' : k' < 3) : ∃ M, IsCentre G g k' M := by
    obtain ⟨M, hM⟩ := h
    obtain ⟨a, ha, e1, e2⟩ := shared k' hk' k hk
    obtain ⟨_, _, _, M', _, _, _, _, _, _, _, r⟩ := crossAt N ha (Or.inr ⟨e2.symm, e1.symm⟩) hM
    exact ⟨M', r⟩
  have even0 : ∃ M, IsCentre G g 0 M := by
    obtain ⟨k, hk, h⟩ := start
    by_cases l : k < 3
    · exact toEven 0 (by omega) (toOdd k l h 0 (by omega)) 0 (by omega)
    · exact toEven (k-3) (by omega) (by rw [show 3+(k-3) = k by omega]; exact h) 0 (by omega)
  have all (k : Nat) : ∃ M, k < 6 → IsCentre G g k M := by
    by_cases hk : k < 6
    · have o0 := toOdd 0 (by omega) even0
      have : ∃ M, IsCentre G g k M := by
        by_cases l : k < 3
        · exact toEven 0 (by omega) (o0 0 (by omega)) k l
        · have := o0 (k-3) (by omega); rwa [show 3+(k-3) = k by omega] at this
      obtain ⟨M, h⟩ := this; exact ⟨M, fun _ => h⟩
    · exact ⟨g 0, fun h => absurd h hk⟩
  exact Classical.axiomOfChoice all
end
end GO24.Geometry
#print axioms GO24.Geometry.allCentred
