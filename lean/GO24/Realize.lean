import GO24.Words

/-! A diagram realization theorem for any checker diagram. Given the core
distances and the incidences of the spare points, the table facts (checked by
the kernel for each concrete diagram) force every distance. -/
namespace GO24.Geometry
variable {V : Type} {G : Geometry V}

section generic
variable (n nl : Nat) (M : Nat → Nat → Nat) (ln : Nat → Check.Tri) (spare : Nat → Bool)
  (lineOf : Nat → Nat) (f : Nat → V)

structure Tables : Prop where
  spareLine : ∀ c, c < n → spare c = true → lineOf c < nl ∧ (ln (lineOf c)).2.2 = c ∧
    spare (ln (lineOf c)).1 = false ∧ spare (ln (lineOf c)).2.1 = false
  spareLt : ∀ i, i < n + nl → spare i = true → i < n
  lines : ∀ j, j < nl → (ln j).1 < n ∧ (ln j).2.1 < n ∧ (ln j).2.2 < n
  thirdRule : ∀ c, c < n → spare c = true → ∀ y, y < n → y ≠ c →
    third (M (ln (lineOf c)).1 y / 2) (M (ln (lineOf c)).2.1 y / 2) = some (M c y / 2) ∧
    M c y % 2 = 0
  lineRule : ∀ j, j < nl → ∀ c, c < n → spare c = true →
    M (n + j) c = 1 + Check.min3 (M (ln j).1 c) (M (ln j).2.1 c) (M (ln j).2.2 c)
  sym : ∀ i, i < n + nl → ∀ j, j < n + nl → M i j = M j i
  diag : ∀ i, i < n + nl → M i i = 0
  lineDistinct : ∀ j, j < nl → ∀ j', j' < nl → M (n + j) (n + j') = 0 → j = j'

structure Embeds (G : Geometry V) : Prop where
  pts : ∀ i, i < n → G.point (f i) = true
  lns : ∀ j, j < nl → G.point (f (n + j)) = false
  perm : ∀ j, j < nl → (G.near (f (n + j))).Perm [f (ln j).1, f (ln j).2.1, f (ln j).2.2]
  core : ∀ i j, i < n + nl → j < n + nl → spare i = false → spare j = false →
    G.d (f i) (f j) = M i j

variable {n nl M ln spare lineOf f}

theorem realizeAll (T : Tables n nl M ln spare lineOf) (E : Embeds n nl M ln spare f G) :
    ∀ i j, i < n + nl → j < n + nl → G.d (f i) (f j) = M i j := by
  have spareCore : ∀ c y, c < n → spare c = true → y < n → spare y = false →
      G.d (f c) (f y) = M c y := by
    intro c y hc sc hy sy
    obtain ⟨lt, cc, _, _⟩ := T.spareLine c hc sc
    have ord := E.perm _ lt
    rw [cc] at ord
    have tr := G.triple (E.lns _ lt) ord (E.pts y hy)
    obtain ⟨ha, hb, _⟩ := T.lines _ lt
    obtain ⟨_, _, sa, sb⟩ := T.spareLine c hc sc
    rw [E.core _ _ (by omega) (by omega) sa sy, E.core _ _ (by omega) (by omega) sb sy] at tr
    have ne : y ≠ c := by intro e; subst e; simp_all
    obtain ⟨fr, _⟩ := T.thirdRule c hc sc y hy ne
    rw [fr] at tr
    have ev := (G.parity (f c) (f y)).mpr (by rw [E.pts c hc, E.pts y hy])
    have := Option.some.inj tr
    have ev2 := (T.thirdRule c hc sc y hy ne).2
    omega
  have spareSpare : ∀ c y, c < n → spare c = true → y < n → spare y = true →
      G.d (f c) (f y) = M c y := by
    intro c y hc sc hy sy
    by_cases ne : y = c
    · subst ne; rw [(G.zero _ _).mpr rfl, T.diag y (by omega)]
    obtain ⟨lt, cc, sa, sb⟩ := T.spareLine c hc sc
    have ord := E.perm _ lt
    rw [cc] at ord
    have tr := G.triple (E.lns _ lt) ord (E.pts y hy)
    obtain ⟨ha, hb, _⟩ := T.lines _ lt
    rw [G.symDist (f _) (f y), spareCore y _ hy sy ha sa,
      G.symDist (f (ln (lineOf c)).2.1) (f y), spareCore y _ hy sy hb sb,
      T.sym y (by omega) _ (by omega), T.sym y (by omega) (ln (lineOf c)).2.1 (by omega)] at tr
    obtain ⟨fr, ev2⟩ := T.thirdRule c hc sc y hy ne
    rw [fr] at tr
    have ev := (G.parity (f c) (f y)).mpr (by rw [E.pts c hc, E.pts y hy])
    have := Option.some.inj tr
    omega
  have points : ∀ i j, i < n → j < n → G.d (f i) (f j) = M i j := by
    intro i j hi hj
    cases si : spare i <;> cases sj : spare j
    · exact E.core i j (by omega) (by omega) si sj
    · rw [G.symDist, spareCore j i hj sj hi si, T.sym j (by omega) i (by omega)]
    · exact spareCore i j hi si hj sj
    · exact spareSpare i j hi si hj sj
  have spareLine : ∀ c j', c < n → spare c = true → j' < nl →
      G.d (f (n + j')) (f c) = M (n + j') c := by
    intro c j' hc sc hj'
    have ne : f (n + j') ≠ f c := by
      intro e; have := E.lns j' hj'; rw [e, E.pts c hc] at this; simp at this
    obtain ⟨ha, hb, hcc⟩ := T.lines j' hj'
    rw [lineMin (E.perm j' hj') ne, points _ _ ha hc, points _ _ hb hc,
      points _ _ hcc hc, T.lineRule j' hj' c hc sc]
  intro i j hi hj
  have notSpare : ∀ k, k < n + nl → ¬ k < n → spare k = false := by
    intro k hk nk
    cases h : spare k
    · rfl
    · have := T.spareLt k hk h; omega
  by_cases pi : i < n <;> by_cases pj : j < n
  · exact points i j pi pj
  · have sj := notSpare j hj pj
    cases si : spare i
    · exact E.core i j hi hj si sj
    · obtain ⟨j', rfl⟩ : ∃ j', j = n + j' := ⟨j - n, by omega⟩
      rw [G.symDist, spareLine i j' pi si (by omega), T.sym _ (by omega) i hi]
  · have si := notSpare i hi pi
    cases sj : spare j
    · exact E.core i j hi hj si sj
    · obtain ⟨i', rfl⟩ : ∃ i', i = n + i' := ⟨i - n, by omega⟩
      exact spareLine j i' pj sj (by omega)
  · exact E.core i j hi hj (notSpare i hi pi) (notSpare j hj pj)

/-- The checker's `possible` accepts every real word on a realized diagram. -/
theorem realPossible (D : Check.Diagram) (hn : D.n = n) (hs : D.lines.size = nl)
    (hM : ∀ i j, M i j = D.d[i]![j]!) (hl : ∀ j, ln j = D.lines[j]!)
    (T : Tables n nl M ln spare lineOf) (E : Embeds n nl M ln spare f G)
    (z : V) (pz : G.point z = true) :
    Check.possible D (Check.realWord G f z n) = true := by
  have R := realizeAll T E
  unfold Check.possible
  apply Check.possibleH_complete G D f z
  · intro i j hi hj
    rw [hn, hs] at hi hj
    rw [← hM]; exact R i j hi hj
  · intro i hi
    rw [hn, hs] at hi
    apply Check.heights_real G D.lines n f z pz E.pts
    · intro j hj
      rw [hs] at hj
      rw [← hl]
      obtain ⟨ha, hb, hc⟩ := T.lines j hj
      exact ⟨E.lns j hj, ha, hb, hc, E.perm j hj⟩
    · rw [hs]; exact hi
  · intro i j hi hj ol
    rw [hn] at hi ⊢
    rw [hs] at hj
    rw [← hl] at ol
    have m : f i ∈ [f (ln j).1, f (ln j).2.1, f (ln j).2.2] := by
      unfold Check.onLine at ol
      simp only [Bool.or_eq_true, beq_iff_eq] at ol
      rcases ol with (e|e)|e <;> simp [e]
    exact G.undirected _ _ ((E.perm j hj).mem_iff.mpr m)
  · intro j j' hj hj' e
    rw [hn] at e
    rw [hs] at hj hj'
    have d := R (n + j) (n + j') (by omega) (by omega)
    rw [e, (G.zero _ _).mpr rfl] at d
    exact T.lineDistinct j hj j' hj' d.symm

end generic
end GO24.Geometry
#print axioms GO24.Geometry.realPossible
