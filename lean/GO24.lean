import GO24.Construction
import GO24.CheckSound
import GO24.Apartment
import GO24.Words
import GO24.Realize
import GO24.Theta
import GO24.Bits
import GO24.SurviveG
import GO24.PointSys
import GO24.LineSys

namespace GO24.Geometry
variable {V : Type} (G : Geometry V)

/-- Remaining local apartment certificate, with no global counting hypotheses.
For line diagrams one may use absence of a seventh point for this pair only. -/
def LocalCertificate : Prop :=
  ∃ F : Weight, ∀ M : List (G.Mark true), M.Nodup → (∀ m, m ∈ M) →
    (∀ d : V × V, G.point d.1 = true → G.d d.1 d.2 = 8 →
      ∃ ts : List (Term G), ∀ H, G.point H = false →
        ps M F (fun _ => ts) d H ≤ 3288) ∧
    (∀ d : V × V, G.point d.1 = false → G.d d.1 d.2 = 8 →
      (∀ s : G.Seed, Based s d.1 d.2 → ∀ w, ¬ Seventh s w) →
      ∃ ts : List (Term G), ∀ H, G.point H = false →
        ls M F (fun _ => ts) d H ≤ 3720)

theorem localPair {U : List V} {d : V × V} {b : Bool}
    (h : d ∈ G.oppositePairs U b) : G.point d.1 = b ∧ G.d d.1 d.2 = 8 := by
  obtain ⟨x,hx,e⟩ := List.mem_flatMap.mp h
  obtain ⟨y,hy,rfl⟩ := List.mem_map.mp e
  exact ⟨beq_iff_eq.mp (List.mem_filter.mp hx).2,
    (G.symDist x y).trans (beq_iff_eq.mp (List.mem_filter.mp hy).2)⟩

theorem seventhOfCertificate (cert : G.LocalCertificate) :
    ∃ (s : G.Seed) (A B w : V), Based s A B ∧ Seventh s w := by
  classical
  apply G.force
  intro neg U _ _ M nd all
  obtain ⟨F,h⟩ := cert
  obtain ⟨p,l⟩ := h M nd all
  have point (d : V × V) : ∃ ts : List (Term G), d ∈ G.oppositePairs U true →
      ∀ H ∈ G.lines U, ps M F (fun _ => ts) d H ≤ 3288 := by
    by_cases e : d ∈ G.oppositePairs U true
    · obtain ⟨a,b⟩ := G.localPair e
      obtain ⟨t,ht⟩ := p d a b
      exact ⟨t,fun _ H hH => ht H (by simpa using (List.mem_filter.mp hH).2)⟩
    exact ⟨[],fun he => False.elim (e he)⟩
  have line (d : V × V) : ∃ ts : List (Term G), d ∈ G.oppositePairs U false →
      ∀ H ∈ G.lines U, ls M F (fun _ => ts) d H ≤ 3720 := by
    by_cases e : d ∈ G.oppositePairs U false
    · obtain ⟨a,b⟩ := G.localPair e
      obtain ⟨t,ht⟩ := l d a b (fun s hs w hw => neg ⟨s,_,_,w,hs,hw⟩)
      exact ⟨t,fun _ H hH => ht H (by simpa using (List.mem_filter.mp hH).2)⟩
    exact ⟨[],fun he => False.elim (e he)⟩
  obtain ⟨T,ht⟩ := Classical.axiomOfChoice point
  obtain ⟨S,hs⟩ := Classical.axiomOfChoice line
  exact ⟨F,T,S,fun d => ht d,fun d => hs d⟩

theorem centerOfCertificate (cert : G.LocalCertificate) :
    ∃ (s : G.Seed) (A B w M : V), Based s A B ∧ Seventh s w ∧
      G.point M = false ∧ ∀ i, G.d M (s.arm i).t = 3 := by
  obtain ⟨s,a,b,w,h,e⟩ := G.seventhOfCertificate cert
  obtain ⟨m,l,c⟩ := centered s e
  exact ⟨s,a,b,w,m,h,e,l,c⟩

#print axioms centerOfCertificate
end GO24.Geometry
