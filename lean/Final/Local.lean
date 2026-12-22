import GO24.Align
import GO24.Directions
import GO24.SeedSound
import GO24.Thin
import Final.Eval
import Final.GridEval

/-! Unconditional consequences of the local certificate. The statements here
inherit the compiler trust of `GO24.Eval`. -/
namespace GO24.Geometry
variable {V : Type} (G : Geometry V)

theorem localCertificate_true : G.LocalCertificate :=
  localCertificate Check.pointOK_true Check.lineOK_true

/-- Every GO(2,4) has a based seed with a seventh point and a centred line. -/
theorem seventhPoint : ∃ (s : G.Seed) (A B w M : V), Based s A B ∧ Seventh s w ∧
    G.point M = false ∧ ∀ i, G.d M (s.arm i).t = 3 :=
  G.centerOfCertificate G.localCertificate_true

/-- Every GO(2,4) has a nine-tip grid; it has a centred transversal or the
81-point direction configuration. -/
theorem gridExists_true : ∃ g, Nine G g ∧ (Centred G g ∨ ∃ F H T, Dirs G g F H T) :=
  gridOfCertificate G G.localCertificate_true

/-- Every GO(2,4) has a nine-tip grid with a centred transversal. -/
theorem centredGrid_true : ∃ g, Nine G g ∧ Centred G g :=
  Net.centredGrid G G.localCertificate_true Net.allExcluded_true

/-- Every GO(2,4) contains a full thin suboctagon of order (2,1). -/
theorem thinSuboctagon_true : ∃ S, Thin.ThinSub G S := by
  obtain ⟨_, N, c⟩ := G.centredGrid_true
  exact Thin.thinOf N c

end GO24.Geometry
#print axioms GO24.Geometry.localCertificate
#print axioms GO24.Geometry.seventhPoint
#print axioms GO24.Geometry.gridExists_true
#print axioms GO24.Geometry.centredGrid_true
#print axioms GO24.Geometry.thinSuboctagon_true
