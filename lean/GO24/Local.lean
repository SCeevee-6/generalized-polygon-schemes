import GO24.Align
import GO24.Eval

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

end GO24.Geometry
#print axioms GO24.Geometry.localCertificate
#print axioms GO24.Geometry.seventhPoint
