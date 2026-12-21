import GO24.Net

/-! Compiler-assisted exclusion of the 19,683 direction words. This lemma trusts
the Lean compiler (`Lean.ofReduceBool`), as in `Final.Eval`. -/
namespace GO24.Net

theorem allExcluded_true : allExcluded () = true := by native_decide

end GO24.Net
#print axioms GO24.Net.allExcluded_true
