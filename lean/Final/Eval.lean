import GO24.Score

/-! Compiler-assisted evaluations.

`native_decide` compiles the closed Boolean, runs it, and accepts the answer
through the axiom `Lean.ofReduceBool`. These lemmas therefore trust the Lean
compiler and runtime, not only the kernel. Every use of `native_decide` in
this project must stay in `Final/Eval.lean` and `Final/GridEval.lean`. -/
namespace GO24.Check

/-- Every surviving line-side triple scores at most 3720. -/
theorem lineOK_true : lineOK () = true := by native_decide

/-- Every surviving point-side triple scores at most 3288. -/
theorem pointOK_true : pointOK () = true := by native_decide

end GO24.Check
#print axioms GO24.Check.lineOK_true
#print axioms GO24.Check.pointOK_true
