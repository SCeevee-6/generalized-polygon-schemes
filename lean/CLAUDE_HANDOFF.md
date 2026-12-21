# Claude verification handoff

This directory is the complete GO24-Lean4-v4 source snapshot. The original README and build.log are retained unchanged. It formalizes parts of the argument in ../thin/apartment_compatibility.md and ../thin/apartment_direct.md, based on repository commit fa0ac979ab5a8bbd95acc666d90d40b1d0a8a718. It does **not** yet establish unrestricted uniqueness.

## First: independently verify the baseline

From the repository root:
```sh
cd lean
lake clean
lake build
grep -nE '\b(sorry|admit|axiom)\b' GO24.lean GO24/*.lean
```
Use the pinned Lean 4.19.0 toolchain; no mathlib is required for this snapshot. Inspect all explicit assumptions (especially Geometry and LocalCertificate), not only the absence of sorry. Confirm the printed axiom dependencies and distinguish a successful build of a conditional theorem from a proof of its hypotheses. The supplied build.log is historical output, not proof input.

## Remaining verification work (in dependency order)

1. Read GO24.lean and GO24/Counting.lean, then the relevant geometry and marking modules. Audit the local scoring assumptions and the reindexing/cancellation argument against the two apartment samplings.
2. Connect the finite certificates from ../thin/apartment_direct.cpp, ../thin/apartment_weights.txt and the Python reference to Lean. Prove enumeration completeness, all pruning soundness, weight alignment and the point/line score bounds (3,288 and 3,720). Do not assume LocalCertificate or accept an external program's result as a Lean theorem.
3. Complete the nine-tip construction, balanced directions, and the centered-transversal search with verified coverage of all 19,683 labeled assignments or a proved symmetry reduction. Cross-check ../thin/grid_direct.cpp and ../thin/grid_path_closure.py; do not reuse bit indices without a checked translation.
4. Prove propagation and construction of a full thin suboctagon. Justify the Geometry interface from the bare incidence axioms for an arbitrary GO(2,4); audit for hidden model or symmetry assumptions.
5. **Formalize De Bruyn's recognition theorem last**, only once the universal existence of the thin suboctagon and all earlier dependencies are established. Do not introduce it as an unproved axiom to claim a completed proof.

Report exactly which declarations are proved, conditional, or missing. Commit incremental checked changes to go24-uniqueness, preserving the rest of the repository. Rebuild from a clean state and audit the final uniqueness theorem's entire dependency chain before claiming success.
