# Independent verification of milestone 4

Snapshot: commit 603395b on go24-uniqueness. Toolchain: Lean 4.19.0
(official release tarball, linked through elan), no mathlib.

## Baseline build

`lake clean && lake build` completes with no errors (13 jobs, about 20 s).
Every printed axiom set is contained in `propext`, `Classical.choice` and
`Quot.sound`. A search of `GO24.lean` and `GO24/*.lean` for `sorry`, `admit`,
`axiom`, `opaque`, `unsafe`, `implemented_by`, `extern` and `native_decide`
finds nothing. No declaration depends on compiled code or an external program.

## The Geometry interface

`Geometry` asks for a bipartite graph whose point vertices have degree 5 and
line vertices degree 3, a function `d` with `d x t = 0 ↔ x = t`, the edge law
`step` and the descent law `down`, diameter at most 8, an opposite pair, and
girth at least 16 through two internally disjoint simple arms.

`step` and `d t t = 0` give `d ≤` graph distance, and `down` gives a
descending path of length `d`, so `d` is exactly graph distance. With
diameter 8 and girth 16 this is precisely the incidence graph of a
generalized octagon of order (2,4). No field refers to Ree–Tits, a group or
a coordinate model. Finiteness is derived (`Layers`), not assumed.

## Status of the dependency chain

| Step | Declaration | Status |
| --- | --- | --- |
| Opposite lines give a seed of three arms with middle tips at mutual distance 6 | `Geometry.construct` | Proved |
| Counting: point and line score sums, reindexing by the marking bijection, cancellation, anchor mass | `pointSum`, `lineSum`, `cancel`, `blocks`, `impossibleBounds` | Proved |
| Local score bounds 3,288 and 3,720 imply a seventh point | `force`, `seventhOfCertificate` | Proved, conditional on `LocalCertificate` |
| A seventh point gives a line at distance 3 from the three middle tips | `centered`, `centerOfCertificate` | Proved (center step proved; overall result conditional on `LocalCertificate`) |
| `LocalCertificate` (enumeration completeness, pruning soundness, weights, the two score bounds) | none | **Missing** |
| Nine-tip grid, balanced directions, exclusion of all 19,683 labelled assignments | `Grid` gives sound pruning predicates only | **Missing** |
| Centered transversals propagate to a full thin suboctagon of order (2,1) | none | **Missing** |
| De Bruyn's recognition theorem | none | **Missing** (no axiom introduced) |

The strongest statement checked by Lean is therefore: every GO(2,4)
satisfying `LocalCertificate` has a based seed with a seventh point and a
centered line. Unrestricted uniqueness is **not** established.

## Independent replays outside Lean

These do not count as Lean evidence. They test whether the open hypotheses
are plausible.

* `python3 thin/apartment_compatibility.py --audit` reaches its
  contradiction (bound 854,398,350 against 50,000,000,000).
* `thin/apartment_direct.cpp` with `thin/apartment_weights.txt` gives the
  largest line score 3,720 and the bound 20,498,400 against 3,000,000,000.
* `python3 thin/grid_path_closure.py` and `thin/grid_direct.cpp` exclude all
  19,683 labelled words.
* The Ree–Tits controls in `thin/apartment_compatibility.log` agree with every
  point-side row, so the known octagon does not refute the local bounds.

## Assessment of the next obligation

`LocalCertificate` quantifies over an arbitrary geometry. Proving it needs
(a) a Lean proof that every observer configuration at an opposite pair
yields a word in the enumerated list (completeness from the `Metric`
triangle and four-vertex tests), and (b) the bound on each of roughly 44,000
point profiles and 750 line profiles. Part (b) is beyond kernel `decide` at
this size without a reflective checker; using `native_decide` would add the
compiler to the trusted base and must be stated explicitly if chosen.
