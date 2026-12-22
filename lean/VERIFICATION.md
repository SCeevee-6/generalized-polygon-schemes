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
| Local score certificate | `localCertificate`, `localCertificate_true` | Proved; the two evaluations use `native_decide` |
| Seventh point and centre line | `seventhPoint` | Proved, compiler trust inherited |
| Nine-tip grid with a centred transversal | `centredGrid`, `centredGrid_true` | Proved; the 19,683-word exclusion uses `native_decide` |
| Full thin suboctagon of order (2,1) | `thinOf`, `thinSuboctagon_true` | Proved, compiler trust inherited |
| De Bruyn's recognition theorem | none | **Missing** (no axiom introduced) |

The strongest statement checked by Lean is therefore: every GO(2,4)
contains a full suboctagon of order (2,1). Unrestricted uniqueness is
**not** established. The sections below are in the order the work was done.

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

## Second implementation of the local certificate in Lean

`GO24/Check.lean` ports `thin/apartment_direct.cpp` to computable Lean, one
function per C++ function, in the same order. `GO24/CheckData.lean` embeds
`thin/apartment_weights.txt` verbatim as a string, which is parsed at run time.
Run `lake build check && ./.lake/build/bin/check`; the run takes about six
minutes on one core. Its output matches the C++ program in every count:

| | words | triples before pruning | supported words | surviving triples | largest score |
| --- | --- | --- | --- | --- | --- |
| point side | 44,205 | 2,352,200 | 42,155 | 2,110,720 | 3,288 |
| line side | 756 | 9,007 | 753 | 8,982 | 3,720 |

All C++ assertions hold (`valid := true` on both sides), and
2925·(3288+3720) = 20,498,400 < 3,000,000,000. The executable exits with
status 0 only if all of this holds.

This is a second implementation, not a proof. Lean compiles and runs the code
but does not reason about it. `GO24/CheckSound.lean` begins the bridge from
the checker to `Geometry`:

* `third_eq`: the checker's projection rule equals `Geometry.third`, so
  `Geometry.triple` and `completeProfile` apply to it.
* `treeTest`: the four-vertex test in `possible` is exactly `Geometry.Tree`,
  so `Geometry.four` shows that a real configuration passes it.

* `possibleH_complete`: if a map from diagram vertices to the geometry
  realizes the diagram's distances, incidences and distinct lines, then the
  true distances from any observer pass `possibleH` (descent, triangle and
  four-vertex tests). `possible` is now written as `possibleH` over list
  predicates. The rerun gives identical counts.
* `heights_real`: the checker's `heights` computed from a real word are the
  true distances to every diagram vertex, points by parity and lines by
  `projection`.
* `GO24/Apartment.lean`: ring vertices by position modulo 16 (`ringV`), all
  ring distances cyclic (`ringCyc`), distance from a line equals one plus the
  least distance from its points (`lineMin`), and every line through two
  given points has a third (`thirdExists`).

All checker loops now run over lists rather than `[a:b]` ranges, so the
kernel can evaluate the diagram constructions; `(mkDiagram 16 (fan 2) 0).ok`
reduces by `decide +kernel` in about 24 s. The full checker rerun after
this change again gives every count in the table above.

* `Ap.cycEq`: the checker's two-arm diagram `mkDiagram 16 (fan 2) 0` equals
  an explicit 24×24 literal, by `decide +kernel`. Ten further table facts
  about that literal are checked the same way (about 40 s in total).
* `apReal`: for any `Ring true`, the map `apV` sends the 24 diagram vertices
  to the ring's eight points and eight lines and to the spare point of each
  ring line, and every geometry distance equals the diagram entry. Ring
  distances come from `ringCyc`, spare points from `Geometry.triple`, and
  spare point to line from `lineMin`.
* `apPossible`: for any ring and any observer point `z`, the checker's
  `possible` test on the apartment diagram accepts the 16-digit word that
  `z` reads on `apV`. This is the pairwise compatibility test in the point
  enumeration, specialized to two real arms.

* `GO24/Words.lean`, completeness of the point-word enumeration:
  `wordComplete` shows that for opposite points `x`, `t`, five routes from
  `x` to `t` through distinct lines at `x`, and any observer point `z`, the
  37-letter word that `z` reads (`fullWord`) lies in `Check.pointWords`. It
  assembles three steps:
  - `armMem`: every real arm reading lies in `Check.armsL`, by
    `Geometry.triple` on the four lines of the arm.
  - `descCount`: if `0 < d(x,z) < 8`, exactly one of the five arms has its
    first point no farther from `z` than `x` is, and the same holds at `t`.
    The proof uses `uniqueDown` and a pigeonhole lemma, `cover5`.
  - `visit_mem`: `visit` produces every pairwise-compatible sequence that
    meets the descent counts. Pairwise compatibility of two real arms is
    `pairPossible`, which follows from `apPossible` on the ring through
    the two routes (`mkRing`, `pairWord`).
  `arms`, `visit` and `pointWords` are now list functions. The checker
  rerun after this change again gives every count in the table above.

* `GO24/Realize.lean`: one realization theorem for any checker diagram.
  `realizeAll` derives every distance from the core distances, the
  incidences of the spare points and finite table facts (`Tables`). Then
  `realPossible` shows that `possible` accepts every real word.
* `GO24/Theta.lean`, completeness of the line-word enumeration:
  `lineWordComplete` shows that for opposite lines `X`, `Y`, three routes
  from `X` to `Y` through the three points of `X`, and any observer point
  `z` whose six spare distances do not all equal 6, the 21-letter word `z`
  reads lies in `Check.lineWords`. The checker's three-arm diagram equals
  an explicit literal by `decide +kernel` (`Th.thetaEq`, about 80 s); this
  needs `--tstack=4000000`, now set in `lakefile.toml`. `lineWords` is now
  a list function, and the checker rerun again gives every count above.

* Item 2, triples and pruning. `triples` and `prune` are now list
  functions with `Nat` bitmasks (`GO24/Check.lean`). The exact-cover search
  pivots on the highest remaining bit and tests `0 ∈ sets` directly. The
  rerun of this version gives every count in the table above.
  - `GO24/Bits.lean`: mask bits (`foldMask`, `maskOf_bit`, `activeOf_bit`),
    completeness of the exact-cover search (`cover_complete`), membership
    under `dedup`, and every observer's masks reaching `choicesOf`.
  - `GO24/SurviveG.lean`: for any word system (`WordSys`: a vertex map, a
    word per observer point present in the word list, real heights), every
    line's observer triple in canonical index order is produced by
    `triplesL` (`foundRealW`, via `obsReal`). It is never pruned
    (`notBadW`): at each point the real masks of its five lines are disjoint
    and cover its active targets, so the exact-cover search succeeds.
    `survivesW` and `everyLineW` state the result.
  - `pointSurvives` (`GO24/PointSys.lean`) and `lineSurvives`
    (`GO24/LineSys.lean`) instantiate it for the five-arm point diagram and
    for the three-arm line diagram. The line side assumes that no point
    marks a seventh point.

* Item 3, score alignment.
  - `GO24/Score.lean` states the score as a pure function. `pointOK` and
    `lineOK` say that every surviving triple scores at most 3288 and 3720.
    The weight file is only a choice of numbers: the proof holds for any
    table, so its expansion over arm permutations needs no proof.
  - `GO24/Align.lean`: `pointBound` and `lineBound` show that the score of a
    line's real triple equals `ps` and `ls` from `Counting.lean`, with
    explicit correction terms (`termsExist`) and with marked apartments
    matched to ordered pairs of arms (`blockArms`).
  - `localCertificate`: `pointOK = true → lineOK = true →
    G.LocalCertificate`, for every geometry `G`.

These lemmas depend only on `propext`, `Classical.choice` and `Quot.sound`.
## `LocalCertificate` is proved, with compiler trust

`Final/Eval.lean` proves `lineOK () = true` and `pointOK () = true` by
`native_decide`. The only other file that uses it is
`Final/GridEval.lean` (item 5). `Final/Local.lean` then
gives, for every `Geometry`:

* `localCertificate_true : G.LocalCertificate`
* `seventhPoint`: there is a based seed with a seventh point and a line at
  distance 3 from the three middle tips.

| Result | Axioms | Trust |
| --- | --- | --- |
| `localCertificate` (from the two evaluations) and everything it uses | `propext`, `Classical.choice`, `Quot.sound` | kernel only |
| `lineOK_true`, `pointOK_true` | also `Lean.ofReduceBool` | kernel, plus the Lean compiler and runtime |
| `localCertificate_true`, `seventhPoint` | also `Lean.ofReduceBool` | the same |

Controls: the evaluation with either bound lowered by one (3719, 3287)
returns `false`, so the check is not vacuous and the weights are loaded.
The point evaluation takes about seven minutes.

`GO24` is built with `precompileModules`, so the evaluation runs as native
code. `pointOK` and `lineOK` take a `Unit` argument so that importing them
does not run them.

This status replaces the rows for `LocalCertificate`, `force`,
`seventhOfCertificate` and `centerOfCertificate` in the table near the top.

## Item 5, grid step: the configuration

* `GO24/Nine.lean`: `gridExists` builds the nine-tip grid (3 rows, 3
  columns, 9 joining lines, 27 points) from a based seed and its centre line.
  `Nine.dist` shows that all distances among its 42 vertices are forced.
* `GO24/Directions.lean`: if no transversal is centred (`Centred`), each of
  the four tips `b` outside the row and column of a tip `a` has a unique mate
  leaving `a` along the same line (`mate`). `dirsExist` assembles the 81
  points (`Dirs`): first points, their distances to all nine tips, the mate
  involution and the third points of the middle lines.
* `gridOfCertificate` states this from `LocalCertificate`; kernel only.
  `gridExists_true` in `Final/Local.lean` is the unconditional form, with the
  compiler trust of `Final/Eval.lean`.

## Item 5, grid step: every grid has a centred transversal

* `GO24/Net.lean`: a computable search on partial distance networks. Hints
  (`GO24/NetData.lean`, 806 words, produced from `thin/grid_direct.cpp`) are
  untrusted: a path is inserted only when its length is already forced.
* `GO24/NetSound.lean`: `refute_sound`, a network realized in a geometry is
  never refuted. It covers the 39 line-pair patterns (`fullSquare`), the
  three-line test (`compatFast_sound`), propagation (`close_sound`) and the
  forced points and lines (`mid_sound`, `edge_sound`).
* `GO24/SeedSound.lean`: `wordExists` gives every `Dirs` configuration one of
  the 19,683 words, `excluded_sound` shows that word is never excluded, and
  `centredGrid` concludes from `LocalCertificate` and
  `allExcluded () = true`. No symmetry reduction is used. Kernel only.
* `Final/GridEval.lean`: `allExcluded_true` by `native_decide`.
* `Final/Local.lean`: `centredGrid_true`, every GO(2,4) has a nine-tip grid
  with a centred transversal. Axioms: the standard three and
  `Lean.ofReduceBool`.

Control (`lake exe nettime`): the first 40 of the 806 hinted words, run
without their hints, all survive, so the search does not reject everything.

The compiled evaluations live in the library `Final`, which is not
precompiled. In a precompiled module each closed evaluation ran again every
time the module was loaded.

## Item 6: the thin suboctagon

* `GO24/Transversals.lean`: `crossTip` uses the zero sum of the nine tip
  vectors to show that a centred transversal through a tip forces the other
  transversal through it to be centred. `allCentred` spreads this to all six.
* `GO24/Thin.lean`: `confExists` completes the grid to 75 labelled vertices
  (45 points, 30 lines). `Conf.dist` shows that all 5,625 distances are
  forced, by a certified 16-cycle through each pair (`GO24/ThinData.lean`,
  untrusted data checked by the kernel).
* `ThinSub G S` is the definition of a full suboctagon of order (2,1): `S`
  contains every point of its lines, has exactly two of its lines through each
  of its points, contains a geodesic step between any two of its vertices (so
  its own distances are those of `G`), and contains an opposite pair.
* `thinOf`: a centred grid gives such an `S`. Kernel only.
* `thinSuboctagon_true` (`Final/Local.lean`): every GO(2,4) contains one.
  Axioms: the standard three and `Lean.ofReduceBool`.

Still missing: De Bruyn's theorem, that a GO(2,4) with a full suboctagon of
order (2,1) is the Ree–Tits octagon. No axiom stands in for it.
Unrestricted uniqueness is **not** established.
