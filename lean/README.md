# GO(2,4) in Lean 4 — milestone 4

This project verifies parts of the argument at [fa0ac97](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/fa0ac979ab5a8bbd95acc666d90d40b1d0a8a718/thin). It does not prove uniqueness. Start at GO24.lean and inspect LocalCertificate and centerOfCertificate.

## Reproduce

With elan installed, extract the archive, open the directory containing lakefile.toml and run

~~~sh
lake clean
lake build
~~~

The toolchain file pins Lean 4.19.0. Only Std is required. The build prints selected axiom dependencies. The included build.log is a record, never an input. No C++ or Python output is accepted as evidence by the Lean proofs.

## What the main result says

Fix a Geometry. Suppose there is a common weight function on ordered lists of observer words. For any complete enumeration of point markings and each ordered opposite pair we require a list of valid weighted targets giving the following local bounds on every observer line.

* Point pair score at most 3,288.
* Line pair score at most 3,720 under absence of seventh points for every seed based at that pair.

Lean proves these assumptions imply the existence of a based seed, a seventh point and a line at incidence distance three from the three middle tips. LocalCertificate is an explicit theorem argument. There is no proof of it yet. In particular this package does not read the repository's weight file.

## Module guide

| Module | Checked content |
| --- | --- |
| Geometry | Metric graph interface, girth via two disjoint simple arms, unique routes below opposition, projection, parity, apartment construction |
| Layers | Finiteness, both layer sequences, global counts, opposite pair lists |
| Marking | A mark stores both endpoints and ordered distinct first neighbors. It determines a unique oriented cycle. Rotation by one incidence step and its inverse identify point and line markings. sameWords preserves all eight coordinates for every point on the same observer line. |
| Base | Integer sum lemmas, earlier abstract row theorem, incidentZero and elementary grid arithmetic |
| Counting | Actual score definitions ps and ls, reindexing, cancellation, anchor and contradiction. This uses the marking bijection directly instead of the earlier assumed permutation. |
| Metric | Triangle inequality, short-tour four-vertex test, forced third-distance word |
| Squares | A pair of indexed lines admits one of 39 parameter choices, including coincident and opposite lines |
| Grid | All 16 cross distances, triangle and four-vertex compatibility, sound synchronous support pruning with a fixed sound allowance predicate |
| Seed | Scalar line-sum identity, center from a seventh point, noThree exclusion, path reuse and segment lengths |
| Construction | Build the three arms from opposite lines, prove their end points cover both lines and compute the mutual middle-tip distances |
| GO24 | Reduction to local score inequalities and the conditional center theorem |

## Conventions for connecting the certificate

Geometry uses incidence distances. Point words divide those distances by two. Ring b places the initial vertex of color b at zero. For b true the first point is v0. For b false the initial line precedes v0. Observer words use the fixed neighbor order of H. A weight implementation can sort the three words before lookup.

Counting uses all ordered line pairs. Both orientations contribute to ls for each pair. Consequently each marking occurs twice across the line sum, with coefficient −2,000 overall. The point sum has coefficient 600. Multiplying the point total by ten and the ordered line total by three cancels the common mass. Terms carry their own point, target, weight and admissibility proofs. Deposit sends one contribution to each incident line. The full marking list is a logical enumeration, unsuitable for direct execution. A local checker should enumerate the ordered distinct first neighbors for each fixed pair and prove equivalence to the block sum.

The grid code uses incidence distances 0,2,4,6,8 as parameter keys and its own list order. Do not import bit positions from the C++ tables without a checked translation. The reference pruning implementation is intentionally simple and has not been benchmarked at full scale.

## Unfinished obligations in suggested order

1. Connect the local arm enumeration to block sums. Define the sorted pattern table and the target weights. Prove completeness of candidate words, inward masks, and five-line cover pruning. Prove both score bounds by a checked certificate or a verified computation.
2. Complete the nine-tip construction, balanced direction argument and matching enumeration. Connect the 81 initial labels and forced extensions to the grid predicates. Verify all assignments or a checked symmetry reduction with explicit coverage.
3. Prove that centered transversals propagate and construct the full thin suboctagon. Relate the metric Geometry interface to a bare incidence definition.
4. Formalize De Bruyn recognition last. No recognition axiom is included.
