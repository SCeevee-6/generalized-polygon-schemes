# GO(2,4) uniqueness

**Computer-assisted proof for independent review.** The [marked apartment
argument](thin/apartment_compatibility.md) proves that every generalized
octagon of order $(2,4)$ is isomorphic to Ree–Tits.

1. Mark a 16-cycle and record the three distance vectors of the points of
   an additional line. Completing the cycle from opposite points and from
   opposite lines gives the same distribution. Under the hypothesis that
   no opposite-line pair admits a seventh point, an
   [integer certificate](thin/apartment_compatibility.json) forces a sum
   equal to 50,000,000,000 to be at most 854,398,350.
2. A seventh point forces a [nine-tip grid](thin/opposite_seed.md). The
   [short-path check](thin/grid_path_closure.md) rules out all 19,683
   assignments without a centered transversal. The centers give a full
   suboctagon of order $(2,1)$.
3. [De Bruyn's Main Theorem](https://doi.org/10.1016/j.disc.2015.04.022)
   identifies the ambient octagon.

### Reproduce both finite checks

Run from the repository root with Python 3.10 or later, NumPy, SciPy and
assertions enabled. Neither check requires a solver or the Ree–Tits data.

~~~sh
python3 thin/apartment_compatibility.py --audit
python3 thin/grid_path_closure.py
~~~

[Certificate checker](thin/apartment_compatibility.py) ·
[Grid checker](thin/grid_path_closure.py) ·
[Replay log with separate model controls](thin/apartment_compatibility.log)

### Direct replay in C++

The [individual line count](thin/apartment_direct.md) checks the same
mathematical obstruction without building the matrix. The two experiments
give a required sum of 3,000,000,000. Scoring every candidate line gives
an upper bound of 20,498,400. The [grid replay](thin/grid_direct.cpp)
checks all 19,683 labelled words individually. These two programs use
only the standard library and the [weight table](thin/apartment_weights.txt).

~~~sh
g++ -std=c++17 -O3 thin/apartment_direct.cpp -o /tmp/apartment_direct
/tmp/apartment_direct < thin/apartment_weights.txt
g++ -std=c++20 -O3 thin/grid_direct.cpp -o /tmp/grid_direct
/tmp/grid_direct
~~~

[Line checker](thin/apartment_direct.cpp) · [Line output](thin/apartment_direct.log) ·
[Grid output](thin/grid_direct.log)

The sections below record other approaches. Earlier notes describe the
status at the time they were written. The proof above is independent of
the reversal estimates, the alternating-form criterion and the binary
opposition rank calculations.

## The line triple count

The [sign-reversal criterion](exterior/GO24-reversal.md) counts triples at
mutual distance three, one point from each 64-point sector of a line.
Ree–Tits has 71,884,800 in total. The [first gap](exterior/GO24-reversal-gap.md)
is strengthened by [the reversal energy and midpoint argument](exterior/GO24-reversal-energy.md).
A second octagon would have at least **72,915,632** triples and at least
**866** exceptional roots. A universal mean of at most **24,928** per line
would suffice for uniqueness. Recognition now gives **24,576 on every line**
by the separate enumeration in the known example.

The [signed branch matrix](exterior/GO24-branch-matrix.md) gives an
exact expression for the excess and an upper estimate using the four
alternative midpoints of each of two opposite pairs. A second geometry
would have mean signed trace $\operatorname{tr}(KT^2)>234$ and mean
switched count $\overline n$ satisfying
$\overline n+(181/16)\overline r>4.473$, where $r=(t-20)/2$.
The known example gives zero trace and switched count four.

~~~sh
python3 exterior/reversal.py --model
python3 exterior/reversal_gap.py
python3 exterior/reversal_energy.py --model
python3 exterior/branch_matrix.py --model
~~~

## Alternating forms and line opposition

[The exterior rank criterion](exterior/GO24-exterior.md) and the
[support theorem](exterior/GO24-support.md) reduce recognition to existence
of a nonzero solution of the distance-three exchange equations (11).
[Local transport and signed line opposition](exterior/GO24-transport.md)
give two ways to attack existence. One tests at most four scalar unknowns
per root independently. The other asks for equality in a signed count on
opposite lines. Both tests pass in Ree–Tits and transfer by isomorphism.

[An explicit candidate](exterior/GO24-flags.md) constructs the maps of
(11) directly from incident lines, signed line opposition and residual
projections. The three contributions on any line sum to zero. The direct checks of
agreement and exchange use the known geometry.

Run the three checks with assertions enabled, NumPy and SciPy.

~~~sh
python3 exterior/verify.py --model
python3 exterior/check.py --model
python3 exterior/transport.py --model
~~~

## Binary opposition rank and marked lines

The [rank-28 argument](bridge/GO24-marked-lines.md) gives a necessary condition of **at least 256 marked lines**. A line is marked if, at one of its points, a distance-two parent reached through that line has at most four trace words among its 64 opposite descendants. The [rank-28 proof for review](rank28/README.md) uses this bound to exclude rank 28. At rank 30, [at most three rank-eleven lines](rank28/GO24-rank30.md) pass through each point. The apartment proof bypasses the higher ranks.

The [fourth-degree identity](fourth/GO24-fourth-moment.md) applies at every rank. A [conditional argument](fourth/GO24-single.md) treats single activity at every distance-three pair. Run `python3 fourth/check_fourth.py` for the arithmetic checks.

| Stage | Proofs |
| --- | --- |
| Trace restrictions | [Three-line criterion and exceptional roots](signed/three_lines.md) |
| Binary ranks | [Opposition rank, five forks and empty activity](signed/GO24-opposition-rank.md) · [Recognition at rank 26](signed/GO24-rank26.md) |
| Local ranks | [Tight flags](signed/GO24-tight-flags.md) · [Large balls](signed/GO24-large-balls.md) |
| Signed correlations | [Triple counts and transport](signed/GO24-signed-transport.md) |
| Rank 28 | [Overlapping geodesics](bridge/GO24-windows.md) · [Existence of a marked line](bridge/GO24-rank28-windows.md) · [The 256-line bound](bridge/GO24-marked-lines.md) |

Run `sh bridge/replay.sh` from the repository root. The [verification guide](bridge/README.md) and [recorded output](bridge/replay.log) cover the finite checks and model tests. The notes give the geometric proofs.

## Additional proof files

- [Uniform trace parity](thin/uniform_trace_parity.md) proves that every point sees exactly sixteen trace words. The [apartment upper-bound criterion](thin/trace_upper_bound.md) reduces uniqueness to excluding counts of 22 and 24. It proves that a bound of 20 everywhere forces equality, transport of the five matchings by projections, and a grid. The [trace gap](thin/trace_gap.md) forces any second octagon to exceed 20 at a minimum of 26 roots, in at least 12,480 entries.

- The [midpoint test](thin/midpoint_traces.md) gives a criterion involving only first steps on geodesics. At any root with a count above 20, every pair of directions gives at least 64 split midpoint sets among 256 choices.

- [Apartment triple counts at every root](thin/apartment_trace_counts.md). Of the 10,240 apartment triples at a point, at least 512 have more than 18 common points in the specified shells. Their overall mean is at least 18.2, and 20 is the only possible constant value at a root. At a one-parity root with no count of 20, at least half must instead have count 22.

- The [line-exterior matching criterion](octagon/line_exterior.md) tests whether a single inward line forces a grid. A second octagon would require a perfect matching of 768 unmarked pairs at every root. Its incidence matrix must also have the [exact rank drop of 692](octagon/line_exterior_rank.md). The [leaf-split verifier](octagon/line_exterior_split.py) proves that a single root with the Ree–Tits folded matrix forces the classical exterior. In Ree–Tits all 768 candidate pairs create grids, 48 apiece. A [sharp re-pairing construction](octagon/root_grid_switch.md) removes all doubled triples at one root at the cost of 8,192 fourteen-cycles.

- [Two root lines through one point](octagon/line_exterior_pencil.md) determine 512 leaf splits at each root. These splits add exactly 508 to the folded rank. This excludes 1,024 simultaneous trades per tested root pair that pass the full rank drop at both roots. The [three-column recognition theorem](octagon/line_exterior_erasures.md) identifies Ree–Tits whenever one folded matrix agrees with the classical matrix after deleting at most three columns from each.

- [Seven folded rows force a grid](octagon/folded_cube.md). A cube with one vertex omitted suffices without sector labels. This recognizes the classical matrix after any 127 column erasures or 511 row erasures. A single square after contracting one matching in an opposite component also suffices. Connected 64-sheet graph covers can pass all five square tests.

- [Middle triples and whole-graph obstructions](octagon/middle_flag_obstruction.md). The signed table passes the joint Gram test, but three signed middles admit no leaf. [Search replay](octagon/flag_search/README.md) and [exact census witnesses](thin/census/README.md).

- [Leaf partitions and projections onto intersecting lines](octagon/middle_leaf_pencil.md). Exactly $36^{16}$ labelled tables in one family admit all 192 leaf partitions, with every face in a 16-face component. Comparing two rows at one intersecting line forces a grid throughout the family.

- [Exact leaf inertia at a line root](octagon/line_exterior_inertia.md). The shifted leaf adjacency has inertia $(975,485,76)$. Two adjacent folded charts must each give a partial matrix of nullity at least 229. Their joint five-branch matrix has nullity at least 275, attained in Ree–Tits. The test excludes all 195,840 same-sector two-column trades in the classical fine exterior.

- [Outer-shell inertia](octagon/outer_inertia.md). Every opposite graph has at most 312 eigenvalues above one and 72 below minus three. Both one and minus three have multiplicity at least 40. The square-free example has a certified 324-dimensional positive subspace after shifting by one.

- [A boundary obstruction for square-free double covers](octagon/double_cover_boundary.md). Fewer than $2^{181}$ of the $2^{207}$ classes over the classical component can extend. The explicit uncoloured graph and three symmetry families are excluded.

- [No 256-point opposite component](octagon/component_moment.md). At every point the opposite shell is connected on 1,024 points or splits as 512 + 512. The proof combines an ambient cubic spectral inequality with seven walk moments on the complement of the Clebsch trace fibres.

- At collinear roots, outer components of sizes $256i,256j$ intersect in exactly
  $32ij$ points. All three component labels on a random opposite line are
  independent. [Collinear component counts](octagon/collinear_components.md)

- `thin/opposite_seed.md` derives the 21-point configuration from two
  opposite lines and explains the centered-transversal criterion.
- `thin/grid_path_closure.md` proves the conditional theorem and records
  the finite classification of grid directions.
- `thin/grid_path_closure.py` and `thin/grid_path_certificates.json`
  replay the direction-class computation.
- `thin/failed_pair_types.md` and `thin/failed_pair_types.py` enumerate
  the five local metrics when an opposite pair fails to give a grid.
- `thin/fixed_involution.md` constrains fixed structures of involutions in
  a hypothetical grid-free octagon.
- In a grid-free octagon every nonidentity involution fixes exactly the
  radius-four ball about a point, with 91 points and 45 lines.
  The earlier parity and quotient counts apply to this remaining case.
  [Central involutions](thin/central_involution.md)
- A repeat among eight leaf-map outputs forces a grid without an
  automorphism hypothesis. [Repeat test](thin/opposite_leaf_maps.md)
- Outside grid components the opposite-pair graph has girth at least eight.
  The nine distinguished points of a nine-cycle have no centered triple.
  [Short cycles and their line labels](thin/opposite_cycles.md),
  [nine-cycle simplex](thin/nine_cycle_simplex.md)
- In a grid-free octagon every opposite-pair component contains an
  indexed cycle of length at least twelve. At least 5,850 distinct
  indexed systems must contain such a cycle. Every assignment on the
  24-cell test tree has at least three reference residues mapping into
  large rooted pieces. [Three marked residues](thin/three_residue_marks.md),
  [two-mark count](thin/all_residue_marks.md),
  [cube-diagonal bound](thin/rooted_cube_diagonals.md)
- Spectral design rigidity, positive semidefiniteness on the twelve-cycle
  witnesses and global GF(2) ranks do not force a grid. The cycle space of
  the incidence graph gives a rank bound on the pair–apartment incidence.
  [Spectral and rank checks](thin/spectral_rank_checks.md)
- Every six-step non-backtracking walk with a shared endpoint line keeps
  that line at every even step. The sixth walk distribution and bounds at
  steps seven and eight still admit an all-18 projected moment witness.
  [Six-step endpoint returns](thin/nb_m6_cross.md),
  [non-backtracking moments](thin/nb_moment_sdp.md)
- Every indexed cycle of length at least twelve has at least one fifth
  of its edges labelled 3. At length twelve there must be at least four.
  [Cyclic comparisons and edge labels](thin/indexed_cycle_paths.md)
- A global complex couples the indexed systems at all root lines. Its
  boundary gives a binary rank bound and its real incidence matrices give
  exact projected moments. [Global compatibility](thin/opposite_boundary.md)
- In a grid-free octagon every line has at least 45 opposite partners
  whose 132-vertex auxiliary graph has two disjoint squares.
  [Opposite-root square count](thin/opposite_root_squares.md)
- A failed opposite pair of 16-cycle shape forces a rooted surface with
  at least fourteen faces. The attachment types through fourteen faces
  are constrained by exact local replays.
  [Small surfaces and the global count](thin/opposite_link_surfaces.md)
- `thin/rooted_grid.md` gives a girth-10 example showing why the nine
  rooted path conditions alone do not force a centered transversal.

Other grid constraints, exact marginal systems, and computational checks
are documented in the remaining files under `thin/`.

## Related uniqueness work

- `octagon/status.md` summarizes recognition and restrictions on opposite
  components.
- `octagon/` contains the associated proofs and verification programs.
- `triple/` studies triple intersection data and non-opposite sets.
- `tits1755/` and `data/` contain the Ree–Tits model, generators, and
  related association-scheme computations.

## Branch contents

The branch was cut from `main` at
`8adffaa3d12d046492327011f4b9a789967f2bd6`. It retains the repository files so
that cited computations and data are available together.
