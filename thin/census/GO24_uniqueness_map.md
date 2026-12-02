# Uniqueness of the generalized octagon of order (2,4)

## Proof status

The repository proves that a single nine-tip grid in any generalized octagon of order (2,4) determines the isomorphism type of the whole geometry. I did not prove that every such octagon contains a grid, or obtain an exhaustive certificate excluding a second octagon. The computation described below tests the grid-free hypothesis throughout the graph of opposite-line pairs. It admits exact fractional populations.

The uniqueness branch at `3f38431` has 524 tracked files. I compared its tree with main at `8e73f15` and the regular-cover branch at `8d94800`. Two ZIP archives on the latter branch contain triple-count arguments absent from the main triple-relations note. The record below identifies what was rerun for this audit. Historical enumerations retain the verification status given in their sources.

## The implication that would complete the proof

Let $J$ be adjacency on unordered pairs of opposite lines. Two pairs are adjacent when each line of either pair is at line-graph distance two from both lines of the other. Every opposite pair has three middle lines, and their three unordered pairs are precisely its neighbors. Thus $J$ is cubic on $N=2{,}995{,}200$ vertices.

Every four-cycle lies in a component isomorphic to $K_{3,3}$, whose two parts recover the rows and columns of a grid. A cubic graph has 15 backtracking closed walks of length four per vertex. A vertex of $K_{3,3}$ has 27 closed walks of length four. Consequently the exact global criterion is

$$
\#\{\text{grid components}\}=\frac{\operatorname{tr}(J^4)-15N}{72}.
$$

It suffices to prove $\operatorname{tr}(J^4)>44{,}928{,}000$ for every octagon. In the classical model every opposite pair belongs to such a component. The trace there equals $80{,}870{,}400$. Substituting the model trace for the unknown ambient trace would assume the conclusion.

Once a grid is present, absence of a centered transversal would give one of $3^9=19{,}683$ assignments. The replay excluded 14,179 by coincident partners, 4,698 on the initial seed, and 806 after completing forced paths. Their orbit counts are 252, 96 and 26. One centered transversal forces the thirty-line full suboctagon. De Bruyn’s theorem then recognizes the ambient geometry. [Opposite-pair construction](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431/thin/opposite_seed.md) · [Direction certificates](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431/thin/grid_path_closure.md) · [De Bruyn, Discrete Mathematics (2015)](https://doi.org/10.1016/j.disc.2015.04.022)

## What a whole-octagon count can determine

For each unordered triple $T$ of mutually opposite lines, let $m(T)$ count the lines at line distance two from all three. It lies between zero and three. Three common middle lines give a grid. There are $1{,}429{,}708{,}800$ eligible triples, since two opposite lines have 1,432 common opposites by the dual intersection array.

Fixing one middle line gives three classes of 32 lines at distance two, indexed by its three attachment points. Choosing one from each class gives exactly the mutually opposite triples using that middle. Fixing two different common middles gives an opposite pair, whose three middle lines uniquely recover the original triple. Thus
$$
\sum_T m(T)=2{,}925\cdot32^3=95{,}846{,}400,\qquad
\sum_T \binom{m(T)}2=N.
$$
Under the grid-free hypothesis these two identities give the following integer census.

| Common middles $m$ | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Required number of triples | 1,336,857,600 | 89,856,000 | 2,995,200 | 0 |

Every entry is nonnegative. The missing count is the third factorial moment. The next test retains information about the points and lines contributing to those configurations.

## An exact test of consistency across adjacent opposite pairs

Take a failed pair $U$, its three neighbors in $J$, and a point $x$ anywhere in the putative octagon. Record the distances from $x$ to the union of the four 21-point seeds. The five possible metrics for that union have 34 or 36 distinct point slots. For every oriented edge $(U,V)$ restrict to the two seeds at $U,V$, preserving their shared points and their full cross distances. Count the same objects in the reverse order $(V,U)$. The counts must agree for every resulting description. Relabeling the two endpoint lines on either side only changes names.

I combined those reversal equations with the point-observer intersection margins for all named point and line pairs, the cubic identities of the least point eigenspace, the geodesic-tree zeros, and the universal triple counts described below. Projecting the weights onto the original 21-point seed also ties them to the repository’s 2,625 equations for both point and line populations and for the five lines incident with each point. The signed counts and relative distances in an oriented two-seed description are retained before averaging. An ambient automorphism realizing a chart relabeling is unnecessary.

The combined equations have a nonnegative rational solution concentrated on one 36-point metric of the 18-cycle type. Its point weights sum to 1,755. There are 3,285 occupied named point profiles and 951 positive variables in the projected star system. A separate verifier reconstructs the underlying chart, checks each reversal, all two-anchor margins, every three-point cubic identity, the stated triple counts and every row of the star system by integer arithmetic. The linear solver is unnecessary for verification. The accompanying archive contains the exact weights and verifier.

This particular assignment cannot be the census of a finite octagon. For each orbit of point profiles on the 21-point seed, summing the population over the $N$ possible root pairs must give an integer. Multiplication by $N$ gives a noninteger in 66 of those orbit totals for the verified assignment. Other feasible weights could have different denominators. Excluding this vector does not exclude those weights. Likewise, equal frequencies for $(U,V)$ and $(V,U)$ do not identify one common set of points and lines around all cycles in $J$.

I also propagated support for whole observer lines across all five failed metrics. At each edge the three point profiles on one line must occur together when read from the opposite end, up to one simultaneous coordinate relabeling and permutation of the three points. At each surviving point profile the possible inward directions must partition into five line slots. Iterating these requirements retained all named points in every type. This support calculation and the rational census test different conditions. No joint realization of their surviving data was obtained.

## How the other recognition routes depend on geometry

| Route | Established implication | Hypothesis still needed |
|---|---|---|
| Line-root exterior | The classical folded matrix forces its unique fine split and the whole octagon. A square in a true two-sector projection, or the seven-row cube pattern without sector labels, already forces a grid. | A witness at one root of an arbitrary octagon. |
| Two incident root lines | Their overlap determines 512 splits on each side. The successive real rank gains are 508 and 184, totaling 692. The shifted full leaf matrix has positive, zero and negative indices $(975,485,76)$. The joint five-branch matrix has nullity at least 275. | A proof that an entire system of root charts obeying the incidence, rank and girth conditions has a recognizable chart. |
| Point-root opposite graph | The 1,024 opposite points form one component or two components of 512. Each component covers the Clebsch graph. A component isomorphic as a bare graph to the classical 512-point component reconstructs a thin suboctagon. | Existence of one such component. Forcing disconnection alone leaves arbitrary 512-point covers. |
| Symmetry | In a grid-free octagon each nonidentity involution has exactly a point-centered radius-four incidence ball as fixed structure. Cohen–O’Brien–Shpectorov give a separate recognition theorem using a point stabilizer with a regular subgroup on its 1,024 opposite points and the required action on its pencil. | The octagon axioms here supply neither such a stabilizer nor an involution with a forbidden fixed structure. |
| Geometric characterization | Van Maldeghem’s finite recognition theorem uses $t=s^2$ together with RT1f, RT1′ and RT3. | The order gives $t=s^2$. A proof of the required trace and gate-set axioms for every octagon is missing. |

[Cohen, O’Brien and Shpectorov, Journal of Algebra (2015)](https://doi.org/10.1016/j.jalgebra.2014.08.034) · [Van Maldeghem, Proceedings of the London Mathematical Society (1998)](https://doi.org/10.1112/S0024611598000070)

## Triple intersections

Write $[ijk]$ for the number of points at distances $i,j,k$ from an ordered triple $(u,v,w)$, whose type is $(d(u,v),d(u,w),d(v,w))$. Pair marginals and the vanishing parameter $q^4_{44}$ give universal equations. The table lists the additional independent affine relations extracted from the Ree–Tits orbit vectors on six larger types. The universal dimensions are the rank increments proved in the repository’s triple-relations note. A universal constraint can be a linear combination of the displayed basis rows.

| Type | Dimension after the basic linear equations | Distinct classical vectors | Extra classical relations | Independent universal constraints proved there |
|---|---:|---:|---:|---:|
| $(2,3,3)$ | 17 | 4 | 15 | 7 |
| $(2,3,4)$ | 13 | 2 | 12 | 3 |
| $(2,4,4)$ | 11 | 4 | 9 | 2 |
| $(3,3,3)$ | 19 | 6 | 14 | 1 |
| $(3,3,4)$ | 15 | 14 | 7 | 1 |
| $(3,4,4)$ | 12 | 18 | 3 | 0 |
| **Total extra relations** | | | **60** | **14** |

For type $(2,3,3)$ the universal zeros are $[113],[122],[212],[231],[232],[321],[322]$. For $(2,3,4)$ they are $[123],[222]$, and $[313]=4$. For $(2,4,4)$ one has $[133]=[313]=4$. For $(3,3,3)$ and $(3,3,4)$ one has $[222]=0$. In particular, $[332]=16$ for $(2,3,4)$ is a classical observation without a universal proof in that note. The exact 60 equations are transcribed in the appendix.

**Complete vectors on eight other types.** Projection onto a three-point line determines every triple vector having a collinear pair. For a shell of radius $j$ about $w$, let $B_h(p)$ count shell points at distance $h$ from the line with nearest point $p$, and let $T_h=\sum_p B_h(p)$. The recurrence $B_h(p)=p^{d(p,w)}_{h,j}-T_{h-1}+B_{h-1}(p)$ determines all seven collinear-pair types. For $(2,2,2)$, the three points have a common neighbor on three distinct branches. Trace words at that root have uniform three-coordinate marginals even if both parity classes occur. Together with the inner tree shells this determines the entire vector, including $[333]=160$. These eight types are disjoint from the six in the table. Both archived checks were replayed against the stored orbit vectors.

**Other types.** The stored orbit vectors and basic LP include $(2,2,3)$, $(2,2,4)$ and $(4,4,4)$ as well. For $(4,4,4)$ the classical model already has 44 distinct vectors. The family computations give additional exact tree counts where the base is a tripod and the short-perimeter condition applies. The stored triple-shape tables distinguish tree, apartment and longer-cycle contributions. Several classical triples with the same base shape have different vectors.

## Repository results and their scopes

### Algebra of points, lines and flags

The point array is {10,8,8,8;1,1,1,5}. Its eigenvalues 10, 5, 1, −3 and −5 have multiplicities 1, 351, 650, 675 and 78. The least embedding has line sums zero and is a spherical 3-design. The rank-16 Weyl-distance algebra on chambers is universal. The Tits group’s rank-18 refinement, character decompositions, stabilizer centralizers and explicit Smith factors use the classical action. [docs/tits1755_orbital_algebra.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/docs/tits1755_orbital_algebra.md) · [triple/krein_convention.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/krein_convention.py) · [flags/flag_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/flag_note.md) · [triple/terwilliger_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/terwilliger_note.md) · [smith/smith_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/smith/smith_note.md)

### Recognition from non-opposition and thin copies

Maximum non-opposite point sets are line neighborhoods, of size 27 here, and the dual maximum is 45. Escaping sets, the 13-point overlap graph on thin copies, its recovery of 1,755 centers, and the two known components are classical calculations. The flag opposition bound is 135. Finding lines from non-opposition presupposes an opposition relation to identify. [triple/max_nonopposite_proof.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/max_nonopposite_proof.md) · [triple/escape_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_note.md) · [flags/max_family_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/max_family_note.md) · [thin/overlap_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/overlap_note.md) · [thin/thin_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/thin_note.md)

### Failed-pair seeds and neighborhoods

Three arms give 21 points and two alternatives for the middle-tip geodesics of a failed pair. After completing these geodesics there are three 16-cycle metrics and two 18-cycle metrics up to relabeling. The parity of an arm permutation determines whether a symmetry of a failed diagram exchanges its ends. Integer point counts, rational point/line margins, star partitions and modulo-two conditions have different realization requirements. The four-neighbor calculation uses one central seed and the seeds of its three neighbors. [thin/opposite_seed.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_seed.md) · [thin/failed_pair_types.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_pair_types.md) · [thin/failed_neighbor_profiles.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_neighbor_profiles.md) · [thin/theta_line_margins.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_line_margins.md) · [thin/theta_star_margins.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_star_margins.md) · [thin/opposite_edge_labels.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_edge_labels.md)

### Grid closure and its controls

The historical star, middle-line, coupled-star and tree checks remove entire direction classes. The final short-path certificates cover all classes in one replay. The 1,755-point rooted-path example has girth ten. It demonstrates the weakness of the nine rooted path conditions. [thin/grid_star_extension.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_star_extension.md) · [thin/grid_middle_extension.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_middle_extension.md) · [thin/grid_coupled_stars.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_coupled_stars.md) · [thin/grid_tree_stars.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_tree_stars.md) · [thin/grid_path_closure.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_path_closure.md) · [thin/rooted_grid.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/rooted_grid.md)

### Cycles in the opposite-pair graph

Outside grid components the girth is at least eight. Each edge belongs to four indexed systems. Each system has two sides of 64 vertices and splits into cycles of length divisible by four. Label-4 edges form disjoint cycles. Long indexed cycles have at least one fifth of their edges labelled 3, and a twelve-cycle needs at least four. The 13 saved twelve-cycle assignments are partial witnesses. Degree, distance, rank, ancestor and nine-cycle simplex tests each specify the diagrams they handle. [thin/opposite_cycles.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_cycles.md) · [thin/indexed_cycle_blocks.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_blocks.md) · [thin/indexed_cycle_geometry.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_geometry.md) · [thin/indexed_cycle_paths.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_paths.md) · [thin/nine_cycle_simplex.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nine_cycle_simplex.md) · [thin/opposite_leaf_maps.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_leaf_maps.md)

### Couplings across indices

Rooted surfaces glue local triangles along their edges. Small pieces, cube diagonals, the global binary boundary matrix and a 24-cell residue count constrain multiple systems simultaneously. The componentwise long-incidence bound progressed from 1/60 through 1/43 and 1/36 to 1/24, giving at least 5,850 unordered indices. The projected walk moments through order eight still allow an all-18 distribution. A different 132-vertex auxiliary graph is used for the two-square lower bound at each root line. [thin/opposite_link_surfaces.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_link_surfaces.md) · [thin/indexed_eight_obstruction.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_eight_obstruction.md) · [thin/rooted_cube_diagonals.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/rooted_cube_diagonals.md) · [thin/all_residue_marks.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/all_residue_marks.md) · [thin/three_residue_marks.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/three_residue_marks.md) · [thin/opposite_boundary.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_boundary.md) · [thin/nb_moment_sdp.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_moment_sdp.md) · [thin/nb_m6_cross.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_m6_cross.md) · [thin/opposite_root_squares.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_root_squares.md) · [thin/spectral_rank_checks.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/spectral_rank_checks.md) · [thin/tip_coupling_audit.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/tip_coupling_audit.md)

### Fixed elements

The fixed-tree argument narrows an involution to a ball. Branch parity and component quotients constrain the surviving cases. The central-involution theorem eliminates the smaller fixed-point counts and leaves 91 fixed points, 45 fixed lines and 135 fixed flags. [thin/fixed_involution.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/fixed_involution.md) · [thin/involution_branch_parity.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/involution_branch_parity.md) · [thin/involution_components.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/involution_components.md) · [thin/central_involution.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/central_involution.md)

### Line exteriors and erasures

The fine incidence has 2,048 rows and 1,536 leaf columns. Folding sibling pairs gives 768 columns. In the classical fine chart each of the 768 far pairs introduces 48 grids. Splitting the three sectors gains ranks 256, 252 and 184. The seven-row criterion gives recognition after r row and c column erasures when r+4c<512. The 195,840-trade test keeps the classical fine incidence fixed. Re-pairing the specified depth-five descendants to remove all doubled triples through a root creates at least 8,192 fourteen-cycles. [octagon/line_exterior.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior.md) · [octagon/line_exterior_rank.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_rank.md) · [octagon/line_exterior_pencil.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_pencil.md) · [octagon/line_exterior_erasures.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_erasures.md) · [octagon/folded_cube.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/folded_cube.md) · [octagon/line_exterior_inertia.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_inertia.md) · [octagon/root_grid_switch.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/root_grid_switch.md)

### Opposite components, boundary data and covers

The boundary span has rank 351 minus the number of components. The distance-two graph on the boundary recovers opposite points as five-cliques. The collinear-root component intersection count is 32ij for component sizes 256i and 256j. Seven walk moments exclude all 256-point components, and hence 768. The surviving partition is 1,024 or 512+512. Outer inertia bounds the numbers of eigenvalues above 1 and below −3 by 312 and 72. The square-free signed-cover family over the classical component passes contraction tests before additional geometry is imposed. [octagon/collinear_components.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/collinear_components.md) · [octagon/boundary_span.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_span.md) · [octagon/boundary_reconstruction.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_reconstruction.md) · [octagon/component_moment.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/component_moment.md) · [octagon/outer_inertia.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/outer_inertia.md) · [octagon/double_cover_boundary.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/double_cover_boundary.md)

### Scope of cover enumerations

The historical regular 256 and double-tower exclusions are superseded by the unrestricted component-size theorem. In size 512, the corrected elementary abelian cross-orbit search replaces an invalid symmetry action in the original run. The 96 saved corrected covers fail the sibling obstruction. The recognized elementary abelian case supplies no general regularity theorem. [octagon/README.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/README.md) · [octagon/status.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/status.md) · [octagon/regular256/PROOF.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/PROOF.md) · [octagon/regular256/check_first_stage.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/check_first_stage.md)

### Other computations

The fusion proofs, Q-polynomial calculations, strongly regular and distance-regular graph searches, packing experiments, GAP character checks, and other maximal-subgroup actions have their own hypotheses. In particular, enumerations of Cayley graphs or unions of orbitals cannot exclude a geometry with a different or trivial automorphism group. [fusion/certify_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/fusion/certify_note.md) · [qpoly/qpoly_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/qpoly/qpoly_note.md) · [drgfusion/drgfusion_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/drgfusion/drgfusion_note.md) · [search/search_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/search/search_note.md) · [search/cayley/cayley_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/search/cayley/cayley_note.md) · [search/primitive/primitive_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/search/primitive/primitive_note.md) · [packing/packing_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/packing/packing_note.md) · [tits1755/coset_fusions_note.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/tits1755/coset_fusions_note.md) · [gap_runs/2026-11-22/README.md](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/gap_runs/2026-11-22/README.md)

## Verification record

Runs completed here include the full grid-direction replay, the integer seven-moment computation, the seed marginal certificate, the adjacent-root inertia and 195,840-trade check, and both archived triple-vector checks. The new rational witness was verified from point distances and exact integer weights. The original long cover searches and the historical group-action sweeps were indexed from their code, proof notes and recorded results. They were not rerun from scratch.

## Appendix A. The 60 model relations

Each row below uses the coordinate basis chosen by the repository. The universal constraints and their span are identified in the triple-intersections section above. [Equation table](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_relations.csv) · [Coefficient matrix](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_relations_long.csv)

### Type (2, 3, 3)

| Row | Equation |
|---:|---|
| 1 | `[133] − [332] + [333] = 66` |
| 2 | `[212] = 0` |
| 3 | `[213] + [332] − [333] = − 65` |
| 4 | `[221] + [332] − [333] = − 65` |
| 5 | `[222] + [332] − [333] = − 65` |
| 6 | `[223] + [332] − [333] = − 62` |
| 7 | `[231] = 0` |
| 8 | `[232] = 0` |
| 9 | `[233] − 4[332] + 4[333] = 264` |
| 10 | `[312] − [332] + [333] = 66` |
| 11 | `[313] − [332] + [333] = 66` |
| 12 | `[321] = 0` |
| 13 | `[322] = 0` |
| 14 | `[323] − 4[332] + 4[333] = 264` |
| 15 | `[331] + [332] − [333] = − 65` |

### Type (2, 3, 4)

| Row | Equation |
|---:|---|
| 1 | `[133] − [333] = − 104` |
| 2 | `[213] − [333] = − 104` |
| 3 | `[222] = 0` |
| 4 | `[223] − 3[333] = − 312` |
| 5 | `[231] + [333] = 105` |
| 6 | `[232] + [333] = 105` |
| 7 | `[233] + 2[333] = 214` |
| 8 | `[313] = 4` |
| 9 | `[322] − [333] = − 104` |
| 10 | `[323] + 3[333] = 316` |
| 11 | `[331] − [333] = − 104` |
| 12 | `[332] = 16` |

### Type (2, 4, 4)

| Row | Equation |
|---:|---|
| 1 | `[213] − 2[332] − [333] = − 144` |
| 2 | `[222] + 2[332] + [333] = 145` |
| 3 | `[223] − 4[332] − 2[333] = − 287` |
| 4 | `[232] − 2[332] − [333] = − 144` |
| 5 | `[233] + 6[332] + 3[333] = 436` |
| 6 | `[313] = 4` |
| 7 | `[322] − 2[332] − [333] = − 144` |
| 8 | `[323] + 6[332] + 3[333] = 436` |
| 9 | `[331] − 3[332] − [333] = − 152` |

### Type (3, 3, 3)

| Row | Equation |
|---:|---|
| 1 | `8[123] − 20[322] + 3[323] − 50[331] + 3[332] − 2[333] = − 14` |
| 2 | `8[132] − 20[322] + 3[323] − 50[331] + 3[332] − 2[333] = − 14` |
| 3 | `[133] − [331] = 0` |
| 4 | `[212] − [331] = 0` |
| 5 | `8[213] + 4[322] + [323] + 4[331] − [332] = 4` |
| 6 | `[221] − [331] = 0` |
| 7 | `[222] = 0` |
| 8 | `4[223] + 8[322] − 2[323] + 27[331] − [332] + [333] = 9` |
| 9 | `8[231] + 4[322] − [323] + 4[331] + [332] = 4` |
| 10 | `4[232] + 8[322] − [323] + 27[331] − 2[332] + [333] = 9` |
| 11 | `[233] + 12[322] − 2[323] + 27[331] − 2[332] + [333] = 9` |
| 12 | `8[312] + 4[322] + [323] + 4[331] − [332] = 4` |
| 13 | `[313] − [331] = 0` |
| 14 | `8[321] + 4[322] − [323] + 4[331] + [332] = 4` |

### Type (3, 3, 4)

| Row | Equation |
|---:|---|
| 1 | `8[123] − 8[133] + [233] − 7[313] − [322] + [323] − 7[331] + [332] − [333] = − 36` |
| 2 | `8[132] − 8[133] + [233] − 7[313] − [322] + [323] − 7[331] + [332] − [333] = − 36` |
| 3 | `[213] + [313] = 1` |
| 4 | `[222] = 0` |
| 5 | `8[223] − [233] − [313] + [322] − [323] + 7[331] − [332] + [333] = 36` |
| 6 | `[231] + [331] = 1` |
| 7 | `8[232] − [233] + 7[313] + [322] − [323] − [331] − [332] + [333] = 36` |

### Type (3, 4, 4)

| Row | Equation |
|---:|---|
| 1 | `7[133] + [232] − [233] + 7[313] + [322] − [323] + 3[331] − [332] + [333] = 72` |
| 2 | `[213] + [313] = 1` |
| 3 | `7[222] − 7[223] − [232] + [233] − [322] + [323] − 3[331] + [332] − [333] = − 65` |

## Appendix B. Proofs, programs and recorded data

The following index links to the pinned sources. Section names locate individual lemmas in multi-result notes. Program names link to their executable specifications. Stored outputs and certificate files are indexed separately from the code that verifies them.

[Uniqueness snapshot](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e) · [Main snapshot](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/8e73f1556fb45e28c1f693bb2212340eb3ab0ff3) · [Regular-cover archive snapshot](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/8d9480055f40cd5ba92e87b170052d5efad02500)

### Opposite pairs and thin suboctagons

- [Two marked residues among all twenty-four](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/all_residue_marks.md). Testing every residue · An upper bound in the other direction · Why the twenty-residue test stops at 43.
- [An involution in a grid-free octagon must be point-centered](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/central_involution.md).
- [Simultaneous point profiles at four neighboring opposite pairs](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_neighbor_profiles.md).
- [Involutions and failed opposite pairs](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_pair_types.md). Fixed flags and exchanged opposite pairs.
- [Fixed elements of a grid-free octagon](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/fixed_involution.md). The fixed incidence graph is a tree · The number of points and lines · Location of the fixed tree.
- [Coupling two completed five-line stars](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_coupled_stars.md). Necessary distances between neighbours · Refutations.
- [The middle-line identity on all ten neighbours](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_middle_extension.md). Necessary condition · Exact exclusions.
- [A nine-tip grid forces a full thin suboctagon](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_path_closure.md). The 39 ordered line-pair patterns · A test on three full lines · Completing a forced path.
- [Extending the five lines at a grid point](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_star_extension.md). Why a completion would satisfy the formula.
- [Tree patterns in coupled stars](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_tree_stars.md). The tree patterns · The formula · Search and result · Triples at mutual distance three.
- [Distance blocks in the local rank test](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_blocks.md). The branch partitions · The four by four blocks · Exact margins on the groups of eight · An abstract example at the threshold.
- [Full lines in the local cycle test](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_geometry.md). What the full-line test uses · An impossible complete star · Attachment patterns of an eight-cycle.
- [Attachment restrictions along indexed paths](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_paths.md). Replay on open paths · Indexed twelve-cycles · Reading comparisons from the cubic edge labels · A restriction on every longer cycle · Joint twelve-cycle metric replay · Four systems through a 4-edge.
- [Every opposite-pair component needs a longer indexed cycle](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_eight_obstruction.md). A finite system of frame relations · What the assigned frames would force · Two configurations of four points · The four remaining geodesics · Counting long cycles · Strengthening the count with rooted surfaces · Dependence on the 16-cycle shape and the equality case.
- [Parity on the points opposite an involution center](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/involution_branch_parity.md). The parity condition · Even branch counts · Counts of individual patterns.
- [Involutions on opposite components](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/involution_components.md). Each component has the same mean · Four-cycles in a quotient component · A check on the binary parity condition.
- [Six-step endpoint returns in the opposite-pair graph](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_m6_cross.md). Computing the sixth walk distribution · Seventh and eighth steps · What the projected moment tests still allow.
- [Non-backtracking moments and a semidefinite test](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_moment_sdp.md). Moments as walk distributions · Walks along indexed systems · The semidefinite program · What would make it bite · The fifth moment.
- [The nine distinguished points of a cubic nine-cycle](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nine_cycle_simplex.md). Excluding centers · Counts in the whole octagon · Remaining compatibility.
- [A global complex and spectral constraints on opposite pairs](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_boundary.md). One complex for all root lines · A real-valued version · The omitted middle lines · Exact projected moments.
- [Short cycles of the opposite-pair graph](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_cycles.md). Short cycle test · Cycles indexed by two lines · Nine-cycles and ten-cycles · A local rank criterion · Cycles of lengths eleven through thirteen.
- [The non-grid components of the opposite-pair graph](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_edge_labels.md). The three possible label multisets · A five-line test on the 21-point seed.
- [A repeat among eight outputs forces a grid](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_leaf_maps.md).
- [Compatibility of indexed systems at a fixed line](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_link_surfaces.md). An Euler restriction on joint cycle counts · The case of eight faces · Surface components with at most fourteen faces · Replaying the attachments · A global count of shared intermediate lines.
- [Squares indexed by opposite root lines](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_root_squares.md). The auxiliary graph · Counting at a single line · Attachment counts · Separating the spare points on the root arms · Six collinearity tests for label 4 · Testing two squares together · Check in the Ree–Tits model.
- [Forcing a thin suboctagon from two opposite lines](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_seed.md). Distances and two elementary facts · The six points and their possible extensions · A global count for the first step · One centered transversal forces thirty lines · What the computations establish · How many direction patterns can avoid all six transversals? · Additional grids among the prescribed lines.
- [Reading O(2) off its thin suboctagons](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/overlap_note.md).
- [Long indexed cycles forced by diagonals of rooted cubes](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/rooted_cube_diagonals.md). A count on one rooted surface · From a surface link to a diagonal at another root · Seventeen comparisons in the twenty-root test · When no opposite pair is large at both endpoints.
- [A full-size incidence structure with nine octagon roots](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/rooted_grid.md). Verification · How the certificate was found.
- [Spectral and rank routes that do not close the gap](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/spectral_rank_checks.md). The least eigenspace is only a 3-design · Positive semidefiniteness on the twelve-cycle witnesses · Rank of the local matrix over GF(2) · An identity from the cycle space · Status.
- [Point and line margins on an opposite pair with no grid](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_line_margins.md). Line profiles and distance tables · Linear equations and certificate.
- [Incidence directions and five-line star partitions](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_star_margins.md). Directions on a prospective line · Star partitions · Necessary integrality congruences · Exact witness for the strengthened relaxation.
- [Thin generalized octagons: fusions of the point-distance scheme](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/thin_note.md).
- [Three marked residues among the twenty-four](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/three_residue_marks.md). What can be identified with two exceptional residues · First lines of short geodesics · Coverage and count.
- [Rooting opposite pairs at their unused tips](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/tip_coupling_audit.md). A simple graph at every point, including in the Ree–Tits octagon · The tip-incidence spectrum · Audit of the other claims.

**Programs**

- [all_residue_marks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/all_residue_marks.py).
- [apartment_failed_pairs.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/apartment_failed_pairs.py).
- [check_opposite_seed.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/check_opposite_seed.py).
- [check_rooted_grid.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/check_rooted_grid.py).
- [check_tip_gram.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/check_tip_gram.py).
- [distance3_triples.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/distance3_triples.py).
- [failed_neighbor_profiles.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_neighbor_profiles.py).
- [failed_pair_types.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/failed_pair_types.py).
- [frame_direction_obstruction.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/frame_direction_obstruction.py).
- [grid_coupled_stars.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_coupled_stars.py).
- [grid_directions.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_directions.py).
- [grid_geodesics.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_geodesics.py).
- [grid_middle_extension.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_middle_extension.py).
- [grid_neighbors.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_neighbors.py).
- [grid_path_closure.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_path_closure.py).
- [grid_rup.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_rup.py).
- [grid_star_extension.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_star_extension.py).
- [grid_tree_stars.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_tree_stars.py).
- [indexed_cycle_blocks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_blocks.py).
- [indexed_cycle_geometry.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_geometry.py).
- [indexed_cycle_paths.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_cycle_paths.py).
- [indexed_eight_obstruction.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_eight_obstruction.py).
- [indexed_twelve_metrics.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/indexed_twelve_metrics.py).
- [involution_parity_model.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/involution_parity_model.py).
- [nb_m5_cross.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_m5_cross.py).
- [nb_m6_cross.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_m6_cross.py).
- [nb_moment_sdp.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nb_moment_sdp.py).
- [nine_cycle_simplex.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/nine_cycle_simplex.py).
- [opposite_boundary.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_boundary.py).
- [opposite_cycles.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_cycles.py).
- [opposite_leaf_maps.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_leaf_maps.py).
- [opposite_link_surfaces.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_link_surfaces.py).
- [opposite_long_cycles.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_long_cycles.py).
- [opposite_nine_cycles.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_nine_cycles.py).
- [opposite_root_squares.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_root_squares.py).
- [opposite_square_geodesics.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_square_geodesics.py).
- [opposite_square_overlap.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/opposite_square_overlap.py).
- [overlap_recognition.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/overlap_recognition.py).
- [partial_frame_metrics.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/partial_frame_metrics.py).
- [spectral_rank_checks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/spectral_rank_checks.py).
- [theta_divisibility.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_divisibility.py).
- [theta_incidence_stars.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_incidence_stars.py).
- [theta_incident_lines.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_incident_lines.py).
- [theta_line_margins.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_line_margins.py).
- [theta_profiles.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_profiles.py).
- [theta_star_margins.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_star_margins.py).
- [thin_fusions.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/thin_fusions.py).
- [verify_t10.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/verify_t10.py).
- [verify_thin_explicit.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/verify_thin_explicit.py).

**Stored certificates, tables and outputs**

- [apartment_failed_pairs.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/apartment_failed_pairs.txt).
- [frame_direction_rectangles.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/frame_direction_rectangles.txt).
- [grid_coupled_refutations.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_coupled_refutations.json).
- [grid_metrics.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_metrics.json).
- [grid_middle_refutations.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_middle_refutations.json).
- [grid_path_certificates.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_path_certificates.json).
- [grid_tree_refutations.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/grid_tree_refutations.json).
- [out_thin/thin_fusions.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/out_thin/thin_fusions.json).
- [overlap_recognition_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/overlap_recognition_output.txt).
- [rooted_grid_lines.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/rooted_grid_lines.txt).
- [theta_line_margins.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_line_margins.json).
- [theta_no_extension.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_no_extension.json).
- [theta_star_margins.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/theta_star_margins.json).
- [verify_t10_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/thin/verify_t10_output.txt).

### Root charts and opposite components

- [Opposite components and GO(2,4) uniqueness](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/README.md). 1. One-component recognition, checked again · 2. The C5-invariant class, reproduced · 3. New necessary conditions · 4. Elementary abelian 32-sheeted covers without the five-cycle · 5. What is still open.
- [Boundary reconstruction and joint outer-shell constraints](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_reconstruction.md). Reconstruction from the boundary metric · Exact Laplacian identities · Joint spectral and girth constraints.
- [Detecting outer components from the distance-three sphere](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_span.md). Proof · Reading a component size without its edges · Further reduction.
- [Exact component overlaps at collinear roots](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/collinear_components.md). Counting across a line · Three independent component labels · A rank constraint coupling all roots.
- [No 256-point opposite component](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/component_moment.md). The least eigenvalue required by the ambient octagon · The eigenvalue forced by 256 vertices.
- [Boundary obstruction for double covers of the classical opposite component](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/double_cover_boundary.md). Two lifts of one vertex · Exact count of the local possibilities · The symmetry exclusions.
- [A square in two sectors, or seven rows without sector labels](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/folded_cube.md). The two-sector square · Forgetting every sector label · Erasures in the classical matrix · Opposite components and an obstruction to proving existence by counting.
- [Detecting a grid by adjoining one inward line](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior.md). Enumerating a mark · Exact calculation · How many inward layers can be chosen? · Erasing one of the three root branches · Testing the first requirement of a mark · Coupling four failed pairs around an apartment · The fixed Ree–Tits folded matrix determines its leaf split.
- [Recognizing a root with three folded columns missing](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_erasures.md). Certifying one set of missing columns · Covering all triples.
- [Leaf inertia and an adjacent-root test](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_inertia.md). The two-root condition · A joint test using all five branches · Saturating the ambient negative index · Rank of the depth-five boundary · Two-column changes with the fine incidence fixed.
- [Folded incidence at two lines through a point](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_pencil.md). Reading a common point from the folded matrices · The exact partial rank · A family passing the original rank test at both roots.
- [An exact rank condition on the sibling matching](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_rank.md). The 78-dimensional subspace · Which ambient functions are constant on siblings? · The rank drop and a constraint on the next partition.
- [Two inertia bounds for the opposite graph](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/outer_inertia.md). Reserving directions in the ambient quadratic form · The 91-point ball · Two forced multiplicities in the outer graph · The connected square-free example.
- [A regular 16-sheeted trace component is impossible in GO(2,4)](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/PROOF.md). An unconditional spectral bound · Spectrum for a hypothetical 256-point component · Exhaustive cover calculation · Scope and remaining gap · Extension to every tower of four double covers.
- [Reproduce the regular 256-component exclusion](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/README.md). Independent verification · Nonregular double towers.
- [First stage of the regular 256-component exclusion, rerun](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/check_first_stage.md).
- [The girth cost of removing all grids through one root by re-pairing](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/root_grid_switch.md). Counting the short cycles · Attaining the bound.
- [Where GO(2,4) uniqueness stands, and the sibling obstruction](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/status.md). An obstruction on the bare outer graph · What happened to the elementary cover enumeration · Recognition and the boundary count · Regular 256-point components · Nonregular 256 covers with 2-group monodromy · Other constraints · Logical route to full uniqueness.

**Programs**

- [base.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/base.py).
- [boundary_reconstruction.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_reconstruction.py).
- [boundary_span.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/boundary_span.py).
- [c5_reproduce.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/c5_reproduce.py).
- [c5enum.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/c5enum.py).
- [check256_first_stage.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/check256_first_stage.py).
- [check_collinear_components.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/check_collinear_components.py).
- [check_mate_action.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/check_mate_action.py).
- [check_model.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/check_model.py).
- [component_moment.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/component_moment.py).
- [contracted_square_covers.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/contracted_square_covers.py).
- [double_cover_boundary.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/double_cover_boundary.py).
- [elem_fast.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_fast.py).
- [elem_run.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_run.py).
- [elem_search.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_search.py).
- [elem_setup.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_setup.py).
- [folded_cube.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/folded_cube.py).
- [geom.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/geom.py).
- [line_exterior.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior.py).
- [line_exterior_arm_counts.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_arm_counts.py).
- [line_exterior_erasures.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_erasures.py).
- [line_exterior_grids.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_grids.py).
- [line_exterior_inertia.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_inertia.py).
- [line_exterior_pencil.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_pencil.py).
- [line_exterior_rank.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_rank.py).
- [line_exterior_split.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_split.py).
- [outer_inertia.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/outer_inertia.py).
- [recog.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/recog.py).
- [base.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/base.py).
- [check_quotients.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/check_quotients.py).
- [check_terminal.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/check_terminal.py).
- [double_towers.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/double_towers.py).
- [finish.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/finish.py).
- [fours.cpp](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/fours.cpp).
- [orbits.cpp](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/orbits.cpp).
- [spectral.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/spectral.py).
- [towers.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/towers.py).
- [root_grid_switch.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/root_grid_switch.py).
- [sibling_check.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/sibling_check.py).
- [sibling_obstruction.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/sibling_obstruction.py).
- [stage3.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage3.py).
- [stage4.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage4.py).
- [verify_recognition.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/verify_recognition.py).

**Stored certificates, tables and outputs**

- [c5_reproduce_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/c5_reproduce_output.txt).
- [check256_first_stage_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/check256_first_stage_output.txt).
- [elem_fp0_summary.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_fp0_summary.json).
- [elem_fp1_summary.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_fp1_summary.json).
- [elem_fp1_switched_summary.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/elem_fp1_switched_summary.json).
- [line_exterior_arm_counts.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_arm_counts.json).
- [line_exterior_erasures.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/line_exterior_erasures.json).
- [regular256/double_towers_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/double_towers_output.txt).
- [regular256/first.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/first.txt).
- [regular256/four.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/four.txt).
- [regular256/result.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/regular256/result.txt).
- [sibling_obstruction_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/sibling_obstruction_output.txt).
- [sibling_stage3_fp1_switched.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/sibling_stage3_fp1_switched.json).
- [stage3_fp0.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage3_fp0.json).
- [stage3_fp1.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage3_fp1.json).
- [stage3_fp1_switched.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage3_fp1_switched.json).
- [stage4_fp0.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/stage4_fp0.json).
- [verify_recognition_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/octagon/verify_recognition_output.txt).

### Triple vectors and non-opposition

- [Non-opposite sets that lie in no line neighbourhood](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_note.md). A local model for the O(2) sets · Open.
- [Maximum sets of pairwise non-opposite points in finite generalized octagons](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/max_nonopposite_proof.md). Setup · Step 1: the ratio bound and what equality gives · Step 2: local lemmas · Step 3: the case analysis · Remarks.
- [Terwilliger algebra of the GO(2,4) collinearity graph at a point](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/terwilliger_note.md). T(x): Wedderburn decomposition · The centraliser algebra C and the 84-dimensional gap.
- [Triple intersection numbers for GO(2,4) and the vanishing Krein parameter](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_note.md). Literature · Computation · Which Krein parameter (`krein_convention.py`) · Triple orbits (`triple_orbits.py`) · Terwilliger algebra · Lines from the 'not opposite' graph (`line_cliques.py`, `ratio_bound_family.py`) · Not done · Summary.
- [The 60 extra triple relations of GO(2,4): exact form, and which ones hold in every GO(2,4)](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_relations_note.md). Background · 1. Exact form (`triple_relations.py`) · 2. Relations that hold in every GO(2,4) · 3. The other 46: where the octagon's own structure comes in (`triple_shapes.py`).

**Programs**

- [clique_certificate.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/clique_certificate.py).
- [escape_bk.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_bk.py).
- [escape_common.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_common.py).
- [escape_dual_orbit.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_dual_orbit.py).
- [escape_local.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/escape_local.py).
- [go24_triple_lp.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/go24_triple_lp.py).
- [krein_convention.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/krein_convention.py).
- [line_cliques.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/line_cliques.py).
- [max_set_all_orders_checks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/max_set_all_orders_checks.py).
- [max_set_checks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/max_set_checks.py).
- [max_set_general_checks.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/max_set_general_checks.py).
- [ratio_bound_family.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/ratio_bound_family.py).
- [terwilliger_wedderburn.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/terwilliger_wedderburn.py).
- [triple_orbits.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_orbits.py).
- [triple_relations.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_relations.py).
- [triple_shapes.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_shapes.py).
- [triple_zero_proofs.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/triple_zero_proofs.py).

**Stored certificates, tables and outputs**

- [go24_triple_lp_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/go24_triple_lp_output.txt).
- [krein_convention_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/krein_convention_output.txt).
- [out_escape/escape_bk_lines_min25.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_lines_min25.json).
- [out_escape/escape_bk_lines_min25_log.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_lines_min25_log.txt).
- [out_escape/escape_bk_lines_min25_sets.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_lines_min25_sets.txt).
- [out_escape/escape_bk_points_min15.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_points_min15.json).
- [out_escape/escape_bk_points_min15_T2.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_points_min15_T2.json).
- [out_escape/escape_bk_points_min15_T2_log.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_points_min15_T2_log.txt).
- [out_escape/escape_bk_points_min15_log.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_points_min15_log.txt).
- [out_escape/escape_bk_points_min15_sets.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_bk_points_min15_sets.txt).
- [out_escape/escape_dual_orbit.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_dual_orbit.json).
- [out_escape/escape_dual_orbit_log.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_dual_orbit_log.txt).
- [out_escape/escape_local.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_local.json).
- [out_escape/escape_local_log.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_escape/escape_local_log.txt).
- [out_orbits/clique_certificate_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/clique_certificate_output.txt).
- [out_orbits/line_cliques_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/line_cliques_output.txt).
- [out_orbits/max_set_all_orders_checks_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/max_set_all_orders_checks_output.txt).
- [out_orbits/max_set_checks_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/max_set_checks_output.txt).
- [out_orbits/max_set_general_checks_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/max_set_general_checks_output.txt).
- [out_orbits/ratio_bound_family_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/ratio_bound_family_output.txt).
- [out_orbits/terwilliger_modules.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/terwilliger_modules.csv).
- [out_orbits/terwilliger_wedderburn_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/terwilliger_wedderburn_output.txt).
- [out_orbits/triple_orbit_vectors.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_orbit_vectors.csv).
- [out_orbits/triple_orbits.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_orbits.json).
- [out_orbits/triple_orbits_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_orbits_output.txt).
- [out_orbits/triple_relations.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_relations.csv).
- [out_orbits/triple_relations_long.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_relations_long.csv).
- [out_orbits/triple_relations_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_relations_output.txt).
- [out_orbits/triple_shapes_233.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_233.csv).
- [out_orbits/triple_shapes_234.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_234.csv).
- [out_orbits/triple_shapes_244.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_244.csv).
- [out_orbits/triple_shapes_333.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_333.csv).
- [out_orbits/triple_shapes_334.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_334.csv).
- [out_orbits/triple_shapes_344.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_344.csv).
- [out_orbits/triple_shapes_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_shapes_output.txt).
- [out_orbits/triple_zero_proofs_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/triple/out_orbits/triple_zero_proofs_output.txt).

### Parameter-family comparisons

- [The Ree-Tits family GO(q, q²): what carries over from q = 2 to q = 8](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/family_note.md). Flags (`hecke_family.py`) · Triples (`triple_family.py`) · Triples: exact tree counts (`tree_counts.py`, `triple_tree_family.py`).

**Programs**

- [hecke_family.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/hecke_family.py).
- [tree_counts.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/tree_counts.py).
- [triple_family.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/triple_family.py).
- [triple_tree_family.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/triple_tree_family.py).

**Stored certificates, tables and outputs**

- [out/hecke_family_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/out/hecke_family_output.txt).
- [out/triple_family.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/out/triple_family.csv).
- [out/triple_family_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/out/triple_family_output.txt).
- [out/triple_tree_family.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/out/triple_tree_family.csv).
- [out/triple_tree_family_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/family/out/triple_tree_family_output.txt).

### Chamber algebra and flag families

- [The orbital algebra of 2F4(2)' on the 8775 flags of GO(2,4)](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/flag_note.md). Question · What is known · What this says · What rests on what · GAP check (22 Nov 2026).
- [Maximum flag families in O(2)](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/max_family_note.md). Exact argument for every octagon of order (2,4).

**Programs**

- [flag_mixed_ilp.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/flag_mixed_ilp.py).
- [flag_scheme.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/flag_scheme.py).
- [flag_structure.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/flag_structure.py).
- [go24_common.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/go24_common.py).
- [o2_build.py](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/o2_build.py).

**Stored certificates, tables and outputs**

- [out/flag_intersection_numbers.csv](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/out/flag_intersection_numbers.csv).
- [out/flag_scheme.json](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/out/flag_scheme.json).
- [out/flag_scheme_output.txt](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/3f38431c0df9cace560075bd437b0e20c8343c2e/flags/out/flag_scheme_output.txt).

### Archived supporting material

- [Non-opposition and collinear-triple archive](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/8d9480055f40cd5ba92e87b170052d5efad02500/octagon-regular-256-exclusion/generalized-octagon-research.zip). Contains the recurrence, proof, point-model check, clique enumerator and its graph input.
- [Six experiments archive](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/8d9480055f40cd5ba92e87b170052d5efad02500/octagon-regular-256-exclusion/octagon-expansion-experiments.zip). Contains the trace-word proof of the full $(2,2,2)$ triple vector, checks for thin-copy overlaps, packing, Smith factors, flag families and a separate Cayley problem.
- [Regular-cover reproduction instructions](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/8d9480055f40cd5ba92e87b170052d5efad02500/octagon-regular-256-exclusion/README.md). The binary orbit data and cyclic-cover records support the historical 256-component exclusion.

### Remaining repository areas

| Directory | Tracked files | Scope |
|---|---:|---|
| [code](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/code) | 2 | ATLAS orbital tables and independent cross-checks. |
| [data](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/data) | 6 | Model generators, structure constants, Krein and fusion data. |
| [docs](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/docs) | 2 | Literature and orbital-algebra notes. |
| [drgfusion](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/drgfusion) | 10 | General distance-regular tables and fusion sweeps. |
| [fusion](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/fusion) | 19 | Symbolic fusion proofs and near-polygon comparisons. |
| [gap_runs](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/gap_runs) | 15 | Recorded GAP character, flag and maximal-subgroup calculations. |
| [packing](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/packing) | 3 | Dual radius-one packing bounds and an explicit classical packing. |
| [qpoly](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/qpoly) | 3 | Tests for Q-polynomial orderings. |
| [search](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/search) | 136 | Fixed-group, primitive, Cayley, distance-regular and strongly regular graph searches. |
| [smith](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/smith) | 2 | Opposition-matrix Smith computations for the known example. |
| [tits1755](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e/tits1755) | 67 | Classical group actions, cosets, structure constants, character tables and exact cross-checks. |
