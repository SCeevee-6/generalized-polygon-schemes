# Uniqueness of the generalized octagon of order (2,4) by counting marked apartments

21 December 2026. Computer-assisted proof for independent review.

**Theorem.** Every generalized octagon of order $(2,4)$ is isomorphic to the Ree–Tits octagon.

The new step proves that some pair of opposite lines has a seventh point in the sense of [the opposite-line construction](opposite_seed.md). The [grid calculation](grid_path_closure.md) then gives a suboctagon of order $(2,1)$, so the Main Theorem of [B. De Bruyn, *Discrete Mathematics* 338 (2015), 2125–2142](https://doi.org/10.1016/j.disc.2015.04.022) applies. Sections 1–5 prove the new step. Section 6 details the remaining implications.

The key is to count an apartment together with **one additional line, retaining the three complete distance vectors of its points**. We count this same object by completing the paths between a pair of opposite points and by completing the paths between a pair of opposite lines. It is important to retain which distances occur together on a single point of the additional line.

The calculation uses no symmetry hypothesis on the octagon, no parity assumption on traces, no opposition rank bound and no model data. Two finite checks are needed, one for the seventh point and one for the grid. The example checks are separate. A [second verification in C++](apartment_direct.md) gives a direct weighted count for the first step and tests all 19,683 labelled grid assignments for the second. The two implementations share the mathematical argument and the discovery data.

## 1. Two ways of sampling the same apartment

Write $d$ for point-graph distance. The incidence graph has girth 16 and diameter eight, with degrees five at points and three at lines. Thus a nonbacktracking walk of at most eight edges is geodesic, uniquely so through seven. Between opposite vertices every first edge starts exactly one geodesic to the other vertex. The distance layers of points about a point have sizes $1,10,80,640,1024$ by branching and division by five at the last layer. There are 1,755 points and 2,925 lines. Each line has 2,048 opposite lines by the dual count. On a three-point line the distances to any point are $h,h+1,h+1$ in some order, with $0\le h\le3$. This follows from the unique nearest point.

An apartment is a simple incidence 16-cycle. Mark it by ordering its eight points $v_0,\ldots,v_7$ cyclically, including a choice of starting point and direction. The lines between them are determined. Consider the following two uniform experiments.

* **Point diagram.** Take an ordered opposite point pair $(v_0,v_4)$. Its five paths have three internal points each. Choose an ordered pair of distinct paths, and follow the first out and the second back.
* **Line diagram.** Take the ordered opposite lines $v_7v_0$ and $v_3v_4$. Of their three paths choose two in order. The first path gives $v_0,v_1,v_2,v_3$ going out. The second gives $v_7,v_6,v_5,v_4$ going out.

The interiors of different geodesics are disjoint by girth. Both procedures are bijections from the indicated data to the marked apartments, since the endpoints and both paths can be read off the marked cycle. In particular the two counts are
$$
           1755\cdot1024\cdot20=2925\cdot2048\cdot6=35\,942\,400.
$$
When labelling the whole diagrams we take the unused paths in uniformly random order as well. This permits the use of path permutations in averaging. On the line side, exchange of the two end lines is also measure-preserving.

For any ambient line $H$ record the multiset
$$
             \tau(H)=\big\{\!\big\{ (d(p,v_i))_{i=0}^7:p\in H
                                   \big\}\!\big\}.
$$
The line $H$ may be a line of the apartment. The expected number of lines of each type $\tau$ must be the same in the two experiments.

## 2. The hypothesis to be contradicted

For opposite lines $A,B$, write the three paths in line notation as
$$
             A,U_j,C_j,V_j,B\qquad (j=1,2,3).
$$
Their consecutive intersection points are $a_j,l_j,r_j,b_j$. The spare points on $U_j,C_j,V_j$ are $u_j,t_j,w_j$, respectively. Put
$$
                          S=\{u_1,u_2,u_3,w_1,w_2,w_3\}.
$$
A seventh point has distance three from all six members of $S$. Suppose **every** opposite-line pair has no seventh point. We will exclude just those point profiles on the line diagram. No exclusions of this kind are made on the point diagram.

For background on the metrics, the core points in either diagram have their distances along the paths. The shortest displayed walks between core points have incidence length at most eight. All missing third points and their distances may be filled in using the rule $h,h+1,h+1$. Equivalently use the point Gram matrix $G_{ab}=(-2)^{4-d(a,b)}$. For completeness, if $C$ is point adjacency, the intersection array is $\{10,8,8,8;1,1,1,5\}$ by projection and girth. It gives $CG=-5G$. The distance matrices are $I,C,C_2=C^2-C-10I,C_3=(C-I)C_2-8C,C_4=\mathbf1\mathbf1^t-I-C-C_2-C_3$. On the image of $G$ they act by $1,-5,20,-80,64$, respectively. Hence $G^2=360G$, so $G$ is positive semidefinite. The sum of the three vectors on a line has squared norm $3\cdot16-6\cdot8=0$. This proves the use of negative sums to fill in the third vectors in the two existing diagram enumerators.

## 3. Necessary local equations

A named point profile gives the distances of one observer point to all named points of a diagram. A named line profile is an unordered triple of named point profiles, with multiplicity. The point diagram has 17 core points and 20 spare points. The line diagram has 12 core points and nine spare points. Neither observer has to lie outside the diagram.

Average over the uniformly labelled diagrams of each kind. Introduce the expected **count per named profile** for each orbit of profiles under path permutations, also allowing end reversal on the line side. Write $X_p$ for a point count and $Y_L$ for a line count. Equalities under relabelling follow by changing the labelling in the sample space. In particular there is no division by the size of a stabilizer in the definition of a count. Every variable belongs to $[0,2925]$. The profile of the first point endpoint has count one. Its orbit is the first column in the program.

Fix one representative point profile $p$ per orbit. Write $m(p,L)$ for the multiplicity of $p$ in a named triple $L$. Sum over **all named triples containing this representative**, using their orbit variables. Counting incident lines gives
$$
                 \sum_L m(p,L)Y_L=5X_p .
$$
For a named vertex $a$ of the incidence graph, let $p(a)$ be the incidence distance indicated by the profile. At a named point this is twice its profile entry, and at a named line it is one plus twice the least entry on it. Let $h(L,a)$ denote the incidence distance from the observer line to $a$. It is $1+\min_{q\in L}q(a)$ unless $a$ is the observer line itself. This exceptional case occurs precisely when $a$ is a line and all three values $q(a)$ are one, in which case $h(L,a)=0$. When $0<p(a)<8$ there is a unique inward line at the observer towards $a$. Consequently
$$
             \sum_{L:h(L,a)<p(a)}m(p,L)Y_L=X_p .
$$
This also counts an incident target line at distance one correctly. On the line diagram the checker uses only named **points** as targets of the inward test. On the point diagram it uses both kinds of targets. Identical equations can be omitted.

### Why the enumerations cover all cases

Here are the filters used by [the checker](apartment_compatibility.py). Each only removes impossible profiles. It is harmless if some surviving profiles cannot occur.

1. On an apartment, successive point distances differ by at most one and cannot both be zero. The spare entry is forced to be $a-1$ for two equal entries $a$, or the larger entry otherwise. Check triangle inequalities including incidence distances to the named lines. At a corner below opposition, the two cycle lines cannot both lead inward.
2. For any four incidence vertices form the three sums of distances over pairings. If the sum of the two smallest is below 16, the two largest agree. Indeed a shortest cyclic tour then has length below 16 and its geodesic legs have tree support. Each tree edge is traversed at least twice, so the tree has at most seven edges and its distances agree with ambient distances. The two largest pairing sums agree in a tree. The apartment filter applies this to the observer and three named vertices.
3. For opposite point endpoints use [the point enumeration](apartment_trace_counts.py), functions `apartment_profiles` and `point_profiles(uniform_parity=False)`. For fixed endpoint distances sort the five internal triples of distances, allowing repetitions. Every pair of arms must give an allowed apartment. At an endpoint at point distance one to three exactly one of its five incident lines is inward. Equivalently, precisely one first point on the arms has distance at most that of the endpoint. Expand all permutations. The two parity filters in the older program are switched off. If the first point is closer it gives the inward direction, and if it is equally far the spare point gives that direction.
4. On the line side [the 21-point enumeration](theta_profiles.py) uses the line rule at both ends and the same successive-distance rule along the arms. It excludes exactly the seventh-point condition of §2 before the triangle and inward tests. The latter require all point triangle inequalities and at most one known inward line through each named point below opposition.
5. Given two profiles on a prospective observer line, the third is forced coordinate by coordinate. Check that the first two differ by at most one and that the third profile occurs. On the point side [`line_places`](apartment_trace_counts.py) also tests distances to the named incidence vertices. From an observer line at incidence distance one through seven, exactly one of its three points is one step nearer the target. At distance eight all three are nearer. The coincident-line case is recognized by all three distances being one. The line side uses [`line_types`](theta_incident_lines.py).
6. A point profile can occur only if five triples containing it cover each required inward target exactly once. The programs `supported` and `unsupported` test this by covering the set of targets with disjoint inward sets, permitting empty sets and repeated choices. If some target remains, the algorithm tries each available set covering the first remaining target. Iterate deletions and discard triples using deleted profiles. A real star survives every iteration. Indeed the five actual incident triples are available initially, and as long as the profiles of actual points are retained, these same triples remain available. On the point side a deleted representative is retained as a variable with degree equation $5X_p=0$.

On the point side it suffices to generate triples with a distinguished occurrence of a representative. Any actual triple can be so relabelled. The other two profile indices are taken in sorted order, and the multiplicity above accounts for repeated equal profiles. To identify the orbit of a triple, `line_orbits` tries all six orders of the observer points. For each order it sorts the five arms, keeping the three rows of each arm together. The end entries are included separately. The keys use at most 21 base-five digits per arm, within a signed 64-bit integer. On the line side [`geometry`](theta_line_margins.py) lists the named triples and explicitly acts by all twelve relabellings.

## 4. Equating the two counts

For a point-diagram line orbit $L$ let $s_L$ be its number of named triples. Choose one representative. Let $m_\tau(L)$ be the number of the 20 ordered path pairs giving type $\tau$ on this representative. This number is independent of which representative was chosen. For a named triple $L'$ of the line diagram read the fixed path pair of §1. Write $t(L')$ for the resulting pattern. Because the three arms have uniform labels, the first two are a uniform ordered pair.

The equality in §1, multiplied by 20, now reads
$$
    \sum_{L\text{ orbit}} s_L m_\tau(L)Y_L
            -20\sum_{L'\text{ named}:t(L')=\tau}Y_{L'}=0.                \tag{1}
$$
The two $Y$ families are separate. Both sides count lines relative to an ordered cycle. Only the three observer points are unordered. For example, replacing each column by its minimum would discard the correspondence between the eight positions in any one row.

The program computes $3s_L$ by summing $m(p,L')$ over triples in the orbit containing each representative $p$, weighted by the size of the orbit of $p$. Indeed each named triple has three point positions. The audit additionally recomputes the left coefficients of (1) by applying all 20 restrictions at every such pointed triple, checking the resulting matrix against three times the first computation. Pattern keys concatenate three sorted base-five words of length eight, so are smaller than $5^{24}<2^{63}$.

## 5. An integer contradiction

The complete system $Az=b$ uses the following sizes.

| Quantity | Point diagram | Line diagram |
|---|---:|---:|
| Named point profiles before the point-side star deletions, or after the line-side deletions | 44,205 | 753 |
| Point variables | 1,129 | 78 |
| Surviving point orbits | 1,022 | 78 |
| Line variables | 22,822 | 824 |
| Degree and inward rows | 13,076 | 631 |

There are 1,424 further rows from (1) and one normalization row. Thus $A$ has 15,132 rows and 24,853 columns, and $b$ is the first coordinate vector. All entries are integers. The [certificate](apartment_compatibility.json) is a JSON object whose `weights` field is a list $y$ of 15,132 integer row multipliers in program order. It gives
$$
  b^t y=50\,000\,000\,000,\qquad
  \sum_j\max(0,(A^ty)_j)=292\,102 .
$$
If a solution came from an octagon, the count bounds of §3 would imply
$$
  50\,000\,000\,000=y^tAz\le2925\cdot292\,102
            =854\,398\,350,
$$
a contradiction. Therefore there is an opposite-line pair admitting a seventh point.

For discovery one can add a nonnegative artificial variable to the first equation to account for missing mass and minimize it, then use the dual multipliers. The search also used symmetry under reversing the point endpoints. Only the displayed integer inequality on the original system matters for the proof. The checker builds the rows from scratch, multiplies and sums with Python integers, and never calls an optimizer. The norm of a numerical residual and the status returned by a solver have no role in the check.

## 6. From the seventh point to recognition

We give the details of the interface with the [grid argument](opposite_seed.md) so that the exact condition forced in §5 is explicit.

**A grid.** The six points of $S$ have mutual distance three, as do the three $t_j$. Also $d(t_j,u_i)=d(t_j,w_i)$ equals two for $i=j$ and four otherwise. These follow by the core distances and negative line sums in §2, equivalently by the 21-by-21 computation in `seed_distances`. The six vectors sum to the sum of the three $t_j$, by taking line sums along the arms. Pairing with the seventh point gives $-12$ on the latter sum. The possible distance multisets are $1,3,3$ and $1,1,2$. The second is impossible by the mutual distances of the $t_j$.

For two points at distance three, the unique point at distance two from both is the third point on the middle line of their geodesic. Indeed the three geodesic lengths in incidence distance are $6,4,4$, and their union is a tree by girth. In particular at most two mutually distance-three points can be at distance two from any one point, since their paths must start on the same line and use distinct next points.

Let the seventh point be adjacent to $t_i$. The third point of their line is at distance two from both other tips, so it is on the middle line $M$ of their geodesic. Hence all three $t_j$ are at incidence distance three from $M$ with distinct projections. The two projections of the other tips on $M$ are the points of their geodesic on $M$. Its third point is the projection of $t_i$, since $t_i$ has distance three from both other tips. The joining line at $t_j$ is different from $C_j$ because $l_j,r_j$ are at distance four from the other tips. Also $M$ differs from $A$ and $B$, which have incidence distance five from each $t_j$. The three rows $A,B,M$ and columns $C_1,C_2,C_3$ are now at line distance two across the two families. Each uses its three different points for the three connections. Within a family the lines are opposite by the nonbacktracking paths through a line of the other family. The unused points on the nine joining lines form a grid of nine mutually distance-three tips, by the same six-point computation on each pair of rows. Each row and each column is a center of the corresponding three tips, meaning a line at incidence distance three from each.

**A centered transversal.** The nine tip vectors sum to zero, since their squared sum is $9\cdot16-9\cdot8\cdot2=0$. On a line through a tip let $a,b$ count geodesics to the other tips via the two other points. Those points see the remaining tips at distances $2,3,4$ with counts $a,b,8-a-b$ or the swapped counts. Pairing with the zero sum gives $a=b$, and the preceding middle-line fact gives $a\le2$. Two targets through the same next point give a centered triple, and conversely. The joining line accounts for the four row and column companions. The four other targets therefore use either one other line with two through each point or two other lines with one through each point. Each additional centered triple must be a transversal, since a row or column already has its full complement of three tips.

Assume there is no centered transversal. Then there are three possible matchings of the four other targets at each tip. The [short-path verification](grid_path_closure.md) covers all $3^9$ assignments up to relabelling. To spell out its initial data, for a pair $x,y$ off a common row and column, the two next points towards one another determine the middle line. If the partners of $y$ at $x$ and $x$ at $y$ coincide, the third point of this line would have three tips at distance two. Otherwise the third point has distances two to $x,y$, four to the two partners and three to all other tips, by the line rule. Along with the nine tips and their six used neighbors each, this gives 81 distinct distance profiles and 51 full lines. The program allows identifications among new labels when forced paths are inserted. It rejects a triple of lines only by metric necessities, including the four-vertex test of §3. The exhaustive replay gives

| Obstruction | Orbits | Assignments |
|---|---:|---:|
| Coincident partners | 252 | 14,179 |
| Inconsistent initial lines | 96 | 4,698 |
| Inconsistent after forced paths | 26 | 806 |
| Total | 374 | 19,683 |

Thus a centered transversal exists. At each of its tips the other transversal there is centered too, by the direction counts. The six transversals correspond to permutations of three symbols. Their intersection graph is $K_{3,3}$ by permutation parity, so all six are centered.

**The thin suboctagon.** There are twelve distinct center lines and two joining lines per tip. The 36 neighbors thus used are distinct, since tips are mutually at distance three. A center contains no tip, by its three projections, and each neighbor lies on its tip line and its assigned center. These exhaust the places on the 30 full lines. Suppressing the 45 points of degree two gives a connected simple cubic graph of girth at least eight. The two depth-three trees growing away from any edge are disjoint and exhaust its $2(1+2+4+8)=30$ vertices. Every vertex is nearer one end of each edge, since both paths of length at most four to the ends are geodesic by girth. Thus parity of distance from a fixed vertex gives a bipartition. The diameter is at most four and a radius-three ball has only 22 vertices. Girth above eight would require a radius-four tree with 46 vertices. Subdivision restores girth 16 and diameter eight. In particular a vertex lies within three steps of an endpoint of any edge, and two edges have opposite-part endpoints at distance at most three. We have a full suboctagon of order $(2,1)$. De Bruyn's theorem proves the assertion.

## 7. Reproduction

From the repository root with Python 3.10 or later, NumPy, SciPy and assertions enabled, run both universal checks.

~~~sh
python3 thin/apartment_compatibility.py --audit
python3 thin/grid_path_closure.py
~~~

Alternatively [the direct replay](apartment_direct.md) uses C++ and a plain text weight table. It scores 2,110,720 and 8,982 named line profiles respectively, and checks each labelled grid assignment.

For optional controls on the supplied example run

~~~sh
python3 thin/apartment_compatibility.py --model
python3 thin/grid_path_closure.py --control
python3 thin/check_opposite_seed.py
python3 exterior/reversal.py --model
python3 exterior/transport.py --model
python3 exterior/check.py --model
python3 exterior/verify.py --model
~~~

The positive control in the new checker verifies the point equations and compares the common distribution with direct counts on all 20 ordered choices in one point diagram. The example itself has seventh points, so its counts do not satisfy the restricted line-side hypothesis. The [log](apartment_compatibility.log) separates the certificate and grid exclusions from the controls.

In particular the [line triple statistic](../exterior/GO24-reversal.md) is 24,576 on each line by recognition and the separate enumeration of all 2,925 model lines. Likewise the [verified model solution of (11)](../exterior/GO24-transport.md) transfers along an isomorphism, hence gives eigenvalue one in [the support operator](../exterior/GO24-support.md). Neither model calculation is needed to force the seventh point.
