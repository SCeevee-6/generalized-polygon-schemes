# A binary rank test and an orbit reconstruction from five signed middle tables

Let the five lines through a point $p$ of a generalized octagon of order
$(2,4)$ be $L_0,\ldots,L_4$. In branch $i$ of the incidence tree from $p$,
write $U_i$ for the 16 points at depth four, and $G_i$ for the 64 lines at
depth five. Each $g\in G_i$ has a parent $u(g)\in U_i$ and two children
at depth six, which we distinguish by a bit. For an opposite point $x$,
write $g_i(x)$ for the line on the unique geodesic from $p$ to $x$ beginning
with $L_i$ at depth five. There is exactly one such geodesic per first
line. The five last lines on these geodesics induce five perfect matchings
on the 1,024 opposite points. Write $T_jx$ for the mate in matching $j$.

## Reading a mate from two middle labels

For $i\ne j$, $g\in G_i$, and $v\in U_j$, the signed table at root $L_i$
determines $M_{ij}(v,g)\in G_i$ and a child bit $s_{ij}(v,g)$.
Indeed $G_i$ consists of the two middle sectors away from $p$ on $L_i$.
In the sector of $p$, $v$ is a signed middle. There is exactly one row
containing $v$ and $g$, by the complementary middle/signed-middle margin.
Its other noncentral middle is $M_{ij}(v,g)$, and its sign at $g$ is
$s_{ij}(v,g)$. For fixed $v$ the mate map is an involution swapping the
two noncentral sectors. Labels must refer to the same tree from $p$ in
all five charts. They may be renamed consistently.

Put $g=g_i(x)$ and $v=u(g_j(x))$. The last line of the $j$-geodesic to
$x$ is the exterior row just described at $L_i$. Its noncentral leaves
are $x$ and $T_jx$. Hence
$$
 g_i(T_jx)=M_{ij}(v,g),\qquad g_j(T_jx)=g_j(x).
$$
The geodesic in branch $i$ to $x$ uses child $s_{ij}(v,g)$ of $g$,
independently of the choice of $j\ne i$. Each $(g,v)$ names exactly
one opposite point. The named row has just one end using $g$; conversely
that end projects to $v$ in branch $j$. In particular the 1,024 opposite
points have distinct projections even to $(g_i,g_j)$ for every pair
of directions.

## Full rank over the binary field at every point

Introduce one binary unknown $b_i(u)$ for each of the 80 points in the
sets $U_i$. For every mate pair form the equation
$$
 b_i(u(g))+b_i(u(M_{ij}(v,g)))=b_j(v).
$$
**The $10,240$ equations have binary rank 80.** Coefficients use only
the two noncentral middles and the central signed middle of a row.
Evaluating the equations does not require its two noncentral signs,
its leaves, a regular action, or a grid.

For a solution evaluate $B(x)=(b_i(u(g_i(x))))_{i=0}^4$ on the opposite
shell. Crossing a $j$-edge adds $B_j(x)$ to all the other coordinates
and retains $B_j(x)$. Identify the five bits with six bits modulo
simultaneous complementation by taking the differences from a reference
bit in position six. The five moves now swap position six with one of
the other positions. Thus the image of any connected outer component is
an entire $S_6$ orbit. The fibres over this orbit have equal size because
each word in the moves is a permutation of the component. For minimum
weight zero, one, two or three among the two complementary representatives,
the orbit sizes are $1,6,15,10$, respectively. Every outer component has
size 512 or 1,024 by the [component theorem](component_moment.md).
Only the singleton orbit divides either size. Thus $B(x)=0$ everywhere.
Every $u$ occurs on an opposite geodesic, so the solution is zero.

## Complete orbits of opposite-point coordinates

On a pair $(g,h)\in G_i\times G_j$, a $j$-edge replaces $g$ by
$M_{ij}(u(h),g)$ and an $i$-edge replaces $h$ by $M_{ji}(u(g),h)$.
Their union partitions the 4,096 pairs into alternating cycles.
The occupied pairs form a union of whole cycles and cover every slot
$(g,u(h))$ and $(u(g),h)$ exactly once. On a $j$-edge the inferred
child at $h$ must stay fixed, and the analogous requirement holds on
an $i$-edge. An occupied cycle of length eight contracts along one of
its two matchings to a square, giving a nine-tip grid by the
[folded square theorem](folded_cube.md). Thus every occupied cycle in
a grid-free octagon has length at least twelve (alternation and the
two root-sector bits give divisibility by four).

There is a stronger test before choosing any common leaf partitions.
Enumerate five-tuples $(g_0,\ldots,g_4)$ for which, for each $i$, the four
values $s_{ij}(u(g_j),g_i)$ agree. Join a tuple to its five mates by the
formula above. If even one move leaves the enumerated set, the entire
connected piece containing the tuple is unusable. A true outer component
is a whole closed piece: the coordinate map is injective, and every
move is forced. It has size 512 or 1,024 and uses each ordered slot
$(g_i,u(g_j))$ at most once. The union of the selected pieces must cover
every slot. For each $j$-edge of a chosen piece, adjoin a new line with
its two ends and the inferred depth-six child of $g_j$. This recovers
all missing incidences once the pieces are selected. Checking degrees
and girth on the resulting graph is sufficient: a connected biregular
incidence graph of these sizes and girth sixteen attains the generalized
octagon tree bound. Equivalently, from each flag the two depth-seven
nonbacktracking trees away from that flag are disjoint and exhaust all
4,680 vertices. From either end, every vertex is within eight steps.

## A synthetic pencil and the missing five-way condition

The [verifier](middle_pencil_orbits.py) constructs five aligned signed
tables and gives a separate occupied set for each of the ten pairs.
At every root the 2,048 middle triples are distinct and fall into 64
components on 32 faces each. All six ordered signed margins hold.
Whenever two triples share a middle pair, their two other middles
have different depth-three parents. In particular the direct
[eight-output repeat obstruction](../thin/opposite_leaf_maps.md) is
absent from these prescribed ancestor assignments. All ten pair covers
pass the signed edge and slot checks. Each uses one 16-cycle and 21
48-cycles. Thus these particular pair requirements, even at all ten
pairs of a pencil, do not force an occupied eight-cycle.

The full binary rank test excludes this witness. Its rank is 77. In the
labelling of the verifier the three bits of the within-side index of the
parent give independent solutions. This witness concerns the stated
pair tests. Its signed cross matrices also fail the earlier spectral
bound, so it does not settle sufficiency after imposing all the
single-root conditions. In the Ree–Tits model the rank is 80, and at
all ten pairs through the test point, 128 of the 512 eight-cycles
are occupied. General grid existence remains open.

    OPENBLAS_NUM_THREADS=1 python octagon/middle_pencil_orbits.py --model-control

## Exhaustive completion of the two pencils

The [orbit enumeration](middle_pencil_completion.py) forms a five-partite
graph on the 128 signed depth-five lines per branch. A pair of signed
vertices from different parts is compatible when the unsigned lines and
their parent labels predict both signs. Enumerate its five-cliques and
remove any tuple with a missing neighbour until the remaining set is
closed. No choice of rows at depths seven or eight enters this step.

For the synthetic example there are 2,097,152 sign-compatible tuples
and no closed component. For the aligned signed pencil at point zero of
Ree–Tits, 360,448 tuples leave 64 closed components of 512. Exactly 512
pairs of components cover every ordered slot. Of the 64 individual
halves, 32 pass the girth test with the inward tree attached. Exactly
16 pairs give the full degrees and girth at least sixteen when combined.
One is the original labelled point set. All sixteen give the classical
isomorphism type by the occupied eight-cycles. These counts keep the
inner tree and all five charts labelled. In particular the checks
distinguish a pairwise cover from a common set of opposite points.

    OPENBLAS_NUM_THREADS=1 python octagon/middle_pencil_completion.py --model-control
