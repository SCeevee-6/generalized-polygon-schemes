# A square in two sectors, or seven rows without sector labels

At a line root, one square in the projection of the folded matrix onto
two true sectors forces Ree–Tits. Without sector labels, seven rows and
nine columns arranged as the three faces at one corner of a cube suffice.
Both assertions apply to arbitrary GO$(2,4)$. They give a recognition
proof using only short geodesics once the configuration has been found.

## The two-sector square

Let $L$ be the root. Choose two of its three points $q,q'$. Retain the
256 depth-six lines (folded columns) in each of their sectors. Each
exterior row is an edge between its columns in the two sectors. The
result is a simple 8-regular bipartite graph. In fact two rows on the
same two columns would yield a cycle of at most eight incidence edges
by passing through the associated leaves or their inward lines.

Let $u_0,u_1,u_2,u_3$ be a square in this graph. Write $r_j$ for the
exterior line between $u_j$ and $u_{j+1}$, with indices modulo four.
At each $u_j$ the two incident rows must use **different** leaves.
Indeed the circuit in the fine graph has length $8+2s$, where $s$
is the number of columns that change leaves. Its four exterior lines
are distinct, and the four columns have disjoint pairs of leaves, so
it is simple. Girth sixteen gives $s=4$. The four $u_j$ and four
$r_j$ alternate around an apartment.

In particular $u_0,u_2$ are opposite. Two of their three geodesics
run through $u_1,u_3$. Their third geodesic starts and ends on the
unused points of $u_0,u_2$, namely their inward depth-five parents.
These parents have incidence distance six. Both are four incidence
edges below $q$, so their tree path via their lowest common ancestor
has length at most eight and is geodesic. It must be the unique
length-six path. Its midpoint is a depth-two line $M$ through $q$.
Interchanging parities gives a depth-two line $N$ through $q'$ for the
other opposite pair. The last connection is $M,q,L,q',N$.

The row centers $u_0,u_2,N$ and column centers $u_1,u_3,M$ now give a
grid. At each $u_j$ the attachments are its two different leaves and
its parent. At $M$ and $N$ they are their two different tree children
and their root-side point. The [grid theorem](../thin/grid_path_closure.md)
and De Bruyn's [suboctagon theorem](https://doi.org/10.1016/j.disc.2015.04.022)
identify the octagon. In the [indexed-cycle formulation](../thin/opposite_cycles.md),
the square is a four-cycle of $J_{M,N}$. The square in the projected
matrix recovers the two indices.

## Forgetting every sector label

Take seven exterior rows $r,x_1,x_2,x_3,y_{12},y_{13},y_{23}$.
Require nine distinct columns, one on each edge of the three squares
$r,x_i,y_{ij},x_j,r$. Here a column on an edge means that both endpoint
rows contain that column. This is the ordinary cube with one vertex
and its three incident edges omitted, with surviving vertices as rows
and surviving edges as columns.

Color a column by its actual root sector. The three columns at $r$
have three different colors, which we name $1,2,3$ in order. At $x_i$
the two columns toward $y_{ij}$ and $y_{ik}$ have the remaining two
colors. They either use $j,k$ in that order or swap them. If both $x_i$
and $x_j$ swap, the two columns meeting $y_{ij}$ have the same third
color, impossible at an exterior row. At most one $x_i$ swaps.
Two unswapped indices $i,j$ give a square using just colors $i,j$.
The preceding proof applies, regardless of any incidences outside the
specified nine columns.

## Erasures in the classical matrix

In the model the 1,536 folded eight-cycles are all two-sector squares,
512 per sector pair. Join two exterior rows when they are consecutive
at a column on one of these cycles. The [verifier](folded_cube.py)
checks that the resulting graph splits into **256 vertex-disjoint
ordinary cubes**, giving all 2,048 rows. It checks all twelve different
column labels on the edges of each cube and that each column occurs in
four cubes.

If only one row of a cube is erased, omit that vertex. If only one
column of a cube is erased, omit either endpoint of its edge. In both
cases the seven-row witness survives. Thus if a folded matrix agrees
with the classical matrix on a submatrix after row and column
permutations, deleting $r$ rows and $c$ columns from each, then
$$
                        r+4c<512
       \quad\Longrightarrow\quad \text{the octagon is Ree–Tits}.
$$
Indeed each deleted row touches one cube, and each deleted column
touches four. Every cube would need at least two deletions to avoid
the witness. This gives recognition after **any 127 column erasures**
with all rows retained, or **any 511 row erasures** with all columns
retained. Sharpness of these bounds is open.

## Opposite components and an obstruction to proving existence by counting

At the third point $p$ of $L$, consider a component $X$ on opposite
points, with edges for collinearity. The five directions through $p$
give five perfect matchings in $X$. The [pencil description](line_exterior_pencil.md)
identifies the contraction of the $L$-matching with a component of
the two-sector projection above. Its vertices are the matching lines,
and all the other outer edges supply the exterior rows. Thus a
nonclassical octagon requires **all five contractions of every opposite
component at every point to be square-free**.

In particular, a square in the Clebsch trace base with a 2-cycle in its
permutation on the sheets forces Ree–Tits. Traversing that base square
twice gives an alternating eight-cycle in the outer component, hence
a square after contracting either of its two colors. A fixed sheet
would already give a forbidden four-cycle in the outer graph. This
settles all elementary abelian regular trace covers at once, including
a hypothetical connected 64-sheet cover with that type of deck group.
Every base square would act by an element of order at most two.

There are nevertheless connected 64-sheet covers passing the girth and
five square tests as graphs. Start with the classical 512-point outer
component $K$, a 32-sheet trace cover. Sign its 1,280 edges over
$\mathbb F_2$ to form a double cover. The ten pairs of directions give
640 alternating eight-cycles. Each produces a square in the two
corresponding contractions. Their $2\cdot640$ occurrences exhaust the
256 squares directly counted in each of the five contractions of $K$.
Contraction commutes with the covering projection: the matching edge
upstairs maps to a matching edge downstairs, and its other eight edge
incidences map bijectively. In particular a square upstairs projects
to a cyclically nonbacktracking four-step walk, hence a square in the
simple graph downstairs.

Require odd sign sum on every one of the 640 alternating eight-cycles.
Then none closes after one trip upstairs, so no contraction has a
square. [Binary elimination](contracted_square_covers.py) gives a
consistent system of rank 562. Vertex switchings have dimension 511
because $K$ is connected. This leaves exactly $2^{1280-562-511}=2^{207}$
switching classes above the fixed base. Each cover is connected by
the odd cycle voltage and has girth at least eight by the covering
property. The count keeps the base labels fixed.

The verifier constructs one such 1,024-point graph and counts its
squares directly. It also checks that the graph is nonbipartite and
has least eigenvalue greater than $-4$, within the
[universal lower bound](regular256/PROOF.md). For both sheet-parity
adjacency blocks $H$, it produces an integer factor $F$ for which
$10^{10}(4I+H)-FF^T$ is strictly diagonally dominant with positive
diagonal. The positivity test is exact. The [boundary obstruction](double_cover_boundary.md) excludes this explicit graph even without its trace map, all deck-invariant, four-cycle and five-cycle classes specified there, and all but fewer than one class in $2^{26}$ of the labelled family.

Run from the repository root:

    python octagon/folded_cube.py
    OPENBLAS_NUM_THREADS=1 python octagon/contracted_square_covers.py
