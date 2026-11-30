# Boundary obstruction for double covers of the classical opposite component

Let $K$ be the 512-point Ree–Tits opposite component with its five direction
matchings. The [square calculation](folded_cube.md) leaves $2^{207}$
connected double covers of $K$ in which every matching contraction is
square-free, counted up to switching over the fixed labelled base.

**Theorem.** Fewer than $2^{181}$ of those switching classes can be the
direction-labelled opposite graph at a point of a generalized octagon of
order $(2,4)$. Three whole families are excluded:

| Symmetry of the signing class over $K$ | Classes tested | Survivors |
|---|---:|---:|
| All 32 translations over the Clebsch trace graph lift | $2^{20}$ | 0 |
| A specified five-cycle of directions fixing a base vertex lifts | $2^{43}$ | 0 |
| A specified four-cycle of directions fixing a base vertex lifts | $2^{56}$ | 0 |

The counts are for each specified action. Conjugate actions give the same
exclusion. Only the graph cover must have the indicated symmetry. An
octagon completion need not preserve it. The explicit square-free witness
in the [earlier calculation](contracted_square_covers.py) is excluded even
as an uncoloured graph.

## Two lifts of one vertex

A point $b$ at point distance three from the root carries four outer
edges. These four are in the same direction and have the same trace
bit in that direction, since their paths inward through $b$ share their
first line and their next point. For two such edges, their minimum
outer endpoint distance $\delta$ is at least six. For edges belonging
to $b$ and its sibling on the inward line, $\delta$ is at least five.
Indeed an outer path of length $d$ gives a path between the two outer
line vertices of incidence length $2d+2$, by using a shortest path
between their endpoint sets. The inward path between the line vertices
has length two or four respectively. Girth sixteen gives the bounds.

In each category (direction and trace bit) an edge of $K$ has a unique
other edge at $\delta\ge6$. This is also checked directly in the
[component recognition](README.md). If a boundary quartet upstairs
contains both lifts of an edge $e$, it therefore consists of both lifts
of $e$ and both lifts of its unique mate. Indeed a path of length at
most five downstairs lifts from either sheet of any proposed other
edge to one of the two lifts of $e$.

Write $x_0,x_1$ for the two lifts of any base vertex $x$. Such a quartet
on an edge through $x$ gives a boundary neighbour common to $x_0,x_1$.
At most one direction at $x$ can do this: two different directions give
distinct boundary points. There would be two distinct length-four
incidence paths between $x_0,x_1$, contrary to girth sixteen.
Consequently **at least four of the five edges at $x_0$ must belong
to quartets projecting to four distinct base edges, each with a
geometrically admissible sibling quartet**.

For the explicit graph, ignore directions altogether. For each of the
first two edges through vertex zero, enumerate all triples of other
edges such that all six pairs have $\delta\ge6$. Each search gives
just one quartet. They are distinct, and each contains the lift of its
anchor at vertex one. The same two-path contradiction applies to any
labelling of this graph. The [outer-shell inertia bound](outer_inertia.md) gives an independent spectral exclusion.

## Exact count of the local possibilities

Give each of the 1,280 edges of $K$ a binary voltage. Impose odd sum
on the 640 alternating eight-cycles and zero on a spanning tree.
The resulting independent signing coordinates number 207. For a base
edge $a$, a bit $s_a$ specifies which lift of its smaller endpoint is
on the chosen edge upstairs. For each pair of base edges enumerate
all nonbacktracking paths of length at most five between their endpoints.
Include the signs of the starting and ending edges when the corresponding
endpoint is the larger one. If the resulting linear form is $w$, the
path is forbidden precisely by
$$
                      s_a+s_b+w=1 \quad\text{over }\mathbb F_2.
$$
The enumeration starts at both endpoints and omits an initial traversal
of the starting edge. Such a traversal can be deleted by starting at
the other endpoint of the same lifted edge. Length zero is included.
For cross pairs in a pair of sibling quartets use length at most four.

Fix edge zero in direction zero at vertex zero. Its category contains 128
base edges. For each of the $\binom{127}{3}$ choices of three others,
test the six within-quartet systems. Exactly 3,191 choices are consistent.
Then enumerate the sibling in the same category. If it repeats a base
edge, it uses both lifts of a base mate pair, so every cross pair must
already have base distance at least five. Otherwise choose four distinct
base edges for the sibling, with fresh sheet variables. Impose all six
internal and sixteen cross-pair tests. This allows the two quartets to
have overlapping projections.

Eliminating the sheet variables leaves a union of **1,776 distinct affine
subspaces** of the 207 signing coordinates. Either choice of the anchor
sheet is equivalent by simultaneously flipping all sheets. If $r_U$ is
the codimension of a resulting subspace, the union bound gives probability
at most $u=\sum_U 2^{-r_U}$ for the fixed edge to pass. A verified
five-cycle of the base directions fixing vertex zero gives the same
bound for all five edges. Since a realizable signing must pass at least
four, its fraction is at most
$$
 \frac{5u}{4}
 =\frac{6646241518315288903794520904973680655}
 {713623846352979940529142984724747568191373312}
 < 2^{-26}.
$$
This uses no independence assumption. Multiplying by $2^{207}$ gives
the stated count.

## The symmetry exclusions

A base automorphism transports the voltage on every edge. Restore zero
voltages on the chosen tree by vertex switching. Equality with the
original 207 coordinates is necessary and sufficient for this automorphism
to lift. The checker verifies the transport on every edge and obtains
fixed affine spaces of dimensions 20, 43 and 56 for the three actions.
For the first space it checks all 32 colour-preserving translations
sending the origin to its trace fibre. These inductions are automorphisms
over the trace graph and exhaust its deck group, since a deck transformation
of a connected cover is determined by the image of one vertex.

For any specified vertex and incident direction, transport the 1,776
subspaces along a verified base automorphism mapping the original edge
there. At each vertex the union for any two directions must contain the
true signing, since at most one direction can fail. Intersecting these
unions with the symmetry spaces gives the following counts of distinct
affine spaces. An empty union certifies exclusion.

| Starting space | After vertex 0 | After vertex 1 | After vertex 2 |
|---|---:|---:|---:|
| Deck-invariant | 8 | 0 | |
| Five-cycle | 4 | 0 | |
| Four-cycle | 7 | 5 | 0 |

At vertex zero in the five-cycle case the ability to pass the test is
constant on all directions, so testing direction zero suffices. In the
four-cycle case the four moved directions include at least three that
must pass, so direction one on that orbit must pass. Later tests use
directions zero and one. These arguments use invariance of *admissibility*,
so they also cover asymmetric choices of true boundary quartets.

Run the [verifier](double_cover_boundary.py) from the repository root:

    OPENBLAS_NUM_THREADS=1 python octagon/double_cover_boundary.py

The theorem concerns double covers of the fixed $K$ with its direction
map. Other 64-sheet trace covers and arbitrary 512-point components
remain possible in the uniqueness problem.
