# Detecting a grid by adjoining one inward line

Fix a root line in a generalized octagon of order (2,4). Write H for the
induced incidence graph on its last two shells. The vertices consist of
1,536 points at incidence distance seven (the leaves) and 2,048 lines at
distance eight. A leaf belongs to four exterior lines, and each exterior
line contains three leaves. All distances below count incidence edges
unless specified otherwise.

Join two leaves in a graph F when their distance in H is at least 14,
including infinite distance. Mark an edge if adjoining a new line vertex
incident to its two leaves exhibits a nine-tip grid. The new vertex can
serve as the intermediate line connecting a row to a column. Both
attachments are present, and the third point on that line is supplied
in any ambient octagon containing it. Let U be F with the marked edges
removed. Both graphs can be computed from the unlabelled exterior.

**Matching criterion.** In any generalized octagon other than Ree–Tits,
U has a perfect matching of size 768 at every root line. In Ree–Tits,
U has no edges at any root. Consequently a matching number below 768 at
even one root identifies the octagon as Ree–Tits. The open step is to
rule out the perfect-matching case for all roots of a hypothetical second
octagon.

Each leaf has a unique inward line. That line has two leaves and one
point at distance five, so the sibling pairs partition the leaves. The
two-edge path through their missing line is internally disjoint from H.
Girth sixteen forces their H-distance to be at least fourteen. If one
of those pairs is marked, its actual inward line supplies the grid.
The [grid theorem](../thin/grid_path_closure.md) supplies a full thin
suboctagon and [De Bruyn's theorem](https://doi.org/10.1016/j.disc.2015.04.022)
identifies the ambient geometry.

## Enumerating a mark

A grid has three row lines and three column lines. Each row meets each
column by a four-edge path. The three attachments on each center line
are distinct. Opposite rows have three such columns as their three middle
lines, one for each arm.

In H enumerate pairs of exterior lines A,B at distance eight with all
three middle lines C,D,Z present. For each choice of the omitted Z,
find a third middle R of C,D besides A,B. The paths via A and B already
use different attachments, so C and D are opposite. If R and Z have an
exterior connector, the whole grid is visible. Otherwise take the unused
point on R in its connections to C,D, and the unused point on Z in its
connections to A,B. If these two leaves are far, a single new line between
them supplies the ninth connector. The partial graph after insertion still
has girth at least sixteen. The eight old connectors and the new one give
distinct attachments at every center, and the nonbacktracking eight-edge
paths certify opposition of centers in the same family in any completion.

This enumerates every grid visible with one new line. Its new line has
degree two in the partial graph, so it must be a connector. The two rows
avoiding it and the two columns avoiding it give the two readings of the
same grid. A fully visible grid is read eighteen times in this enumeration
if all three omissions are included for each opposite pair (three row
pairs and three column pairs, times three omissions).

## Exact calculation

The [enumerator](line_exterior_grids.py) uses H to find the marks, then
compares them against the inward lines deleted from the ATLAS model.
It verifies that the generators have a single orbit on root lines.

| Quantity at a root of Ree–Tits | Count |
|---|---:|
| Grids already visible in H | 0 |
| Unordered far pairs | 768 |
| Marked far pairs | 768 |
| Grids introduced separately by each of these pairs | 48 |
| Grids with exactly one inward connector and the other eight connectors in H | 36,864 |

In particular **no generalized octagon of this order has a grid entirely
visible in a line exterior**. Such a grid would identify it as Ree–Tits,
where the exhaustive count at every root is zero. The first inward layer is therefore the earliest layer in which a
grid can be exhibited by its nine connectors.

## How many inward layers can be chosen?

Given an arbitrary line exterior, only the first two partitions can require
choices in a completion. They group the 1,536 leaves into 768 sibling
pairs and the 768 new lines into 192 sets of four. After that the
remaining layers of any completion are forced by distances in the
successive partial graphs.

To see this, retain every vertex at depth at least h about the root
line, with h at most five. The omitted inward tree T, including its
frontier at depth h, has diameter at most ten. A retained path between
distinct frontier vertices with no interior frontier vertex closes a
cycle with their path in T and has length at least six. Two different
frontier vertices with a common parent have retained distance at least
fourteen.

Conversely, let x,y be distinct frontier vertices with different parents.
Their ambient distance d is even and at most eight. A path of length
two either stays in the retained graph or uses their common parent.
For d equal to 4, 6 or 8 there is a simple path of length at most twelve
whose first and last edges are retained. For d=8 there are at least
three disjoint geodesic interiors, and only one inward direction is
forbidden at each endpoint. For d=4 or 6, extend a geodesic from x
through y to length eight, taking a retained first edge at y different
from the reverse geodesic. The terminal vertex is opposite x. Choose
an alternative geodesic there from x with a retained first edge different
from the original one. These opposite geodesics have disjoint interiors.
Following the alternative and returning along the extension to y gives
length 16-d.

If this path enters the omitted interior, it contains an initial retained
segment and a final retained segment of length at least six each, and an
inward excursion of length at least two. This exceeds twelve. Thus the
far relation on the frontier is exactly the disjoint union of sibling
cliques. Repeating the argument determines all remaining parents.

In Ree–Tits the same distance rule already forces the first two partitions.
Starting with H alone, the [reconstruction](line_exterior.py) gives

    1536 -> 768 -> 192 -> 96 -> 24 -> 12 -> 3 -> 1.

The verifier compares every one of the 8,775 reconstructed incidences
against the source. Independently, for each leaf observer it starts with
exterior distances at most eight, which are genuine ambient distances.
If two point distances to an exterior line are known, its third follows
from the line profile (j,j+1,j+1). The successive numbers determined
are 1,175, 1,447, 1,533 and all 1,536 for every observer. All entries
agree with the original point metric.

## Erasing one of the three root branches

There is a second exact reduction for arbitrary octagons. Retain the
root line, two of its three depth-seven branches, and all outer lines,
which now have two visible points each. The only choice needed to
reconstruct the missing branch is how to partition the 2,048 outer
lines into 512 sets of four through their missing points. Each such set
is a clique at mutual retained distance at least fourteen. After this
choice the entire rest of the missing branch is forced.

For the first subsequent pairing let P be the new 512 leaves. The
interface with the missing interior is P together with the root line.
The tree path between two elements of P has length at most twelve,
so a retained path between distinct interface vertices has length at
least four (take consecutive interface vertices on it). A retained
path from the root line to P has length at least nine, by the
seven-edge tree path and girth. Any ambient path of length at most
eight between leaves with both ends pointing outward therefore stays
in the retained graph: a hidden excursion would cost at least 4+2+4.

A true sibling pair has retained distance at least fourteen. For
nonsiblings at ambient distance two or eight, the previous arguments
give a retained path of length at most eight. For distance four or six,
a shortest path is already retained unless one end, say x, points
inward. Extend this geodesic beyond y to length eight, first taking
an outer line other than the incoming edge and then a leaf of a retained
sector. If two more steps are needed, take a different outer line
and a leaf in the other retained sector. The terminal leaf w is opposite
x. Use the geodesic from x to w that arrives along the retained inward
line at w. The extended path arrived on an outer line, so the new path
starts outward at x. Starting at w along its inward line takes at least
four steps to reach P: two steps are needed to reach P from a different
retained leaf, and one must first return to leaf depth. The root line
is at ambient distance seven from w. Any hidden excursion would again
cost at least 4+2+4. Appending the reversed extension gives a retained
path of length 16-d, at most twelve. This proves the first pairing is
forced. At the following depths the missing subtree within a single
sector has diameter at most ten, including its attachment at the root
line. The six-step separation argument above applies until the final
point is attached to the root line.

The quartet search has an intrinsic filter. Take the sixteen depth-three
points of the two retained sectors. For each such probe its distances
to both visible points of every outer line are obtained by truncating
retained distances at eight. A hidden shortcut between probe and visible
leaf through two outer lines has length at least 5+2+1. A shortcut
through the root line and an outer line is longer. Thus every path
shorter than eight needed here is retained. The line rule gives the
distance to the missing point. On each of the eight depth-two lines
(one of four in either sector) exactly one of its two depth-three
points is at point distance three from that missing point. The other
is at distance four, as is the root point on that line. The nearer
probe specifies a bit. The four outer lines through the same missing
point have identical eight-bit signatures. In each retained sector
their leaves descend from four *different* depth-two lines: if two
used the same one, the path via that line would close a cycle shorter
than sixteen. Thus each signature must occur equally often in each of
the four first-line classes on each side. The verifier checks all
three deletions in Ree–Tits. Each has 32 signatures occurring 64
times apiece, and the far relation forces the quartet partition itself.

Run from the repository root with NumPy and SciPy:

    python octagon/line_exterior_grids.py
    python octagon/line_exterior.py

## Testing the first requirement of a mark

Fix a root line A and one outer line E. A mark requires an opposite pair
whose three arms are entirely visible. To test whether path counts already
force such a pair E,F, label the three sectors at A by the projections of
the three points on E. Count eight-step nonbacktracking paths from E ending
on an outer line. Record the depth of every vertex and its sector at
depths one through seven. Every such path is an arm to an opposite F.
At an inner vertex one edge goes inward and the others go outward. At an
outer line there is one edge to a leaf of each sector. Subtract the edge
just used. This gives 81 distinct path records, with multiplicities
totalling 4,296. Each possible F accounts for three paths, so there
are 1,432 partners opposite to both A and E.

Exactly 1,944 paths stay in H. In fact there are three choices of first
point, followed by three choices of line and then alternating factors
two and three to the end. Hence at least 256 partners have two or three
visible arms: allowing one per partner leaves 512 more, and each partner
can absorb at most two more.

The [integer certificate](line_exterior_arm_counts.json) meets **all 81**
path counts with zero three-arm partners. Its 1,432 partner counts split as 181 with no complete arm, 558 with one,
and 693 with two. Its 91 occupied types come from
the branch's [filtered line profiles](../thin/theta_star_margins.md)
for a root observing a failed E,F seed. The root is opposite both end
lines. Projection of the first end's three points labels the root points,
and distances to them determine the sector of each interior path vertex.
The [verifier](line_exterior_arm_counts.py) compares each individual
record with the independent walk recurrence. These are multiplicities
for one rooted count. Compatibility between different partners and
different roots is still required in a geometry. This rules out a proof
that the 81 path margins and allowed individual profiles alone force the
first fully visible pair used in the mark test.

    python octagon/line_exterior_arm_counts.py

## Coupling four failed pairs around an apartment

An apartment has eight lines in cyclic order, hence four opposite-line
pairs. For each pair two of its arms run around the apartment. The third
arm joins the unused points of its two end lines. The four third arms
together supply 20 additional point slots. The geodesic between the
unused middle points on the two apartment arms is already the third
arm of the opposite pair a quarter-turn away. Adding the other two
middle-tip geodesics at each pair gives a diagram on 76 points and 44
lines. Thus the four proposed failures must agree on substantially more
than the original apartment.

The [joint metric](../thin/apartment_failed_pairs.txt) gives the 18-cycle
shape at **all four** pairs simultaneously. The [checker](../thin/apartment_failed_pairs.py)
verifies the metric restrictions against the exhaustive single-pair
list, the three-point line rule, inward-line uniqueness on the named
lines, both point and line shell capacities, and the identifications
of short geodesics from all named triangles of perimeter below sixteen.
All four nonprincipal cosine matrices are positive semidefinite by exact
elimination. Their ranks in eigenvalue order -5, -3, 1, 5 are
32, 76, 76, 76. This witness shows exactly which simultaneous local
conditions an all-18 apartment can satisfy. Its extension to an ambient
octagon is open.

    python thin/apartment_failed_pairs.py

## The fixed Ree–Tits folded matrix determines its leaf split

Let B have one row per exterior line and one column per sibling pair,
with the two leaf columns of the fine incidence matrix M added together.
Every column of B meets eight exterior lines. A lift splits them into the
two sets of four that meet the two leaves. Interchanging the two names
within one pair gives the same lift.

**Conditional recognition.** If B at any root is isomorphic to the
Ree–Tits folded matrix, the octagon is Ree–Tits. Row and column
permutations transport any proposed lift to the following fixed matrix.

On a simple cycle of length 2k of B, a passage between exterior lines at
one column costs two incidence edges if the lines use the same leaf and
four via the common inward line otherwise. Distinct columns have disjoint
leaf pairs and distinct inward lines, so the lifted cycle is simple.
Writing j for the number of passages that change leaves, girth sixteen
requires k+j ≥ 8. Every passage on an eight-cycle must therefore change
leaves. On the classical support these forced oppositions at each column
are exactly four disjoint pairs of incident rows. Choosing a bit for
each pair and fixing the label of the first row leaves three free bits
per column. Every such choice already has four rows at each leaf.

The [verifier](line_exterior_split.py) enumerates cycles from their least
row and pairs the two paths to the opposite vertex. It finds 49,152
ten-cycles. Each requires at least three of its five passages to switch.
Equivalently, each choice of three passages must contain a switch. After
omitting clauses with an already forced switch and removing duplicates,
there are 380,928 ternary clauses on the switch variables. The classical
split satisfies all of them. Blocking it leaves an unsatisfiable formula.
The auxiliary XOR variables are completely determined by the pair bits,
so the blocking clause removes exactly one oriented assignment. Thus the
fine exterior is classical. All its 768 candidate sibling pairs are
marked, so the matching criterion identifies the whole octagon. Whether some root always has this folded
matrix remains open.

With NumPy, SciPy and python-sat installed, the following command also
exports the exact blocked instance and the solver certificate. The
verifier replays every clause addition by reverse unit propagation with
a second backend and requires a final empty clause.

    python octagon/line_exterior_split.py --cnf blocked.cnf --proof blocked.drat

The [adjacent-root calculation](line_exterior_pencil.md) recovers two
sectors of the leaf split from two folded matrices. The
[three-column recognition theorem](line_exterior_erasures.md) allows
three arbitrary columns to be missing from a single classical support.
