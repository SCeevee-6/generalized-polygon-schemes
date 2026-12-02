# Eight projections through a boundary point exclude a coarse signed table

**Theorem.** Retain the first two signed columns of the
[Latin-square example](middle_leaf_pencil.md). In its third column retain
only $z$ and the child sign, allowing either twin middle $2z,2z+1$ at
every row. Exactly $2^{256}$ labelled refinements preserve all the signed
pair margins. No refinement can occur at any line of a GO$(2,4)$,
for **any** grouping of the middles into branches and depth-three parents
in all three sectors. This includes the previously excluded $2^{128}$
family. The exclusion uses geodesics in an arbitrary octagon and applies
before asking for a grid. The fixed coarse table is still a restriction.

## A transversal of the eight middles below a branch

Use incidence distance and root the octagon at a line. Choose a depth-seven
point $b$ in sector $i$ and a depth-two branch $K$ of that sector other
than the branch of $b$. There are four exterior rows $r$ through $b$.
On each choose in turn each of the two other points $y$. Among the four
exterior lines through $y$, exactly one has its sector-$i$ point $z$ below
$K$, by the complementary depth-seven and depth-two prefix bijection.
It differs from $r$. From $b$ go along $r$ to $y$, along the selected
line to $z$, and three edges inward to its middle $m$ at depth four.
This is a nonbacktracking path of length seven. The eight paths differ
at $r$ or $y$. Girth sixteen makes their endpoints distinct. Thus they
hit each of the eight middles below $K$ **exactly once**. The
opposite-bit requirement at each individual row is another consequence
of projection. Here all eight paths have to agree on a bijection.

For a possible four-row block for $b$, and each of these eight readings,
list the middles reachable by the remaining possible blocks for $y$.
The eight lists must admit distinct representatives. Each actual block
is retained if the initial lists contain every geometric possibility.
Pruning other sectors' lists by independently forced conditions therefore
preserves every realization.

There is also a way to infer branch coincidences before labelling the
tree. Two signed middles in sector $i$ and in different depth-two branches
are opposite points: their tree path has length eight. There are five
geodesics between them. Besides the tree path, each goes outward from
both endpoints, since distinct geodesics between opposites use different
first and last edges. The initial three edges from each end lead to
an exterior row. The midpoint lies on both rows in another sector. At
this midpoint its four rows have distinct sector-$i$ branches, so it
determines at most one geodesic for the given two endpoints.
Consequently at least **four distinct four-row blocks** in the other
two sectors must contain rows reading the two signed labels. Fewer
than four possible blocks force a common depth-two branch. Siblings on
a middle also have the same branch.

## The switches and the relaxed block lists

Write the third packed label as $4z+2t+s$, with unknown twin $t$.
Keep the row indices and the first two signed labels as given in the
[example](middle_leaf_pencil.py). For each unchanged signed column and
each value $(z,s)$ its nonempty cells contain two rows. Their twin bits
must differ by the signed-middle/middle margin. Conversely those
inequalities leave each signed pair multiset unchanged: the two rows
use both twins with fixed $s$. The graph of the two pairings on the
2,048 rows has 256 components of size eight. The original labels solve
the inequalities. Every solution flips all original twin bits on an
arbitrary union of components. The two unchanged signed labels
determine the row, so the $2^{256}$ choices are distinct.

List all four-row induced matchings in each signed fibre of sectors
0 and 1, initially ignoring all branch conditions. In sector 2 use
the entire coarse fibre $(z,s)$ of 64 rows in place of either 32-row
signed fibre. The two possible third labels on a row have identical
neighbourhoods in the other two signed sectors. All switches preserve
the three signed pair supports. Thus these enlarged lists contain every
possible leaf under every switch and every tree grouping. The counts
are 25,856, 25,856 and 333,312 blocks. The girth argument for the
induced matching condition is in the
[signed middle obstruction](middle_flag_obstruction.md).

Apply the four-geodesic test to sectors 0 and 1. In each it gives
eight forced groups of eight signed labels. Each group consists of four
whole middles. Order $(2,4)$ gives exactly eight middles per branch.
Every possible branch partition pairs the eight groups. There are
$7\cdot5\cdot3\cdot1=105$ choices per sector. Remove blocks that
already use two rows from one forced group in another sector.

For one partition in sector $i$, retain in the other two lists only
blocks meeting each of its four branches. For a candidate sector-$i$
block, test the eight lists of target middles at each of its three
other branches. Take the union of the passing blocks. If it misses a
single row then no geometric leaf partition exists. For either sector
in isolation the exact count is

| Rows covered | 512 | 640 | 896 | 1,024 | 1,152 | 1,792 | 2,048 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Partitions | 8 | 32 | 16 | 4 | 16 | 12 | 17 |

Combine the 17 surviving choices on each side. Enforce both transversality
conditions and repeat the eight-list test only in sector 0. The largest
number of covered rows among the 289 choices is **1,920 out of 2,048**.
Even the best joint choice leaves at least 128 rows without a possible
leaf. No partition in sector 2 or depth-three parent was fixed. The
[verifier](middle_pencil_fan.py) gives the complete histogram and checks
all 1,536 actual leaves at the standard Ree–Tits root as a positive
control.

    OPENBLAS_NUM_THREADS=1 python octagon/middle_pencil_fan.py --model-control
