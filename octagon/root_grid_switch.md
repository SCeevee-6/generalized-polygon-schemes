# The girth cost of removing all grids through one root by re-pairing

Fix a root line of Ree–Tits. Keep every point and the tree down to
depth three. At each of the 24 points at depth three, repartition its
eight depth-five descendants into four sibling pairs. Assign one pair
to each of its four depth-four lines. Keep the remainder of the
incidence graph. Reassigning names to those four lines has no effect.

**Sharp result for this class.** Making all 2,048 middle triples at
the root distinct costs at least **8,192 cycles of length fourteen**.
An explicit re-pairing attains the minimum. It preserves the point and
line degrees, every two-sector complementary-prefix bijection, and all
three pairwise projection tables of the depth-five ancestors. It has
girth fourteen. This example is a finite incidence structure. Its
middle triples describe its three original rooted tree paths to each
outer line; the generalized-octagon axiom fails.

## Counting the short cycles

The counting argument applies in any GO(2,4) under the same kind of
re-pairing. Each broken old pair creates one new pair in the total
count. Precisely **256 cycles of length fourteen per new pair** occur,
and no shorter cycle occurs.

Retain the part at depth at least five. A path there joining distinct
depth-five frontier points has length at least six: the complementary
path in the original inward tree has length at most ten. These two
paths have disjoint interiors as far as the inward tree edges are
concerned; even if they share another frontier vertex, their union
contains a cycle, since their edges are disjoint. A short cycle in the
modified graph can use at most one inward excursion. Two such
excursions and two retained paths would already cost at least
2+6+2+6=16. An inward tree path between frontier points changes length
only if its ends change sibling status. The only possible shortening
is from four to two, so a new cycle below sixteen has length fourteen.
It uses exactly one new pair and a retained path of length twelve.

For the leaves of a new pair u,v (here at depth five), the old
four-edge path from u to v uses their common depth-three ancestor.
Extend it beyond v by four edges without backtracking. This gives
4·2·4·2=64 possibilities, ending at a point opposite u. There are
four other geodesics from that point to u. Each gives an apartment
through the old u,v path. Conversely each such apartment gives exactly
one extension and one return geodesic. Its complementary twelve-edge
path starts and ends outward because its end edges differ from those
on the old path. Entering the inward tree anywhere else would cost at
least 6+2+6, so the complementary path is retained. This proves the
count, with unique assignment of every new cycle to one new pair.

## Attaining the bound

Originally every middle triple occurs twice, giving 1,024 duplicate
pairs of outer lines. The two lines in a duplicate pair use opposite
children at each of their three middles. Separating that pair requires
breaking at least one of these three old sibling pairs. Each middle
is used by 64 exterior lines, hence covers 32 of the duplicate pairs.
At least 1,024/32=32 old sibling pairs must be broken, even when
changes are allowed simultaneously in all three sectors.

For the attaining construction, choose one sector and give each of its
64 depth-five points its vector of point distances to all 128 depth-five
points in the other two sectors. The 32 middles in the chosen sector fall
into 16 disjoint pairs. In each such pair one child of the first middle
has the same distance vector as a child of the second. The two middles
have the same depth-three parent. The verifier finds all these pairs
from the actual distances and exchanges one such child in each, keeping
its descendants. Both old sibling pairs in each exchange are broken.
Every old doubled triple splits, since its two other middles are
unchanged and exactly one of its children in the chosen sector moves.
Those two unchanged middles occur for exactly two outer lines, so this
also rules out new repetitions.

For two exterior lines sharing a prefix down to depth h in one sector,
the path through their deepest common ancestor there has length 16−2h.
Thus every circuit via two distinct sectors and two exterior lines
has length at least sixteen precisely when every pair of prefixes of
depths h and 9−h in different sectors occurs at most once. The checker
tests all such tables, all depth-five cross-pair tables and all middle
triple multiplicities.

An independent count computes nonbacktracking walks from every vertex
of the changed graph. All counts through length six are at most one
for each ordered endpoint pair, excluding all even cycles through length
twelve. Each pair of distinct seven-step walks with the same ordered
endpoints consequently gives a fourteen-cycle. Summing the binomial
counts and dividing by fourteen gives exactly 8,192.

    python octagon/root_grid_switch.py
