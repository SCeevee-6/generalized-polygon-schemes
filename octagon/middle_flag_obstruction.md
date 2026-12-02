# Choosing a root for the flag search

In a hypothetical grid-free GO(2,4) there is a line at which the table of
2,048 middle triples differs in at least **32 triples** from every simple
table made entirely of eight-face components. This includes every affine
middle table on eleven binary coordinates. The root may be chosen before
searching for a counterexample. The assertion about 32 edits is existential
in the root.

## Which roots the search must cover

For a root line, use its three points as sectors. Each of the 2,048 opposite
lines contributes a triangle on its three middle lines, one of the 32
in each sector. In a grid-free geometry these triangles are distinct, and
each pair across two sectors occurs twice. Join faces that share an edge.
An eight-face component consists of all eight triples on two labels of each
color. See [the surface construction](../thin/opposite_link_surfaces.md).

By the [three-residue theorem](../thin/three_residue_marks.md), at least
one eighth of all rooted faces lie in components larger than eight.
Every root has the same number of faces. Choose a root with at least 256
such faces. Compare its table with any simple table on the same labels
whose components all have eight faces. If all eight triples of a component
survive, both incidences of every one of its edges are already used,
so it remains a whole component. Deleting d triples touches at most d
components. At least 2048 - 8d faces therefore remain in small components,
giving 8d >= 256. This counts a replacement as one edit and holds after
any relabeling of the rows and middle lines.

To apply this to affine labels, let the rows be the vectors of F_2^11
and the three label maps be affine maps to F_2^5, up to arbitrary separate
renamings. The pair counts force the linear part of each pair map to
have a one-dimensional kernel. Crossing the corresponding edge of a
triangle adds its unique nonzero kernel vector. The three moves commute,
so their orbits have at most eight faces. A simple table with the pair
counts has at least eight faces in each component by the surface lemma.
Thus every component is a cube. If an affine comparison table has repeated
triples it is outside the simple-table edit bound.

## Checking a flag assignment before completing it

The incidence graph decomposes at a flag into two depth-seven trees and
4,096 edges joining their leaves. Label the children in any orders.
At complementary prefix depths h and 8-h, for 1 <= h <= 7, there are 4,096
cells, and each contains one crossing. Two crossings in a cell would give
a cycle of length at most 2(7-h)+2(7-(8-h))+2 = 14. This also covers
crossings that share a leaf. A cycle using the central flag edge and a
single crossing has length 16. Replacing successive input digits by output
digits consequently permutes the digit independently in every context
of the other digits. At the ends one labels the incident crossings by
the first branch on the other side. This yields the six interior switch
layers with radices 4,2,4,2,4,2. These are necessary prefix bijections.
Short cycles can also use more than two crossings.

The saved first candidate with distinct triples fails before the last
five layers. On rows indexed by the left leaves, take the two right
outputs (one per right branch), discard the branch bit and keep the
next two bits in each. The four-by-four counts are

    127 132 128 125
    118 124 138 132
    131 130 125 126
    136 126 121 129

Each selected label groups eight middle lines. Every cell must therefore
have 8 times 8 times 2 = 128 rows. The total surplus is 32. At full
middle depth the required 32-by-32 table has two rows per cell and the
total surplus is 366. These are lower bounds on the number of rows
whose projected pair must change at the respective depths. The 250
iterations of the earlier cycle-cut search did not exhaust the switches.

## An exact test on the signed middle choices

Orient the two children of each middle line with signs + and -. Form a
2048-by-96 matrix Q with one signed entry per sector per row, recording
the chosen children. Every column has 64 entries. Between sectors the
block of Q-transpose times Q equals 2S, where S records agreement of the
child signs on the two rows with the given middle pair.
The normalized point-vector differences at the middle lines in the
78-dimensional representation have unit diagonal, zero off-diagonal
within each sector, and cross inner products -S/8.
See [the middle-line Gram calculation](line_exterior_rank.md).
Consequently T = (80I - Q-transpose times Q)/2 is eight times their Gram.

In fact T must be positive semidefinite of rank at most **64**. All 96
differences are perpendicular to the point vectors at depths one and
three from the root line. From any such point the two child distances
agree, as their tree paths through the middle line are at most eight
incidence steps. The three root points span a plane. Each of their twelve
outward lines supplies one normalized child difference at depth three.
Those twelve are mutually orthonormal and perpendicular to the root
plane by the same tree distances. Hence the reserved dimension is 14.
In particular 80 is an eigenvalue of Q-transpose times Q with multiplicity
at least 32.

For an explicit test use binary polynomials of degree at most ten as the
rows. Use the low five coefficients at zero, at one (expand in t+1), and
at infinity (reverse coefficient order) as the middle labels. Prefixes
of complementary lengths k and 11-k in any two flags determine the
polynomial. A difference in their common kernel would have prescribed
zero multiplicities totaling eleven on a homogeneous form of degree ten.
The same argument with five coefficients at each of the three positions
makes all middle triples distinct.

With the sixth coefficient for each child bit, the two child bits of
any sector pair both change on the nonzero pair-kernel vector. Their
sum descends to an affine bit on the pair of middle labels. The sign
matrix is thus an outer product and has norm 32, exceeding eight.
The same exclusion applies to any pair of affine signed flags satisfying
the pair margins, even with arbitrary sign reversals at individual middles.

A quadratic refinement in the [exact checker](middle_flag_obstruction.py)
passes all six ordered signed pair margins and all three pair norm bounds.
The monomial masks in the checker specify its three child bits. For
the second standard coordinate e, the integer vector v = (8I-T)^3 e
satisfies v-transpose times T times v = -3,407,872. This excludes every
deeper completion of those signed choices, even at a root where cubes
are permitted. It leaves the other nonlinear signed refinements open.

Run from the repository root with NumPy.

    python octagon/middle_flag_obstruction.py

## A simple table passing the full joint Gram test

The [signed table](middle_signed_candidate.csv) lists three integers per
exterior line. In each integer the bottom bit selects a child of the
middle line, integer division by two gives the middle, and division by
sixteen gives its depth-two ancestor line. Starting with the classical
signed table, one can exchange the two third-sector values in each row of
a two-by-two intercalate. This preserves all signed pair counts. Disjoint
exchanges first removed the repeated triples, then nine further exchanges
joined cube components. Middle labels in each sector were permuted to put
the two replacements across each face edge under different depth-two lines.

The [standalone verifier](middle_flag_completion.py) reads the final
table directly. Its 2,048 triples are distinct. There are 221 components
of size 8, seven of size 32 and one of size 56. Thus 280 faces belong to
large components. The signed Gram has eigenvalues 32, 64, 80 with
multiplicities 16, 48, 32 respectively. The cubic annihilating polynomial
and two exact traces certify those multiplicities.

All pairwise complementary prefixes can be imposed simultaneously on
this table. At each signed middle, use the 32 incident rows as edges
between the depth-three ancestor points in the other two sectors.
The signed margins make this a four-regular bipartite multigraph on
eight vertices per side. Four perfect matchings assign its four
depth-six labels. Within each resulting group the other sectors each
supply every depth-three label once, hence each depth-two label twice.
Two perfect matchings now assign the depth-seven labels. At each stage
the choices are independent across signed middles and sectors. This
constructs the three sector trees and gives each exterior line one leaf
in each. The verifier checks all complementary prefix pairs and obtains
girth six for its deterministic completion.

## A girth obstruction independent of both remaining layers

Fix a signed middle in sector i. The 32 exterior lines through its
descendants must split into eight groups of four, one group for each
depth-seven leaf. In either other sector, two rows in one group must
have different depth-two ancestors. Their two-edge path via the shared
leaf and a path of length at most twelve via a common depth-two ancestor
would otherwise form a cycle of length at most fourteen.

Consider two candidate rows u,v in a group, and write j,k for the other
sectors. If a third row w has the signed middle of u in sector j and
the signed middle of v in sector k, it gives a path of length at most
six from u to w in j and at most six from w to v in k. Together with
the common leaf this makes a cycle of length at most fourteen. The paths
have disjoint interiors because their tree sectors are distinct. The
depth-two test already ensures w differs from u and v. The same test
applies with u and v reversed.

Equivalently, plot the rows as edges joining signed labels in j and k.
A group of four must form an induced matching in the full pair support,
using four distinct depth-two ancestors on each side. At signed labels
24, 26 and 51 of sector 1 (zero-based), exhaustive enumeration finds
**no such four-row group**. Thus even one leaf below each of those labels
is impossible. This excludes every full graph with this signed table
and these depth-two groups, including every refinement or permutation
of their interior ancestor points. The classical table admits a group
at all 192 signed middles. The test for a single group is weaker than
requiring eight disjoint groups covering all 32 rows.

    python octagon/middle_flag_completion.py

The [leaf partitions and intersecting-line test](middle_leaf_pencil.md) exhibit tables passing all 192 partition tests simultaneously and give a two-row grid certificate for their switch family.
