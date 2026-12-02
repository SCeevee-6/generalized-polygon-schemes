# Leaf partitions at a line and projections onto an intersecting line

There are signed middle tables with 2,048 distinct faces, all in components
of size 16, for which all 192 signed middles admit partitions into eight
admissible leaves. One example also admits sibling pairs for every leaf
that give all complementary prefix bijections. Thus the large-component
bound and the leaf partitions can hold simultaneously.

An intersecting line gives a further necessary condition for every
GO(2,4). It uses only the signed table and the four depth-two branches
in each sector. In the family below, exactly $36^{16}$ of $2^{128}$
labelled tables pass the leaf-partition test. For every member of the
family, two exterior rows force a nine-tip grid in any putative octagon
realizing that table. General coverage of the signed tables at a
hypothetical grid-free root remains open.

## Reading a projection from a leaf

Fix a line R with sectors numbered 0, 1, 2. Fix its point p in sector i.
The four other lines through p are the depth-two branches of this sector.
Write K for one such line, and give its two points other than p bits 0
and 1. A depth-four middle below K inherits the bit of its depth-three
parent. Four of the eight middles have each bit.

A depth-seven leaf x in a sector different from i is opposite p. Its four
exterior rows use four distinct branches in i. Take the unique one in K.
Follow this row from x to its sector-i leaf and then follow four tree
edges inward. This is a six-edge geodesic to the bit point on K. Thus x
projects onto that point of K. This reads its bit from the middle of a
single row of its four-row block.

Now take an exterior row r whose branch in i is different from K. Its
sector-i leaf has incidence distance eight from *each* bit point of K.
Indeed their tree path through p has length eight and is geodesic by girth.
From either bit point of K, the nearest point on r is unique and is at
point distance three. The other two points on r are at distance four.
Consequently the two leaves on r in the other sectors project to
**different** bit points of K. When K is the branch of r itself, both
select r and have the same bit. For a four-bit word indexed by the
branches, the two words at r differ in exactly the three coordinates
other than its branch.

This yields a test before choosing any leaf partitions. For a row r and
a branch K different from its own, form U and V as follows. In each of
the two other sectors enumerate the admissible blocks containing r. Take
the middle on the unique K-row in each block. U and V are the resulting
sets of middles in the respective sectors' readings, all below K. Each
set must be nonempty. At least one member of U and one of V must have
different bits. Equivalently their union must meet both sides of the cut
of the eight middles at K.

In a grid-free octagon there is a second obligation. Suppose two faces
agree in the other two middles and their sector-i middles both lie under
K. Those two middles must have different depth-three parents. If they
had the same parent, the other two middles would occur as a repeated
input-output pair in its eight-place block, forcing a grid by the
[repeat theorem](../thin/opposite_leaf_maps.md). The two rows are
different places because the geodesic through the chosen child
determines the exterior line. A repeated middle triple already gives a
grid directly.

There are only $\binom{8}{4}/2=35$ balanced cuts at each K. If all 35
violate some obligation at even one of the twelve depth-two lines, the
octagon contains a grid. This implication allows arbitrary signed tables.
A surviving cut certifies only the individual obligations at that line.
The function `branch_cuts` in the [verifier](middle_leaf_pencil.py)
enumerates the cuts directly.

## A signed table and its leaf partitions

The verifier stores a Latin square L of order 16 and two sign arrays B
and C, each with 16 binary entries per row. These constants are sufficient
to reconstruct and independently check the witness. Enumerate rows in
lexicographic order on $(a,b,x,y,s)$, with $x,y$ in 0 through 15 and
the remaining three indices bits. Write $\oplus$ for bitwise XOR and put
$z=L(x,y)\oplus(ab)$. With sign in the low bit, the three signed labels are

$$
\begin{aligned}
t_0 &= \bigl(4x+2a+(s\oplus B_{xz})\bigr)\oplus(16a),\\
t_1 &= \bigl(4y+2b+(s\oplus C_{yz})\bigr)\oplus(16b),\\
t_2 &= 4z+2(a\oplus b\oplus s)+s .
\end{aligned}
$$

Integer division of $t_i$ by 2 gives the middle and division by 16 gives
the branch. The six ordered middle–signed-middle margins are bijective.
The 2,048 middle triples are distinct. Joining the two faces on each
edge gives 128 components on 16 faces each. The signed incidence
matrix Q has $Q^TQ$ spectrum $32^{(16)},64^{(48)},80^{(32)}$.
The verifier uses the integer cubic annihilator and its first two
traces as in the [joint Gram test](middle_flag_obstruction.md).

At each signed label enumerate every four-row induced matching in the
full signed pair support of the other two sectors with four different
branches on both sides. For the original saved CSV, every signed label
has an uncovered row. For the new example these matchings give exact
partitions. They can also be paired into sibling leaves. Use bit 1 of
the packed label (weight 2) as the depth-three bit, reversing it in
sector 2 for $z=3,7,9,13$. Within each signed label, pair matchings
whose words in both other sectors are bitwise complements. An exact
cover by four such pairs gives four depth-six lines and their eight
leaves. The verifier checks every parent fibre and every complementary
prefix pair in the resulting hierarchy.

## Independent switches and exact count

In any face component one may exchange the two sector-2 middle labels
$2z$ and $2z+1$, moving their sign bits with them. All rows of a
component have the same z. In packed labels the move is $t_2\gets t_2\oplus 2$. The unsigned face set of each component and
every signed pair multiset within it are invariant, as checked directly
for each of the 128 possible single switches. Therefore arbitrary
subsets also preserve the faces, margins, pair supports and joint Gram.
The sector-0 and sector-1 signed pair on a row uniquely identifies it,
so the switches give $2^{128}$ distinct tables on the fixed labels.

All admissible leaves in sectors 0 and 1 stay available, with exactly
the same four row indices. Membership in either signed fibre is fixed.
The two sector-2 signed labels exchanged by a switch have identical
neighborhoods on both other sectors, and they share their depth-two
branch. These observations preserve both the induced-matching and the
branch tests for every block.

The sector-2 count separates over the 16 values of z. For each z there
are eight switches, and four signed middles to partition. For each
sign, enumerate the admissible four-row subsets on all 64 rows before
assigning the twin bit. After applying a switch mask, keep only the
blocks inside each designated 32-row fibre, then test exact cover. For
**each** of the sixteen z, the census is

| Number of switches | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Masks admitting the four partitions | 1 | 0 | 8 | 0 | 18 | 0 | 8 | 0 | 1 |

Thus exactly $36^{16}$ tables admit all 192 partitions. The paired
completion above is checked for the unswitched representative.

## Two rows force a grid

Take $i=2$ and branch $K=3$, with branches numbered from zero.
Rows 1725 and 1753 both belong to branch 1. For each row and each of
sectors 0 and 1, there are precisely two admissible leaves containing
that row. Both have the **same** entry for the pair (component, middle)
of their unique K-row, as follows. Components are named by their least
row index.

| Exterior row | K-row read from its sector-0 leaf | K-row read from its sector-1 leaf |
|---:|---:|---:|
| 1725 | (184, 31) | (220, 24) |
| 1753 | (220, 24) | (184, 30) |

In the base table both 30 and 31 must therefore use the bit opposite
24. After arbitrary switches, the two readings from component 220
still select the same middle (24 or 25). The two readings from
component 184 select 30 and 31 in some order. **Middles 30 and 31
must have the same depth-three parent.** But the faces
$(0,2,30)$ and $(0,2,31)$ share an edge and persist after all
switches. The repeat theorem now gives a nine-tip grid. The
[grid theorem](../thin/grid_path_closure.md) gives a thin suboctagon,
so [De Bruyn’s theorem](https://doi.org/10.1016/j.disc.2015.04.022) identifies any such ambient octagon as Ree–Tits.
In fact the model has doubled triples at every root, so these simple
tables cannot be realized there either.

For the base table the projection obligations alone leave two cuts at
each branch of sectors 0 and 1 and a unique cut at each branch of
sector 2. Adding the repeat obligations removes that last cut at all
four sector-2 branches. The two-row certificate needs just one of them.

Run from the repository root. The model control verifies the projection
identity at all 2,048 rows for each of the three choices of p at line 0.

    python octagon/middle_leaf_pencil.py --classical-control

The [eight-projection theorem](middle_pencil_fan.md) excludes all $2^{256}$ twin refinements even with free choices of every sector tree. The [five-line pencil test](middle_pencil_orbits.md) compares incident signed charts before choosing their leaves.
