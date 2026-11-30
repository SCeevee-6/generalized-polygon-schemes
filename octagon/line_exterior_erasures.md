# Recognizing a root with three folded columns missing

**Theorem.** Let $B$ be the folded incidence matrix at a line of a
GO$(2,4)$. If deleting three columns from $B$ and three columns from
the Ree–Tits matrix gives isomorphic matrices, the octagon is Ree–Tits.
All 2,048 rows are retained, including rows whose weight drops to zero.
The isomorphism may permute rows and surviving columns arbitrarily.
It need not preserve sector labels or a proposed leaf split.

In particular every nonclassical root must disagree with the classical
matrix on at least four whole columns under every alignment. The
verification proves more for eleven explicit sets of 48 deleted columns
and all their images under the root stabilizer. Arbitrary redistributions
of the missing incidences are allowed.

## Certifying one set of missing columns

Transport the surviving part of any proposed matrix to the fixed model.
Each surviving column has eight rows to be split into two sets of four.
The [cycle argument](line_exterior.md#the-fixed-ree-tits-folded-matrix-determines-its-leaf-split)
applies to every simple cycle on surviving columns. On an eight-cycle
every turn must change leaves. On a ten-cycle at least three of the five
turns must change leaves. Otherwise the cycle, lifted using the inward
line at each change, has fewer than sixteen incidence edges.

The verifier enumerates the classical support cycles once and filters
out every cycle meeting an erased column. At each remaining column an
eight-cycle can force two rows to receive opposite bits. If some
classical forced pairs lose their witnesses, the now-unpaired rows
receive independent bits. Clauses on every subset of five rows
require four of each bit. The label of the least surviving row at each
column fixes the exchange of the two leaves. For every surviving
ten-cycle, each triple of its turns must include a change.
The known split satisfies the resulting clauses. After blocking it,
the solver returns an unsatisfiability proof for each of the eleven
sets. A second solver replays the additions by reverse unit propagation
through the empty clause. The retained splits are thereby fixed.

Keep the exterior rows, these known leaves and the inward line connecting
each known pair. For a missing leaf its four rows must have pairwise
distance at least fourteen in this retained incidence graph. Any shorter
path together with the two new incidences would give a cycle shorter
than sixteen. Enumerate every four-clique in this far relation among
rows with a positive deficit. Each row must belong to exactly its deficit
number of selected quartets. Two missing leaves cannot have the same
quartet, since two lines cannot share two points.

Whenever a row has as many available quartets as its remaining deficit,
all of them are forced. After selecting them, remove other quartets
meeting a saturated row. For each of the eleven sets this procedure
fills all deficits and gives exactly the 96 original leaf supports. At
this point the entire fine matrix $M$ has been recovered, with no
assumption on the missing sibling pairs. In the exterior of $M$ alone
the verifier computes all leaf-to-leaf distances. The only unordered
pairs at distance at least fourteen are the 768 classical pairs. Every
true sibling pair must be among them by girth. This restores $B$ and
the [classical exterior criterion](line_exterior.md) identifies the
octagon.

## Covering all triples

The [eleven lists](line_exterior_erasures.json) use zero-based column
indices in the sorted ATLAS line ordering. Three words in the supplied
point generators fix the root line. Their induced permutations on the
768 columns generate 12,288 distinct permutations and act transitively.
The cover check only needs that these permutations are induced by
automorphisms and that their enumerated images cover the triples.

Send the first column of a triple to 0. For every image of a certified
48-set containing 0, mark all pairs of its other columns. All
$\binom{767}{2}=293,761$ pairs are marked. Hence each of the
$\binom{768}{3}=75,202,816$ triples lies in a certified set. If only
those three columns are missing, discard the other 45 columns of the
set from the observed matrix and apply its certificate. The same
argument covers one or two missing columns.

The [adjacent-root rank tests](line_exterior_pencil.md) distinguish
trades that fail before this girth calculation, including paired
candidates passing the full rank drop at both roots. The existence of
a root in the certified family in every octagon remains open.

Run from the repository root with NumPy, SciPy and python-sat.

    python octagon/line_exterior_erasures.py

The [seven-row argument](folded_cube.md) subsequently raised the
uniform column bound to 127 and also permits row erasures.
