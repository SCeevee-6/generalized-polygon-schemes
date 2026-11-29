# An exact rank condition on the sibling matching

Root an arbitrary generalized octagon of order (2,4) at a line. Write H
for its depth-seven points and depth-eight lines, and M for their incidence
matrix, with 2,048 rows (lines) and 1,536 columns (points). A proposed
perfect matching identifies the two leaves on each missing inward line.
Sum the two columns of each proposed pair to get a matrix B with 768 columns.

**Theorem.** For the true matching,
$$\operatorname{rank}_{\mathbb R}M-\operatorname{rank}_{\mathbb R}B=692.$$
In particular a second octagon requires an *unmarked* perfect matching
satisfying this exact equality at every root. The marks are defined in
the [single-line grid test](line_exterior.md). The proof allows arbitrary
component sizes, point stabilizers and layer metrics.

## The 78-dimensional subspace

Let W be the real kernel of M acting on leaf functions. The ambient
point adjacency matrix A has eigenvalues 10, 5, 1, −3, −5. Its
−5 eigenspace consists of the point functions summing to zero on every
line, since point–line incidence N satisfies NNᵀ=A+5I. It has dimension
78. Restriction to the leaves is injective: on every inward line the
two child values determine their parent, successively through the tree.
Let V be this 78-dimensional restriction in W.

If f belongs to W perpendicular to V, extend f by zero to all points.
This extension is orthogonal to the ambient −5 eigenspace. The smallest
positive eigenvalue of NNᵀ is two. Writing \(p,q\) for true sibling
leaves gives
\[
  2\|f\|^2 \ \le\ \|N^Tf\|^2
  =\sum_{\{p,q\}} (f(p)+f(q))^2 \ \le\ 2\|f\|^2 .
\]
Thus every such f is constant on siblings and the extension has
adjacency eigenvalue −3. In particular, at each depth-five parent
the sum of the four pair values on its outward lines is zero.

## Which ambient functions are constant on siblings?

For a true sibling-constant f in V the zero sum on the inward line
determines its value on the depth-five parent. Each pair of leaves has
value minus one half of the parent value. Therefore the three
depth-five ancestors of each exterior line have values summing to
zero. We show that only the sector constants, summing to zero, solve
this last system.

There are 32 middle lines at depth four in each of the three sectors.
Each has two child points at depth five. Give the children arbitrary
signs + and −. A uniform exterior line selects a middle and a sign in
each sector. Every middle in one sector occurs exactly once with every
signed middle in a second sector. Indeed a common prefix of depths
four and five on two distinct exterior lines would give a cycle of
length at most fourteen through the two sectors. There are 32·64=2,048
possible pairs. In particular the middle choice in one sector is
independent of the entire signed choice in another.

For a pair of middle lines m,n in different sectors, the two exterior
lines using both give a bijection of their two children. Write
\(S_{mn}=+1\) if the signs agree under that bijection and −1 otherwise.
The lines m,n are opposite. One of their three arms runs through the
root, and the other two run through the two exterior lines just counted.
Consequently matched children have point distance three and unmatched
children have distance four.

Use the unit point vectors with inner products \((-1/2)^{d(x,y)}\) in
the −5 eigenspace. For each middle take the difference of its two
child vectors divided by \(\sqrt3\). These 32 differences are
orthonormal within each sector: the tree paths between children of
distinct middles in one sector have length at most eight, and all four
cross-distances agree. Between sectors the inner product is
\(-S_{mn}/8\). Thus every 32-by-32 cross sign matrix has operator norm
at most eight, being eight times the cross Gram of two orthonormal
families.

Write an arbitrary function of a sector's depth-five point as
\(c_i(m)+a_i(m)\epsilon\), with \(\epsilon\) its sign. If three such
functions sum to zero on every exterior line, condition on the middle
m in sector i. Independence just proved shows \(c_i\) is constant,
and the three constants sum to zero. For the remaining signed terms
the mean square, multiplied by 32, is
\[
 \sum_i\|a_i\|^2+
 \frac{2}{32}\sum_{i<j}a_i^T S_{ij}a_j
 \ \ge\ \frac12\sum_i\|a_i\|^2 .
\]
Here each middle pair has probability 1/1,024, and the norm bound
and \(2xy\le x^2+y^2\) give the inequality. Vanishing therefore
forces all three signed terms to vanish. This also proves that the
2,048-by-192 incidence matrix of exterior lines against their depth-five
ancestors has **real rank exactly 190**.

The two independent sector constants on the leaves do extend to
ambient line-zero-sum functions. Give each parent minus twice its
child-sector value, continuing inwards. The sum on the root line
vanishes. Hence the sibling-constant subspace of V has dimension two.

## The rank drop and a constraint on the next partition

The sibling-constant subspace of W is naturally the kernel of B.
All of \(W\ominus V\) belongs to it, and its intersection with V
has dimension two. Thus \(\dim\ker B=\dim\ker M-76\). Subtracting
the respective column counts gives the stated rank drop.

For every kernel vector of B, the sum of its four entries on the
lines of a depth-five parent is constant within that sector. Indeed
the contribution of \(W\ominus V\) sums to zero at every parent by the
−3 equation, and the remaining contribution is a sector constant.
Consequently any proposed groups of four at the next stage must have
the same vector sum within each sector, simultaneously for every
kernel basis vector.

In the Ree–Tits model the ranks at 1,536, 768 and 192 columns are
1,455, 763 and 190. The [verifier](line_exterior_rank.py) gives
modular lower bounds at prime 101. It checks five independent integer
kernel vectors for the middle matrix: two sector constants and a
contrast from the two outer components at each of the three points on
the root line, with opposite signs in the two participating sectors.
These give the matching upper bound, and the universal identities give
the other two upper bounds.

    python octagon/line_exterior_rank.py

For two [root lines through the same point](line_exterior_pencil.md),
the first two sectors can be unfolded from their common incidence data.
The successive rank gains for unfolding the three sectors in any order
are 256, 252 and 184.
