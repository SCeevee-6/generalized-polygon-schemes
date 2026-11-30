# Leaf inertia and an adjacent-root test

At any root line of a generalized octagon of order $(2,4)$, let $H$ be
point adjacency on the 1,536 leaves, including the sibling edges.
**The positive, zero and negative indices of $H+3I$ are exactly
$(975,485,76)$.** This gives a test on the two partially unfolded charts
of [adjacent roots](line_exterior_pencil.md) and rejects every two-column
re-pairing in a single sector of the classical fine exterior.

## The two-root condition

Let $B$ contain the sums of the sibling columns of the fine incidence
matrix $M$, and let $D$ contain their differences in any orientations.
Let $P_B$ be orthogonal projection onto the real column space of $B$,
and write $k=768-\operatorname{rank}B$. Then
$$
                         G=D^T(I-P_B)D
$$
has 76 eigenvalues zero, $485-k$ equal to four, and $207+k$ strictly
greater than four. Thus the [rank gain of 692](line_exterior_rank.md)
comes with a gap and a prescribed multiplicity.

Two incident roots determine the two leaves in each of 512 columns at
either root after alignment. Form $D_T$ from these 512 signed differences.
At both roots the entirely observable matrix
$$
 C_T=\begin{pmatrix}B^TB&B^TD_T\\D_T^TB&D_T^TD_T-4I\end{pmatrix}
$$
has at most 975 positive and 76 negative eigenvalues and **nullity at
least 229**. Indeed it is a principal submatrix of the full matrix for
all 768 differences, congruent to twice $H+3I$ by the orthonormal
sibling sums and differences. Equivalently $G_T=D_T^T(I-P_B)D_T$ has
at most 76 eigenvalues below four, at most $207+k$ above four, and
at least $229-k$ equal to four. Four of its eigenvalues are zero by
the adjacent-root rank gain of 508. These conditions require no choice
for the other 256 splits.

## A joint test using all five branches

Two aligned roots through $p$ also determine the outer graph $X$ on
the 1,024 points opposite $p$ and a $320$-by-$1,024$ matrix $P$.
Its rows are all 320 depth-five lines from $p$, 64 in each branch;
$P_{gv}=1$ when the depth-seven line of that branch through $v$
descends from $g$. The two charts together supply each ancestor:
use the chart in which that depth-seven line is an exterior row,
then use the two point labels recovered for the row. Each column of
$P$ has five ones and each row sixteen.

For every such pair the integer matrix
$$
                        8(X+3I)-P^TP
$$
has at most **671 positive** and **78 negative** eigenvalues, hence
nullity at least **275**. Here $X$ denotes adjacency. This condition
mixes the fifth branch with the other four and uses no depth-six
point labels.

Indeed compress the ambient form $A+3I$ to the opposite points and
the 320 unnormalized sums of sibling pairs in the distance-three
sphere of $p$. Each pair has squared form eight, distinct pairs
are orthogonal for this form, and their block against the opposite
points is $P$. This space is orthogonal for the form to the eleven
point coordinates at distance at most one from $p$. Their block is
positive definite: the five sibling blocks have eigenvalues two
and four, and eliminating them leaves $3-5/2=1/2$ at $p$.
The ambient positive index is $1755-675-78=1002$. Reserving eleven
directions and eliminating the positive $8I$ block leaves at most
$1002-11-320=671$. The ambient negative index is 78. The checker
rebuilds $X,P$ from the model geometry and tests the resulting
1,024-dimensional matrix at prime 101. Its modular nullity is exactly
275, so the universal lower bound is attained over the reals. Both
inertia bounds are therefore attained in the model as well.

## Saturating the ambient negative index

Let $S$ be the 192 depth-five points, $J$ adjacency on the remaining
27 interior points and $A$ adjacency on all points. Removing $S$
separates $J$ and $H$. The 27 interior points are the root triangle
and four sibling pairs at each vertex of that triangle. In $J+3I$
each pair has block with diagonal three and off-diagonal one.
Eliminating a pair subtracts $1/2$ from its parent's diagonal.
The root block becomes the all-ones matrix. Hence $J+3I$ is positive
semidefinite with kernel dimension two. Its kernel couples injectively
to $S$, since each outer child in the 27-point ball has descendants
in $S$, and zero child values force zero root values.

Write $R$ for the matrix swapping sibling leaves. On the leaves,
$H+3I=M^TM-I+R$. In orthonormal sibling coordinates, twice this
quadratic form is the matrix $C_T$ above with all columns included.
Eliminate the nonsingular part of $B^TB$. The remaining form is
zero on $\ker B$ and equals $G-4I$ on the difference coordinates.
Now $\operatorname{rank}G=\operatorname{rank}M-\operatorname{rank}B=692$,
so $H+3I$ has at least 76 negative directions.

The ambient matrix $A+3I$ has exactly 78 negative directions. The
[bordered-form argument](outer_inertia.md) reserves two of them for
the ball kernel, so $H+3I$ has exactly 76. Moreover the boundary images
of **all** kernel vectors of $(J+3I)\oplus(H+3I)$ together have rank
exactly two. Indeed each independent image adds one more hyperbolic
pair to the nonsingular part. The two ball images already span this
space. Consequently every leaf $-3$ eigenfunction extends uniquely
to an ambient $-3$ eigenfunction zero on $S$: use the unique ball
kernel vector cancelling its boundary image. The converse follows by
restriction.

## Rank of the depth-five boundary

It remains to compute the dimension of the span of the $-3$ point
vectors on $S$. Their unit inner products at point distances zero
through four are $(320,-96,8,8,-5)/320$ by the intersection-array
recurrence. Each sector has 32 sibling pairs in $S$ below its 32
depth-four lines. Use normalized sums and differences in each pair.
These two subspaces are orthogonal even across sectors: between two
pairs in distinct sectors the two matched distances are three and the
two unmatched distances are four, by the
[middle-line calculation](line_exterior_rank.md).

On the differences the diagonal blocks are $(13/10)I$. Each cross
block is $13/320$ times a sign matrix of operator norm at most eight,
as proved in the same middle-line calculation. The sum of the two
cross-block norm bounds is $13/20<13/10$, so this whole block is
positive definite.

On the sums each sector has diagonal $7/10$. Distinct pairs in that
sector have entry $1/20$ when below the same depth-two line (eight
pairs per line) and $-1/32$ otherwise. These follow from the tree
distances two or three in the first case and four in the second.
The eigenvalues on contrasts within the four groups and between their
averages are $13/20$ and $13/10$. The sector row sum is $3/10$.
Every entry across sectors is $3/320$, also with row sum $3/10$.
Thus the three sector constants carry $(3/10)$ times the all-ones
matrix; its kernel is the entire nullspace. The boundary Gram rank
is 190.

The ambient $-3$ eigenspace has dimension 675. Exactly $675-190=485$
of its dimensions vanish on $S$. The extension bijection gives the
stated leaf nullity; the positive index is $1536-485-76=975$. The
Schur complement now gives the exact multiplicity of four in $G$.

## Two-column changes with the fine incidence fixed

Replace sibling pairs $(a,b),(c,d)$ by $(a,d),(c,b)$. The change to
$H+3I$ is $uv^T+vu^T$, with $u=e_a-e_c$ and $v=e_d-e_b$.
If the two evaluation differences are independent on the old leaf
kernel, the new inertia is **$(976,483,77)$**. In fact one can choose
a complement to that kernel on which both functionals vanish by
adjusting each complement vector inside the kernel. On the old
kernel the change supplies one hyperbolic pair.

The [checker](line_exterior_inertia.py) verifies independence for both
re-pairings of every pair of columns in each sector of the Ree–Tits
model. It uses the Schur complement of the boundary Gram on the leaf
points, the Gram of the point vectors after projection off the boundary
span. The two differences are independent whenever their two-by-two
Gram determinant is nonzero. A nonzero reduction modulo a prime
certifies this over the rationals: the checker inverts a nonsingular
190-point principal minor at that prime. It also checks the shifted
leaf rank modulo 101 directly.

All $3\binom{256}{2}\cdot2=195{,}840$ labelled changes fail this
single inertia test, including all 48,384 that pass the rank gain
of 692. This excludes these proposed splits on the fixed fine
exterior. Recognition from erased folded data is treated separately
in the [seven-row theorem](folded_cube.md).

    OPENBLAS_NUM_THREADS=1 python octagon/line_exterior_inertia.py
