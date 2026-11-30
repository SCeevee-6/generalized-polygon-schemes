# Two inertia bounds for the opposite graph

Fix any point $p$ of a generalized octagon of order $(2,4)$. Let $H$ be
the adjacency matrix of the induced collinearity graph on all 1,024
opposite points. Counting eigenvalues with multiplicity,
$$
              n_{>1}(H)\le312,\qquad n_{<-3}(H)\le72 .
$$
Moreover $\dim\ker(H-I)\ge40$ and $\dim\ker(H+3I)\ge40$.
The bounds hold for both component patterns and all direction
maps. In a disconnected shell the counts are summed over both components.

## Reserving directions in the ambient quadratic form

Let $D$ be the adjacency matrix on the ball of point radius two,
and $S$ the 640 points at distance three. Deleting $S$ leaves the
disjoint union of the ball and the opposite graph. For a shift $t$,
let $k=\dim\ker(D-tI)$. The coupling from this kernel to $S$ is
injective. Each point of $S$ has a unique neighbour in the second
sphere, its parent. Thus vanishing of the coupling kills every value
in the second sphere, and the ball eigen-equations at zero-valued
points successively kill the first sphere and the centre.

For the full point adjacency $A$ this gives, with either sign,
$$
 n_\pm(A-tI)\ \ge\ n_\pm(H-tI)+n_\pm(D-tI)+k .
$$
To see this, retain the nonsingular part of $(D-tI)\oplus(H-tI)$,
the $k$ ball-kernel vectors and $k$ vectors from $S$ that pair
nonsingularly with this kernel. Eliminate the nonsingular part by
congruence. The matrix on the last $2k$ vectors then has blocks
$0,I;I,T$ in suitable bases. Subtracting half the lower diagonal
block by a change of basis gives $k$ positive and $k$ negative
directions. Other null directions may be discarded.

## The 91-point ball

The ball consists of the centre, five sibling pairs of neighbours,
and four further sibling pairs at each of those ten neighbours.
The edges are the ten first-level parent edges, the eighty second-level
parent edges, and the edges within the sibling pairs.

* At $t=1$ each of the 40 outer pairs contributes a negative
  antisymmetric direction and a symmetric null direction before
  coupling. The ten parents pair independently with the ten sums
  of their respective four symmetric directions. This gives ten
  hyperbolic pairs. The remaining 30 symmetric differences are null.
  The centre retains diagonal $-1$: it couples only to the parent
  halves of the hyperbolic pairs, whose inverse has zero parent-parent
  block. Thus $n_+(D-I)=10$ and $k=30$.
* At $t=-3$ each outer sibling pair has shifted eigenvalues 2 and 4.
  Eliminating it subtracts $1/2$ from its parent's diagonal. The ten
  parents are left with diagonal one and entry one to their siblings.
  Their five antisymmetric directions are null. The five symmetric
  directions have eigenvalue two. Eliminating them subtracts five
  from the centre diagonal three. Thus $n_-(D+3I)=1$ and $k=5$.

The ambient eigenvalues $10,5,1,-3,-5$ have multiplicities
$1,351,650,675,78$ from the point intersection array. At $t=1$ the
ambient positive index is 352; reserving $10+30$ leaves 312. At $t=-3$
the negative index is 78; reserving $1+5$ leaves 72.

## Two forced multiplicities in the outer graph

For an ambient $t$-eigenvector $f$, its values on $S$ are orthogonal
to the $k$ independent boundary images of $\ker(D-tI)$: this follows
by testing the ball equation against each vector of that kernel.
Consequently at least $m_t(A)-(640-k)$ independent ambient
$t$-eigenvectors vanish on $S$. Restrict these to the opposite
shell. Their restrictions are $t$-eigenvectors of $H$, and the
restriction is injective: a vector vanishing on $S$ and the opposite
shell would be a ball-kernel vector with zero boundary coupling.
Thus $m_1(H)\ge650-640+30=40$ and
$m_{-3}(H)\ge675-640+5=40$. In a connected shell, the inherited
Clebsch eigenfunctions supply ten and five of these dimensions
respectively. At least 30 and 35 additional dimensions are required.

## The connected square-free example

For the [explicit signed double cover](contracted_square_covers.py) the
sheet-even and sheet-odd adjacency blocks have positive subspaces for
the shift by one of dimensions 131 and 193. Their sum 324 violates the
first bound. This excludes the uncoloured graph independently of the
[quartet obstruction](double_cover_boundary.md).

The [checker](outer_inertia.py) computes the characteristic polynomial
of the ball by integer polynomial factors from its rooted subtrees.
It also produces integer matrices $F$ for which $F^T(H_{\rm block}-I)F$
is strictly diagonally dominant with positive diagonal. Floating point
only proposes the columns. Integer arithmetic verifies positivity and
bounds on intermediate products.

    OPENBLAS_NUM_THREADS=1 python octagon/outer_inertia.py
