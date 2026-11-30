# Folded incidence at two lines through a point

Let two distinct root lines meet at $p$ in a GO$(2,4)$. Their folded
matrices determine 512 of the 768 leaf splits at **each** root once the
common rows and line labels have been identified. If $C$ is the resulting
2,048-by-1,280 partially unfolded matrix at either root, then
$$
  \operatorname{rank}_{\mathbb R} C-\operatorname{rank}_{\mathbb R} B=508,
  \qquad
  \operatorname{rank}_{\mathbb R} M-\operatorname{rank}_{\mathbb R} C=184.
$$
These equalities apply before the other 256 splits have been chosen. A
calculation below excludes simultaneous changes at two roots that pass
the full rank-drop test at both. An [erasure certificate](line_exterior_erasures.md)
also excludes every nonclassical single-root matrix that agrees with the
classical one outside three columns, up to row and column permutations.

## Reading a common point from the folded matrices

Measure incidence distance from $p$. Write $L_0,\ldots,L_4$ for the
lines through $p$, $T_k$ for the 512 lines at distance seven whose
unique path starts with $L_k$, and $A_k$ for the 64 lines at distance
five in that branch. These counts follow from the tree through depth
seven. Each point in the set $O$ of 1,024 opposite points lies on
exactly one member of each $T_k$. Indeed the five geodesics arrive on
its five different lines and start on the five different lines at $p$.
Each member of $T_k$ contains two points of $O$ and its predecessor at
distance six.

At $L_i$, the rows of $B_i$ are the four $T_k$ with $k\ne i$. The columns
are $T_i$ and the four $A_k$ with $k\ne i$. This follows by changing
the root across the first edge of the unique path to a depth-five or
depth-seven line. For $r\in T_k$, $k\ne i$, its three entries are its
depth-five ancestor in $A_k$ and the two members of $T_i$ through its
points in $O$. Thus $T_i$ accounts for the two sectors at the points
of $L_i$ other than $p$.

For a second root $L_j$, the following are explicit necessary tests on
a proposed alignment. Write $B_i(r)$ for the set of columns used by row
$r$.

1. The 1,536 common rows have identical entries in the 192 common
   ancestor columns. The two 512-by-512 blocks $B_i[T_j,T_i]$ and
   $B_j[T_i,T_j]$ are transposes. Their common support is a bipartite
   graph $P$ on $T_i,T_j$ of degree two. Its 1,024 edges label $O$.
   An edge $uv$ labels the unique common point of lines $u,v$.
   Every cycle of $P$ has length at least eight, since it lifts to an
   incidence cycle of twice that length.
2. At a common row $r$, the two members of $B_i(r)\cap T_i$ and the
   two of $B_j(r)\cap T_j$ must induce **exactly two disjoint edges**
   of $P$. They label the two opposite points on $r$. An extra edge
   would join lines through different points of $r$ at a third point
   and give an incidence six-cycle.
3. At a row $v\in T_j$ of $B_i$, use the two edges of $P$ incident
   with $v$. At a common row use the two edges just recovered. Replace
   the two $T_i$ entries in every row by these edge labels. Keep the
   ancestor entry. This constructs $C_i$, and exchanging $i,j$
   constructs $C_j$. Every edge label must have four rows at either
   root. The three common rows through that label agree, and each root
   has one additional row. The 192 common ancestor columns must
   eventually use identical leaf splits on their common supports.

For an unlabelled pair the requirement is the existence of such an
alignment. The charts need no leaf names to construct $C_i,C_j$.

## The exact partial rank

Use the [full rank theorem](line_exterior_rank.md). On the leaves let
$W=\ker M$. The differences between sibling values of functions in
$W$ are exactly those obtained from the 78-dimensional ambient
line-zero-sum space $V$. Indeed $W$ is the sum of the restrictions of
$V$ and sibling-constant functions. For a set $D$ of folded columns
let $s(D)$ be the rank of these difference functionals on $V$.
If the columns in $D$ remain folded while all others are split, the
kernel has dimension $\dim W-s(D)$. Comparing column counts gives
$$
 \operatorname{rank} C_D-\operatorname{rank} B=692-|D|+s(D).
$$
For $C_i$ the set $D$ consists of the 256 depth-five lines in the four
branches at $p$ other than $i$. We prove $s(D)=72$.

Represent $V$ by its unit point vectors $e_y$, with
$\langle e_y,e_z\rangle=(-1/2)^{d(y,z)}$ in **point** distance.
Write $f(y)=\langle f,e_y\rangle$. The sum of the three vectors on
every line vanishes. For a depth-five line $g$ with depth-six children
$u,v$, put $h_g=(e_u-e_v)/\sqrt3$. Let $U_p$ be the span of $p$ and
its ten neighbours in this representation. It has dimension six.
The five unit differences of the neighbour pairs on the five lines
through $p$ are mutually orthogonal and perpendicular to $e_p$.
Each $h_g$ is perpendicular to $U_p$. The two children have equal tree
distances to each of these eleven points, and those paths have incidence
length at most eight. Girth sixteen makes each path shortest.

Here is a quantitative spanning argument. For $f\perp U_p$ let
$F_t=\sum_{d(p,y)=t} f(y)^2$. The point vectors form a tight frame with
frame constant $1755/78=45/2$, since they are the scaled columns of
the rank-78 orthogonal projector. Also $\sum_y e_y^{\otimes3}=0$.
Its squared norm divided by 1,755 is
$$
  1-10/8+80/64-640/512+1024/4096=0.
$$
Contracting with $e_p\otimes f\otimes f$ and using $F_0=F_1=0$ gives
$F_4=2F_3-4F_2$. The frame identity now gives
$F_3=(15/2)\|f\|^2+F_2$.

The 80 points at point distance two form 40 sibling pairs. Their
normalized differences are orthonormal, since the four tree distances
between two different pairs agree and are at most eight incidence
edges. The sum on each pair is zero for $f\perp U_p$. Hence
$F_2\le(3/2)\|f\|^2$. Summing the squared depth-five differences over
all five branches yields
$$
 \sum_g\langle f,h_g\rangle^2
 =\frac{2F_3-4F_2}{3}
 =5\|f\|^2-\tfrac23 F_2
 \ \ge\ 4\|f\|^2.
$$
Here each depth-four parent occurs on four outward lines, with
$f(u)+f(v)=-f(\text{parent})$. In any one branch, each of the two
depth-two points has 32 such lines below it. Its 32 unit differences
are orthonormal by the same tree-distance argument. Discarding the
entire branch removes at most $2\|f\|^2$. The surviving 256 differences
therefore span $U_p^\perp$ with squared sum at least $2\|f\|^2$.
This proves $s(D)=78-6=72$ and the two stated rank identities.

In fact splitting the three sectors of a line in **any order** adds
ranks **256, 252, 184** successively. For two remaining sectors based
at points $p,q$ of the root line, the differences span
$U_p^\perp+U_q^\perp$, of dimension 76. To see this, the root line
spans a plane. At each of $p,q$ the four unit differences on its other
lines are perpendicular to that plane and to the four at the other
point, by the short tree paths through the root line. Thus
$U_p\cap U_q$ is exactly the plane. Use the formula for $C_D$ with
$|D|=512,256,0$ in turn.

## A family passing the original rank test at both roots

Fix the classical point $p$ and two of its lines $L_i,L_j$. In one
of the other three branches $k$, take two columns $a,b\in A_k$.
Keep the four individual leaves and their row supports, and re-pair
them across $a,b$ in either of the two ways. Use this change in both
folded matrices. The reciprocal blocks, the two opposite-point
entries on every shared row and their matching in $P$ are unchanged.
The common ancestor entries still agree. These are
$3\binom{64}{2}\cdot2=12,096$ labelled trades per root pair.

At each root let $K=\ker B$, represented by the five integer basis
vectors in the [rank calculation](line_exterior_rank.py). Write
$K(a)$ for the five evaluations at column $a$. The full fine matrix
$M$ stays fixed. The functions in $W$ constant on the other 766 pairs
are already constant on the two original pairs. Indeed the other two
sectors still span all 76 difference functionals. The trade therefore
imposes one additional equation on $K$, equality at $a,b$. Folded rank
rises from 763 to 764 exactly when $K(a)\ne K(b)$.

For the partial matrix $C$ keep the 254 unchanged pairs of the
$p$ sector folded. Their differences still span $U_p^\perp$.
In the preceding lower bound of two, removing two unit vectors costs
strictly less than two in operator norm. They are nonparallel because
their four distinct point vectors have pairwise off-diagonal inner
products of absolute value at most $1/2$, giving
$|\langle h_a,h_b\rangle|\le 2/3$. Consequently the old partially
folded kernel is the sum, on the leaves, of $K$ and the restrictions
of $U_p$. The new pairing again imposes equality at $a,b$ on this
kernel.

When $K(a)=K(b)$, the two evaluations on $U_p$ agree exactly when
the two columns have the same depth-two ancestor from $p$. For a
depth-six child, its distance to $p$ is three, its distance to its
first depth-two point is two, to the other point on that first line
is three, and to all other neighbours of $p$ is four. These distances
give its evaluations against the spanning point vectors of $U_p$.
Thus a trade with equal $K$ profiles but different depth-two ancestors
gives $\operatorname{rank} C'=1272$ and $\operatorname{rank} B'=763$.
The gain of 509 violates the adjacent-root identity even though
$1455-763=692$.

| First test excluding the trade | Labelled trades per root pair |
|---|---:|
| Full rank drop at one or both roots | 9,216 |
| Partial rank gain (509 at both roots) | 1,024 |
| Girth after both rank tests pass | 1,856 |
| Total | 12,096 |

The counts are checked for all ten pairs in the model pencil at point
zero. For roots 0 and 1, exchanging the second children of lines 56
and 544 gives a direct modular witness. At **each** root the modified
folded and partial matrices have ranks 763 and 1,272 modulo 101.
The kernel calculation above gives the matching real upper bounds.
For the last row of exclusions the classical fine exterior gives just
768 pairs at distance at least fourteen, precisely the original pairs.
The [three-column theorem](line_exterior_erasures.md) also rules out
a different fine lift or a different marking rescuing any nonclassical
support in this family.

Over a single root, allowing any two columns in the same sector gives
195,840 labelled whole-leaf re-pairings. The five kernel evaluations
have four classes of size 64 in each sector. Of these trades 147,456
fail the full rank test and 48,384 pass it. The counts throughout refer
to labelled changes, without quotienting by isomorphism.

Run from the repository root with NumPy, SciPy and python-sat.

    python octagon/line_exterior_pencil.py
    python octagon/line_exterior_erasures.py

The [leaf inertia theorem](line_exterior_inertia.md) gives a further test using these same 512 recovered splits. Its 1,280-column symmetric matrix has nullity at least 229 at each of the two roots.
