# Trace parity is constant in every generalized octagon of order (2,4)

**Theorem.** Choose either orientation of the two other points on each line through a point $x$. Write $s_i(r)=\pm1$ for the choice nearer $r$ when $r$ is opposite $x$, and $R(x,r)=\prod_i s_i(r)$. Then $R(x,r)$ depends only on $x$, for every choice of orientations.

The argument below is unconditional. It uses the sibling calculation in [apartment trace counts](apartment_trace_counts.md) and a short consequence of the spectral gap. In particular it makes no assumption about automorphisms or the existence of a grid.

## The consequences of mixing

Suppose some point sees both parities. By the propagation argument in the linked note, every point sees both. At every point the outer graph then consists of two components, exactly the two parity classes. Each point at distance three has two outward lines of each parity, by the [component count](../octagon/README.md) and the [exclusion of size 256](../octagon/component_moment.md). The sign $R$ is constant across each outer edge.

For points $x,h$ at distance three in the point graph, let $k$ denote the first direction from $x$ to $h$. Form the four-by-four matrix with rows indexed by directions other than $k$ at $x$ and columns by the four outward lines at $h$. In each column choose one of its two outer points $r$ and write $s_i(r)$ in row $i$. This matrix records projection between opposite lines, so its transpose is the corresponding matrix with $x,h$ exchanged, up to row and column sign changes. Exactly two columns have each product sign, and exactly two rows have each product sign.

Call two rows a matched pair if they are equal up to overall sign. There can be **at most one** such pair. Any pair must lie within one of the two row parity classes. Two pairs would make the product of the four rows constant across columns.

## A product of component signs

Fix a line $U=\{x,y,z\}$. Write $X,Y,Z$ for the three sets at incidence distance seven from $U$ projecting to $x,y,z$, respectively. For instance $Z$ consists of points at point distance three from $z$ and four from $x,y$. Each exterior line (a line opposite $U$) has one point of each set. Its three labels are the first directions off $U$ on the paths from $x,y,z$ to the respective points.

For $r\in Z$ put $f_z(r)=R(x,r)R(y,r)$. We show that $f_z$ depends only on the first direction from $z$ to $r$.

First take a point $t$ at distance two from $z$ off $U$. The points $x,y$ are siblings at distance three from $t$. The two matrices rooted at $t$ with boundary points $x,y$ have the same multiset of columns up to sign by the sibling identity. Indeed their six row-pair sums agree, as do the sums of the column products, and these characters together with the constant determine the eight classes modulo negation. Consequently the vectors of four row products agree up to one overall sign. By transposition these are the four signs $R(x,r)$ and $R(y,r)$, each up to one overall sign, on the four outward lines at $t$. Either child on each line gives the same value. Thus $f_z$ is constant on all eight children of $t$.

Extend $f_z$ by zero to the rest of the distance-three shell of $z$. At any $p\in X$ the four neighbors in $Z$ give the same $R(y,\cdot)$ as $p$ and two of each $R(x,\cdot)$ by the boundary count at $p$ relative to $x$. The fifth boundary neighbor relative to $z$ is in the branch $U$. The sum is therefore zero, and likewise for $p\in Y$.

To finish this step, let $D$ have rows the opposite points of $z$ and columns its distance-two points, with entry one when the column lies on a geodesic from $z$ to the row. The vector of parent values just obtained lies in $\ker D$. Columns have weight 64, are disjoint within a branch, and intersect in four places across branches. In the latter case the two parents are opposite via $z$ and their four other geodesics have midpoints opposite $z$. Hence $D^TD$ acts as $64I$ on within-branch contrasts. The parent values are constant in each branch, as claimed. Each of the four directions occurs once among the four exterior neighbors of any $p\in X$, by projection from $p$ to $z$. The resulting sign function $\sigma_z$ on those directions has two of each sign.

By cyclic symmetry we have $\sigma_x,\sigma_y$ as well. On each exterior line, with labels $i,j,l$ at $x,y,z$, respectively,
$$
                 \sigma_x(i)\sigma_y(j)\sigma_z(l)=1.
$$
In the product each root contributes two equal component signs.

## Incompatible pairs at a single pencil

Fix $x$ and keep $U$ as one of its five directions. On the outer graph at $x$, which is $Y\cup Z$, put $s= f_y$ on $Y$ and $s=f_z$ on $Z$. Across an edge of color $i\ne U$ the multiplier of $s$ is $\sigma_x(i)$ by the preceding identity. Across an edge of color $U$ it is one because the two leaves have the same first direction at their projection on $U$.

Let $D$ be the two negative directions of $\sigma_x$. The function $\prod_{i\in D}s_i$ has exactly the same multipliers. Their quotient is constant on each of the two components and therefore equals $\pm1$ or $\pm R(x,\cdot)$. On $Y$ the sign $s_U$ is fixed. Replacing $D$ by its complement in the four directions off $U$ if needed, we obtain a two-element set $D_U$ off $U$ and a constant sign $\epsilon$ such that
$$
              R(z,q)=s(q)R(x,q)=\epsilon\prod_{i\in D_U}s_i(q)
              \quad(q\in Y).
$$

Now let $h$ be any point at distance three from $x$ whose first direction is $k\ne U$. Then $h\in X$. Choose the $Y$ endpoint on each outward line at $h$ in the matrix rooted at $x$. All four have component sign $R(z,h)$ at $z$. Their sign products on $D_U$ thus agree. The $k$ and $U$ signs are both fixed on these four points, so replacing $k$ by $U$ if present gives a matched pair of rows
$$
                        A(k)=(k\ U)D_U .
$$
Here $(k\ U)$ is the transposition on the five directions. Since there is at most one matched pair, this expression is independent of $U\ne k$.

Number the directions so $D_0=\{1,2\}$. Then $A(3)=A(4)=\{1,2\}$. Taking $U=1$ forces $D_1=\{3,2\}$ from $k=3$ and $D_1=\{4,2\}$ from $k=4$. This contradiction proves the theorem.

## Consequences

The trace set has exactly sixteen words at every point, each realized 64 times, by the five outer matchings. Orienting each pencil suitably gives product $+1$. Equivalently, for the binary point opposition matrix $P$, choose one neighbor $a_i$ per direction so the number of them opposite any outer point is even. Then
$$
                          \sum_i P_{a_i,*}=0\quad\text{over }\mathbb F_2.
$$
Inside radius two all entries vanish. At radius three exactly the four neighbors in other directions are opposite. The single-parity conclusions of [apartment trace counts](apartment_trace_counts.md) now hold everywhere. They still allow different triple counts at a root.
