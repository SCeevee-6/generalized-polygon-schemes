# A gap in the number of exceptional apartment counts

In a generalized octagon of order $(2,4)$ let $N_j(x)$ count occurrences of $j$ among the 10,240 [apartment triple counts](apartment_trace_counts.md) at $x$. These counts take values in $\{18,20,22,24\}$ by [uniform trace parity](uniform_trace_parity.md). Put
$$
 W(x)=N_{22}(x)+3N_{24}(x),\qquad
 B_* = \{x:N_{20}(x)<10240\}.
$$

**Theorem.** At each point either $W(x)=0$ or $W(x)\ge1440$. In the latter case at least four directions have some signed pair sum that varies among the children of a distance-two parent. At every point in $B_*$ at least 480 entries differ from 20. If the octagon is not Ree–Tits, then
$$
 |B_*|\ge68,\qquad
 \sum_x (10240-N_{20}(x))\ge32640 .
$$
At least 26 roots must have $W(x)\ge1440$, so at least 12,480 entries exceed 20 and $\sum_x W(x)\ge37440$. The [upper-bound theorem](trace_upper_bound.md) would give uniqueness if this positive alternative could be excluded.

## A projection equation on the Petersen graph

Work at a point $x$, using signs with product $+1$ and the notation of the upper-bound theorem. Sample an opposite point $y$ uniformly. In branch $k$ denote by $c_k$ and $L_k$ the point at distance two and the next line on the geodesic from $x$ to $y$. There are 16 possibilities for $c_k$, each with four lines $L_k$, each line occurring 16 times. For $l\ne k$, $L_k$ and $c_l$ are independent. Indeed, any two specified parents in different branches are opposite via $x$. The four other geodesics between them use the four outward lines of each parent once each, and their midpoints are opposite $x$.

For a two-element set $e=\{i,j\}$ put $f_e=s_i s_j$. For $k\notin e$ define
$$
 r_{e,k}=\mathbb E(f_e\mid L_k),\quad
 m_{e,k}=\mathbb E(f_e\mid c_k),\quad
 v_{e,k}=r_{e,k}-m_{e,k}.
$$
By sibling equality $r_{e,k}$ is the boundary value $g_e/8$ on either child of the line. It is $0$ or $\pm1$, and when nonzero it equals $f_e(y)$. For $k\in e$ take all three functions to be zero, as the matching of color $k$ reverses $f_e$.

Take the Petersen graph on the ten two-element subsets of the directions, joining disjoint sets. An edge $M=ee'$ has color $k$ given by the omitted direction. Since $f_{e'}=s_k f_e$ and $s_k$ is determined by $c_k$,
$$
 v_{e',k}=s_k v_{e,k}.
$$
Assign the edge weight $d_M=\mathbb E v_{e,k}^2$ and retain the edges of positive weight. The variance identity of the upper-bound theorem gives
$$
                 W(x)=1024\sum_M d_M.                                    \tag{1}
$$
In fact the contribution to $\|g_e-\bar g_e\|^2$ from slot $k$ is $128\cdot64 d_M$. Summing over $e$ counts every edge twice and the variance identity gives $16W(x)$.

For fixed $e$ write $v_k,r_k,m_k$ without subscripts $e$. Then
$$
           v_k=\mathbb E\left(\sum_{l\ne k}v_l\ \middle|\ L_k\right)
                       \quad(k\notin e).                                 \tag{2}
$$
Indeed $T^TTg+B^TBg=16g$ at a child of $L_k$ says that the average of $\sum_l r_l$ over its eight outer neighbors is $2r_k-m_k$. Average over the two children. Each $m_l$ for $l\ne k$ has conditional mean zero by independence and the zero mean of $f_e$. This proves (2). In particular a vertex incident to a retained edge has degree at least two in the retained graph. Another useful identity follows by taking the inner product with $v_k$,
$$
 d_M=\sum_{l\ne k}\Pr(r_k\ne0,\ r_l\ne0).
$$
Here $r_k r_l$ is the joint activity indicator and all cross terms involving a parent mean vanish by independence.

## Two bounds on the weights

At a vertex of degree two, (2) gives $v_k=v_l$ for the two incident colors. Indeed the inner product of these functions equals each squared norm. Also $v_k$ is independent of $c_k$ since it equals a function of $L_l$. Its conditional variance at every parent is therefore the same positive number. Four values from $\{-1,0,1\}$ with positive variance have variance at least $3/16$, so both edge weights are at least $3/16$.

At a vertex of degree three choose a parent for slot $k$ at which $r_k$ varies. Subtract (2) at the largest and smallest of its four values. The left hand side is at least one. At any fixed $L_k$, the parent $c_l$ remains uniform. Thus the contribution from $l\ne k$ is bounded above by the average, over $c_l$, of the range of $r_l$ at that parent. Four values in $\{-1,0,1\}$ have variance at least $3/16$ times their range. Consequently the weights on the two other edges sum to at least $3/16$. Adding the three inequalities gives incident weight at least $9/32$.

Let $n_i$ count the vertices of degree $i$ in the retained graph and $u$ the edges meeting a vertex of degree two. We have
$$
              64\sum_M d_M\ge \max(12u,12n_2+9n_3).
$$
The [checker](trace_gap.py) enumerates the $2^{15}-1$ nonempty edge sets. After removing those with a vertex of degree one, all sets with at least seven edges have at least four colors and right hand side at least 90. The remaining possibilities are a five-cycle in five colors or a six-cycle using each of three colors twice. Indeed the Petersen graph has girth five, since two vertices have at most one common neighbor and three disjoint pairs would require six directions.

## The short cycles

For a cycle component the functions $v_{e,k}/f_e$ on its incidences coincide. Equality along a vertex follows from degree two and along an edge from the multiplication rule for $s_k$. Call the common function $t$.

For a five-cycle, $t$ is invariant on each outer matching, because $L_k$ and $f_e$ are unchanged along the matching of color $k$ at an incidence $(e,k)$. Thus $t$ is constant on each outer component. Some $r_{e,k}$ is nonzero on some $L_k$. There $f_e$ is fixed, and the neighbors of either child meet every component by the [component count](../octagon/README.md). Hence $t$ is a single nonzero constant. This makes $f_e$ determined by $L_k$, so $r_{e,k}=f_e$ and $m_{e,k}=(1-t)f_e$. If $t\ne1$, the sign is determined by the parent too, contradicting positive weight. Thus all five weights are one.

We need one observation about the boundary block $B$. For a sibling-constant vector $w$ on the distance-three shell, orthogonal to constants,
$$
                        \|Bw\|^2\le16\|w\|^2.                            \tag{3}
$$
On the subspace $Tw=0$, $w$ is perpendicular to the ambient $-5$ space, since values of a line-zero-sum function on the two children sum to minus its value on the parent. Moreover $(C-I)w=Bw$ there, so (3) follows from the ambient spectrum. On parent pullbacks $T^T h$, $BT^T$ has column Gram with diagonal 64, entries zero between distinct parents in a branch and four across branches. The bound there is eight for mean-zero vectors since $TT^T=8I$. The images of the two subspaces are orthogonal by independence of $L_k$ and $c_l$ across branches and zero parent sums within a branch.

A function on opposites determined by $L_k$ separately for three distinct $k$ is constant. Subtract its mean, call the result $q$, and put the corresponding values on the three boundary branches, zero elsewhere. Then $Bw=3q$ and $\|w\|^2=3\|q\|^2/8$ by fibre sizes, so (3) gives $9\|q\|^2\le6\|q\|^2$.

For a six-cycle, $|t|$ is determined by each of three line variables, hence constant and positive. At a repeated color $k$ there are two different matchings. Multiply the two $v$ functions using one endpoint of each matching. Their product is $t^2$ times a pair character of the third matching, since the two chosen pairs meet in one direction. Hence this third character, and also the complementary one by multiplication by $s_k$, are determined by $L_k$. In each of the three colors the third matching contains the pair of directions outside the three colors, as checked by enumeration. The character of this pair would be determined by three line variables. This contradicts its zero mean and absolute value one.

This proves the first assertion by (1), since $1024\cdot90/64=1440$.

## Counting from the other endpoint

Call a point ordinary if it lies outside $B_*$. Suppose the octagon is not Ree–Tits. The [upper-bound theorem](trace_upper_bound.md) gives $B_*\ne\varnothing$ and the grid theorem excludes a grid. Put $b=|B_*|$ and write $b_j(r)$ for the number of exceptional points at distance $j$ from $r$.

At any root with $W=0$ the signed values are constant on each of the 16 descendants of a middle line, by the variance identity and $MTg=Tg$. If a pair is ever active in one branch, it cannot occur in another, since any two parents in different branches occur together. Within its branch, at each of the two first neighbors the four signed values on the four middle lines sum to zero by $GTg=0$. Thus an individual pair covers a multiple of two of the eight possible middle lines, with 128 opposites per middle line. In fact if a pair has fewer than 1024 occurrences it misses at least 256, and its complementary pair in the same slot has exactly the same coverage and cannot occur elsewhere when the coverage is positive. If coverage is zero it misses 1024. Hence at any exceptional root with $W=0$ there are at least 512 entries equal to 18. For $W>0$, at least $1440/3=480$ entries exceed 20.

For opposite $r,x$, let $h_k$ be the boundary neighbors of $x$ relative to $r$. Whenever $x$ and $h_k$ are ordinary, the matching recorded at slot $k$ of $r$ is exactly the matching of $x$ at line $xh_k$, pulled back along the projection between $r$ and $x$. This is the [transport argument](trace_upper_bound.md#transporting-the-five-matchings) with $z=h_k$. Only the two roots $x,z$ need be ordinary. Each supplies a triple of partitions, which must coincide by the bound of two shared edges. At $r$ the column pairing exists by transposition of the matrix at $z,r$, which has matching type because $z$ is ordinary. The balanced sign at $x$ reads this partition. In particular all such slots at $r$ are pairwise disjoint. Also, whenever $h_k$ alone is ordinary its slot has matching type.

At a fixed $x$ let $d$ count exceptional $h_k$ and $F$ count full six-edge slots. Then $F\le d$. The contribution to $W(r)$ is the sum of pairwise overlaps of slots. Each full slot meets each matching in one edge, and two full slots meet in six. If $x$ is ordinary the overlap among matching slots is at most $4(d-F)$, since every such overlap involves an exceptional slot and two different slots that are matchings share at most one edge. For arbitrary $x$ the overlap among matching slots is at most six by the finite slot check, allowing empty slots. Thus in both cases the contribution is at most
$$
                 4d+\binom F2+6\,1_{x\in B_*}.
$$
Let $w$ indicate full boundary points at $r$ and put $p=\|w\|^2\le b_3(r)$. This vector is sibling-constant and $Bw$ counts $F$. The constant direction has squared gain $40$ under $B$, by the row and column sums. Applying (3) to the centered vector gives
$$
 \sum_x \binom F2\le \tfrac12(16p+24p^2/640-8p)=4p+12p^2/640.
$$
Here the sum runs over opposites of $r$. Each boundary point occurs eight times, so for $b\le67$ and $r\in B_*$ we obtain
$$
                 W(r)\le \tfrac{149}{4}b_3(r)+6b_4(r).                    \tag{4}
$$
In particular $W(r)>0$ requires $b_3(r)\ge32$, since $b_3(r)+b_4(r)\le66$.

## Ruling out a small exceptional set

Continue to suppose $b\le67$. At an exceptional $r$ with $W(r)=0$, every branch must have some activity, since an empty branch would give 128 exceptional boundary points by transposition. The five branch supports are pairwise disjoint, each of size at least two, so each branch has just one possible matching when active. Some matching is missing on at least two middle lines through the same neighbor $a$ of $r$, by the signed sum at $a$. Each such line gives 16 exceptional boundary points by transposition. In particular every exceptional point has $b_3\ge32$ whether or not $W$ vanishes.

The 32 points from these two lines cannot all be exceptional. Denote them by $S$. From $a$ they are the eight outward neighbors of each of four points $c$, two on each of the two chosen lines through $a$. Each point of $S$ has exactly eight points of $S$ at distance three, by the tree distances through $a$. Outside $S$, the six neighbors of $a$ off the two lines each have 32. All other points have at most 16.

For the last bound, a point at distance zero or one from $a$ is immediate from the tree. At distance two, the path to $a$ can use at most one of the chosen lines, and the 16 leaves on the other line are at distance four. At distance three, on a chosen line off the path both $c$ are opposite the point, each contributing four leaves at distance three. On a chosen line on the path, one $c$ is at distance two and contributes at most six leaves, the other is at distance three and contributes at most one. At distance four each chosen line has one $c$ at distance three and one at distance four, giving at most five leaves. These bounds use the unique inward line at distance below four.

Counting distance-three incidences from $S$ to $B_*$ would therefore give
$$
            32\cdot32\le32\cdot8+6\cdot32+(67-32-6)\cdot16=912,
$$
a contradiction. Thus all exceptional roots have $W\ge1440$ under the small-set assumption.

Finally let $a_j$ be the average of $b_j(r)$ over $r\in B_*$. The cosine matrices for eigenvalues $1,-5$ are positive semidefinite, so testing on $1_{B_*}$ gives
$$
 E_1=1+a_1/10-a_2/8-a_3/80+a_4/64\ge0,\quad
 E_{-5}=1-a_1/2+a_2/4-a_3/8+a_4/16\ge0 .
$$
Averaging (4) gives $H=149a_3/4+6a_4-1440\ge0$. The exact combination
$$
 8080E_1+7788E_{-5}+54H+4023a_1=937(b-1)-61892
$$
is negative for $b\le67$. This proves $b\ge68$ and the total bound.

Run the finite checks from the repository root with `python thin/trace_gap.py`. They require only the standard library. The [upper-bound proof](trace_upper_bound.md) lists the separate recognition and activity checks.

## At least 26 roots must exceed 20

There is a separate lower bound on roots actually attaining 22 or 24, even allowing arbitrarily many roots with some 18s. In any second octagon,
$$
 \#\{x:W(x)>0\}\ge26,\qquad
 \sum_x(N_{22}(x)+N_{24}(x))\ge12480 .
$$

Suppose the set $S$ of roots with $W>0$ has size $s\le25$. Call the other roots clean. A clean root $x$ assigns a bit to each middle line $F$ at incidence distance three from it, indicating whether there is activity on the paths through $F$. This is well defined by the upper-bound proof, even when $x$ has some 18s. Through each neighbor $a$ of $x$ the four assigned bits on lines other than $ax$ sum to zero modulo two. At any $F$, assignments by clean roots in different attachment groups agree by transposition. Thus if two or more groups contain clean roots, the line has one common bit.

Call a line deficient if at most one of its three groups contains a clean root. There is at most one deficient line. Indeed each needs two groups of eight members of $S$. For disjoint lines the two sets of 16 intersect in at most four points, since each pair of distinct attachment points has at most one common neighbor. For intersecting lines the intersection is at most six. Only the groups at the common point can intersect, by the tree around that point, and the common neighbors must lie off both lines. Either case would require at least 26 elements of $S$ for two such lines.

Color the nondeficient lines by their bits, and the possible deficient line by the more frequent bit, breaking a tie arbitrarily. Call the less frequent color red. Temporarily code red as one and the other color as zero. This preserves every four-term parity equation. There are at most 1,462 red lines. At every point $a$ except possibly **one** point $a_*$, each clean neighbor $x$ sees the assigned colors on the four lines through $a$ off $ax$. Indeed only the one attachment of the deficient line which may support clean roots can be exceptional. At any other $a$, if $j$ lines through $a$ are red, then every line through $a$ containing a clean neighbor has bit $j\bmod 2$, by the parity sum. For $j=1,2,3,4$ this leaves respectively $4,2,2,4$ lines with both other points in $S$.

### Few points can meet both colors

At each point $a\ne a_*$ incident to both colors choose two such lines and let $P_a\subset S$ be their four neighbors of $a$. Write $t$ for the number of these points. Two different sets $P_a,P_b$ meet at most once. For a fixed $a$, at most $(s-4)/2$ other sets meet $P_a$. To see this, if $v\in P_a\cap P_b$, take the other selected line through $b$ off $bv$. Both its other points belong to $S$. They lie beyond $b$ in the tree of depth three in point distance about $a$. Indeed $b$ is either the third point on $av$ or reached via $v$ in two steps. In both cases $bv$ is its inward line. Thus the new pairs are disjoint as $b$ varies and avoid $P_a$.

Writing $h_v$ for the number of sets containing $v$, Cauchy–Schwarz gives
$$
 16t^2\le s\sum_{v\in S}h_v^2\le st\left(4+(s-4)/2\right).
$$
Hence $t\le22$. Including the possible exception, at most 23 points meet both colors.

Let $I$ be the points on five red lines, $H$ the points on at least one red line. Thus $|H|\le |I|+23$ and $5|I|\le3\cdot1462$. All neighbors of $I$ lie in $H$. With $i=|I|>0$, the point adjacency spectrum and Cauchy–Schwarz give
$$
 100 i^2\le |H|\,\|C1_I\|^2\le(i+23)(25 i+75 i^2/1755).
$$
For the last inequality, the constant component has squared gain 100, and its orthogonal complement has squared gain at most 25. The inequality gives $i\le7$ for $1\le i\le877$. In particular $|H|\le30$, also when $I$ is empty.

### Cost of a red line

Root the incidence tree at a red line, through incidence depth seven. Follow red lines outwards and consider one of its three branches, avoiding $a_*$. At a point on $j$ red lines there are $2(j-1)$ new points on outward red lines. At least $c_j$ outward lines have both children in $S$, where
$$
                 (c_1,c_2,c_3,c_4,c_5)=(4,1,2,3,0).
$$
These follow from the parity counts above, removing the inward red line if necessary. Distinct charged lines have disjoint child sets. We count each pair of children as a unit of cost.

Let $D_m(q)$ be a lower bound on the number of points of $H$ reached from a point of the branch, including itself, following at most $m$ further red lines and allowing at most $q$ units of cost. Set $D_0(q)=1$. For $m>0$ minimize
$$
                1+\sum_{i=1}^{2(j-1)} D_{m-1}(q_i)
$$
over $j\in\{1,\dots,5\}$ and nonnegative integer budgets with $c_j+\sum q_i\le q$. This drops any obligations beyond the last level. The [checker](trace_gap.py) computes the following bounds.

| $m$ | $q=0$ | $q=1$ | $q=2$ | $q=3$ | $q=4$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 9 | 3 | 3 | 3 | 1 |
| 2 | 73 | 19 | 13 | 7 | 1 |
| 3 | 585 | 147 | 93 | 39 | 1 |

With $j\ge2$ at the first point, the last entry for $m=3$ rises to 33. Since $|H|\le30$, each branch avoiding $a_*$ requires at least eight points of $S$, and at least ten if its first point is on two or more red lines.

If a red line passes through $a_*$, its other two branches require at least 16 points of $S$ in total. The deficient line through $a_*$ requires 16 more in the branch of $a_*$, a contradiction. Thus no red line passes through $a_*$, and every red subtree avoids it. A red line is nondeficient, so at least two of its attachment points have a clean neighbor off the line. At each such point $j=1$ is impossible by parity, and $j\ge2$. The three branches would require at least $10+10+8=28$ points of $S$. This excludes every red line.

All clean assignments therefore have the same bit. Even on the possible deficient line this follows by the parity sum with the three other assigned bits. The bit cannot be zero by the [positive activity certificate](apartment_trace_counts.md#exact-finite-bound-in-the-one-parity-case). Every clean root consequently has five nonempty pairwise disjoint matchings at each opposite, and all its counts are 20. This gives $B_*=S$, contradicting $|B_*|\ge68$. The lower bound of 12,480 now follows from $26\cdot480$.
