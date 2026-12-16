# The case of a single matching at every distance-three pair

In this note assume all distance-three pairs have single activity. This is a condition on the octagon, not an automatic consequence of high binary opposition rank. The fourth-moment theorem gives this condition, for example, at ranks $74,76,78$ **if** the global mean is 20.

**Theorem.** In a second octagon under this hypothesis there are at least 1,053 high points. At each of them at least 14 of the 15 possible direction matchings occur with positive probability, none with probability one. All five directions are unwitnessed. At least 351 lines consisting entirely of high points have neighborhood rank ten or eleven.

The proof uses [the projection equation](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/thin/trace_gap.md), [the partition and witness arguments](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/three_lines.md), [recognition and the construction of a partition from an ordinary point](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/thin/trace_upper_bound.md) and [the transport lemma in §2 of the window argument](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/bridge/GO24-windows.md). Run `check_fourth.py` with assertions enabled for the finite arithmetic.

## 1. Activity weights

Fix a root $x$, and take a uniform opposite $y$. Number the five directions $0,\ldots,4$. The ten pairs of directions are vertices of the Petersen graph. Its 15 edges $M=\{e,e'\}$ are the disjoint pairs of pairs. Their color $k$ is the one direction outside $e\cup e'$. The $k$-geodesic has vertices $x,a,c_k,h_k,y$ and $L_k$ is the line $c_kh_k$. There are 16 equally likely parents $c_k$ and four equally likely choices of $L_k$ at each. Each possible $h_k$ in the branch has probability $1/128$. Let $p_M$ be the probability of matching $M$ in slot $k$. The hypothesis gives one matching per slot, so each color sums to one. By the fourth-moment identity $E=F=0$ implies $a_{x,e}=128$ at all roots. Hence
$$
       \sum_{M\ni e}p_M=1\quad(e\text{ a vertex}),\qquad
       \sum_{M\text{ of color }k}p_M=1\quad(k\text{ a color}).       \tag{1}
$$

Write $f_e$ for the trace sign product of the two directions of $e$. For $k$ outside $e$ the quantities
$$
 r_{e,k}=\mathbb E(f_e\mid L_k),\quad m_{e,k}=\mathbb E(f_e\mid c_k),
 \quad v_{e,k}=r_{e,k}-m_{e,k}
$$
obey $r_{e,k}=f_e I_{e,k}$ with $I_{e,k}$ the corresponding activity indicator. On the edge $M=\{e,e'\}$ of color $k$, the products $f_{e'},r_{e',k},m_{e',k},v_{e',k}$ equal their counterparts for $e$ times $s_k$, since the orientation has product one and $s_k$ is fixed by the parent.

Retain an edge if $\mathbb E v_{e,k}^2>0$. In the cited projection equation,
$$
 v_{e,k}=\mathbb E\left(\sum_{l\notin e,\ l\ne k}v_{e,l}\ \middle|\ L_k\right).
$$
It follows that no vertex of the retained graph has degree one. At degree two both incident functions coincide, since each is the projection of the other, so the squared norm of their difference is zero. A point is high when some apartment entry exceeds 20. By the variance identity of the cited projection argument this is equivalent to a nonempty retained graph. At a point that is not high all entries must be 20 by (1), so the point is ordinary.

A witnessed matching has a product $f_e$ constant at some parent of its color. Then $I_{e,k}=1$ on that parent. Every line fiber of any other color outside $e$ meets that parent, by the independence of $L_l$ and $c_k$ for $l\ne k$. Thus all nonzero values of $r_{e,l}$ have the same sign, but their overall mean is zero. They vanish, and (1) gives $p_M=1$. A positive edge with zero variance is witnessed, since $r=m$ and one nonzero value suffices.

## 2. A high point has no fixed matching

Suppose $p_M=1$. By (1), the four other edges touching either endpoint and the two other edges of its color have probability zero. The edge itself cannot be retained by the projection equation. The remaining eight edges form one eight-cycle, two edges of each of the four remaining colors. The verifier constructs this graph for all 15 choices. A high point would retain the entire cycle by the degree condition.

On a cycle of retained vertices of degree two, the function $t=v_{e,k}/f_e$ is identical at every incidence. At a vertex use equality of the two functions and across the edge use the common multiplier $s_k$. Here at each opposite some edge of the cycle is active, since in each of its four colors the only options with positive probability are the two edges of that cycle. At an active incidence $t=1-m_{e,k}f_e$. This is strictly positive unless there is a witness on that edge, which would give probability one and zero variance. It follows that $t>0$ everywhere. On any inactive line fiber at a retained incidence we would have $t=-m_{e,k} f_e$. This cannot be strictly positive on the fiber since the average of $f_e$ there is zero. Thus every retained edge is always active, contradicting the two edges in a color. This excludes $p_M=1$ at a high point. All positive edges there are retained, and no direction is witnessed.

## 3. At most one missing matching

At a vertex of degree two write $k,l$ for the two positive colors there. Since $v_{e,k}=v_{e,l}$ and $L_l$ is independent of $c_k$, the common function has its unconditional distribution at **every** parent of $k$. The corresponding assertion at each parent of $l$ follows from independence of $L_k$ and $c_l$.

At a parent the four equally likely values of $r$ form a multiset in $\{-1,0,1\}$. Their centered distribution has positive variance. If all parent means in the two colors are the same, that mean must be zero. Then the common distribution of $r$ gives identical activities in the two colors, each $1/2$ by (1). Otherwise there are two translates of the same nonconstant multiset, necessarily supported on $\{-1,0\}$ and $\{0,1\}$. Let $b$ be the proportion of the larger number in the multiset, so $b\in\{1/4,1/2,3/4\}$. The means are $b-1,b$ respectively. In either color the unconditional mean is zero, so the first multiset has proportion $b$ and the second has proportion $1-b$. Each color's activity probability is $b(1-b)+(1-b)b$. Equation (1) gives $4b(1-b)=1$, forcing $b=1/2$. Thus **every edge touching a degree-two vertex has probability one half**.

Two missing edges sharing a vertex or color would force a probability one. For each of the other 60 unordered choices of two missing edges the verifier solves (1), sets those two entries to zero and sets every edge touching one of them to $1/2$. Exact elimination gives a unique solution in each case. Its positive support is two five-cycles, each using all five colors, and all positive entries are $1/2$. This exhausts the cases even if further entries vanish since their values are already determined.

On either cycle the common $t$ from §2 is invariant along every outer matching. Indeed the incidence of color $k$ uses $L_k,c_k$ and $f_e$, all unchanged on moving along that matching. Thus $t$ is constant on each outer component. Any active line fiber makes $f_e$ constant there, hence $t$ constant there, and it meets every component by the boundary count cited in the projection argument. The resulting common constant is positive by absence of witnesses. The inactive-fiber contradiction of §2 applies again. This proves the assertion.

## 4. Counting high points

If a line through a high point admits a partition in the sense of the cited three-line argument, its assigned matching is direct or twisted. In the direct case the sign product is a function of the middle line through the first neighbor, giving a witness. In the twisted case the product is that function times a sign distinguishing the two outer components. Every line fiber meets both, so the product is nonconstant on every fiber. Its conditional mean must therefore be zero by the three-value rule. This is a missing edge. By §3 at most one direction through a high point admits a partition.

An ordinary point supplies partitions on all lines through it by the cited construction. Thus every high point lies on at least four lines consisting entirely of high points. Write $h$ for the number of high points. It is positive in a second octagon by the recognition result. The high points induce minimum degree at least eight. Splitting their indicator into the constant vector of value $h/1755$ and a perpendicular vector, and using the nonprincipal eigenvalue bound five, gives
$$
 8h\le10h^2/1755+5(h-h^2/1755).
$$
Hence $h\ge1053$.

## 5. Two successive transports

Call a line good if its neighborhood rank is nine and it has no link. In the notation of the cited transport lemma, each such line $U$ identifies the three matching spaces at its points with a common two-dimensional binary space. At a point shared by $U,A$ the map $S_{UA}$ just exchanges the names $U,A$ in a matching and hence takes a matching off $U$ to one off $A$.

Here is the precise consequence used. For a four-step geodesic $d,x,a,c,b$ whose end lines $dx,cb$ are good, take the matching at $d$ for $d,x,a,c$ and transport it along $dx$ to $x$. Then exchange the names $dx,xa$. The result is the matching at $x$ for $x,a,c,b$. This is the single case of the transport lemma. No assumption on the two interior lines is required by that lemma.

Suppose four distinct directions at $x$ each admit a three-step geodesic starting at $x$ with all three lines good. Fix one such path for each direction. Denote a chosen path $x,d,e,f$ when its direction is $U$ and $x,a,c,b$ when its direction is $A\ne U$. Let $M_A$ be the matching at $x$ for the latter path. All four-step segments of the concatenation $f,e,d,x,a,c,b$ are geodesics since their incidence lengths are eight without reversal and the girth is sixteen. Apply the transport consequence to

1. $f,e,d,x,a$, giving the matching at $e$ from the matching at $f$ for $f,e,d,x$,
2. $e,d,x,a,c$, giving the matching at $d$ from that at $e$,
3. $d,x,a,c,b$, giving $M_A$ by transporting that last matching to $x$ and exchanging $U,A$.

In the first two steps the maps used depend only on the fixed path in direction $U$. The final transport to $x$ along $U$ is also fixed. Therefore for every fixed $U$ the three matchings $S_{AU}M_A$ for the three other chosen directions must be equal.

This is impossible. Call the common matching off $U$ the partition $(ij)(kl)$, choosing names so that $i,j,k$ are the three other chosen directions. Such naming is possible since one pair avoids the unique unchosen direction $l$. The forced matching off $j$ is $(iU)(kl)$ and the one off $k$ is $(ij)(Ul)$. Exchanging $j,i$ in the former gives $(jU)(kl)$ and exchanging $k,i$ in the latter gives $(kj)(Ul)$. These have different partners of $U$. This contradicts the same requirement at $i$.

## 6. From the path obstruction to the line count

Use as vertices the high points and as triples the good lines entirely on them. If there were more triples than vertices, repeatedly deleting a vertex on at most one remaining triple and deleting its incident triple if present would preserve this strict inequality. The process would stop with a nonempty system of minimum degree two. In that system every incident direction starts a three-step path on remaining lines. At each of the next two points choose any line different from the preceding one, possible by minimum degree two. The resulting path is geodesic by girth. Section 5 now bounds the degree by three, so counting incidences gives at most one triple per vertex, a contradiction.

At least $4h/3$ lines are entirely on high points, and at most $h$ of these are good. No line entirely on high points has a link, since it would give a witness at either involved point. The neighborhood rank is $11$ minus the dimension of the joint relation space, whose projection to each two-dimensional matching space is injective in the absence of links. Thus the only ranks on these lines are nine, ten and eleven. At least $h/3\ge351$ such lines have rank ten or eleven.

These arguments permit high points with 14 or 15 positive matchings and many lines of rank ten or eleven. They do not establish that an all-single octagon is classical.
