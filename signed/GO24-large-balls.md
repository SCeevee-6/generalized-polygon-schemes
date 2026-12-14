# At least sixteen balls of rank at least sixteen

**Theorem.** In a generalized octagon of order $(2,4)$, let $P$ be the binary point opposition matrix and $d_x$ the rank over $\mathbb F_2$ of its rows at point distance at most two from $x$. If at most fifteen points satisfy $d_x\ge16$, the octagon is Ree–Tits.

In particular, if another octagon has $\operatorname{rank}_2 P=28$, then at least sixteen of its balls have rank exactly 16. At this rank the preceding tight-flag theorem also requires at least 29 lines of neighborhood rank at most 9.

Use the notation and results of GO24-tight-flags.md (T), GO24-rank26.md (L), GO24-opposition-rank.md (R) and three_lines.md. In particular a high point is one with an apartment entry above 20. The word high always refers to the apartment count, irrespective of rank. A line is supported in the proof below if it has at least two points with $d_x\le15$. The term split refers to the real projections of T, section 1.

Assume a second octagon and let $B=\{x:d_x\ge16\}$, $b=|B|\le15$. Call the other points small. A small point has only lines with $s_U\le9$ by $s_U+6\le d_x$. At a small point of a rank-nine line the flag is tight. Thus on a supported line of rank nine, T, section 1 applies at every small point of the line. In particular either the line splits or at each such point **every** group has its frequencies doubled.

## 1. A large connected set of small points

Set aside the small points having at least eight neighbors in $B$. There are at most two. Three sets of eight such neighbors would have union of size at least $24-3=21$, as two distinct points have at most one common neighbor. Call the remaining small points $G$. Every point of $G$ has at least three small neighbors and at least one neighbor in $G$.

The graph on $G$ is connected. Otherwise take a component of size $i\le877$. Its edge boundary has size at least $5i(1755-i)/1755$ by the adjacency spectrum and at most $170$ since at most 17 points are outside $G$. This excludes $38\le i\le877$. Its neighborhood has size at most $i+17$. Summing the squared numbers of neighbors in the component gives at most $10i+i(i-1)$ by the common-neighbor bound. Cauchy–Schwarz gives $100i\le(i+17)(9+i)$, excluding $3\le i\le37$.

A two-point component would require all 17 remaining neighbors of its two points to be outside $G$. At least two of those 17 must be small. But the 17 consist of the third point of the common line and the eight points off it on each side. Each has at most one neighbor among the 17 by girth. Such a small point cannot have eight neighbors in $B$, since all of $B$ would be among the 17. The minimum degree condition excludes size one.

## 2. Propagation through $G$

Suppose $x\in G$ is on a split rank-nine line $U$. Then at $x$ every other line $D$ has rank nine and no link involving $x$. Indeed splitting forbids repeats, so each group image in $Q/J_U$ has dimension three, and a link at $x$ would give an internal repeat. Here $Q=R_x/W_x$ and $J_U=H_U^x/W_x$ as in T. Moreover $J_D\cap J_U=0$, since $J_D$ has dimension three. On interchanging the lines, the $U$ group at $D$ has each frequency coincidence precisely when the coordinate rows agree modulo $W_x$. The halves are disjoint by the exclusion of odd relations in R, section 3. Within a half, a coincidence is equivalent to a link involving $x$ and that half's point, as in L, section 3.

If $x$ has exactly one link on $U$, in the sense of being linked to exactly one other point there, choose $D\ne U$ containing another small point. This is possible by the three small neighbors of $x$. The $U$ group at $D$ would then have some repeats but also an unrepeated half. This contradicts the dichotomy for the supported rank-nine line $D$.

If $x$ is unlinked on $U$, every other supported line $D$ at $x$ is split, since its $U$ group has no repeats. On each such $D$, any other point in $G$ can have at most one link there, since $x$ is unlinked. The previous paragraph excludes exactly one. Thus a split rank-nine line with an unlinked point in $G$ propagates this property throughout $G$ by connectivity, including to other points of $G$ on the initial line. In that case every supported line through $G$ has rank nine and splits.

Discard from $G$ every point incident to a line with two points of $B$. This deletes at most $\binom{15}{2}=105$ additional points. There are still at least $2925-5(17+105)>2925-2048$ lines made up entirely of the remaining points. Choose two opposite members of this set. All their first directions now lead to supported lines, split as just proved, with tight flags at the starting points and a second tight point. By the pairing and label argument of T this gives all six forks, impossible.

Consequently there is no split rank-nine line with an unlinked point in $G$.

## 3. Restrictions at a high point

At a high point $h$ let $\mathcal F$ be the set of unwitnessed directions. Its size is four or five. We record two additional Petersen graph consequences of three_lines.md.

* If $|\mathcal F|=4$, no direction in $\mathcal F$ can be entirely empty of activity, and at most one member of $\mathcal F$ admits a partition.
* If $|\mathcal F|=5$, at most two members of $\mathcal F$ can be either entirely empty or partitioned, counting the union.

Indeed there is at most one empty direction since variation occurs in at least four directions. A partition on an unwitnessed direction must be twisted, by the direct and twisted alternative. Three partitioned directions are already excluded. For the other statements apply the deletions of three_lines.md, including the one-parent deletion for the witnessed matching when present. An empty direction deletes its entire color. Prune degree-one vertices. The checker gives the following counts of assignments of matching labels for fixed colors.

| Witness | Empty | Twisted | Repeated twisted endpoint | Empty core | 5-cycle | 6-cycle |
|---:|---:|---:|---:|---:|---:|---:|
|1|1|0|0|0|0|3|
|1|0|2|9|6|6|6|
|0|1|2|3|6|0|0|

The cycles are impossible by the six-cycle argument and the one-parent five-cycle argument in three_lines.md. This proves the two assertions.

### Supported directions

Take $h$ high, of either ball rank category. Any supported $U\in\mathcal F$ has rank nine, since an unwitnessed direction has rank at least nine. It has no link at $h$.

Such a $U$ cannot split. Suppose it does.

* If $h\in G$ this was proved in section 2. If some other small point lies in $G$, it has at most one link on $U$ since $h$ is unlinked. Both possibilities contradict section 2.
* Otherwise there are two small points on $U$, both set aside, and the third point is in $B$. In fact three set-aside points are impossible. The two small points require at least seven additional members of $B$ each off $U$. These sets are disjoint and exhaust the budget together with the third point on $U$. Each small point therefore has an additional small neighbor off $U$. That neighbor is in $G$. The argument in section 2 excluding exactly one link uses only the existence of such a supported line off $U$. As neither small point has more than one link, both are unlinked. The additional supported line now splits by section 2, and its neighbor in $G$ has at most one link, a contradiction.

Now let $a$ be any small point of $U-\{h\}$. It has links to **both** other points on **each** of its four other lines. To see this, apply the proof of (7) in L, section 4 with $h$ unwitnessed. It gives $J_U\cap J_D=0$ at $a$ for each $D\ne U$. Thus the two halves of group $D$ at $U$ have disjoint frequency supports, and internal repeats are precisely links at $a$. All frequencies are doubled by T. Hence both halves have repeats. In particular $a$ is clean and at most one matching can occur in direction $U$ at $a$, by the disjointness argument of L, section 4.

Suppose all members of $\mathcal F$ are supported. Every $U$ in it has at least one such small $a$. For any other $V\in\mathcal F$ with small point $d\in V-\{h\}$, a link from $a$ to a point $c$ off $U$ gives activity on the path $c,a,h,d$. By transposition and cleanliness at $d$, this gives activity through $h$ on middle line $U$ in direction $V$ at $d$. Varying $U$ gives at least three of the four middle lines. By evenness and the unique matching, all four occur. Thus the return argument of L, section 5 applies to every $V$ whose two points other than $h$ are small. If those two are linked then $V$ admits a partition. Otherwise the entire direction at $h$ is empty.

By the Petersen restrictions at most one such $V$ exists for $|\mathcal F|=4$ and at most two for $|\mathcal F|=5$. In particular every high point in $B$ has at least one member of $\mathcal F$ with a second point in $B$. For a high small point with all of $\mathcal F$ supported there are at least three distinct directions in $\mathcal F$ containing a point of $B$.

### Which of the neighboring points witness a matching?

Let $h$ be high and small and suppose some $U\in\mathcal F$ is supported. At $h$ the supported $U$ must be in case C of T. Indeed for any other $D\in\mathcal F$ the two halves in group $D$ have equal direction subspaces by the two relations at $D$ and the absence of a link at $h$ (L, section 3). Case I would require two doubled nonparallel lines in that group to span dimension three, which is impossible.

For each $D\in\mathcal F-\{U\}$ both other points on $D$ witness a matching on $D$. If they are linked this follows directly. If they are not, all three projections of the two line relations are isomorphisms. On $B_U(h)$ the two classes are related bijectively, and their first-sign product is balanced conditional on the classes (R, section 4). Thus no cross-half product is constant. All frequencies in that group are doubled, so each half has an internal repeat, giving the witnesses. If all members of $\mathcal F$ are supported, we can interchange their roles to cover $U$ as well.

## 4. A short-path count on the large balls

We use only the girth and the preceding restrictions from this point on. Let $m$ count high points in $B$ and $t$ count high small points with **no** supported direction in $\mathcal F$. Each of the latter points was set aside in section 1, so $t\le2$.

Construct pairs and triples on the vertex set $B$. For each high small point with a supported direction in $\mathcal F$ make one choice.

* If a direction of $\mathcal F$ contains two other points in $B$, choose one such direction and take those points as a pair.
* Otherwise all members of $\mathcal F$ are supported. Take three distinct directions in $\mathcal F$ containing a member of $B$ and take those three members as a triple.

Call these the selected pairs and triples. At every incident vertex its line to the selecting root witnesses a matching by section 3. Two selections cannot use the same line at a vertex. For a pair this follows because the third point of its line is fixed. For two triples using the same line there, the two selecting roots would be the other two points of the line. Each such root would witness a matching by the other selection, contradicting the unwitnessed choice. A pair and a triple require different numbers of points in $B$ on that line. In particular a high vertex of $B$ occurs in at most one selection, by the one-parent theorem.

We also add auxiliary pairs, at most one on any given line.

* At each of the $t$ exceptional high small points choose four lines from $\mathcal F$. All eight other points are in $B$. Use the four resulting pairs. The $4t$ lines are distinct.
* Each high vertex of $B$ has an unwitnessed direction leading to another vertex of $B$, by section 3. Take one such line per high vertex, counting repetitions only once. On any of these lines not used already for an auxiliary pair, choose any two vertices of $B$ as another auxiliary pair.

These lines cannot conflict with a selected pair, because the selecting root for a selected pair is outside the $t$ exceptional points and both of its vertices witness that line. Nor can they coincide with a line used by a triple, which has only one point in $B$. The first $4t$ lines can cover at most $8t$ high vertices of $B$ for the second rule. Thus the sum $F$ of auxiliary pair degrees satisfies
$$
                F\ge\max\big(8t,2\lceil(m+4t)/3\rceil\big).
$$
For $t=2$ the two sets of eight vertices meet in at most one point. Consequently $b=15$ and every vertex is in at least one auxiliary pair.

For a vertex $v\in B$ let $a,c,f$ count incident selected pairs, triples, and auxiliary pairs respectively, let $k=a+f$, and put $u=1$ if $v$ is high, $u=0$ otherwise. Then $k+c\le5$ and $a+c\le1$ when $u=1$. There are at least 26 high points, so
$$
                     26\le m+t+\sum_{v\in B}(a/2+c/3).
$$

Regard any pair as a step of length one, and movement between members of a triple as a step of length two via its selecting root. Distinct steps at a vertex use distinct incident lines, except for the two choices in a single triple. Paths below always leave a triple by a different line at its selecting root, and do not use that triple again at the next vertex. Their expansions are nonbacktracking in the incidence graph. Distinct expanded paths of length at most three in point distance from a fixed root have distinct endpoints by girth sixteen.

Count paths of length at most three between distinct vertices of $B$. Single pairs contribute $\sum k$, triples $2\sum c$, two successive pairs $\sum k(k-1)$, and a pair and a triple in either order $4\sum kc$. Three successive pairs can be counted at the middle pair. Using ordered pairs $(v,w)$ for the two orientations of each pair of either kind gives
$$
        \sum_v(k^2+2c+4kc)+
        \sum_{(v,w)}(k_v-1)(k_w-1)\le b(b-1)\le14b.                 \tag{1}
$$
There is another inequality starting at each selecting root of a triple. Count its three vertices and, from each, the $k$ pair steps and $2(c-1)$ steps in other triples. These also end at distinct members of $B$. Sum over triples and multiply by three to get
$$
                          \sum_v c(3k+6c-18)\le0,                  \tag{2}
$$
using $b\le15$.

## 5. Integer certificate

Here is the whole last calculation. A row of constants consists of $D,L,Y,Z,W,H$ and five numbers $p_1,\ldots,p_5$, with $p_0=0$. In each row
$$
\begin{aligned}
 p_i+p_j &\le Y(i-1)(j-1) &&(1\le i,j\le5),\\
 D(a/2+c/3)&\le L+Y(k^2+2c+4kc-14)+2kp_k
           +Zc(3k+6c-18)-Wf-Hu.
\end{aligned}
$$
The second inequality is for all nonnegative integer $a,c,f$ and $u\in\{0,1\}$ satisfying the local bounds above. There are 72 cases. Sum the first inequality over directed pairs and use (1) and (2) in the summed second inequality. The resulting upper bound on the number of high points is
$$
                   m+t+\frac{15L-WF-Hm}{D}.
$$

| $D$ | $L$ | $Y$ | $Z$ | $W$ | $H$ | $(p_1,p_2,p_3,p_4,p_5)$ |
|---:|---:|---:|---:|---:|---:|---|
|13392|23196|204|20|3348|11160|$(-804,12,396,537,804)$|
|7992|11904|156|64|1692|4608|$(-636,-12,256,471,636)$|

The first row suffices if $F\ge 2m/3+4t$, giving $15\cdot23196/13392<26$. For $0\le m\le15$ and $0\le t\le2$, the lower bound on $F$ leaves just the cases $t=1$ with $m\in\{7,8,10,11,13,14\}$ and $t=2$ with $m\in\{13,14,15\}$. The second row gives strict bounds below 26 for the four cases with $m<13$. For $m\ge13$ the sum of $a+c$ is at most $m+(15-m)\cdot5$ for $t=1$ and $m+(15-m)\cdot4$ for $t=2$, using $f\ge1$ in the latter case. Thus the count of high points is at most $25.5$ throughout these remaining cases.

This contradicts the lower bound of 26 and proves $b\ge16$. The script check_large_balls.py checks the Petersen deletions, size inequalities, local certificate and all final cases with integer arithmetic. This argument does not give an upper bound on $b$ in an unrestricted octagon.
