# A three-line criterion for GO(2,4) and a bound of 187 exceptional roots

This note uses the results on the [go24-uniqueness branch at 727b4a4](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac). References to filenames below are relative to its thin directory. The new finite checks are in three_lines.py and use only the Python standard library.

## Statement

Use point-graph distances unless specified otherwise. For opposite points $x,y$, let $a_i$ be the neighbor of $x$ on the geodesic toward $y$ in direction $i$. Put
$$
t_{ij}(x,y)=|\{w:d(w,y)=2,\ d(w,a_i)=d(w,a_j)=3\}|.
$$
Call $x$ ordinary if all 10,240 entries at $x$ are 20. Write $E$ for the exceptional points, and $S\subset E$ for points having an entry greater than 20. Call points outside $S$ clean. A clean point may be exceptional.

For a line $U$ with points $x,y,z$, an opposite line has three geodesic arms from $U$, one from each of its points. Record the first lines on the arms after $U$ as $i,j,l$ respectively. Say $U$ admits a **partition** if one can assign two plus and two minus signs to the four lines other than $U$ at each of its three points so that
$$
                     \sigma_x(i)\sigma_y(j)\sigma_z(l)=1
$$
on all 2,048 opposite lines. The property refers only to incidences and projections. No compatible numbering between different root lines is assumed.

**Theorem.**

1. At a point in $S$ at most two of the five lines admit partitions. If the graph on the 1,024 opposite points is connected, at most one does.
2. Every point of $S$ is on at least three lines contained entirely in $E$. In particular, if at each point there are three lines admitting partitions, the geometry is Ree–Tits.
3. At any point in $S$, at least 64 of its 80 distance-two parents have at least six distinct trace words among their 64 descendants. For at least eight of its ten neighbors the rows of the binary opposition matrix indexed by the union of the two closed neighborhoods have rank eight. In particular, **if there are three neighbors giving rank at most seven at each point, uniqueness follows**.
4. In any second octagon, $|E|\ge187$, hence at least 89,760 entries differ from 20. If every clean point is ordinary, then $|S|\ge351$ in a second octagon.

The proof does not show that three such lines exist at each point. The first assertion concerns precisely the roots that need to be excluded to apply the upper-bound theorem.

## Inputs and notation

We recall the specific branch results used here. They apply to every octagon of the given order.

* The component theorem and uniform_trace_parity.md give one or two components in the outer graph, with both components of size 512 in the latter case. Every point at distance three meets both in that case. Orient the five lines at $x$ so that the five signs $s_i$ of the nearer neighbors, evaluated at an opposite point, have product one. Moving on an outer edge of color $k$ preserves $s_k$ and reverses the other four. The color is the direction to the third point on the edge line.
* Sample an opposite uniformly. Let $c_k,L_k$ be the distance-two point and the next line on the geodesic in direction $k$. The line $L_k$ determines $c_k$. For $k\ne l$, $L_k$ and $c_l$ are independent. In fact for any two specified parents the four alternative midpoints use their four outward lines bijectively. Write $F_k$ for the line just before $c_k$.
* For a two-set $e$ put $f_e=\prod_{i\in e}s_i$. For $k\notin e$ put
$$
 r_{e,k}=\mathbb E(f_e\mid L_k),\qquad
 m_{e,k}=\mathbb E(f_e\mid c_k),\qquad
 v_{e,k}=r_{e,k}-m_{e,k}.
$$
By apartment_trace_counts.md and uniform_trace_parity.md, $r_{e,k}$ is $0$ or $\pm1$. It is the average on the eight opposites adjacent to **either** child of $L_k$. When nonzero, $f_e$ is constant on the whole fiber. Call the pair active there. The active pairs in slot $k$ are empty, one matching, or all six pairs off $k$. Transposing the four-by-four sign matrix of two points at distance three preserves this type.
* In the Petersen graph with vertices the ten two-sets, an edge $M=\{e,e'\}$ consists of disjoint pairs. Its color $k$ is the omitted direction. Then $f_{e'}=s_k f_e$ and $v_{e',k}=s_k v_{e,k}$. Retain an edge when its variance $\mathbb E v_{e,k}^2$ is positive. By trace_gap.md the retained graph is nonempty exactly at points of $S$. At every vertex $e$,
$$
 v_{e,k}=\mathbb E\left(\sum_{l\notin e,\ l\ne k}v_{e,l}\ \middle|\ L_k\right).
$$
Thus its nonisolated vertices have degree at least two. At degree two the incident functions coincide, by taking their inner products in the two equations. We will also use the fact that any real function determined separately by $L_k$ for three distinct colors is constant. Indeed, center the function $q$ and place it on the three corresponding boundary branches by pullback from $L_k$, zero elsewhere. This sibling-constant vector $u$ has $\|u\|^2=3\|q\|^2/8$ in counting norms. Its image under boundary incidence $B$ is $3q$. Inequality (3) of trace_gap.md gives $9\|q\|^2\le6\|q\|^2$.

## How a line removes Petersen edges

Fix a partition on direction $k=U$ at $x$. The two negative directions at $x$ give a pair $e$, and the positive directions its mate $e'$. On the outer graph at $x$ define $p$ by using the signs at the nearer of the other two points of $U$, evaluated on $F_k$. A move of color $k$ keeps $F_k$ fixed. On a move of another color $i$, the exterior line condition multiplies $p$ by $\sigma_x(i)$. These are exactly the multipliers of $f_e$.

Consequently $p/f_e$ is constant on each outer component. With two components fix a sign $\chi$ distinguishing them. Up to overall signs we have one of two cases for **both** endpoints of $M=\{e,e'\}$.

* In the direct case $f_e$ and $f_{e'}$ are functions of $F_k$.
* In the twisted case $\chi f_e$ and $\chi f_{e'}$ are functions of $F_k$.

Here $s_k$ is itself determined by $F_k$. Both indicated functions are balanced, since within each half of $U$ the four choices of $F_k$ occur equally often. In the connected case only the direct case exists.

Within either case two different colors cannot use the same endpoint. Such a balanced function would be determined by two independent parents. Let $A,T$ be the sets of endpoints used by the selected direct and twisted edges, respectively. No disjointness between $A$ and $T$ is required.

1. Delete every edge touching $A$ from consideration for positive variance. In its assigned color the endpoint has $r=m=f$. In any other color the conditional mean is zero by independence.
2. Delete each assigned twisted edge $M$ in its own color $k$. On every fiber of $L_k$, $f_e$ is a fixed sign times $\chi$. It takes both values, so $r_{e,k}=0$.
3. In that same color let $N$ be another edge and $P$ the third. If $P$ meets $T$, delete $N$. Indeed suppose $N$ is active on a fiber. The products of a character from $M$ and one from $N$ give both characters of $P$ by symmetric difference. Hence both $\chi f_d$ with $d\in P$ are constant on that fiber. For $d\in P\cap T$, the assigned twisted color must differ from $k$. Thus $\chi f_d$ is a balanced function of another parent, a contradiction to independence on the fiber.

These deletions only remove edges incapable of positive variance.

## The finite step and the three possible cycles

Choose three partitioned directions. Relabel them $0,1,2$, with the direct ones first. For a fixed number of direct choices there are $3^3$ choices of matchings. Reject repeated endpoints within a case and perform the deletions above. Repeatedly prune edges incident with a degree-one vertex. The checker verifies that every nonempty remainder is a single cycle, so the actual nonempty retained graph would have to be the entire remainder.

| Direct choices | Repeated endpoint | Empty | 5-cycle | 6-cycle | 9-cycle |
|---|---|---|---|---|---|
| 0 | 19 | 6 | 0 | 0 | 2 |
| 1 | 9 | 6 | 6 | 6 | 0 |
| 2 | 9 | 6 | 12 | 0 | 0 |
| 3 | 19 | 8 | 0 | 0 | 0 |

The checker also verifies the color and endpoint statements used below. On any one cycle, $t=v_{e,k}/f_e$ agrees at all incidences. Equality follows along a vertex from degree two and across an edge from multiplication by $s_k$.

If all five colors occur, $t$ is invariant along each outer matching, using an incidence of its color. Thus $t$ is constant on components. Some $r$ on the cycle is nonzero on some fiber. There both $v$ and $f$ are constant, and the fiber meets every component. Hence $t$ has one common nonzero value everywhere. It follows that each $f_e$ on the cycle is determined by the corresponding $L_k$, so $r_{e,k}=f_e$ and $m_{e,k}=(1-t)f_e$. If $t\ne1$ this makes $f_e$ parent-determined and kills the variance. Thus $t=1$.

* **Five.** All colors occur and a direct edge was assigned in at least one color. In that color the direct and the cycle matchings are active everywhere. Multiplying their characters shows the third matching is active too. Its conditional parent means vanish since a direct character is parent-determined and the cycle character has parent mean zero. This gives another positive edge outside the cycle.
* **Six.** Three colors occur twice each. The magnitude $|t|$ is determined by each of their line variables, hence is a positive constant. In each repeated color multiply two $v$ functions belonging to its two distinct edges. The product is $t^2$ times a character of the third matching. The pair outside the three colors belongs to that third matching in every case. Its character would be determined by three line variables, impossible since it is balanced. This also recovers the six-cycle exclusion of trace_gap.md.
* **Nine.** All three assigned edges are twisted, all five colors occur, and the cycle misses one vertex $d$. In each of the three assigned colors a cycle edge and the assigned edge have $d$ in their third matching. Multiply the corresponding $L_k$-determined cycle character by the parent-determined twisted character. The result $\chi f_d$ is determined separately by three line variables. It cannot be constant, because $f_d$ changes on the two colors in $d$ and $\chi$ never changes.

This proves the three-line assertion. For two direct assignments in different colors, a repeated endpoint is impossible and otherwise pruning leaves a five-cycle in all five colors, excluded by the same proof. The checker verifies this additional calculation.

Every line through an ordinary point admits a partition by the construction in trace_upper_bound.md under “Transporting the five matchings”. Only ordinariness of that one point is needed to construct it. Thus at least three lines through any member of $S$ lie wholly in $E$. If every point has three partitioned lines then $S$ is empty, and the upper-bound theorem gives recognition.

## A smaller test using just one parent

Say a matching of color $k$ is witnessed if some single parent $c_k$ makes one of its two sign products $f_e$ constant on its 64 descendants. The other product is constant too, since $s_k$ is fixed. This already removes every variance edge touching either endpoint, just as in deletion 1. Indeed, every fiber of every other color meets these descendants. Its conditional mean for that endpoint is zero or the same fixed sign, by the three-value rule for $r$. As $f_e$ is balanced, all these means are zero. The projection equation then also gives $v_{e,k}=0$.

**At a point of $S$ there is at most one witnessed matching in total.** Two different ones cannot share an endpoint by the preceding argument. For two of the same color with distinct endpoints, removing the four vertices and pruning gives the empty graph. For two of different colors there can only remain the five-cycle described above. At a parent witnessing the first matching, its cycle matching in the same color has $r=f$ with parent mean zero. On this one parent the products yield the third matching with nonzero variance, contradicting that the cycle was the entire retained graph. The finite cases in this argument are checked by the same code.

Consequently in at least four directions every parent has at least six trace words. To see this, group the eight possible words with $s_k$ fixed into four classes modulo reversal of the other four signs. Both representatives occur together by the outer matching of color $k$. The three products up to complementation are exactly the three nontrivial characters on the four classes, after choosing an origin. On a set of at most two classes some product is constant. A single class would in fact witness all three matchings in one color. This test gives another sufficient condition for uniqueness. It suffices to find at each root two parents in different directions that each see at most four words, or a single parent that sees only two.

### Binary opposition ranks

Let $P$ have entry one precisely at distance four and work over $\mathbb F_2$. Denote by $W_x$ the row span on $x$ and its neighbors. A line has row sum zero by nearest-point projection. By the uniform parity theorem the sum of one chosen neighbor row on each line through $x$ is zero after suitable choices. This statement also follows by evaluating the sum at each point, using parity on opposites, four off-path neighbors at distance three from the root, and no contributions closer in.

For $U=\{x,y,z\}$ put $D_U=\langle P_x,P_y\rangle$, of dimension two since the two nonzero rows are different. Modulo $D_U$ the space $W_x$ is generated by one row from each of the four directions off $U$, with the sum relation. There are no other relations. On the sector of leaves projecting to $y$, the two rows of $D_U$ are constant, while the four chosen rows run through all four-bit words of one parity. This follows from the uniform sixteen trace words at $x$ with the sign along $U$ fixed. The only linear forms constant there are the zero form and the four-term sum. Thus $\dim W_x=5$, and likewise $\dim W_y=5$.

Suppose $\dim(W_x+W_y)\le7$. Then $W_x\cap W_y$ contains a vector outside $D_U$. Represent it on each side by a subset of the four off-line rows plus a vector from $D_U$. Take an observer at distance two from $y$ in a branch away from $U$. It has distance three from $x$, and all four off-line rows at $x$ take value one there, while every row in $W_y$ vanishes. Thus the subset on the $x$ side is even, hence of size two since the vector is outside $D_U$. Interchanging the roles gives size two on the other side too.

On the sector projecting to $y$, each chosen neighbor of $y$ gives the indicator of directions **other** than its own. The sum of the two rows is a function of the first direction at $y$. The $D_U$ terms are constant there. The same binary vector on the $x$ side thus says that a sign product at $x$ is fixed on every parent through $y$, witnessing a matching in direction $U$. At a point of $S$ this can happen on at most one line, with at most two neighbors. The maximum joint rank is $5+5-2=8$, proving the claim.

These tests do not require the line-partition search. The separate model check gives joint rank seven at all ten neighbors of point zero, four trace words at each of the 80 parents, and one partition up to signs at each of the five lines. It verifies transitivity on the 1,755 points. None of the steps excluding cycles or bounding the size of $E$ uses model-specific ranks.

Run the following from a checkout of the pinned branch with the three files in its thin directory. The first check uses the standard library and is independent of the checkout. The second uses NumPy and SciPy.

~~~sh
python3 thin/three_lines.py
python3 thin/model_check.py data/generators.npy
~~~


## Counting exceptional roots

Assume a second octagon. Then $S$ is nonempty. If $E=S$, the graph induced on $E$ has minimum degree at least six. Point adjacency has nonprincipal eigenvalues at most five. Testing on $1_E$ gives
$$
                  6\le 5+5|E|/1755,
$$
hence $|E|\ge351$. For the rest suppose $b=|E|\le186$ and some clean exceptional root exists.

For a clean root $u$, its activity on all sixteen descendants through a middle line $F$ at incidence distance three is the same, and the number of active middle lines among the four through any neighbor off the inward line is even. These are the zero-variance and parity calculations in trace_upper_bound.md, valid separately at a clean root. If all these middle lines are active, at each opposite the five nonempty slots are disjoint, hence partition all ten pairs. This makes $u$ ordinary. Every clean exceptional $u$ therefore has an inactive middle line.

For a line $F$ and $a\in F$ call the eight neighbors of $a$ off $F$ its group at $a$. Mark $(a,F)$ when some clean $u$ in that group assigns inactivity to $F$. Call $a$ a center if it has such a mark. Each center has at least two marked lines by even parity. Also each clean exceptional point neighbors a center.

A mark at $a$ forces **all eight** points in each of the other two groups of $F$ to be exceptional. In fact the matrix for $u$ and any such point is empty in active pairs, and so is its transpose. Any clean point there therefore also marks $F$ at its attachment. Write $q(F)$ for the number of marked attachments of a marked line. At each unmarked attachment of that line, all eight points in its group belong to $S$.

### Two spectral estimates on the number of centers

At a center $a$, choose two marked lines. At their four other points $d$ we have eight exceptional neighbors off the chosen line. This gives $b_2(a)\ge32$ where $b_i(a)$ counts members of $E$ at distance $i$. Each of the four groups supplies at least sixteen further exceptional points at distance three from $a$. If a group contains a clean point, it marks the incoming line at $d$, so there is a second marked line at $d$ and its other two groups give sixteen. If the group is entirely in $S$, each of its eight points needs at least two additional all-exceptional lines and contributes four children, giving 32. The tree through point depth three has no overlaps. Thus $b_3(a)\ge64$, improved to 128 if every marked line has just one marked attachment.

Let $A_i$ be the distance matrices. The eigenvalues of $(A_2,A_3)$, in order of adjacency eigenvalues $10,5,1,-3,-5$, are
$$
               (80,640),(10,0),(-10,-8),(2,16),(20,-80).
$$
They follow by $A_2=A_1^2-A_1-10I$ and $A_3=(A_1-I)A_2-8A_1$. For a linear combination $M$ of distance matrices, write $d$ for its row sum and $r$ for its norm off constants. If $M1_E\ge L$ at all centers and $L>db/1755$, their number is at most
$$
                 \frac{r^2 b(1-b/1755)}{(L-db/1755)^2}.
$$
Apply $M$ to the centered indicator and sum squares. For $4I+8A_2+A_3$ we have $r=84,L=320$, giving at most 34 centers. If every marked line has one marked attachment, use $20I+12A_2+5A_3$ with $r=140,L=1024$ to get at most nine. The checker evaluates these inequalities exactly for all $1\le b\le186$.

In the latter case there are at most 90 clean exceptional points. Around a center at least $128-90=38$ exceptional points in the third sphere belong to $S$. Each contributes at least four neighbors in the fourth sphere, and any fourth-sphere point has only five inward neighbors. This gives
$$
              b\ge32+128+\lceil4\cdot38/5\rceil=191.
$$

### Trees at marked lines

There is now a marked line $F$ with $q(F)\ge2$. All three groups lie in $E$. Count in its three disjoint branches through incidence depth seven. Every vertex at these depths has a unique path back to $F$, by incidence girth sixteen.

* An unmarked attachment contributes at least $8+8\cdot4=40$ exceptional points, using two further all-exceptional lines through every one of the eight members of $S$.
* A marked attachment $a$ has another marked line $G$. Count the eight group members off $F$, then for each of the other two points on $G$ count its eight exceptional neighbors off $G$ and their offspring as in the center argument. This costs at least $8+2(8+16)=56$. For each unmarked attachment of $G$ add $32-16=16$ to this bound. If there are two choices of $G$ at $a$ the contributions after the first eight are disjoint, giving at least $8+4(8+16)=104$.

The second possibility with 104 would give at least $104+56+40>186$. Thus at each marked attachment of $F$ there is a unique further marked line $G$. If $q(G)\ge2$, the two other points of $F$ must be in $S$. Indeed any clean one sees $G$ inactive by a witness at another attachment of $G$, and needs a second inactive line at $a$ different from both $F$ and $G$. That would contradict uniqueness of $G$.

If there is a line with three marked attachments, take it for $F$. The basic count is 168. There is room for at most one extra 16, so all three further lines have at least two marked attachments. The preceding paragraph puts all three points of $F$ in $S$, contributing three more. Even one extra 16 now gives 187. Thus all further lines also have three marked attachments. This holds for every such $F$. Starting on one and following these lines in the incidence tree through depth seven yields at least $3(1+2+4+8)=45$ distinct centers, contradicting 34.

Otherwise $q(F)=2$ is maximal. The basic count is $2\cdot56+40=152$. Each of the two further lines contributes at least one extra 16. A third such increment is impossible, so both have two marked attachments. Again all three points of $F$ lie in $S$. This gives $152+32+3=187$, the last contradiction.

Thus $|E|\ge187$. The lower bound of 480 exceptional entries per exceptional root from trace_gap.md now gives $187\cdot480=89,760$.

## Remaining implication

The proof still permits points with fewer than three partitioned lines. In particular, with no partition constraints at a root the Petersen test retains all fifteen edges. Nothing here proves that configuration is realizable, or that it can be excluded. The result is a recognition criterion and a necessary bound on a counterexample.
