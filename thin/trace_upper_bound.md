# An upper bound of 20 would suffice for unrestricted uniqueness

**Theorem.** Suppose that in a generalized octagon of order $(2,4)$, for every pair of opposite points $x,y$ and every two distinct neighbors $a_i,a_j$ of $x$ nearer $y$,
$$
 t_{ij}(x,y)=|\{w:d(w,a_i)=d(w,a_j)=3,\ d(w,y)=2\}|\le20.
$$
Then all these counts are 20 and the octagon is Ree–Tits. In particular, any second octagon must realize **22 or 24**. The inequality is the outstanding hypothesis.

The proof uses [uniform parity](uniform_trace_parity.md), the spectral identities and the positive lower bound on activity in [apartment trace counts](apartment_trace_counts.md). It uses the boundary and pencil arguments supplied in the accompanying research notes. The two finite steps specific to this proof are checked in [trace_upper_bound.py](trace_upper_bound.py).

## The excess measures variation

Fix $x$ and a pair $i,j$ of its pencil directions. Use the matrices of the apartment note. In particular $C$ is point adjacency, $B$ connects opposites to the distance-three shell, $T$ sums the eight children at each distance-two parent, and $G$ sums the eight children at each distance-one point. Write $M$ for the sibling involution at distance two. Put $f=s_i s_j$ on opposites, zero elsewhere, and $g=B^Tf$ on the distance-three shell, zero elsewhere. Write $n=(t_{ij}-18)/2$. Uniform parity gives $g\in\{0,8,-8\}$, with nonzero values precisely at active pairs. At an opposite $y$, $n(y)$ counts the boundary neighbors of $y$ where the pair is active. For $\bar g=T^TTg/8$ on the boundary, the spectral identities give
$$
 \boxed{\quad \|g-\bar g\|^2=8\sum_y n(y)(n(y)-1).\quad}
$$
Indeed $\|g\|^2=8\sum n$, $\|Bg\|^2=64\sum n^2$ and $\|Tg\|^2+\|Bg\|^2=16\|g\|^2$. The right side weights occurrences of 22 and 24 by 16 and 48 respectively.

Two more identities follow by evaluating $(C-I)^2g=16g$ at distances one and two. Since $g$ agrees on siblings, $(C-I)g$ is supported at distances two and four with blocks $Tg,Bg$. Hence
$$
                       GTg=0,\qquad MTg=Tg.
$$
Under the upper bound, $n$ is zero or one. Thus $g=\bar g$, and by the second identity $g$ is constant over all sixteen boundary descendants of any one line at incidence distance three from $x$.

## Activity is forced onto every middle line

For points $x,h$ at distance three, write their path as $x,L,a,F,c,W,h$ in the incidence graph. Call it active if the sign matrix for $x,h$ has two rows equal up to sign. Its active row pairs are either empty, a perfect matching, or all six pairs of its four rows. The same type occurs on transposing. Indeed the sums of squares of the off-diagonal entries of the two Gram matrices agree and all nonzero off-diagonal entries have magnitude four.

For fixed $x,F$, activity is independent of $c,W,h$ by constancy of all $g$ above. By transposition the same holds for fixed $h,F$ at the other end. Thus activity depends only on $F$. Explicitly, the 24 points at incidence distance three from $F$ fall into three groups by attachment. Every pair from different groups has middle line $F$. The value is constant on all edges at any one vertex of this connected complete tripartite graph.

At a fixed point $a$, pick any line $L$ through it and $x\in L$ distinct from $a$. For the four choices $F\ne L$ through $a$, sum $g/8$ using the common value on the descendants of each $F$. This sum is zero by $GTg=0$, for each of the six pairs off $L$ at $x$. Use just the three pairs containing one fixed direction off $L$. In each active matrix an odd number of those three pairs occurs (one or three). Reducing modulo two shows that an even number of the four lines $F$ is active. This holds for each omitted $L$, so all five lines at $a$ have the same status. By connectivity, all lines have the same status. The [integer lower bound](apartment_trace_counts.md#exact-finite-bound-in-the-one-parity-case) excludes zero activity. Thus every middle line is active.

At any opposite $y$ there are now five nonempty active sets, one per branch. Each has at least two edges, and they are disjoint since $n\le1$. They partition all ten pairs, so each is a matching and $n=1$ everywhere. For each branch $k$ the matching is independent of $y$. Indeed two distance-two parents in different branches are opposite via $x$ and each of their four other geodesics has midpoint opposite $x$. Thus any two matchings available in different branches are disjoint. Fix choices in four branches. They leave a unique matching for the fifth. Write $A_x(k)$ for this matching of the four directions off $k$.

## Transporting the five matchings

Suppose for contradiction there is no grid. Use a line $U=\{x,y,z\}$ and its three sectors $X,Y,Z$ as in the [parity proof](uniform_trace_parity.md). Choose one pair $D$ of $A_x(U)$ and put $f=\prod_{i\in D}s_i$ on $Y\cup Z$. For any $r\in Y$ all eight outer neighbors of the boundary point in branch $U$ on the path to $r$ have this same product, because $D$ is active there. In particular $f(r)=g(h)/8$ at that boundary point $h$. The line at incidence distance three from $x$ on this path is exactly the first direction at $y$ toward $r$. Constancy over its descendants shows that $f$ on $Y$ depends only on that direction. The same holds on $Z$.

Write $i,j,l$ for the first directions at $x,y,z$ leading to the three points of any exterior line. The product $f$ changes sign across its outer edge at $x$ just when $i\in D$. Thus there are sign functions on the four directions at each of the three points satisfying
$$
                   \sigma_x(i)\sigma_y(j)\sigma_z(l)=1,
                  \qquad \sigma_x(i)=(-1)^{1_{i\in D}} .
$$
Each sign is balanced. For the other two, fix a leaf in the remaining sector and use the bijection on four directions. This construction works starting at each of $x,y,z$.

There is at most one triple of such partitions up to sign. Indeed, if two solutions agree up to sign at one point they agree up to sign everywhere, by the occurrence of every pair of labels in the other two sectors. Every pair occurs by varying the four lines through a leaf of one sector. If they differ everywhere, the two balanced signs jointly distinguish all four directions at each point. Hence any two labels determine the third. For the triangle of middle lines of any opposite partner of $U$, changing any one middle while retaining the other two would then preserve its first direction. This gives three shared edges at that face, contradicting the [bound of two](opposite_link_surfaces.md#a-global-count-of-shared-intermediate-lines). Therefore each partition $\sigma_x,\sigma_y,\sigma_z$ is exactly $A_x(U),A_y(U),A_z(U)$ respectively.

Now take any $r\in Z$, opposite $x$, and let $K$ at $r$ be the direction toward $z$. Projection from $r$ to $x$ takes $K$ to $U$. For the other four lines through $r$ choose their points $p\in X$ as column representatives in the sign matrix rooted at $z$ with boundary point $r$. The product of two rows belonging to one pair of $A_z(U)$ on these columns is, up to overall sign, precisely $\sigma_x(i)$ by the construction starting at $z$. Equal columns up to sign have equal products. By transposition their two classes are exactly the pairs of $A_r(K)$. The products are balanced since the four projected directions $i$ at $x$ are distinct. Hence projection takes $A_r(K)$ to $A_x(U)$. Any opposite points and any one pencil direction arise this way, choosing $z$ nearer $r$ on the specified $U$.

## From transport to six forks

The [finite check](trace_upper_bound.py) enumerates the $3^5$ choices of matchings. The six that partition all pairs admit labels in $\mathbb F_5$ with the pair $i,j$ assigned to its midpoint $(i+j)/2$. Any bijection preserving this rule is affine, as is also checked on all 120 permutations. Choose these labels separately at each point. All projections between opposite points are affine in them.

At $x,y,z$ translate $U$ to zero. A chain of projections $x,r,y$ through $r\in Z$ pairs exactly the directions $i,j$ on each of its four exterior lines. It fixes zero and acts on the other four labels by multiplication. Thus the four possible multiplication maps suffice for the whole sector. At a point of $X$ all four maps occur on its four neighbors in $Z$, since its input $i$ is fixed and the outputs $j$ are distinct. At a point of $Y$ use the inverses.

For completeness, each of these maps is the same at siblings in $Z$. At root $z$ put its indicator minus $1/4$ on $Z$, zero on the rest of the boundary. For this function $v$, $Bv=0$ by the preceding four-map property. Here is the boundary argument for sibling equality. Write $R$ for the boundary sibling swap and $s=Tv$, $s_\pm=(I\pm M)s/2$, $w=s_+/4+s_-/2$ supported at distance two. The positive semidefinite polynomial $Q=(C-I)(C+3I)$ has blocks
$$
 Q_{33}=B^TB+T^TT-2(I-R),\quad Q_{23}=(3I+M)T,\quad Q_{22}=6I+2M+G^TG.
$$
Thus $w^TQv=\|s\|^2$ and $w^TQw\le\|s\|^2$, since $GM=G$ and $GG^T=8I$. Consequently $0\le(v-w)^TQ(v-w)\le-\|(I-R)v\|^2$. This proves the claim.

For opposite lines $U,V$, use the [seed notation](opposite_seed.md#the-six-points-and-their-possible-extensions) with three arms indexed by $x,y,z$. At the attachment of arm $z$ on $V$, its exterior line $V$ pairs the first directions of arms $x,y$. Its sibling is the unused point $v_z$ on the last connector. The same pairing there gives a single exterior line through $v_z$ starting both geodesics to $u_x,u_y$. Indeed the projection onto the first connector of arm $x$ is $u_x$, as the other two points on it are at distance four from $v_z$ in the seed metric. The same holds for $u_y$. Call this common first line a fork. Symmetry among arms and interchanging $U,V$ give all six forks.

The two paths at each fork use different next points. Otherwise a common next point would be at distance two from both targets. Their unique such point is the unused point of the middle line of their geodesic, here the third attachment on the opposite root line. It is at distance greater than one from the fork tip. The checker therefore gives each fork two next points and joins the appropriate two by a full line for each cross path. It starts from every [completed middle-tip metric](failed_pair_types.md) and allows coincidences between unspecified slots. The [three-line constraints](grid_path_closure.md) reject all 32 failed metrics. The centered metric survives. Thus a grid is forced, and the [grid theorem](grid_path_closure.md) and [De Bruyn's theorem](https://doi.org/10.1016/j.disc.2015.04.022) give recognition.

Run from the repository root

```sh
python octagon/component_moment.py
OPENBLAS_NUM_THREADS=1 python thin/apartment_trace_counts.py --model
python thin/trace_upper_bound.py
python thin/grid_path_closure.py
```
