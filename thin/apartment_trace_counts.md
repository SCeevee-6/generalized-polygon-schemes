# A lower bound for apartment triple intersections at every root

**Update.** [Uniform trace parity](uniform_trace_parity.md) rules out the mixed case discussed below. The [upper-bound theorem](trace_upper_bound.md) and [trace gap](trace_gap.md) give further restrictions on the four possible counts.

Let $x$ be any point of a generalized octagon of order $(2,4)$. For each of its 1,024 opposites $y$, let $a_1,\ldots,a_5$ be the neighbors of $x$ nearer $y$, in the five pencil directions. For each unordered pair of distinct directions put
$$
 t_{ij}(x,y)=|\{z:d(z,a_i)=d(z,a_j)=3,\ d(z,y)=2\}|.
$$
All distances in this definition are point-graph distances. The two geodesics form an apartment and this is its $[332]$ intersection number. There are 10,240 entries at $x$.

**Theorem (computer-assisted).** At every root the mean of these entries is at least $91/5=18.2$, and at least 512 entries exceed 18. If the root has one trace parity, each of those entries is at least 20. If the root has both parities, its mean lies between 19 and 20 by a counting argument alone. If all 10,240 counts at one root coincide, their common value must be 20. In Ree–Tits all 10,240 entries at the checked root are exactly 20.

At a root with one trace parity and no entry equal to 20, every entry is 18 or 22, at least 5,120 entries are 22, and every boundary point has a nonzero pair correlation. Whether these configurations extend to an octagon, and whether entries of 22 or 24 can coexist with 20 in a second octagon, remain open.

## A signed sum for the intersection number

Write $O=S_4(x)$, $S=S_3(x)$, let $B$ be the $O\times S$ adjacency block, and let $T$ sum the eight children of each point of $S_2(x)$. Orient the two nonroot points on each root line. The sign $s_i(y)$ specifies which of them is nearer $y$. Color each edge of the graph induced on $O$ by the branch of its third point. Crossing the edge of color $k$ leaves $s_k$ fixed and flips all four other signs. This follows by projection between the edge line and the other four root lines. Each color is a perfect matching. Consequently each component has uniform trace fibers on its parity class of 16 words: compositions of the five matchings implement all even translations on the words.

Fix $i,j$. Write $f=s_i s_j$ on $O$, zero elsewhere, and $g=B^T f$ on $S$, zero elsewhere. Then
$$
                         4(t_{ij}(x,y)-18)=f(y)(Bg)(y).                 \tag{1}
$$
Here and below the subscripts on $t$ select the neighbors nearer this particular $y$.

To check (1), write the five geodesics as $x,a_k,c_k,b_k,y$, and let $b'_k$ be the third point on $yb_k$. The eighty points at distance two from $y$ are the eight children at each of $b_k,b'_k$. In branches $i,j$ the counts contributed at $b_k,b'_k$ are respectively three and zero. Indeed $b_i$ is at distance two from $a_i$, with one of its four child lines leading toward $a_i$. On the other three, $a_j$, opposite $b_i$, selects one child each. From $b'_i$ the direction toward $a_i$ is the parent line. The same argument applies in branch $j$.

For $k\notin\{i,j\}$, $x,a_i,a_j$ are all opposite $b'_k$. The traces of $a_i,a_j$ there differ in exactly two coordinates, by their different edge colors at $x$. Both select $y$ on the parent line. Exactly two child lines therefore contribute at $b'_k$. At $b_k$ both select $c_k$ on the line toward $x$, and both select $y$ on the line $b_k y$. Replacing the first line by the second leaves the agreement count unchanged. On the four lines outward from $b_k$ relative to $x$, agreement means that the two outer points have sign product $f(y)$. The number of these lines is $2+f(y)g(b_k)/4$. The boundary sums in branches $i,j$ are zero because the sign product changes across the corresponding outer edges. Summation gives (1).

## A spectral identity and propagation of parity

Let $C$ denote ambient point adjacency, and let $R$ swap siblings on $S$. On $O$, the two sign-changing and three sign-preserving matchings give $Cf=f$. Thus $(C-I)f=g$ on all points. The function $f$ is orthogonal to constants and to the $-5$ eigenspace. For the latter assertion use the unit vectors $e_u$ of the least-eigenvalue representation, with inner products $(-1/2)^{d(u,v)}$. The squared norm of $\sum_u e_u^{\otimes3}$ is
$$
 1755\big(1+10(-1/2)^3+80(1/4)^3+640(-1/8)^3+1024(1/16)^3\big)=0.
$$
Thus a pointwise product of two least-eigenspace functions is orthogonal to that entire eigenspace. The differences of the two neighbor functions on lines $i,j$ have disjoint supports outside $O$, since inside radius three at most one root branch can distinguish its two neighbors. On $O$ these differences are nonzero scalar multiples of $s_i,s_j$. Their product gives the claim. Orthogonality to constants follows from the uniform trace fibers.

The remaining possible eigenvalues of $C-I$ on $f$ are $-4,0,4$. Since $g$ and $f$ have disjoint support, the two extreme spectral weights of $f$ are equal. Hence $\langle g,(C-I)g\rangle=0$, and $(C-I)^2 g=16g$. The first equality reads $\langle g,(R-I)g\rangle=0$, so $g$ agrees on siblings. The second gives
$$
          \|Tg\|^2+\|Bg\|^2=16\|g\|^2, \qquad
          \|g\|^2=\sum_{y\in O}4(t_{ij}(x,y)-18).
$$
If $\delta_y=t_{ij}(x,y)-18$, it follows that
$$
 \sum_y \delta_y^2+\|Tg\|^2/16=4\sum_y \delta_y.                       \tag{2}
$$
In particular the number of positive entries of $\delta$ is at least $\sum_y \delta_y/4$, by Cauchy–Schwarz applied to the positive entries.

There is also an equation on individual outer edges. Let $H$ be outer adjacency, and $y_k$ the neighbor of $y$ along color $k$. The vector $(C-I)g$ has blocks $Tg$ on $S_2(x)$ and $Bg$ on $O$, with zero elsewhere. Evaluating $(C-I)^2g=16g$ on $O$ and on $S$ gives
$$
 HBg=Bg,\qquad T^TTg+B^TBg=16g.
$$
Thus the same two-direction count obeys
$$
 \delta_y=\sum_{k\notin\{i,j\}}\delta_{y_k}-\delta_{y_i}-\delta_{y_j}.
$$
If the count is constant on the 1,024 opposites for this pair of directions, then $Bg=4\delta f$ and $T^TTg=(16-4\delta)g$. For $g\ne0$, $T^TT$ has only eigenvalues 0 and 8 because the child sets are disjoint and have size eight. Hence that constant is 20 or 22. For $g=0$ it is 18.

The property of having one trace parity is the same at every point. Here are details needed to use parity at both endpoints of the finite test. If both parities occur at $x$, the [component-size theorem](../octagon/component_moment.md) makes the two parity classes components of size 512. Each boundary point has two outward lines of each parity by the [boundary count](../octagon/README.md). If only one occurs, every outward line has that parity.

At $h\in S$ in branch $k$, its four outer edges give four antipodal pairs of words on the other four coordinates, each with the same fixed $k$-bit. These four pairs, with multiplicities, coincide at siblings $h,h'$. Indeed all six two-coordinate character sums agree by $Rg=g$. The remaining nonconstant even character is the product of all four coordinates. Its sum agrees by the preceding parity count and the common $k$-bit. These seven characters and the constant span all functions on the eight antipodal classes.

To see the consequence at $h$, put the four words in columns of a binary matrix. Its rows index the four outward lines at $x$ relative to $h$, and its columns index the outward lines at $h$ relative to $x$. A bit records which endpoints project to one another between these two opposite lines. Projections pair $x$ with $h$. Reversing an orientation complements a row or a column. The sum of the four columns modulo the all-ones word records the four row parities up to simultaneous reversal. It vanishes exactly when the eight outer neighbors of $x$, viewed from $h$, have a common trace parity: their inward bit is fixed, and the two choices within each row complement four bits. By the boundary count at $h$, this is equivalent to $h$ having one trace parity globally. The multiset of column classes determines this sum, so $h,h'$ have the same status. Every collinear pair occurs as siblings, by putting a root two point steps beyond their third point through another line. Connectedness proves propagation. This argument allows the possibility that all roots are mixed.

## The local possibilities and the lower bound

Use signs instead of bits in the four-by-four matrix at $h$. For $i,j\ne k$, $g_{ij}(h)$ is twice the inner product of rows $i,j$. If the geometry has one parity, both the rows and the columns have a common parity within their respective families, using the two roots $h,x$. Thus $g_{ij}(h)\in\{0,8,-8\}$. Call a pair **active** at $h$ if its absolute value is 8. Its two row words are equal up to sign. In the four-element affine space of row words of fixed parity modulo complementation, the four rows sum to zero (after translating the origin), by column parity. They are therefore all distinct, two equal pairs, or all equal. The corresponding active pairs form the empty set, a perfect matching, or all six edges of the four directions different from $k$.

Write $n_{ij}(y)$ for the number of active boundary neighbors of $y$ for pair $i,j$. At an active boundary point all eight sign products agree with $f(y)$, so (1) gives
$$
           t_{ij}(x,y)=18+2n_{ij}(y),\qquad 0\le n_{ij}(y)\le3 .
$$
Let $A_x$ count all active pairs over all 640 boundary points. Then $\sum_{y,i<j} n_{ij}(y)=8A_x$. The integer certificate below gives $A_x\ge128$. Hence $\sum_{y,i<j}(t_{ij}-18)\ge2048$, which proves the mean and frequency bounds in this case by (2).

If the geometry has both parities, at each boundary point exactly two columns have each parity. Four unordered pairs of columns have opposite parities and hence squared inner product 4 each. For a square sign matrix the sum of squared inner products over unordered pairs of rows equals that over unordered pairs of columns: expand the squared Frobenius norms of its two Gram matrices and subtract their equal diagonal contributions. Thus $\sum_{i<j}g_{ij}(h)^2\ge64$. Summing over 640 boundary points and using (1) gives $\sum_{y,i<j}(t_{ij}-18)\ge10240$, yielding mean at least 19 and at least 2,560 positive deviations by (2).

In the mixed case the preceding mean also has upper bound 20. The one even-even and one odd-odd column pair can each contribute 16 or zero to the squared-inner-product sum. They cannot both contribute 16. That would make the columns equal in pairs modulo complementation, so their sum modulo the all-ones word would vanish, contrary to mixed parity at $h$. Thus $\sum_{i<j}g_{ij}(h)^2\le128$, giving the upper bound.

Suppose all counts at a root are equal. The eigenvalue calculation restricts their common value to 18, 20 or 22. The lower bound excludes 18. In the mixed case the upper mean bound excludes 22. In the one-parity case even a single opposite $y$ cannot have all ten multiplicities equal to two. If $r$ of its five local sets are full six-edge sets and $s$ are matchings, counting edges would give $6r+2s=20$ with $r+s\le5$. The only solution is $r=3,s=1$. But the pair of indices outside the three full slots is covered at least three times. This proves the constant-root assertion.

## What equality at a single one-parity root forces

Suppose every count at a one-parity root $x$ equals 20. For each $i,j$ the eigenvalue calculation gives $T^TTg=8g$, so $g$ is constant on the eight children of each shell-two parent. At an opposite $y$ the five local edge sets must disjointly cover all ten pairs. Each is a matching: a full slot would cover all six pairs off its index, and any other nonempty slot would repeat one of those six. The remaining four pairs could then never be covered.

Moreover the matching in slot $k$ is independent of $y$. It is already determined by the shell-two parent in branch $k$. Any two parents in different branches can occur together at an opposite point. They are opposite via $x$, and the four geodesics other than the one through $x$ have midpoints opposite $x$ by girth. Consequently every matching available in one slot is disjoint from every matching available in another. Hold a matching fixed in each of the other four slots. They leave exactly two uncovered edges, so there is only one possibility in the remaining slot. The five matchings therefore give a fixed partition of the ten pairs of directions at $x$. This is the local structure sought in the five-direction projectivity argument.

## If a one-parity root has no 20

For fixed $i,j$ denote the four frequencies by $N_{18},N_{20},N_{22},N_{24}$. Equation (2) says
$$
                    N_{20}-3N_{24}=\|Tg\|^2/64 .                       \tag{3}
$$
Thus no 20 implies no 24, and $Tg=0$. At every $y$ all ten multiplicities $n_{ij}$ are even. For direction $i$ the degree $\sum_{j\ne i}n_{ij}$ modulo two counts the nonempty local edge sets in the four slots other than $i$: either possible nonempty set has odd degree at each of its four indices. Comparing degrees for all five $i$ shows the five slots are all empty or all nonempty. This status agrees across each outer edge through its common boundary point. It agrees between components as every boundary point has neighbors in every component. The finite lower bound excludes the all-empty case. Now $A_x\ge2\cdot640$, and $N_{22}$ summed over the ten pairs is $4A_x\ge5120$.

For clarity, the finite list at $y$ has two forms. If all five slots are matchings, the doubled edges form a simple 2-regular graph on five vertices, hence a pentagon. Otherwise there are exactly two complete four-vertex graphs and three matchings, and nine pairs have multiplicity two. This can also be checked by trying the four nonempty choices per slot. A direct count gives the same restriction: with $r$ complete slots the doubled graph has $5+2r$ edges and degree $2+r-1_{\{i\text{ complete}\}}$ at $i$. Thus $r\le2$. For $r=1$, the complete slot already covers all six edges off its index once, so they must all have multiplicity two. Each of the four remaining matchings can supply only one such edge, a contradiction. The identities in (3) and these local alternatives still allow mixed distributions of the triple counts.

## Exact finite bound in the one-parity case

Fix an opposite pair $x,y$ and name its five geodesics in any order. The diagram has 17 path points and 20 further points, one third point on each path line. The core distances are the shorter path lengths through the diagram (at most four). In the least-eigenvalue representation the third vector on each line is minus the sum of its two neighbors. This determines all 37 point distances and distinguishes the named points. A prospective observer has a distance profile on the 37 points and 20 lines.

The [verifier](apartment_trace_counts.py) constructs necessary profile and incidence counts directly from this diagram.

1. On one apartment enumerate all eight corner distances. The two distances on a line determine the third. Keep the triangle inequalities, the unique inward direction below opposition, and the four-point condition on incidence distances. For the latter, if two of the three cross sums add to less than 16, their four geodesics form a closed walk shorter than the girth. Its union is a tree with fewer than eight edges, so the two largest cross sums are equal.
2. Assemble five branches, checking every pair against the apartment table. At each endpoint the five directions are complete, so exactly one is inward at distances one through three. For an observer opposite $x$, an even number of the $a_i$ are opposite the observer, since $y$ is nearer all five. Apply the same test at $y$. There are 14,349 named profiles in 385 branch-permutation orbits.
3. An incident line consists of three profiles obeying the unique-nearest-point rule in each named point coordinate. For each named line check the incidence-distance pattern as well, including coincident and opposite lines. Iteratively discard a point orbit if there is no choice of five lines covering each required inward direction once. This leaves 351 point orbits and 5,607 line orbits.
4. Average a hypothetical octagon over names of the five branches. Variables are nonnegative rational multiplicities per named profile or named line type within an orbit. This averaging uses no automorphism of the geometry. For every two named vertices use the joint point-observer counts from the [incidence radial quotient](theta_line_margins.md). For core point triples impose the vanishing cubic identity above. At every retained point profile the line places total five times its multiplicity, with exactly one inward line to each target at incidence distances one through seven. A repeated point profile on a line contributes its full multiplicity.
5. For each pair $i,j$ evaluate $f_{ij}$ on these profiles. At a point outside $S_3(x)$, summing $f_{ij}$ on neighbors gives its value there. For each boundary profile the discrepancy is the signed sum of $g_{ij}(h)$ over points with that profile. Include a positive and a negative variable whose difference times eight is this sum. Their sum can be taken at most the multiplicity of actual active pairs for that profile and pair, by averaging the positive and negative occurrences. Identical local equations can share variables using the positive and negative parts of the common signed average. Weight their contribution by the number of represented direction pairs and named profiles. The resulting objective is at most $A_x$ in any completion.

Let the constructed equations be $Mu=b$, the objective be $c^Tu$, and $0\le u\le U$. The upper bounds 1,755 for point and signed variables and 2,925 for line variables follow from their counts before averaging. For any integer multiplier vector $v$ and positive integer $s$,
$$
 s\,c^Tu\ \ge\ b^Tv + \sum_j U_j\min\{0,(s c-M^Tv)_j\}.
$$
The [saved multipliers](apartment_trace_counts.json) give the exact lower bound $12{,}760{,}554{,}045/100{,}000{,}000$. Integrality gives $A_x\ge128$. The model has $A_x=1,280$. The bound concerns every realization of the necessary equations and does not require identifying the actual profile orbits of any hypothetical counterexample.

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python thin/apartment_trace_counts.py --model
```

This replays the certificate with integer arithmetic and constructs the model separately from the repository's point generators. It checks the model multiplicities against all 8,032 equations, as well as directly counting every one of the 10,240 intersections at its root. The optional `--solve` switch searches for new multipliers. The default replay does not call a linear-programming solver.
