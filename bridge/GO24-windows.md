# Overlapping geodesics in a generalized octagon of order (2,4)

All distances are point distances. Let $P_{xy}=1_{d(x,y)=4}$, $p_x$ its binary rows, and $r$ its binary rank. A line $U$ has rank $s_U$ equal to the dimension spanned by the rows within distance one of $U$. Use the definitions of joint relation and link in section 1 below.

**Theorem.** Suppose every line has rank nine with no link, and every distance-three sign matrix has at least one active pair. Then there are at least **33 distinct middle points** $a$ of geodesics $x,a,c$ such that all four outward lines through $c$ have full activity as viewed from $x$. There are at least **66 ordered pairs** $(x,c)$ of this kind. No global rank assumption is needed.

There is also an unconditional inequality. Call a line good if it has rank nine with no link. Count a point $a$ in $b$ once if it has at least one of the following properties.

* Some line through a point at distance at most one from $a$ is not good.
* Some three-step geodesic with $a$ as an interior point has empty activity.
* Some $x,a,c$ has all four outward lines at $c$ full as viewed from $x$.

Let $N_0$ be the number of **ordered** pairs of points at distance three with empty activity. Then
$$
                     8775\ \le\ 273b+\frac{3N_0}{32}.                  \tag{1}
$$

The proof gives a second test independent of the line ranks. Four directions at one point, each with two different matchings active on whole parent fibers, imply a bound of $5/3$ on the expected number of full directions at a random opposite, plus half the expected number of empty directions. A matching need only be active in absolute value on a fiber. Its sign can differ between the four lines.

These results leave open the exclusion of $r\ge28$. In particular the hypotheses of the first theorem need not follow from $r=28$, and the full parents it forces have not been ruled out.

## 1. Binary matching spaces

We use uniform trace parity, the sibling identity, and the projection equation in [the pinned branch](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac), specifically thin/uniform_trace_parity.md, thin/apartment_trace_counts.md and thin/trace_gap.md. We recall the inputs explicitly. Section 3 of the accompanying signed/GO24-opposition-rank.md proves the joint-relation dimension below.

For a four-set $I$ write
$$
       E(I)=\{v\in\mathbb F_2^I:\sum_i v_i=0\}/\langle {\bf1}\rangle .
$$
It is two-dimensional, with nondegenerate alternating form given by the dot product. Its three nonzero elements are the partitions into two pairs, called matchings. All isomorphisms of these spaces preserve the form. At $x\in U$, use $E_{x,U}$ for this space on the four lines through $x$ other than $U$. If $A\ne U$ also passes through $x$, interchanging the names $A,U$ induces an isomorphism $S_{UA}:E_{x,U}\to E_{x,A}$. The inverse is $S_{AU}$. A matching and its image have exactly one pair in common.

For a line $U$ take one neighbor of each $z\in U$ on each of its four lines off $U$. Sum their binary rows over chosen subsets at the three points, modulo the span of the rows of $U$. Endpoint choices have no effect in this quotient because the three rows on a line sum to zero. All four directions at any one point also sum to zero there by trace parity. The space of relations modulo these three four-term relations has dimension $11-s_U$ and uses only even subsets at each point. In particular it lies in $\bigoplus_{z\in U} E_{z,U}$. A link is a nonzero relation omitting a point. On a good line each projection of the relation space to an $E_{z,U}$ is an isomorphism. Use these projections to identify all three spaces with the common space $E_U$.

For $x,b$ at distance three with geodesic $x,a,c,b$, write $A=xa$, $V=cb$, using two points to name a line. On each of the four outward lines at each end choose one neighbor. Form the binary four-by-four matrix of $P$ between the selected neighbors. Its entries are the sign exponents up to the conventions for choosing endpoints. Changing a choice complements the corresponding row or column. The matrix gives a bilinear form
$$
        T_{xb}: E_{x,A}\times E_{b,V}\longrightarrow\mathbb F_2 .
$$
Indeed its row parities agree and so do its column parities, by uniform trace parity at the two ends. Complementing rows or columns has no effect on the even subsets. Transposition exchanges the two ends.

A row pair is active if the two rows agree up to complementation. This is precisely the condition that its matching belongs to the left kernel. Ranks $0,1,2$ thus mean full activity (all six pairs), single activity (one matching), and empty activity respectively. The same type holds at the other end. On replacing $b$ by the other child $b'$ of $c$ on $V$, the activity and the active pairs at $x$ stay unchanged by the sibling identity. We use this also on reversing paths.

## 2. Transport along a four-step geodesic

Consider $d,x,a,c,b$. Write $U=\{d,x,d'\}$, $V=\{c,b,b'\}$, $A=xa$, $B=ac$. Assume only the two end lines $U,V$ are good.

**Transport lemma.** If neither $T_{xb}$ nor $T_{dc}$ has full activity, their ranks agree. In the single case the matching at $x$ for $x,b$, moved from $E_{x,A}$ to $E_{x,U}$ by $S_{AU}$, equals the matching at $d$ for $d,c$ under the $U$ identification. The reverse conclusion holds at $b,c$. Also, when $T_{xb}$ is single, the matching at $b$ corresponds to that at $b'$ under the $V$ identification, whether or not $T_{dc}$ is full.

### Projection between opposite points

For $u\in\{d,d'\}$ and $v\in\{b,b'\}$, the points $u,v$ are opposite. The bijection between pencils by the five geodesics sends $V$ to $U$ in the direction from $v$ to $u$. Pulling back subsets of the four other lines gives an invertible linear map
$$
                  F_{uv}:E_U\longrightarrow E_V .
$$
View such a map as a bilinear form by pairing its output with the second argument. Interchanging the two points gives the adjoint map, since the inverse of an isometry is its adjoint.

We claim
$$
 \langle(F_{db}+F_{d'b})\alpha,\beta\rangle
       = T_{xb}(S_{UA}\alpha_x,\beta_b),                          \tag{2}
$$
where subscripts on $\alpha,\beta$ denote representatives at the indicated points using the line identifications.

Take a line $L$ at $b$ off $V$. Its three points $b,q,t$ are at distance three from $x,d,d'$ respectively, opposite the other two points of $U$. Indeed $b$ is opposite $d,d'$, each of which projects to a point of $L$ other than $b$. They project to different points by unique nearest-point projection onto $U$ and $L$. The first labels at $d,d'$ toward $q,t$ are the images of $L$ under the respective pencil bijections.

Evaluate the relation $\alpha$ on $U$ at $q$. The correction from the three rows on $U$ is constant as $L$ varies. At $d$ a chosen neighbor contributes zero precisely on the first label toward $q$, so an even sum gives its subset indicator on that label. At $d'$ compare the evaluations at $q$ and $b$. Both are opposite $d'$. On crossing $bq$, all four off-$U$ trace signs at $d'$ reverse except the first label toward $t$, by the outer-edge rule. The difference for an even sum is again the subset indicator on the label. The evaluation at $b$ is constant in $L$.

At $x$ choose the representative of $\alpha_x$ avoiding $A$ as well as $U$. This is possible by complementation and is exactly a representative of $S_{UA}\alpha_x$ on the four directions off $A$. The remaining term is therefore the sum of these rows in column $L$ of the matrix defining $T_{xb}$, choosing $q$ on $L$. Summing the identity over the even subset $\beta_b$ removes all constants. This proves (2).

### The two column sums coincide

The right side of (2) is unchanged on replacing $b$ by $b'$ and $\beta_b$ by $\beta_{b'}$. To see this let $w$ be the sum of the two selected neighbor rows at $x$ off $A$ (or zero). Use $[p_y,p_z]=P_{yz}$, well-defined on the row space by symmetry. Then $w$ annihilates every row in the closed neighborhood of $c$. For neighbors of $c$ on $B$ both distances to the selected neighbors are at most three. For all other neighbors both are four by the reduced four-step paths through $x,a,c$. The two sums representing $\beta_b,\beta_{b'}$ differ by a member of that neighborhood span by the relation on $V$. Pairing them with $w$ proves the assertion. This also proves the claimed identification of the kernel at siblings. Thus
$$
                   F_{db}+F_{d'b}+F_{db'}+F_{d'b'}=0 .             \tag{3}
$$

By (2) the first difference $F_{db}+F_{d'b}$ represents $T_{xb}$ in the indicated coordinates. Applying (2) in reverse shows that $F_{db}+F_{db'}$ represents the transposed form for the other window, with arguments in the same order $E_U,E_V$. In particular its left kernel is the kernel at $d$ for $T_{dc}$.

There are six invertible binary two-by-two matrices and their sum is zero. No four distinct ones sum to zero, since the two remaining matrices would agree. If both differences are nonzero, (3) therefore gives $F_{db}=F_{d'b'}$ and $F_{d'b}=F_{db'}$. The two differences coincide, proving the transport lemma. The full exception is essential to this deduction. The checker finds 18 ordered squares with ranks $(0,1)$ and 12 with ranks $(0,2)$.

The sibling kernel calculation by itself needs only the good line at the sibling end. Its proof by pairing with $w$ works for any row matching on the other end.

## 3. A bound on full activity at one root

Fix $x$. Pick a uniform opposite $y$. There are five geodesics from $x$ to $y$, indexed by the directions $k$ at $x$. Let $c_k$ be the point at distance two and $L_k$ the next line on that geodesic. Each of 16 parents occurs equally often in the branch and each of the four outward lines at the parent occurs equally often. For $j\ne k$, $c_k$ and $L_j$ are independent. These are the parent and line counts of thin/trace_gap.md. The type of slot $k$ is the type of the distance-three matrix at $x$ and either outward child on $L_k$.

For a pair $e$ of directions let $f_e$ be the product of the two nearer-neighbor signs at $y$. For $k\notin e$ set
$$
   r_k=\mathbb E(f_e\mid L_k),\qquad m_k=\mathbb E(f_e\mid c_k),\qquad
   I_k=1_{\{r_k\ne0\}},\qquad a_{e,k}=\mathbb E I_k.
$$
The sibling and parity identities give $r_k\in\{0,1,-1\}$ and $r_k=f_e I_k$. Thus $I_k$ records activity of $e$. Write sums only over the three directions outside $e$. The projection equation of thin/trace_gap.md and the independence above give
$$
       r_k-m_k=\mathbb E\left(\sum_{j\ne k} r_j\ \middle|\ L_k\right).
$$
Indeed the other $m_j$ have mean zero even conditional on $L_k$. Multiply by $r_k$ and condition on $c_k$. Since $r_k r_j=I_k I_j$, we obtain
$$
 \mathbb E(I_k\mid c_k)-m_k^2
   =\mathbb E\left(I_k\sum_{j\ne k} I_j\ \middle|\ c_k\right).       \tag{4}
$$

Call a matching guaranteed in direction $k$ if there exists a single parent at which it is active on all four lines. The two signs of the correlation need not be the same on those lines. For each of its two pairs $e$ and each such parent $c$ we have the exact restriction
$$
                     \sum_{j\ne k}a_{e,j}=1-m_k(c)^2\le1.            \tag{5}
$$
In fact $I_k=1$ throughout that parent and $I_j$ is independent of it. In particular the sum is $0,3/4$ or $1$.

Let $F_x,E_x$ denote the expected numbers of full and empty slots. Write $u_k$ for the probability of a full slot, $z_k$ for empty and $s_{kt}$ for single with matching $t$. Thus
$$
     u_k+\sum_t s_{kt}=1-z_k,\qquad a_{e,k}=u_k+s_{k,t_k(e)}
$$
where $t_k(e)$ pairs $e$ with its complement off $k$.

**First bound.** At every root,
$$
                           F_x\le 2+E_x/2.                         \tag{6}
$$
For each pair $e$, put $n_e=\sum I_k$. Sum (4) in expectation to get
$\mathbb E[n_e(n_e-2)]=-\sum\mathbb E m_k^2\le0$.
For any five slot types, with $f$ full and $z$ empty,
$$
              \sum_e n_e(n_e-2)\ge6(f-2)-3z .
$$
The checker verifies this integer inequality for all $5^5$ lists of types. Taking expectations proves (6).

**Second bound.** If at least four directions each have at least two different guaranteed matchings, then
$$
                          F_x\le 5/3+E_x/2.                        \tag{7}
$$

Number the four directions $0,1,2,3$ and the last one $4$. Choose two guarantees per numbered direction other than 4. The omitted matching indices form a word $h$. On a sorted four-set $a<b<c<d$ index the matchings $ab|cd,ac|bd,ad|bc$ by $0,1,2$. There are six orbits under relabeling the first four directions.

| Omitted indices | Orbit size | Constant in the bound |
|---|---:|---:|
| 0000 | 12 | $13/8$ |
| 0010 | 24 | $3/2$ |
| 0011 | 12 | $3/2$ |
| 0012 | 24 | $3/2$ |
| 0112 | 3 | $5/3$ |
| 0121 | 6 | $5/3$ |

Here is the certificate convention used in check_windows.py. After each word with a terminal 3 as placeholder, the first number is a common denominator. The next 16 numbers weight the inequalities (5), in lexicographic order of $e$ then $k$, skipping $k=4$, $k\in e$, and $t_k(e)=h_k$. The final five weight the equalities $u_k+\sum s_{kt}=1-z_k$. After division, inequality weights are nonnegative, equality weights lie in $[-1/2,0]$, and the coefficient on every $u_k$ is at least one and every $s_{kt}$ at least zero. Hence the right side is at most the sum of all weights plus $E_x/2$. The checker verifies every coefficient, the constant and coverage of all 81 words by integer arithmetic. This proves (7) without a numerical optimization assumption.

## 4. The local implication of transport

Call a point outside the set counted by $b$ a regular center. Call a line regular if all three of its points are regular centers. In particular it is good. Regularity here is defined only for this proof.

At a regular center $x$ and distinct directions $U,A$ through it define a label
$$
                            m^x_{U,A}\in E_U-\{0\}.
$$
Take $d\in U-\{x\}$, $a\in A-\{x\}$ and a continuation $d,x,a,c$ of single type. Such a continuation exists since no empty path goes through $x$ and the parent $a$ as seen from $d$ through $x$ is not all full. Use the matching at $d$ transported into $E_U$.

This label is well-defined. Choose a single continuation in the other direction $a,x,d,e$. Apply section 2 to $e,d,x,a,c$. Both end lines are good by regularity at $x$. The matching at $d$ is fixed by the matching at $e$, independently of $c$. Replacing $a$ by the other point on $A$ keeps the same matching at $e$ by the sibling identity. Replacing $d$ by its sibling on $U$ preserves the label at $d$ in the common space by the sibling kernel calculation. This proves the assertion for all choices.

Fix a regular line $A$. At $x\in A$ form two sets in $E_A$,
$$
   D_x=\{m^x_{A,U}:U\ne A\},\qquad
   R_x=\{ S_{UA}m^x_{U,A}: U\ne A\}.
$$
Here and below $S$ at a point means to take the representative at that point before transposing direction names and then use the destination line identification.

For distinct $x,a\in A$ consider the four-by-four array with rows the lines $U\ne A$ at $x$ and columns the lines $V\ne A$ at $a$. Its entry is the type of $d,x,a,c$, with $d\in U-\{x\}$ and $c\in V-\{a\}$. This type is independent of endpoint choices by sibling equality. Every row and column has a single entry in the sense of activity, possibly several, by regularity. There are no empty entries.

At a single entry continue by $b$ with $x,a,c,b$ single. This is possible by regularity at $a$. Applying section 2 with good end lines $U,cb$ gives
$$
                 S_{UA}m^x_{U,A}=m^a_{A,V}.                       \tag{8}
$$
Reversing the path and using regularity at $x$ gives $S_{VA}m^a_{V,A}=m^x_{A,U}$. Consequently $R_x=D_a$ for any two different points on $A$. Using all three points gives one common set $H_A$ for all six lists of labels.

At $x$ in direction $A$, the set $H_A$ is exactly the set of single matchings that ever occur, and each is guaranteed. Indeed if the first neighbor is $a$ and the next line is $V$, then for either parent $c\in V-\{a\}$ every continuation from $x$ through $a,c$ is full or single with label $m^a_{A,V}$. There is at least one single continuation for each such parent. This proves both assertions.

### Two consequences

If $|H_A|\ge2$, the array for $x,a$ has at most ten single entries. By (8) they are confined to equal labels in two lists of length four, each using at least two different labels. Each multiplicity vector has squared norm at most $3^2+1^2=10$, so their dot product is at most ten. At least six of the sixteen entries are full.

If $H_A$ is a singleton and $x\in A$, at most two other regular lines can pass through $x$. Indeed write the singleton as the two pairs $e,e'$ off $A$ at $x$. Both have activity probability one in direction $A$. For every other regular $U$ at $x$, (8) and the common-set conclusion imply $m^x_{U,A}\in H_U$ is the image of this singleton under the transposition at $x$. It shares one of $e,e'$ with the singleton. If there were three other regular directions, two of them $U,V$ would share the same pair, say $e$. Apply (5) to the guarantee for $e$ in $U$. It gives $a_{e,A}+a_{e,V}\le1$, impossible since the first is one and the second positive. Also three singleton lines cannot meet. Any two of their matchings must share a pair by the same transposition. If the first two share $e$, their other pairs are distinct and intersect in one direction, so a third matching sharing a pair with both must contain $e$ as well. This violates (5).

## 5. Double count and conclusion

Write $n=1755$. Let $l$ be the number of nonregular lines, so $l\le5b$. There are at most $2l$ incidences between regular centers and nonregular lines, since each such line contains at least one nonregular center. Let $s$ count regular lines with singleton $H_A$. At each of their points at most two such lines meet and at least two nonregular lines occur, by section 4. Hence $3s\le2l$.

For any regular line with nonsingleton $H_A$, its six ordered pairs $x,a$ each have at least six full entries. Each entry accounts for four ordered geodesics by endpoint choices. Every ordered distance-three pair has a unique geodesic and a unique middle line. A branch has 128 choices of the last point, all equally frequent in the random-opposite experiment. Therefore
$$
 \sum_x F_x\ \ge\ \frac{6\cdot6\cdot4}{128}(2925-l-s)
                \ \ge\ \frac{15}{8}n-\frac{15}{8}l .               \tag{9}
$$

At a point on at least four regular lines all of these have nonsingleton sets. Thus (7) applies. The remaining points number at most $b+l$, since each regular center among them has at least two nonregular incidences. Applying (6) there gives
$$
 \sum_x F_x\ \le\ \frac53 n+\frac{b+l}{3}+\frac12\sum_x E_x .         \tag{10}
$$
Since $\sum_x E_x=N_0/128$, equations (9) and (10) give
$$
          \frac5{24}n\le\frac{91}{8}b+\frac{N_0}{256}.
$$
Multiplication by 24 proves (1).

With all lines good and no empty matrices, $b$ counts only middle points of all-full parents. Hence $b\ge\lceil8775/273\rceil=33$. Replacing $x$ by its sibling on $xa$ preserves all four full slots by transposition and sibling equality. An ordered distance-two pair determines its middle point, giving the claimed 66 pairs.

## Verification and limits

Run the following from the extracted directory with Python 3.10 or later.

~~~sh
python3 bridge/check_windows.py
~~~

The six certificates are embedded in the verifier. It checks the finite matrix, moment, inequality and rounding steps. It does not enumerate geometries. The geometric arguments use the stated earlier identities. This calculation does not eliminate mixed line ranks, general empty activity, or sufficiently many all-full parents. In particular a whole parent with full activity need not have a fixed trace class on all four outward lines.
