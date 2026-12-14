# Binary opposition rank and the geometry of a line in GO(2,4)

This note concerns arbitrary generalized octagons of order $(2,4)$. It uses the [go24-uniqueness branch at 727b4a4](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac) and the supplied three-line note. Distances are in the point graph. No automorphism assumption is made.

## Results

Let $P$ be the binary opposition matrix on the 1,755 points. Write $r$ for its binary rank, $d_x$ for the binary rank of the rows at distance at most two from $x$, and $s_U$ for that of the rows at distance at most one from a line $U$. The following hold.

1. For every flag $x\in U$,
   $$
        s_U+6\ \le\ d_x\ \le\ r/2+2 .
   $$
2. The binary rank satisfies $r\ge26$. If $d_x\le14$ everywhere, the geometry is Ree–Tits. At a point with an apartment entry above 20, $d_x\ge15$ and at least four incident lines have $s_U\ge9$. In the classical model the parameters $(r,d_x,s_U)$ equal $(26,14,8)$.
3. Call a line $V$ marked if at some point $a\in V$ there is a point $c$ at distance two, reached from $a$ via $V$, whose 64 opposite descendants at $a$ realize at most four trace words. In any nonclassical octagon with $d_x\le15$ everywhere, **at least 170 lines are marked**. This applies in particular if $r=26$. Thus the low rank and the absence of such parents cannot hold together in a counterexample.
4. A separate upper bound on $r$ uses the binary matrix $K$ of empty matchings at distance three and a matrix $V_*$ defined below. With $k=\operatorname{rank}_2K$ and $t=\operatorname{rank}_2[P;V_*]$ one has
   $$
           r+k\le 2t-r-k\le78 .
   $$
   The model has $(r,t,k)=(26,52,0)$.

The arguments do not settle uniqueness. In particular the theorem does not exclude nonclassical rank 26 with many marked lines, or higher ranks.

## Background and dependencies

The branch proves uniform trace parity. At any root, orient its five lines so the signs specifying the neighbors nearer an opposite have product $+1$. Each of the sixteen words occurs 64 times. Crossing an edge between two opposites reverses all signs except the direction of the third point. Each line has zero sum of its three opposition rows, by nearest-point projection. The five suitably oriented neighbor rows at a point also sum to zero over $\mathbb F_2$.

Two recognition inputs are used. The upper-bound theorem in thin/trace_upper_bound.md gives Ree–Tits if all apartment entries are at most 20. The one-parent argument in three_lines.md proves that at a point having an entry above 20, at most one matching can be witnessed by a constant sign product on the descendants of one distance-two parent. The finite step of the latter argument is verified in three_lines.py. In particular at least four directions there have no parent with at most four words. Section 6 strengthens the last step of thin/trace_upper_bound.md by testing five forks in place of six. It uses the same grid recognition theorem.

For clarity, on a fixed half of a root line the other four trace signs have fixed product. Modulo simultaneous negation their words form four classes, an affine plane over $\mathbb F_2$. A nonzero linear functional on the plane, up to a constant, is the binary exponent of a product of two signs. Both representatives of a class occur among the descendants of any one parent whenever one does, by the edge matching in the root direction. Seeing at least six words is equivalent to spanning the affine plane. The aim in the proof is to compare the dimension of these binary functions with ranks over the reals.

## 1. Two representations at a flag

Write $p_z$ for the row at $z$ in the binary row space. There is a nondegenerate alternating pairing defined by
$$
                 [p_z,p_w]=P_{zw}.
$$
Indeed the space is the quotient by the kernel of $P$ with its induced bilinear form. Write $W_x$ for the span on the closed neighborhood, $T_x$ for the span on the ball of radius two, $S_U=\sum_{x\in U} W_x$, and $R_x$ for the radical of the restricted form on $T_x$.

The restricted pairing vanishes on $W_x$ against $T_x$. Between distance-two points it is one exactly when they are in different branches at $x$, by girth sixteen. Thus its rank is the binary rank of $J_5+I_5$, namely four. Consequently
$$
     \dim R_x=d_x-4,\qquad R_x\subseteq T_x^\perp,\qquad 2d_x-4\le r .
$$
For $U=\{x,y,z\}$ through $x$, the subspace $S_U\subseteq T_x$ has pairing of rank one against $T_x$, since its distance-two points all lie in the one branch. Hence
$$
 H_U^x=S_U\cap R_x,\qquad \dim H_U^x=s_U-1,\qquad
 \dim R_x/H_U^x=d_x-s_U-3.                                      \tag{1}
$$

The real representation uses vectors $v_w$ with Gram matrix $G_{uv}=(-2)^{4-d(u,v)}$. The intersection array $\{10,8,8,8\,;\,1,1,1,5\}$ gives $G=360E_{-5}$, where $E_{-5}$ is the orthogonal projector of rank 78. For example the distance recurrence gives $AG=-5G$ for point adjacency $A$, and the trace is $1755\cdot16$. The line vectors sum to zero.

At the flag $x\in U$, take an orthonormal list $\mathcal B_x$ of 32 vectors in this representation. For each of the four lines $D\ne U$ at $x$, for each $a\in D-\{x\}$ and each line $F\ne D$ at $a$, take the vector
$$
                  (v_{c_1}-v_{c_2})/\sqrt{48},\qquad F=\{a,c_1,c_2\}.
$$
The order of the two endpoints is arbitrary. Within this list, distances between endpoints belonging to different choices of $F$ are independent of the choices of the endpoints, by the tree paths of length at most four in the point graph. This proves orthonormality. Use the same construction at $y,z$ with $U$ fixed. Between different lists every inner product is $\pm1/8$. Indeed the corresponding two lines $F,F'$ are opposite with attachment points paired by projection. Their other two points pair at distance three, while the two crossed distances are four. The numerator of the inner product is therefore $\pm6$.

We will prove that the quotient in (1) has dimension at least three. This is the bound
$$
                       \boxed{d_x\ge s_U+6}.                    \tag{2}
$$

## 2. Why two binary variables do not suffice

Write $B_U(x)$ for the 128 points at distance three from $x$ in the branch through $U$. They form 64 sibling pairs, 32 via $y$ and 32 via $z$. The pairs correspond exactly to the vectors of $\mathcal B_y,\mathcal B_z$. For a representative $h$ of a pair the 32 coordinates obtained by projection of its unit difference vector to $\mathcal B_x$ are
$$
                 \pm\frac18\left((-1)^{[p_{c_1},p_h]}\right)_{F} .       \tag{3}
$$
Here the overall sign depends on the choice of representative and orientations. This is the same opposite-line calculation as above. The four groups of eight coordinates in (3) are indexed by $D$.

Every vector in $H_U^x$ takes a constant value on $B_U(x)$. For $W_x$ this follows from the common first direction. A neighbor off $U$ of $y$ or $z$ contributes zero on its own side and one on the other, and membership in the radical requires an even total number of such terms. This proves the assertion. In each group $D$ the sum of any two rows $p_{c_1}$ in that group lies in $R_x$. In particular after removing a common sign from each of the four groups, the coordinates in (3) are functions of at most
$$
                    m=\dim R_x/H_U^x
$$
binary variables, obtained by evaluating a basis of the quotient on $h$. The variables agree on siblings since vectors of $R_x$ vanish on their distance-two parent.

Suppose $m\le2$. For a fixed variable value $\lambda$ and group $D$, write $w_{D,\lambda}$ for its eight signs in the eight coordinates of $D$, with the common sign removed. Thus all projected rows lie in a space of dimension at most $4\cdot4=16$. The sum of squared projected lengths of the 32 orthonormal members of $\mathcal B_y$ is $32\cdot32/64=16$. Every singular value of the projection is at most one. It follows that all four variable values occur, the projection has rank sixteen, its nonzero singular values are one and its image is the entire indicated space. In particular this image is contained in the span of $\mathcal B_y$. The same holds for $\mathcal B_z$.

On this image the sum of outer products of the projected rows from $\mathcal B_y$ is the identity. Restrict to a group $D$. The four vectors $w_{D,\lambda}$ with weights $n_\lambda/64$, where $n_\lambda$ is the number of occurrences in $\mathcal B_y$, therefore sum in outer products to the orthogonal projection onto their four-dimensional span. A square matrix whose columns are the weighted vectors in orthonormal coordinates has product with its transpose equal to the identity. Thus the four vectors are mutually orthogonal. This holds in every group.

The residual spaces of $\mathcal B_y$ and $\mathcal B_z$ perpendicular to the image are mutually orthogonal as well. Their common image already contributes 16 to the squared Frobenius norm of the cross Gram matrix, and the entire squared norm is $32^2/64=16$. A row from $\mathcal B_y$ and one from $\mathcal B_z$ with different variable values now have inner product zero. This contradicts the absolute inner product $1/8$, proving (2).

## 3. Line relations and the lower bound

Let $D_U$ be the two-dimensional binary span of the three points of $U$. At each of $x,y,z$ the four neighbor rows off $U$, choosing one per direction, generate a three-dimensional space modulo $D_U$ with the four-term sum relation. One can verify this by evaluating at an opposite in either of the other two sectors of $U$, where all eight words of the prescribed parity occur. Thus $s_U=11-\dim\mathcal L_U$ where $\mathcal L_U$ is the space of joint relations among the three sets of generators modulo $D_U$.

Every such relation uses **even subsets at each of the three points**. To prove this, evaluating at distance two off $U$ from each point first shows the three subset parities are the same. Suppose all are odd. Consider the sector $X$ of 512 leaves at distance three from $x$ off $U$. A single off-line row at $x$ indicates every first direction except its own. An odd subset therefore gives a sign of nonzero mean on $X$, since it singles out one of four equally frequent directions, up to complementation. At $y,z$ the odd subsets each reduce to a single sign up to a constant. The product of those two signs has zero mean on $X$.

Here is a proof of the last assertion, also needed for even relations. For two chosen directions at $y,z$, use the functions
$$
               \big(G_{a_2,*}-G_{a_1,*}\big)/3
$$
with $a_1,a_2$ the other two points in the indicated direction at each root. The two functions have scalar product zero since $G^2=360G$ and all four crossed distances are three. On $X$ they give the desired signs. On each of the other two sectors one function is constant on each sibling pair and the other changes sign. At all remaining points one of the functions vanishes, by the paths through $U$ of length at most three to the relevant root. This proves the mean claim and rules out odd subsets, as $D_U$ is constant on $X$.

The even subsets at each point modulo the four-term sum form a two-dimensional space. If $\dim\mathcal L_U\ge3$ there is a relation omitting any one specified point. The remaining two terms are nonzero by the individual dimension calculation. Evaluated in the sector of one of those two points, the relation makes a product of two trace signs at the other depend only on the first direction there. It is therefore constant on the descendants of each parent in that half of $U$. In particular, both points witness a matching. This works for every choice of omitted point.

Now a point with an entry above 20 has at least four directions with no witness by the supplied note. In each such direction $s_U\ge9$, so (2) gives $d_x\ge15$, hence $r\ge26$. If there is no such point the branch recognition theorem applies. The model rank calculation in rank_tests.py gives 26, completing the lower bound in all cases. This also proves recognition under $d_x\le14$ everywhere.

A useful consequence when $d_x\le15$ is that $s_U\le9$ at every incident line. If $U$ is unmarked, projection of $\mathcal L_U$ onto each of the three even-subset spaces is injective, since a kernel would give the two-point relation just considered. Thus on every unmarked line incident with such a point,
$$
                   s_U=9,\qquad \dim\mathcal L_U=2,
$$
and all three projections are isomorphisms.

## 4. The equality case with five unmarked lines at a point

Assume $d_x\le15$ and that all lines at $x$ are unmarked. Fix $U=\{x,y,z\}$. We have $d_x=15$, and the quotient in (1) has dimension three. Use the three binary variables $\lambda$ in (3).

Fix one of the other four lines $D=\{x,a,b\}$. On the 512 leaves in the $x$ sector of $D$ write $u_a,u_b$ for the two affine-plane classes of the four signs at $a,b$ off $D$. Write $j$ for the first direction at $x$, identified with a point of an affine plane. The two line relations at $D$ give
$$
                         u_b=L u_a + M j + e,                            \tag{4}
$$
where $L,M$ are invertible binary two-by-two matrices and $e$ is constant. Indeed the products of pairs of signs at $a,b$ give the affine linear functions on their classes. The even subset functions at $x$ give the affine linear functions of the four first directions. The isomorphisms in section 3 give exactly (4).

On $j=U$ the four signs of $a$, divided by their first sign, are the four characters of $u_a$ up to fixed signs. The corresponding statement holds for $b$. Write $\rho$ for the product of the two first signs. The sum of $\rho$ over each fixed pair $(u_a,u_b)$ is zero. To see this, multiply $\rho$ by any character in the two class variables. The result up to sign is one of the sixteen single-sign products between $a$ and $b$, each of zero mean on the 512 leaves by section 3. Invert the character table. Since (4) determines $j$ from the two classes, $\rho$ takes both values equally often at each occurring $u_a$ on $j=U$.

On $j=U$, $u_a$ spans the affine plane because $D$ is unmarked. Both coordinates of $u_a$ and the exponent of $\rho$ are affine linear functions of $\lambda$, since all are pair products within the group. By the preceding balancing they give three independent linear parts. The eight entries of each group, after removal of one common sign, therefore consist of all eight characters of $\lambda$ up to fixed signs. In particular two different values of $\lambda$ give orthogonal eight-vectors in **each** group.

For rows of (3) with the same $\lambda$, the product of the four removed group signs is constant on either side and reverses between the sides $y,z$. In fact choose the four corresponding distance-two rows, one per group, and add one distance-two row in branch $U$ through $y$. Their sum is in $R_x$, since there is now one row per branch. The last row is zero on the $y$ side and one on the $z$ side. This proves the product assertion for fixed $\lambda$.

Let $E_x,E_y,E_z$ be the real spans of the lists at $U$, and $\Pi_x$ orthogonal projection to $E_x$. If $b_y\in\mathcal B_y$ and $b_z\in\mathcal B_z$, then
$$
 \langle \Pi_x b_y,\Pi_x b_z\rangle =
 \begin{cases}
 0 & \lambda_y\ne\lambda_z,\\
 \pm1/4 & \lambda_y=\lambda_z .
 \end{cases}
$$
In the second case the four group signs disagree an odd number of times, giving $\pm2\cdot8/64$. Hence every entry of the cross Gram matrix of the residuals has absolute value at least $1/8$. Yet
$$
 \sum_{b_z\in\mathcal B_z}|\langle (I-\Pi_x)b_y,b_z\rangle|^2
             \le\|(I-\Pi_x)b_y\|^2=1/2=32/64.
$$
Equality forces each residual of a $y$ row into $E_z$, and conversely.

The residual span from $E_y$ is contained in $E_z\cap E_x^\perp$. The former has dimension at least 16 and the latter at most 16, by the squared lengths of the projections and the singular-value bound one. Thus all nonzero singular values of the residual projection on $E_y$ equal one. By symmetry this holds for $E_z$ too. It follows that $E_y$ and $E_z$ each split into a 16-space in $E_x$ and a common 16-space perpendicular to $E_x$. The common space exhausts the squared cross Gram norm 16, so their projections into $E_x$ are orthogonal. In particular the two sides have disjoint sets of $\lambda$ values.

Each value supports at most four dimensions in $E_x$. Thus each side has exactly four values, and for each value the four group sign patterns modulo common negation, of the prescribed parity, all occur. These four patterns give mutually orthogonal projections of squared norm $1/2$. The projected rows form a tight frame of bound one on their image, since the image is a subspace of the original space. Therefore each of the four patterns occurs twice per value. This proves two consequences.

* Each of the eight values occurs eight times across the 64 rows. Within each group of eight coordinates all eight different coordinates are orthogonal as functions on those rows. Coordinates from different groups are also orthogonal, by the four equally frequent sign patterns.
* The 32 members of $\mathcal B_y$ are paired. In a pair their projections onto $E_x$ agree up to sign, and their projections onto $E_z$ agree with the **opposite** sign. Indeed after making the first projections equal, orthogonality and the squared norms $1/2$ make the residuals negatives of each other. The residuals are exactly their projections onto $E_z$. This also holds with $y,z$ exchanged.

## 5. Forcing sibling agreements

Assume now $d_x\le15$ at every point. Call a point good if all five lines through it are unmarked. Call a flag $(x,U)$ usable if $x$ is good and $U$ contains at least one further good point.

Take a usable flag $(x,U)$ and a line $D=\{x,a,b\}$ different from $U$. Consider the leaves $p$ in the $x$ sector of $D$ with first direction $U$. They are exactly $B_U(x)$. Let $\tau_x(p)$ indicate by a sign which of the two first neighbors on $U$ is used. Write $s_{a,i}$ and $s_{b,j}$ for signs on the four directions off $D$ at $a,b$. Orient each direction consistently with the corresponding first-neighbor sign when used in its own sector.

Since $U$ contains another good point, the second consequence in section 4, applied there, pairs the members of $\mathcal B_x$ at $U$. Each resulting pair has product of signs in (3) equal to $\pm\tau_x(p)$ on the two sides. Its two members belong to the same group. Otherwise for fixed $\lambda$ at $x$ the product would vary over the four patterns on that side, contradicting the prescribed product. They cannot be in the same half $a$ of a group. Indeed that would mean a product of two signs at $a$ was constant on one half of $B_U(x)$, giving a witness through $D$ at $a$. Thus the pairing identifies the four directions at $a$ with the four at $b$ by a permutation $J_{x,U}$. For every $i$, the quantity
$$
            F_x(p)=\tau_x(p)s_{a,i}(p)s_{b,j}(p)
$$
is constant if $j=J_{x,U}(i)$ and has mean zero for the other three values of $j$. The zero mean follows by multiplying by the constant case and using coordinate orthogonality within the group from section 4. All statements on sibling representatives pass to both leaves because the two signs flip together.

Use the notation $(k,i,j)$ for the first directions at $x,a,b$ on an exterior line opposite $D$, with leaves $p,q,t$ respectively. Fix a prospective triple of labels. The three sets of 128 leaves of these individual labels are pairwise matched by exterior lines. For example each $p$ has just one such neighbor $q$ of direction $i$, by projection at opposite points $p,a$. Define $F_x,F_a,F_b$ on the three sets by the same formula with cyclic changes. On the matching between the first two sets, the event that the third label is $j$ is precisely
$$
                              F_x(p)=F_a(q).
$$
In fact $s_{a,i}(p)=\tau_a(q)$ and $s_{x,k}(q)=\tau_x(p)$, and the two signs at $b$ agree exactly on the actual third direction. The analogous statements hold for the other two matchings. The frequency of the triple among the 128 matched pairs is the same in all three counts.

Assume the first two flags are usable. If the first two functions are constant and agree, the frequency is one. If they are constant and disagree, frequency zero would require the third function to be everywhere opposite to each of two opposite constants, impossible. If exactly one of the first two is constant, frequency is $1/2$ by the zero mean of the other.

Fix $k,i$ for which $(x,k)$ and $(a,i)$ are usable. If the first two sectors assign the same $j$ it always occurs. If they assign different values, each occurs half the time and there are no others. In the latter case occurrence of the value assigned by $a$ is determined by the value of $F_x(p)$ against a constant. This function is unchanged at siblings. Thus the exterior permutation at $p$ agrees with that at its sibling on input $i$. By symmetry there is also agreement for $q$ at its actual input. The argument needs no assignment on the third sector.

In the terminology of thin/trace_upper_bound.md, agreement on the actual input gives a fork at the corresponding arm of the far end. Therefore, for an ordered pair of opposite lines, at least two usable flags among the three first directions give forks on those two arms. If all three flags are usable, all three arms give forks.

## 6. Five forks and the number of marks

A fork is the coincidence of the first lines of the two cross paths starting at a tip in the opposite-line seed. To see the link to sibling agreement, take the leaf on the arm in question. Its four exterior lines biject the first directions of the other two arms. Agreement means that the unused sibling on the last connector has one exterior line with those same two directions. This gives a common first line toward the two unused points on the corresponding first connectors, since on each such connector the other two points are opposite the sibling. The two next points on the common first line are distinct, by the unique distance-two midpoint argument in thin/trace_upper_bound.md.

The finite six-fork test still works if any one fork is omitted. The checker fork_bound.py uses the 36-slot completed middle-tip metrics of the branch. It adds the same six connector lines and only **five** of the six lines at the fork tips. Each required tip line joins the two distinct first neighbors of its two targets, as in the branch proof. The omitted tip contributes no constraint at all, and the unused slots of the corresponding connectors can be filled by their actual points. Thus this is a relaxation of the five-fork configuration. For each choice of the omission, all 32 failed metrics are rejected by the line constraints and the centered control survives. The branch grid theorem handles the centered case. In particular a nonclassical octagon has at most four forks between any two opposite lines.

For each ordered pair of opposite lines $(D,D')$, let $w(D,D')$ count the unusable first directions among the three arms starting at $D$, counted at the relevant points of $D$. We have proved in a second octagon that
$$
                      w(D,D')+w(D',D)\ge2 .
$$
Otherwise one end gives three forks and the other at least two.

Let $b$ count marked lines, and $n_i$ count lines containing exactly $i$ points that are not good. Thus $n_3\ge b$ and $n_1+2n_2+3n_3\le15b$, since there are at most $3b$ points that are not good. Put $\mathcal D$ equal to the lines of types zero and one, and $l=|\mathcal D|=2925-n_2-n_3$. Count ordered pairs of opposite members of $\mathcal D$, writing $N$ for their number. Summation of the last inequality gives
$$
                     N\le \sum_{D,D'\in\mathcal D,\ D\ \mathrm{opp}\ D'} w(D,D')
                       \le2048(n_1+n_2).
$$
In the second bound the points that are not good on type-one lines contribute at most $2048n_1$. At a good point a flag is unusable only if its line has type two. Each type-two line has one good point, which can start on at most four other lines. For each starting line the specified direction occurs exactly 512 times among opposite lines, since its 128 sector leaves each have four exterior lines. This accounts for at most $2048n_2$ more.

The line graph has intersection array $\{12,8,8,8\,;\,1,1,1,3\}$ and nonprincipal eigenvalues $7,3,-1,-3$. Its distance-four graph has valency 2048 and nonprincipal eigenvalues $-32,32,-32,8$ by the distance recurrence. Testing the indicator of $\mathcal D$ gives
$$
                 2080l^2/2925-32l\le N .
$$
Also $n_1+n_2\le15b-2n_3-(2925-l)\le13b-2925+l$ and $l\ge2925-7b$. Combining,
$$
              13b\ge2925-\frac{65}{64}l(1-l/2925).
$$
For $b\le169$ we have $l\ge1742>2925/2$. The right side is increasing there and at 1742 equals $3181607/1440>13\cdot169$. This proves $b\ge170$.

## 7. The upper bound from empty matchings

Use the four-by-four sign matrices for points $x,h$ at distance three as in thin/apartment_trace_counts.md. Their rows index the four outward directions at $x$, and columns those at $h$. A sign records whether selected endpoints of the two opposite lines pair under nearest-point projection. Define $K_{xh}=1$ if the four row classes modulo negation are all distinct, and zero in all other cases including all other distances. This is exactly the empty activity case. The local parity enumeration below also proves symmetry.

At every $x$ select the five neighbors $a_i$ toward a fixed opposite of $x$. Let $N$ have these five entries one in row $x$, the others zero. Put
$$
 W=-I-N/2,\quad V_*=WG,\quad Z=WGW^T .
$$
The rows of $V_*$ are integral because $NP=0$ in characteristic two. Since $2Z=-2V_*^T-NV_*^T$,
$$
                        2Z\bmod 2=NV_*^T\bmod2.
$$
This is independent of the allowed choice of orientations. Reversing an even number of choices changes the real vector $-v_x-\frac12\sum v_{a_i}$ by an integral linear combination of point vectors, by the line sum. Its inner products with all the original and changed vectors are therefore changed by integers.

We claim $2Z\bmod2=K$. The parity of $(V_*)_{xu}$ vanishes at distances zero through two. At distance three it is one precisely if the inward path at $x$ goes through the unselected endpoint. At distance four it is one precisely if the trace differs from the selected one in two positions. These formulas follow by inserting $16,-8,4,-2,1$ into $WG$. To compute the entry for $(h,x)$ of $NV_*^T$, sum this parity over the five chosen neighbors of $h$.

* At distances zero and one the result is zero. At distance two the four outward contributions agree and the remaining one vanishes. At distance four orient both pencils toward one another. All five chosen neighbors of $h$ are at distance three from $x$ via chosen endpoints, giving zero.
* At distance three orient the inward lines toward one another, adjusting the other choices to preserve parity. The inward contribution vanishes. The other four give one each precisely for columns with two mismatches. In binary coordinates each row and column of the four-by-four matrix has even parity. This follows by applying uniform parity to each selected outward neighbor at the opposite end, since the inward coordinate already agrees. The four column classes modulo complementation sum to zero in the four-element affine plane with origin the constant class. They are all distinct, two equal pairs, or all equal. Thus the number of weight-two columns is odd just in the first case. The same holds for rows, since the parity of the number of weight-two columns is half the total weight modulo two, equally computable by rows.

This proves the claim. The small checker also verifies all 512 parity matrices.

Let $r,k,t$ be as in the statement. In the binary span of the rows of $P,V_*$, multiplication of column vectors by $N$ has image of dimension $k$ and kills the $P$ part. Its kernel has dimension $t-k$ and is generated by the rows of $P$ together with combinations of rows of $V_*$ indexed by $\ker K$. This already gives $r+k\le t$.

Consider the real Gram matrix
$$
              \mathcal G=\begin{pmatrix}G&V_*^T\\V_*&Z\end{pmatrix},
              \qquad \operatorname{rank}\mathcal G=78.
$$
Make an integral change of basis on the second indices whose reduction modulo two is an adapted basis for the form $K$, with its radical last. A lift with odd determinant suffices. The first $k$ changed indices there have Gram block $B/2$ with $B$ integral and invertible modulo two. Their cross entries with all remaining indices are integral, and the entire remaining block is integral. Eliminate the $k$ indices by a Schur complement over the rationals with odd denominator. The correction is zero modulo two because the pivot inverse is $2B^{-1}$.

The remaining matrix has binary top-left block $P$, and its first block of columns has binary rank $t-k$ by the kernel description. A symmetric matrix whose leading block has rank $r$ and whose corresponding full columns have rank $q$ has rank at least $r+2(q-r)$. Indeed split off a nonsingular part of the leading form and the remaining leading zero block has cross rank $q-r$, contributing at least twice that many pivots. Rank after reduction modulo two is a lower bound for rational rank over the odd-denominator ring. Consequently
$$
                    78\ge k+r+2(t-k-r)=2t-r-k .
$$
For $k=0$ this bounds $t$ by $(78+r)/2$. It does not give a bound of 26 on $r$.

## Reproduction and scope

Run the following commands with the files from this package and the pinned branch available. The first two use only the Python standard library. The third needs NumPy and SciPy and the branch generator file. The five-fork check uses the branch modules on the Python import path. The last two commands replay the branch checks.

~~~sh
python3 three_lines.py
python3 rank_tests.py
python3 rank_tests.py data/generators.npy
PYTHONPATH=thin python3 fork_bound.py
python3 thin/trace_upper_bound.py
python3 thin/grid_path_closure.py
~~~

The algebra and dimension arguments above are proofs on paper. The checker verifies the local parity cases, sign arithmetic, line bound and the stated numerical ranks in the transitive model. It does not search all incidence structures. The model calculation is also a consistency check that the 78-dimensional inequality can be sharp.

An unresolved case has $r=26$, some $d_x=15$ and at least 170 marked lines. Rank $r\ge28$ is also possible under the inequalities. No example of a second octagon is provided. A proof of $d_x\le14$ throughout every octagon would suffice, as would an independent proof of the branch's upper bound on apartment entries.

