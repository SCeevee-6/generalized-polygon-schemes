# Exclusion of binary opposition rank 28 in GO(2,4)

**Theorem.** A generalized octagon of order $(2,4)$ cannot have binary opposition rank 28. Thus any octagon of this order other than Ree–Tits has binary opposition rank at least 30.

This argument is relative to the pinned results listed in GO24-pencils.md (Pencils) and [the rank-26 recognition theorem](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-rank26.md). For rank ten use GO24-rank-ten.md. Only §§1–3 and 5 of Pencils are needed here or in the rank-ten argument. No spectral estimate on the number of marks is needed. The two new finite checks are `python3 check_block.py` and `python3 check_two.py`. Both use the standard library.

Assume $r=28$ for a contradiction. We have $d_x\le16$ everywhere and now $s_U\le9$ everywhere by the exclusion of rank ten. Let $\mathcal L$ consist of all lines of rank at most eight and all lines of rank nine with at least one repeated frequency at a flag. A rank-nine member has repeats at all three flags by S §7. A rank-nine nonmember has evaluation rank four and ball rank sixteen at every point. The family is nonempty by [the branch-constants theorem](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/bridge/GO24-rank28-windows.md), since one witness gives a repeat at the flag of the middle line, by M §1.

## 1. The possible groups at a boundary point

Suppose a point $x$ is on both a member and a nonmember. No line at $x$ has rank below nine. Such a line would give a link involving $x$ and force the other four lines into $\mathcal L$, while belonging to $\mathcal L$ itself. Every link involving $x$ must be on the sole nonmember if there is just one, and there is none if there are two or more nonmembers.

Fix a member $U=\{x,y,z\}$ at $x$. In the notation of Pencils we have $\dim Q=7$ and every $J_D$ at $x$ has dimension three. For any $D\ne U$ at $x$ without a link involving $x$, the eight offsets fill $J_D$. We call their uncollapsed image a cube. A collapse can only give a plane with every frequency doubled because the multiplicity is at most two. At least three groups are of these kinds. Thus $e(x,U)$ cannot be three. Indeed that would give full pairing and a doubled plane, contrary to §§1–2 of GO24-rank-ten.md at $d_x=16$. Hence $e(x,U)=4$ and $K_U=J_U$.

Any nonmember $R$ through $x$ satisfies $J_R\cap J_U=0$. In fact the $U$ offsets fill $J_U$ since $x$ has no link on $U$, and they have no repeat at $(x,R)$. Thus $J_R$ injects at $(x,U)$. This applies also if $R$ carries a link involving $x$.

For the four groups $G$ at $(x,U)$ let
$$
 A_G(w)=\sum_{i\in G}(-1)^{f_i\cdot w},
$$
where $f_i$ are the frequencies in a binary four-space. Denote by $H_G$ the annihilator of all frequency differences in the group. The variables $\lambda$ range on the $Y,Z$ lists of the two other points. Call a coordinate of either list repeated if it belongs to a repeated pair in its own group at its own flag. There is at least one in each list. For every difference $w$ from the value of a repeated coordinate to any occurring value, the signed sum of the four $A_G(w)$ is $0,\pm8$ or $\pm32$, by the projection identity in Pencils §2. It has magnitude eight precisely for a coordinate on the opposite list.

For a cube or doubled plane, $|A_G(w)|=8\,1_{H_G}(w)$. If there is an exceptional nonmember $R$ with a link at $x$, the other three groups already obey this rule. Consequently $A_R(w)$ must be divisible by eight at all the tested differences. It has absolute value at most eight and attains eight precisely on $H_R$. Hence the same rule holds at the tested differences.

The exceptional group cannot have links from $x$ to both its off-points. Its four distinct frequencies would then be affinely independent, doubled, since it injects and spans dimension three. After translation these frequencies are $0,p,q,r'$ with $p,q,r'$ independent. For any argument pairing to one with $p+q+r'$ the absolute sum is four. All differences from one fixed repeated coordinate would have to annihilate $p+q+r'$, contrary to affine spanning of the values.

With just one link the exceptional group consists of a doubled line in one half and a plane in the other. The line direction lies in the plane direction, because the two within-half spaces together span two dimensions before the independent cross translation. The frequency pair sums cover the whole three-dimensional direction space, by taking within-plane sums and then sums from the line to the plane. We call this group an effective cube for the following two tests only. Its $H_R$ is a line as for a genuine cube.

1. At differences based at a repeated coordinate, a group contributes in absolute value $8\,1_{H_G}(w)$.
2. If $f$ denotes the multiplicity of $\lambda$ on $Y$ less that on $Z$, then
$$
                   \sum_{v\in H_G} f(u+v)=0\qquad\text{for all }u.
$$
Indeed S §1 gives vanishing of the Fourier transform of $f$ at every frequency pair sum. In all three group types these sums exhaust $H_G^\perp$, giving the formula by Fourier inversion on the quotient.

There cannot be three or more cubes counting the effective one. Pencils §2 uses only these two tests on its three cubes, and on the fourth group only the first test and $|H_G|\le4$. In particular all the differences considered in that proof are based at a repeated coordinate. It therefore applies here.

## 2. Two cubes and two doubled planes

Assume exactly two cubes counting the effective one. At least one cube is genuine. Identify the arguments with four-bit integers under exclusive-or. Define the binary function
$$
                    g(w)=\sum_G 1_{H_G}(w)\pmod 2 .
$$
Translate a repeated $Y$ value to zero. The first test shows $g=0$ on the $Y$ support and $g=1$ on the $Z$ support, so they are disjoint. Write $M$ for their union. At a repeated value $u$ on either list we have
$$
                g(u+v)=g(u)+g(v)\qquad(v\in M).
$$
Each support has at least four elements by the bound of eight coordinates per value. Every occupied coset in test 2 must contain both signs of $f$.

The following is the exhaustive small calculation in `check_two.py`. Call the generator of the genuine cube annihilator 9, and that of the other cube 9 or 12, according as it agrees or differs. These are the two basis-change cases for an ordered pair of nonzero vectors over the binary field. Of the $15\cdot14/6=35$ planes, choose an unordered pair with replacement, giving $35\cdot36/2=630$ choices in each case. For each possible repeated $Z$ value $z$ start with all $u$ for which $g(u+z)\ne g(u)$. Repeatedly delete a position if some one of its four cosets has no surviving position of opposite sign. This deletion cannot remove a member of a feasible support by test 2. Enumerate **all subsets** of the remaining set containing $0,z$, spanning the space, with each sign occurring on at least four positions and both signs on each occupied coset. There are zero surviving systems with equal normals and 24 distinct systems with different normals, counting each support once per plane pair. The verifier maps the following representative under every invertible map fixing 9 and 12 and checks equality with the entire surviving set.
$$
\begin{aligned}
 H_1&=\{0,9\}, & H_2&=\{0,12\},\\
 H_3&=\{0,3,8,11\}, & H_4&=\{0,6,11,13\},\\
 M_Y&=\{0,5,1,4,10,15\}, & M_Z&=\{9,12,3,6,8,13\}.
\end{aligned}
$$
The only possible repeated values by the displayed additivity test are $0,5$ on $Y$ and $9,12$ on $Z$. Translation by 9 and by 12 each negates $f$. Thus its magnitudes are constant on the three occupied cosets of $\{0,5,9,12\}$, represented by $0,1,10$. Denote them by $a,b,c$. The total on $Y$ gives $a+b+c=16$. Test 2 on $H_3$ at zero gives $a=b+c$ because 11 is missing and 3 and 8 are on $Z$ in the last two cosets. Thus $a=8$, $b+c=8$. At this stage all seven choices $b=1,\ldots,7$ survive. It is important not to assume uniformity at the other values.

## 3. Distinguishing the four groups by the alternating form

For the chosen line $U$ work in $V=S_U^\perp/S_U$ as in GO24-rank-ten.md §1. Here $\dim V=10$. Let $L$ be the span in $V$ of the $X$ differences. It has restricted rank two. Its radical contains the images of the within-group differences. These span at least four dimensions because their evaluations modulo constants on $Y,Z$ contain the two different frequency hyperplanes, which span four dimensions. Indeed all the within-group sums belong to $R_x$ and $S_U\cap R_x$ evaluates constantly on the **combined** lists, by R §2. Thus any dependence modulo $S_U$ among these sums gives a dependence of their frequencies. This reasoning does not require a difference between two different lists to lie in $S_U^\perp$.

Now $\dim L\ge6$ and $L^\perp$ contains its radical of dimension at least four. Because $\dim V=10$, equality holds, and $L^\perp=\operatorname{rad}L$ is generated by those within-group differences. If two $Y$ coordinates have the same value of $\lambda$, their difference therefore belongs to $(L^\perp)^\perp=L$.

Orient the projections of the $Y$ coordinates so the first group sign is positive. At the value zero there are eight coordinates, hence all four possible patterns twice each. Differences of coordinates at zero pair against the $X$ groups by the differences of these sign exponents, modulo a constant across groups. In detail the double difference of exponents against two $X$ coordinates cancels the fixed coordinate signs, and all frequency terms vanish at equal arguments. The four patterns differ by the full space of even four-bit words modulo $1111$. These give all linear functionals on $L/\operatorname{rad}L$, since the group words there are the even words modulo $1111$ and the dot product is nondegenerate on that quotient. Hence the differences at zero span $L/\operatorname{rad}L$ after projection.

For **any** fixed value, two $Y$ coordinates in the same $Y$ group must have identical patterns up to overall sign. Otherwise their difference would be nonzero in $L/\operatorname{rad}L$, detected by pairing against an $X$ difference. It would then pair nontrivially against some $Y$ difference at zero by the preceding spanning statement. But a difference within a $Y$ group pairs to zero against every $Y$ difference, by the group form. This proves the claim.

Two such coordinates in the same group at the same value form a genuine repeat at $y$. Their signs agree up to one fixed factor against $X$. The mean of their product thus has absolute value one, and S §1 gives the same mean against $Z$, forcing the same product throughout. Consequently at each of $0,5$ the eight positions split as two in each $Y$ group, by multiplicity at most two. At each other value at most one coordinate per group occurs, since a repeat there was excluded by the additivity test. Thus $b,c\le4$ and $b+c=8$ give $b=c=4$. Every $Y$ group has the multiset
$$
                       0,0,5,5,1,4,10,15 .
$$

## 4. The contradiction from siblings

In a $Y$ group the map to $\lambda$ is affine on the offsets in the original group space at $y$. Indeed its bits come from evaluating representatives of $R_x$ against the coordinate point rows. For differences in a $Y$ group this factors through the original group space modulo $W_y$ because $W_y\subset S_U\subset T_x$ and $R_x\perp T_x$. Each half is therefore an affine list of four. The six distinct values span dimension three, so the original group space, of dimension at most three, maps injectively. The two half supports are disjoint by exclusion of odd relations. Consequently one half has values $0,0,5,5$ and the other $1,4,10,15$. In fact each half has size four with distinct count two or four, and the total distinct count is six. The second half has direction plane $\langle5,11\rangle$, containing the first half direction.

Take one half of the genuine cube of $X$ with normal 9. Its four frequencies form a plane of direction $P$ with $\dim P=2$ and $P\subseteq 9^\perp$. Use its four coordinates as rows and either $Y$ half as columns of a distance-three sign matrix. Indeed the two attachment points off $U$ have their three-step path through $x,y$, and the coordinates index the four off-path directions at each end. For a row pair with nonzero difference $p\in P$ its sign product across columns has exponent
$$
                       \text{constant}+p\cdot\lambda .
$$
The constant is the same for both halves since both rows belong to the same $X$ group.

On the first half there exists a nonzero $p\in P$ annihilating 5, since one equation on a plane has nonzero kernel. The product is constant on all four columns. The two $Y$ attachments are siblings relative to the row attachment. The **signed** sibling identity gives the same constant product on every column of the other half. To see the normalization, the four columns choose one representative per outward line. Using its other endpoint reverses both individual signs so the product is unchanged. The signed correlation is the mean of those four products up to a fixed row orientation factor. Thus $p$ annihilates every difference of the six values. They span $\langle1,4,10\rangle$, which does not contain 9. Since $p$ also annihilates 9, it vanishes, a contradiction. This excludes two cubes, even with one effective cube.

## 5. No boundary

Return to the point $x$. At every member through it there is at most one cube counting an effective cube. Every nonmember supplies such a group. Therefore there is exactly one nonmember and four members. Fix any member $B$. At each of the other three members its group is fully paired, because the nonmember accounts for the sole cube. By S §7 it is then paired at the nonmember, a contradiction. This proves there is no point on both kinds of lines.

Since $\mathcal L$ is nonempty and the octagon is connected, **every line belongs to $\mathcal L$**.

## 6. Four unwitnessed directions at a high point

There is a high point $x$ by recognition under the apartment upper bound, since the model has rank 26. Choose four unwitnessed directions there by F. Write $\mathcal A$ for those four lines. They all have rank nine, since rank at most eight gives a link at $x$.

Take $U=\{x,a,b\}\in\mathcal A$. At $a$ the intersection $J_D\cap J_U$ is zero for every other line $D$ by S §6, since $U$ is unwitnessed at $x$. At least two lines off $U$ through $a$ have links involving $a$. Indeed if at most one did, at least three would have rank nine with their offsets filling their binary three-spaces. If $e(a,U)=4$ the intersections just proved give three genuine cubes, contradicting Pencils §2 since $U$ has repeats everywhere. If $e(a,U)=3$ and $d_a=15$ the map is also injective modulo $J_U$, so such a cube contradicts full pairing. If $e(a,U)=3$ and $d_a=16$ the full pairing of a cube gives a doubled plane, excluded by GO24-rank-ten.md §2. These are all cases since $15\le d_a\le16$ and $3\le e(a,U)\le d_a-12$. The same reasoning with reference $b$ uses unwitnessedness at $x$ and gives two links off $U$ at $b$. Both $a,b$ are clean by F.

For any other $V=\{x,c,d\}\in\mathcal A$, choose a linked neighbor $h$ of $c$ off $V$. The path $h,c,x,a$ has activity at $h$ since the link fixes a product on the sector through $c$ at label $V$. By transposition it has activity at $a$. Cleanliness there forces an internal repeat in the $a$ half of the $U$ group at $(x,V)$. Using the path $h,c,x,b$ gives an internal repeat in the other half as well.

At $x$ every $U\in\mathcal A$ has $K_U=J_U$. This follows from the dimension bound unless $d_x=16$ and $e(x,U)=3$. In that case full pairing would collapse the genuine three-space of any other line of $\mathcal A$ to a doubled plane, excluded by GO24-rank-ten.md §2.

## 7. The six intersections on four lines

For each unordered pair $U,V$ of the four lines the intersection $J_U\cap J_V$ has dimension exactly one. The $U$ offsets fill their three-space, and projecting them modulo $K_V=J_V$ gives a repeat and no multiplicity greater than two. Write $v_{UV}$ for the unique nonzero vector of the intersection. Both halves supply an internal representative by §6, and the same holds with $V$ as the supplying line.

Fix $U=\{x,a,b\}$. For each of the three other lines of $\mathcal A$ the active matching at $a$ via $x$ is unique there, by the multiplicity bound. Each matching occurs an even number of times over the **four** possible labels through $x$ off $U$, by the signed zero-sum at the clean point $a$. Therefore two of the three specified labels use the same matching. Otherwise three different matchings would all have to occur in the last position. That would give multiplicity four within this half. The same matching represents the same nonzero vector in $J_U$, since the sum over all four directions in a half lies in $W_x$.

Thus, labeling the six edges of a complete graph on the four lines by $v_{UV}$, each vertex has two equally labeled incident edges. Two such edges complete a triangle of that label, because the shared nonzero vector belongs to all three spaces and each pair intersects in dimension one. Pick one such triangle. The vertex outside it lies in a second such triangle. The triangles share an edge, so have the same label. All four spaces contain the same nonzero vector $v$, and therefore **all six labels are equal**.


## 8. From the common class to partitions

We give the last argument of S §8 in this setting. A representative in $R_x$ of $v$ is constant on the four branches because the class lies in all four $J_U$. It is constant on the fifth as well. Choose a within-half representative in one line $U$. Its product has mean zero over the four branches off $U$ by trace uniformity at the root of the half with the first neighbor fixed. Three constant signs on equal sized branches force the fourth constant, with two plus and two minus in total. The representative is zero on $B_U(x)$. Adding neighbor rows in the two negative directions cancels all branch bits. Hence there is a corrected representative vanishing through distance three. On the opposites it is constant on each component since every line sums to zero and the third point on an outer edge has distance three. Its sign $\chi$ is nonconstant because the original class was nonzero modulo $W_x$ and the indicator of the entire outer shell is $p_x$. Any two such corrections differ by at most $p_x$ since the kernel of the branch map on $W_x$ has dimension one.

For a half at $a$ on $U=\{x,a,b\}$ take its within-half pair representative. On opposites reached through $a$ it gives the balanced binary function testing the next line $F_U$ at $a$ against that pair, by the distance-three path from $a$. The correction gives a trace pair $e$ off $U$ at $x$. With $f_e$ the product of the corresponding trace signs we have
$$
                       \chi f_e=\pm\text{a balanced sign of }F_U
$$
on this half. The complementary pair works too because the inward sign is fixed. This assigns a matching to every half of each of the four directions.

Matchings assigned to different directions cannot share a trace pair. On conditioning on the two specified halves, the two next lines are independent uniform choices by F. A common product $\chi f_e$ would be a balanced function of both, which would require two independent balanced signs to agree identically up to a constant. Pick one matching in each of the four directions. These eight pairs use each of the four chosen directions three times and the fifth direction four times. The two unused pairs therefore form a matching omitting the fifth direction. An alternative matching in one chosen direction would avoid the six pairs in the other three directions and the two pairs already used in its own direction, since distinct perfect matchings on four labels share no edge. It cannot consist of the two unused pairs, which omit the wrong direction. Thus the two halves in each chosen direction have the same matching.

Take either pair $e$ of this matching. At $a,b$ use the two balanced signs supplied by $\chi f_e$ on the two halves. On any exterior line opposite $U$, the points in the sectors at $a,b$ are adjacent opposites of $x$. Across their edge $\chi$ stays fixed and $f_e$ reverses precisely when the first label at $x$ is in $e$. Thus taking the balanced sign at $x$ negative precisely on $e$ gives product one on every exterior line. These are partitions on each of the four lines. F allows **at most two** at a high point. This contradiction excludes $r=28$.

The global binary rank is even by alternation. R gives $r\ge26$ and the rank-26 theorem recognizes Ree–Tits at equality. This yields the stated lower bound 30 for a second octagon. The two uses of $2d-4=r$ in the new obstructions do not supply an exclusion of all larger ranks.

