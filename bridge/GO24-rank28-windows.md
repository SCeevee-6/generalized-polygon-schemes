# A rank-28 obstruction from the branch constants

This note uses *Overlapping geodesics* (GO24-windows.md, abbreviated W) and the earlier notes signed/GO24-opposition-rank.md (R) and signed/GO24-signed-transport.md (S). Use the binary opposition rank $r$, the line neighborhood ranks $s_U$ and the ball ranks $d_c$ as in those notes. A direction at $x$ is witnessed if one of the products of two trace signs off that direction is constant on all 64 opposite descendants of a distance-two parent reached through it. The word guaranteed in W allows different signs on the four outward lines.

**Theorem.** If $r=28$, at least one direction is witnessed. Equivalently, at some root at least one of the 80 distance-two parents has at most four distinct trace words among its 64 opposite descendants. In the terminology of R, there must be a marked line. The conclusion allows arbitrary line ranks and arbitrary empty matrices.

The equivalence follows because fixing the inward neighbor fixes one of the five trace signs. The remaining four have fixed product and form four classes modulo simultaneous negation. Each occurring class contributes both words by the outer edge in the inward color. A set of at most two classes is precisely a nonempty set on which some nontrivial character is constant.

This excludes the entire unmarked case at rank 28. It does not exclude an octagon at this rank with witnesses or one of higher rank.

### Reduction to good lines

Suppose for contradiction that there is no witness. A link would give a witness by R, section 3. Thus all ranks $s_U$ are at least nine and at most ten, using $s_U+6\le d_c\le16$ for $c\in U$.

A rank-nine line excludes rank ten at each of its three points by S, section 6, applied with an unwitnessed other point. The connectedness of the incidence graph therefore makes the ranks uniform. If all were ten then each evaluation rank would be three by S, section 4, and every flag fully paired, since all three flags have a repeat. For a fixed line $D$, in each sector all four groups are then completely cross paired. Indeed neither half can contain an internal repeat since it would make a trace product constant on a whole parent. This gives eight complete groups in any two sectors, violating the upper bound four of S, section 3.

Thus all lines have rank nine with no link, so they are good in W. This reduction uses neither the rank-ten count at high points nor the previous bounds on the number of high points.

## 1. When branch constants have even weight

Use the alternating pairing $[p_x,p_y]=P_{xy}$. Write $T_c$ for the row span of the closed two-ball, $R_c$ for its radical and $W_c$ for the closed one-ball span. On rows at distance two the form has matrix $I+J$ in the five branch indices, with $J$ the all-ones matrix. It vanishes against $W_c$. Thus in any octagon with $2d_c-4=r$ one has $T_c^\perp=R_c\subset T_c$.

Suppose $v$ annihilates $W_c$ and its evaluations on the distance-two points are constant on each of the five branches, with values $t\in\mathbb F_2^5$. If $t$ has even weight, take the sum $w_t$ of one distance-two row in each of the indicated branches. Its evaluations agree with $v$ throughout $T_c$ since $(I+J)t=t$. Consequently $v-w_t\in T_c^\perp$. At $2d_c-4=r$ it follows that $v\in T_c$ and any two such vectors with even branch words pair by
$$
                           [v,v']=t\cdot t'.                         \tag{1}
$$
This is a local identity, valid without any line-rank hypothesis.

Fix a path $x,a,c$ and a pair of directions at $x$ off $xa$. Let $v$ be the sum of the two neighbor rows, one on each chosen line. It belongs to $R_a$ since both rows are at distance two from $a$ in the same branch. It annihilates $W_c$. On the distance-two branch at $c$ through $A=ac$ the sum vanishes, by the paths through $a$ or the third point on $A$. Each other branch is precisely the 16 descendants of that outward line for the parent $c$ as seen from $x$. On it $(-1)^{[v,p_y]}$ is the chosen trace product up to a fixed sign. A guarantee gives a five-bit branch word with zero in position $A$.

If the correlation mean is zero, the four other bits have weight two. For a fixed $a,c$ all the vectors $v$ just constructed belong to $R_a$, even when $x$ varies. Hence they pair to zero. By (1), two balanced words on the four positions cannot intersect in one position. They must coincide up to complementation.

In particular at $2d_c-4=r$ a full parent cannot have all four trace classes different. Here a class is the four trace signs off the inward direction at $x$ modulo simultaneous negation. Fixed parity gives four classes, with the three matchings their three nontrivial characters up to sign. Four different classes on the four lines would give three different balanced partitions, contradicting (1).

## 2. Excluding odd branch words at a guarantee

Continue under the assumption of no witnesses, with all lines good by the reduction. At $c$, set
$$
 Q=R_c/W_c,\qquad J_D=(R_c\cap S_D)/W_c,\qquad
 S_D=\sum_{z\in D}W_z .
$$
Here $\dim Q=d_c-9$ and $\dim J_D=3$ for every $D$ through $c$. In the projection at $(c,A)$ the group for each $D\ne A$ consists, after removing a common sign, of the eight different characters of the image of $J_D$. More precisely the eight frequencies fill that three-space, and evaluation on the branch through $A$ is injective on each such space, modulo constant functions.

We recall the justification to distinguish injectivity on a single group from injectivity on the entire quotient. Write $D=\{c,h,h'\}$. At leaves three steps from $c$ through $A$, the classes of the signs at $h,h'$ are related by an invertible affine map for the fixed label $A$, by the two relations on $D$. The two bits at $h$ span affinely by absence of witnesses. The product of the first signs at $h,h'$ is balanced conditional on the classes, by Fourier inversion of the sixteen zero cross means in R, sections 3 and 4. The two classes determine the first label at $c$, so the balancing persists at $A$. This gives three independent bits in the group. The two halves of four signs give one complete list of the four characters of the class and the translate by the product bit. Thus all eight frequencies are distinct. In particular $J_D\cap J_A=0$.

We have $d_c=16$. In fact $15\le d_c\le16$ by R. If $d_c=15$, then $Q/J_A$ has dimension three and the evaluation rank is three, with no repeats in any group. This contradicts S, section 4, which proves that every evaluation-rank-three flag has a repeat by the signed balance and the splitting argument. Hence $2d_c-4=r$ throughout.

Suppose a guarantee along $x,a,c$ has odd branch word $t$. Pair with its vector $v$ on $R_c$. This gives a functional on $Q$ vanishing on **every** $J_D$. Indeed the latter is generated modulo $W_c$ by sums of two distance-two rows within branch $D$. The functional is nonzero, since one distance-two row per branch sums to a member of $R_c$ pairing to $\sum t_i=1$. Thus all five $J_D$ lie in a common six-space in $Q$ of dimension seven. Modulo $J_A$ the four other images are all the **same** three-space. Evaluation preserves that space by the preceding individual injectivity.

### A common three-space forces splitting

Use the three real orthonormal lists $\mathcal B_c,\mathcal B_a,\mathcal B_{a'}$ at $A=\{c,a,a'\}$ from R, section 1. Their elements are normalized differences on the 32 outward lines two levels below the attachment, off $A$. Write $X,Y,Z$ for their spans, and $\Pi_X$ for projection. Every cross inner product has magnitude $1/8$, so every vector of another list has projected squared length $1/2$.

For $y\in\mathcal B_a$ and $z\in\mathcal B_{a'}$, compute $64\langle\Pi_X y,\Pi_X z\rangle$ by the four groups. The normalized signs in each group are all characters of the common three-space, times coordinate signs and a group sign. At different values of the three bits all four inner products vanish. At equal values the answer is a sum of four signed eights. In particular
$$
                64\langle\Pi_X y,\Pi_X z\rangle\in16\mathbb Z .
$$
This uses no assertion that the parity of the group signs is a function of these three bits. As $64\langle y,z\rangle=\pm8$, every residual cross inner product $\langle(I-\Pi_X)y,z\rangle$ has magnitude at least $1/8$. Its squares sum over $z$ to at most $\|(I-\Pi_X)y\|^2=1/2$. Equality is forced, so $(I-\Pi_X)Y\subset Z$, and conversely $(I-\Pi_X)Z\subset Y$.

For completeness the residual image of $Y$ has dimension at least 16 by its squared projection norm summed over the 32 basis vectors. It lies in $Y\cap Z$ once both inclusions hold, since applying $I-\Pi_X$ twice is the same as applying it once. The dimension of $Y\cap Z$ is at most 16 from the sum of the squared cross inner products. The residual image is therefore a common 16-space, and exhausts that sum. The remaining 16-spaces in $Y,Z$ lie in $X$, are orthogonal, and together fill $X$. In particular
$$
        (\Pi_X+\Pi_Z)|_Y=I_Y ,
$$
with the same statement on cyclic permutation.

### Returning to the parent

At the reference $a$, this splitting means that the columns of the combined projection matrix from the other two lists to $\mathcal B_a$ are orthonormal. Take the two coordinates in the half belonging to $x$ that define $v$. Their sign product has zero mean on the combined lists. It has equal means on the two lists separately by S, section 1 (for this within-half case the parent sibling identity suffices). On the list at $c$ this is precisely the mean of the trace product at the parent $c$ as seen from $x$. Indeed the 32 entries represent the 32 sibling pairs among its 64 opposite descendants, and both representatives give the same product. Hence this mean is zero, contrary to odd $t$.

Thus a guarantee has even branch word. Weight zero or four off $A$ would be a witness, so it is balanced. Section 1 now proves the shared-partition assertion. If a parent were all full, all three characters would have mean zero, forcing the four classes to occur equally often by character orthogonality. This was excluded in section 1. Thus every ordered two-step path admits a nonfull continuation.

## 3. An empty and a full continuation cannot coexist

Fix $x,a,c$ with $A=ac$. Let $v$ again range over pair sums of neighbor rows at $x$ off $xa$. For $D$ through $c$ other than $A$, denote the two other points of $D$ by $b,b'$. Evaluating $v$ on the eight distance-two coordinate rows at $c$ from $D$ reads the trace product on the four outward lines at $b$ and the four at $b'$. A coordinate row is one choice of endpoint on such a line. Either choice has the same pair product.

Suppose $x,a,c,b$ has full activity. For every $v$ the eight bits just described are constant. The equality between the halves follows from the **signed** sibling identity, since each mean is $+1$ or $-1$. Thus $v$ annihilates all pair sums of the eight rows. It also annihilates $W_c$, and it vanishes on $S_A$ by the branch-through-$A$ calculation of section 1. Pairing against $v$ consequently gives a functional on $Q/J_A$ vanishing on the image of $J_D$. This last image has dimension three by section 2, inside dimension four. All these functionals together span at most one dimension.

For any other outward line $D'$ at $c$ and $h\in D'-\{c\}$, the mixed binary sign form $T_{xh}$ is obtained by restricting these very functionals to the column pair sums at $h$. Those sums belong to $R_c$ because both points are in the same distance-two branch. Hence its rank is at most one. This excludes an empty continuation (rank two). This step compares the full eight-coordinate group with the two-dimensional matching spaces inside the other groups.

## 4. Emptiness would propagate to every path

Take any two-step path $x,a,c$. Each side admits a nonfull extension, by section 2 applied in either orientation. The transport lemma of W shows that all nonfull extensions on the two sides have the same rank, by comparing each extension on one side with one fixed extension on the other. If any extension is empty, all nonfull ones are empty, and section 3 now rules out every full extension on both sides. Thus **all** extensions on both sides are empty.

Here are details that this local conclusion propagates globally. For a fixed ordered edge $a,c$, let $x$ run over neighbors of $a$ off $ac$ and $h$ over neighbors of $c$ off $ac$. In the array of types of $x,a,c,h$, an empty entry forces its whole row and column empty by the preceding two-step-path conclusion. It follows that the whole array is empty. Mark the edge $ac$ in this event, disregarding orientation. An empty path forces each of its three edges marked, by extending its two-step subpaths at either end. Thus if $ac$ is marked, so is every edge at either end off that line. The remaining edge at either end on the line can be reached by applying the same rule via a different line there. Connectivity propagates the marking to every edge. All three-step paths would then have empty activity.

This contradicts the strictly positive activity bound at every root in thin/apartment_trace_counts.md. The pinned integer verifier gives $12760554045/100000000>0$ as its lower bound on the weighted count, before integer rounding. Its replay is recorded in apartment.log. Therefore no path has empty activity.

We now have all lines good, no empty matrix, and no all-full parent. These were proved from $r=28$ and the assumption of no witnesses. W, equation (1), gives $8775\le0$ with $b=N_0=0$. This contradiction proves the theorem.

## 5. Separate count without the rank-28 hypotheses

The following auxiliary bound explains the size of the gap in the counting step. It is independent of the propagation proof in sections 3 and 4. If all lines are good and there are no all-full parents, at any global rank, then at least **14,784 ordered distance-three pairs** have empty matrices.


We give the argument for any octagon in which every line is good and there is no all-full parent. Allow empty activity. In section 4 of W, use a nonfull continuation wherever a single continuation was used. A single matrix retains its matching as label and an empty matrix gets a separate symbol $0$, fixed by all transports. The transport lemma compares the types when both are nonfull. The same choice of backward continuation therefore proves well-definedness, including for the empty symbol. Any row or column of the four-by-four array has a nonfull entry, since otherwise one parent is all full. Equation (8) of W holds for such entries, including the empty type. Thus each line $A$ still has the common set $H_A$, with every nonzero symbol a guaranteed matching and the zero symbol indicating empty activity. The two labels $m^x_{U,A},m^x_{A,U}$ are either both zero or both nonzero, by applying transport to a pair of nonfull extensions of the wedge in opposite directions.

No line has just one nonzero symbol and no zero symbol. Otherwise the corresponding matching is active with probability one and its transports to each other direction are nonzero guarantees there. The singleton contradiction in W, section 4, uses (5) only, and remains valid with empty slots elsewhere.

Call a line pure if $H_A=\{0\}$. Let $s$ count these lines. Each other line has at least two symbols, so at most ten nonfull entries per array by the multiplicity bound in W, and
$$
                  \sum_x F_x\ge15n/8-9s/8,\qquad n=1755.             \tag{2}
$$

At $x$ let $q_x$ count incident lines with $0\in H_A$ and $p_x^*$ count incident pure lines. Form a graph on the five directions joining $U,A$ if $m^x_{A,U}=0$. This is symmetric as just proved. Its nonisolated vertices number $q_x$, and pure lines have degree four. Let $d_{x,A}$ denote the degree at $A$ and $D_x=\sum_{A\ni x}d_{x,A}$.

For middle line $A$ and ordered attachments $x,a$, each of the $d_{x,A}$ zero rows has at least one nonfull entry. Here a zero row means a row whose label in (8) of W is the symbol $0$. All its nonfull entries are empty. The row label is zero precisely when $m^x_{A,U}=0$, by symmetry of the graph. Each such entry accounts for four ordered paths and there are two choices of $a$. Hence
$$
               \sum_x E_x=N_0/128\ \ge\ \frac1{16}\sum_x D_x .       \tag{3}
$$

If $q_x\le1$ then four directions have two nonzero guarantees, so W (7) applies. Otherwise use W (6). Combining with (2) gives
$$
 \frac5{24}n\le\sum_x\left(\frac38 p_x^*+\frac13 1_{\{q_x\ge2\}}\right)
                       +\frac12\sum_x E_x .
$$
The expression in parentheses is at most $D_x/6$. With no pure line this follows from $D_x\ge q_x$. With a pure line all five vertices are nonisolated and $D_x\ge 5+3p_x^*$. Inserting (3) gives
$$
                 \frac5{24}n\le\frac{19}{6}\frac{N_0}{128}.
$$
The count $N_0$ is a multiple of eight, by choosing the unordered middle attachments and the two outer lines, then allowing four choices of endpoints and both orientations. Rounding up gives $N_0\ge14784$.

## Scope

The conclusion counts occurrences. It does not give a comparable lower bound on the binary rank of the empty-activity matrix. In particular the earlier inequality $r+\mathrm{rank}_2 K\le78$ cannot be combined with the occurrence bound by replacing rank with weight. Mixed line ranks, witnesses and the possible large support of $K$ remain unresolved.
