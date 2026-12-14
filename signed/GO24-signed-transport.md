# Signed triple counts and the obstruction to complete pairings

## Statements

Let $\mathcal O$ be any generalized octagon of order $(2,4)$. Distances are in its point graph. For the binary opposition matrix $P$ let $r$ be its rank, $d_x$ the rank of the rows in the radius-two ball about $x$, and $s_U$ the rank of the rows within distance one of line $U$. All ranks in this note are over $\mathbb F_2$ unless explicitly described as real.

A point $h$ is high if one of its apartment counts exceeds 20. A direction $D$ at $h$ is unwitnessed if, for every distance-two parent reached through $D$, no product of two different trace signs off $D$ is constant on the 64 opposite descendants through that parent. These are the definitions in three_lines.md. We prove the following results.

1. **Signed balance.** For each line, fix one first direction off it at each of its three points. On the opposite lines realizing these directions, the product of the three first-neighbor signs has sum zero. In particular each prescribed triple occurs an even number of times. Every pair of coordinates in one group of the real projection matrix has the same mean product on both sides of the flag.
2. **Transport.** Complete pairings at two of the three sectors of a line must agree on the direction they assign to the third. The agreement forces a complete pairing there. At an unwitnessed direction there can be at most four complete cross pairings across the eight groups in the other two sectors.
3. **Recognition by a directly observable rank.** At each flag define $e(x,U)$ by the binary rank calculation in section 4. It satisfies
$$
                   3\le e(x,U)\le d_x-s_U-3 .
$$
Any second octagon must have $e(x,U)\ge4$ at **87 or more flags on at least 44 lines**. If all distance-three sign matrices have activity, the lower bounds are **468 flags on 234 lines**. The numerical ranks need no classification of the lines or computation of the global row space. In particular the result applies with no assumption on $r$.
4. **A restriction at global rank 28.** An unwitnessed direction of line rank nine at $h$ excludes every line of rank ten at either of its other points. Every high point has at most three lines of rank ten, hence at least one unwitnessed line of rank nine. A line of rank nine with a flag free of repeats has all three flags free of repeats and all three ball ranks equal to 16. In a second octagon at least **242 flags on at least 92 lines** must have $e\ge4$. These conclusions use only $d_x\le16$ throughout in place of the global rank hypothesis.

These are necessary conditions on a second octagon. They do not give a general upper bound of 26 on $r$.

We use the notation and earlier arguments of the accompanying notes GO24-opposition-rank.md (R), GO24-rank26.md (L), GO24-tight-flags.md (T), three_lines.md, and the [pinned branch](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac).

## 1. Three simultaneous signs

Fix a line $D=\{x,y,z\}$. Its far points fall into sectors $X,Y,Z$ according as their unique nearest point on $D$ is $x,y,z$. Each sector has 512 points at distance three from its attachment. Use labels $k,i,j$ for the first directions in the three sectors. Each sector is divided into four sets of 128 leaves, denoted $X_k,Y_i,Z_j$.

An opposite line has one leaf $p,q,t$ in $X,Y,Z$ respectively. Each leaf is on four opposite lines, and their two other labels run bijectively over the four possibilities at either other attachment. In particular the edges between any two prescribed sets $X_k,Y_i$ give a perfect matching. These facts follow by projection at opposite points, as in R, section 5.

Choose orientations on the four lines off $D$ at each point of $D$. Use $\tau_x(p)$ for the sign of the first neighbor on the path to $p\in X_k$. On $Y\cup Z$ use $s_{x,k}$ for the sign of the nearer neighbor on the line with label $k$. Define the corresponding signs at the other points in the same way. On an actual triple of labels $k,i,j$ the signs $s_{x,k}(q)$ and $s_{x,k}(t)$ both equal $\tau_x(p)$, and similarly at the other attachments. The other three $x$ signs reverse between $q$ and $t$. This is the outer-edge rule. Also, at siblings in $X_k$ the first sign $\tau_x$ agrees and all eight signs from $y,z$ reverse. Indeed the parent is at distance three from $y,z$ and the sibling edge is of inward color $D$ for both of those roots.

For fixed $k,i,j$ put
$$
   F_X(p)=\tau_x(p)s_{y,i}(p)s_{z,j}(p),\qquad
   F_Y(q)=\tau_y(q)s_{x,k}(q)s_{z,j}(q)
$$
and form $F_Z$ cyclically. Denote their sums over the respective 128-element sets by $m_X,m_Y,m_Z$. Let $T$ be the sum of $\tau_x\tau_y\tau_z$ on the opposite lines with the prescribed labels.

On the matching $X_k\leftrightarrow Y_i$, the two values of $F$ agree and equal the triple product when the third label is $j$. Otherwise they cancel. Hence
$$
                 m_X+m_Y=m_Y+m_Z=m_Z+m_X=2T.                    \tag{1}
$$

For the other equation use the real Gram matrix $G_{ab}=(-2)^{4-d(a,b)}$. The sum of pointwise products of any three rows is zero. Indeed let $v_a$ have this Gram matrix. Then
$$
 \left\|\sum_a v_a^{\otimes3}\right\|^2
 =1755\big(16^3+10(-8)^3+80\cdot4^3+640(-2)^3+1024\big)=0 .
$$
Take one row difference at each attachment, subtracting the positive endpoint row from the negative endpoint row on the prescribed direction and dividing by three. The resulting function at $x$ equals $s_{x,k}$ on $Y\cup Z$, equals $-2\tau_x$ on $X_k$, and vanishes on the rest of $X$. Outside the three sectors at least one factor is zero, since at a nonnearest attachment the inward path goes through $D$ and has length at most three. The cubic identity thus gives
$$
                            m_X+m_Y+m_Z=0.                       \tag{2}
$$
Equations (1) and (2) force $m_X=m_Y=m_Z=T=0$ over the integers.

In particular the product of one sign at $y$ with one at $z$ has equal means on the two halves of $X_k$ distinguished by $\tau_x$. For products at the same attachment the equal means follow from the sibling-parent identity $MTg=Tg$ of thin/trace_upper_bound.md, before any upper bound is imposed. Thus in the coordinate group at $D$ of the reference $x$ on flag $(x,k)$, **all** pair products have equal means on the two sides. This proves the first statement.

## 2. One constant product forces exactly half the matches

A second identity will be useful. On the same matching $X_k\leftrightarrow Y_i$,
$$
 \sum_{p\in X_k}s_{y,i}(p)s_{z,j}(p)
    =2\sum_{\text{actual }k,i,j}\tau_y\tau_z .                 \tag{3}
$$
Indeed the summand on the left is $\tau_y(q)s_{z,j}(q)$ on an actual triple and its negative otherwise. Its comparator $\tau_y(q)s_{z,j}(q)$ sums to zero over all $Y_i$ by sibling reversal.

Suppose this product on $X_k$ is a constant $c=\pm1$. Then (3) requires at least 64 actual triples. Each such triple has $\tau_y(q)s_{z,j}(q)=c$, which holds on exactly 64 leaves of $Y_i$, one per sibling pair. Thus the count is exactly 64 and the condition is sufficient. The identical conclusion holds on $Z_j$ by symmetry.

For any fixed pair of labels on the other two sectors, there can therefore be **at most two** labels at the first sector giving constant products, because the sets of actual triples are disjoint in the matching between those other sectors. If there are two, their signs are opposite. In fact these two sets exhaust the matching and the sign of the product of the two first-neighbor signs is balanced by sibling reversal at one sector.

We will also use that
$$
                \sum_{k}\sum_{p\in X_k}s_{y,i}(p)s_{z,j}(p)=0.     \tag{4}
$$
This follows by summing (3), or from R, section 3.

## 3. Complete pairings

Write $s_y(p)$ for the column of four signs. Call the group at $X_k$ completely cross paired if there is a signed permutation matrix $A$ satisfying
$$
                              s_y(p)=A s_z(p)\quad(p\in X_k).
$$
Use the same terminology at the other two sectors. For $Z_j$ write the pairing as $s_y(t)=B s_x(t)$. For a label $l$ let $D_l$ be the diagonal sign matrix fixing coordinate $l$ and reversing the other three coordinates in its pencil.

Suppose both of these complete pairings exist. Let $i$ be the row of $A$ selecting column $j$, and let $i'$ be the row of $B$ selecting column $k$. We claim $i=i'$.

On any actual line with labels $k,l,j$ the outer-edge rule gives
$$
 s_z(p)=D_j s_z(q),\qquad s_y(p)=D_l s_y(t),\qquad
 s_x(t)=D_k s_x(q).
$$
Substituting the two pairings yields
$$
                   s_z(q)=D_j A^{-1}D_l B D_k s_x(q).             \tag{5}
$$
For $l=i$, section 2 applied at $X_k$ says that the actual lines in (5) use one leaf from every sibling pair of $Y_i$. Both sign columns in (5) reverse on passing to the sibling, so the equation holds throughout $Y_i$. Likewise the pairing at $Z_j$ makes (5) hold throughout $Y_{i'}$ for $l=i'$.

If $i\ne i'$, the two signed permutation matrices on the right have the same underlying permutation, and the signs change in exactly two of the rows. In either unchanged row we have two constant products with **equal** signs for the same other two labels, contrary to section 2. Therefore $i=i'$, and (5) supplies a complete pairing on $Y_i$. No assumption on the ball ranks has been used.

### Counting complete groups at one line

Suppose three groups of $X$ are completely cross paired. For a fixed $i$ the three paired products in those groups have absolute mean one at their assigned $j$. All unassigned means for this $i$ are zero. Indeed the repeated columns in the real projection onto the other two lists use up squared norm one for their aligned normalized sum on each side. The remaining columns are orthogonal to their projections, by orthogonality of the original basis. This is the repeated-coordinate calculation of T, section 1, which needs no rank assumption.

The same projection calculation prohibits a sign coordinate from having two different partners. Equation (4) now forces at least one product of absolute mean one for that $i$ in the fourth group. To see this, a sum of three signed unit coordinate vectors has some odd entry, and every entry of the vector which cancels it has magnitude at most one. Doing this for all four $i$ gives a bijection at the fourth group. Thus three complete groups in one sector imply four.

If all four groups of $X$ are complete, none of $Z$ can be complete. Otherwise fix a complete $Z_j$. Agreement just proved says that as $k$ varies the $i$ assigned by $X_k$ to $j$ runs through the four different rows of $B$. For a fixed $i$ this gives exactly one nonzero term of magnitude 128 in (4), impossible. Hence among $X$ and $Z$ together at most four of the eight groups are completely cross paired. This holds for any pair of sectors.

For a direction $D$ unwitnessed at $y$, no two $y$ coordinates can agree up to sign throughout any $X_k$ or $Z_j$, since that would fix a sign product on a whole parent fiber. If all eight coordinates of one such group occur in pairs up to sign, each $y$ coordinate must therefore be paired with a coordinate from the other half. This gives a complete cross pairing. In particular **at least four groups have a singleton coordinate**, one whose column up to sign occurs exactly once within that group.

## 4. The rank seen on one branch

For a flag $(x,U)$ with $U=\{x,y,z\}$, let $B_U(x)$ consist of the 128 points at distance three via $U$. This is one of the sets $X_k$ when the base line $D$ is another line through $x$. Take one representative of each of its 64 sibling pairs. Write $W_x,T_x,S_U$ for the binary row spans on the closed neighborhood at $x$, its radius-two ball and the line neighborhood of $U$, respectively. Put
$$
 R_x=\operatorname{rad}(T_x),\qquad H_U^x=R_x\cap S_U,\qquad
 Q=R_x/W_x,\qquad J_U=H_U^x/W_x.
$$
Here the pairing on point rows is $[p_c,p_h]=P_{ch}$. By R, $\dim Q=d_x-9$ and $\dim J_U=s_U-6$.

Evaluate $R_x$ on the 64 representatives modulo the constant functions. The rank of this map is $e(x,U)$. Siblings have equal evaluations since their parent is annihilated by $R_x$. Since $H_U^x$ evaluates to constants, the map factors through $Q/J_U$ and
$$
                          e(x,U)\le d_x-s_U-3.
$$

Here is an explicit small matrix computing the rank. Use the four groups at $x$ from T, section 1. For each $D=\{x,a,b\}\ne U$ through $x$, use one coordinate point $c$ on each of the four lines off $D$ at each of $a,b$. In the group take the seven binary row sums $p_c+p_{c_0}$ with one fixed coordinate $c_0$. Add one more row, the sum of the four fixed rows and any one distance-two row through $y$ on $U$. Restrict these 29 rows to the representatives and add the first column to each column. The rank of this matrix is $e(x,U)$.

Indeed, modulo $W_x$ either choice of coordinate point on the same outward line gives the same row. On distance-two rows the form is $J_5+I_5$ in the five branch indices, with $J_5$ the all-ones matrix. In a radical sum the parities of the five branches must therefore all agree. Even sums on the branch $U$ vanish after evaluating modulo constants. This proves the generator assertion.

Choose a basis of the image and take representative functions, giving values $\lambda(h)\in\mathbb F_2^{e(x,U)}$. These values span the space affinely. The projection signs in each group $D$ have the form
$$
          \epsilon_D(h)c_i(-1)^{f_i\cdot\lambda(h)}
$$
as in T. The $f_i$ are the images of the pair sums just used, including $f_0=0$. The last generator gives the parity rule for $\prod_D\epsilon_D(h)$ at fixed $\lambda$ on the two sides. In particular the arguments bounding the number of occurrences of one value on each side by eight apply without change. The dimension-two contradiction in R, section 2 uses only this representation and applies to $e$ itself. Thus $e\ge3$.

A repeat means equality of two frequencies within one group, equivalently equality of the two coordinate columns up to sign on the combined sides. Call a flag defective if some group has a singleton frequency. Equivalently at least one group is not entirely paired, since no multiplicity exceeds two.

### When $e=3$

**Every flag of evaluation rank three has a repeat.** Otherwise each group has all eight frequencies. The splitting proof in T, section 1 gives disjoint supports of $\lambda$ on the two sides. But the products with the first coordinate of one group give, up to signs, all eight characters of $\lambda$. Their means on the two sides agree by section 1 above. Fourier inversion gives identical distributions, a contradiction.

Moreover, if either other flag of the line has a repeat, all four groups of this rank-three flag are entirely paired. For clarity, take a member $b_y$ of the repeated pair and let $b_z$ vary over the other list. Its projected cross inner products at $x$ equal the original $\pm1/8$, by the sum and difference property of a repeated pair. Write
$$
 A_D(w)=\sum_{i=1}^8(-1)^{f_i\cdot w},\qquad
 L(b_y,b_z)=64\langle\Pi_x b_y,\Pi_x b_z\rangle
  =\sum_D\epsilon_D(b_y)\epsilon_D(b_z)A_D(\lambda_y+\lambda_z),
$$
where $\Pi_x$ projects onto the span of the orthonormal list at $x$. At $w=0$ a signed sum of four eights cannot have magnitude eight. At every other $w$ each of four orthogonal sign patterns up to negation can occur at most twice on the $z$ side, as in T. Thus with $m_D(f)$ the frequency multiplicities,
$$
 2048=\sum_{b_z}L^2\le 8\sum_D\sum_{w\ne0} A_D(w)^2
  =8\sum_D\left(8\sum_f m_D(f)^2-64\right)\le2048.
$$
Equality requires $m_D(f)\in\{0,2\}$ throughout. In particular, **a defective flag with $e=3$ requires both other flags on its line to have $e\ge4$**.

## 5. Counting flags

Suppose the octagon is nonclassical. Choose $n=26$ distinct high points by thin/trace_gap.md. If $K=0$ in R, section 7, we can instead choose $n=351$, since then every clean point is ordinary by three_lines.md. This includes the case $r=78$ by $r+\operatorname{rank}_2K\le78$.

For each selected $h$ choose four unwitnessed directions $D$ at $h$ by three_lines.md. At each $D$ choose four of the defective flags $(x,U)$ given by section 3, where $x\in D-\{h\}$ and $U\ne D$. Call the resulting set of sixteen flags $P_h$. For each defective flag $v$ put $d(v)=|\{h:v\in P_h\}|$. We have $d(v)\le8$ since the selecting root must be one of eight neighbors of the attachment off the flag line. Write $b$ for the total number of defective flags.

Fix $h$. Each different selecting root $h'$ with $P_h\cap P_{h'}\ne\varnothing$ shares at most four flags with $h$, because their attachments must be common neighbors of $h,h'$ and there is at most one such point $x$. The set $P_{h'}$ has at least twelve flags attached off the line $h'x$. Their attachments are at distance two from $h$ if $h,h',x$ are collinear and at distance three otherwise. For distinct such $h'$ these sets of attachments are disjoint. In fact the geodesic from $h$ to each attachment has penultimate point $h'$, and is unique by incidence girth sixteen. They are also disjoint from the attachments of $P_h$. Therefore
$$
 \sum_{v\in P_h}(d(v)-1)\le4\left\lfloor\frac{b-16}{12}\right\rfloor.
$$
Sum over the roots and balance the nonnegative integers $d(v)$ of sum $16n$. Writing $16n=tb+z$ with $0\le z<b$ gives
$$
   bt(t-1)+2tz\le \sum_v d(v)(d(v)-1)
       \le 4n\left\lfloor\frac{b-16}{12}\right\rfloor,\qquad b\ge 2n .
$$
These inequalities give $b\ge130$ for $n=26$ and $b\ge702$ for $n=351$.

A line with a single flag of $e\ge4$ can carry at most one defective flag. A line with none carries none. A line with two or three carries at most three. Hence at least $\lceil2b/3\rceil$ flags have $e\ge4$, on at least $\lceil b/3\rceil$ lines. This proves the two stated bounds. All of these flags satisfy $d_x\ge s_U+7$.

## 6. Four variables and rank 28

### A restriction on the other two flags

Suppose $e(x,U)=4$ and no group at $x$ has a repeat. If **one** group is an affine three-space of frequencies then neither of the other two flags of $U$ has a repeat. This implication uses no bound on $r$.

Suppose to the contrary that $y$ has a repeat, and choose $b_y$ as before. With eight different frequencies per group, Parseval in four variables gives
$$
       \sum_{w\ne0} A_D(w)^2=16\cdot8-64=64.
$$
Consequently the same total bound of 2048 is sharp. Equality has two consequences.

* At any $w\ne0$, every pattern among the four with nonzero $L$ must occur twice among the $z$ vectors, and all patterns actually occurring give $|L|=8$. In particular all projections of the $z$ list onto the $x$ space are paired up to sign. For the affine group, at its nonzero annihilator $w$ we have $|A_D(w)|=8$. Thus the sum of the four pattern squares is at least 256, and each is at most 64. All four patterns occur twice there. Some value on side $z$ has multiplicity eight.
* The supports of the two sides are disjoint. Indeed, after aligning each pair $b_z,b'_z$ of equal projections, their sum belongs to the $x$ space because its projected squared norm is two. Thus $\Pi_x b_z=(b_z+b'_z)/2$. For **any** $b'_y$ this implies $L(b'_y,b_z)\in\{0,8,-8\}$. Equal $\lambda$ on opposite sides instead gives magnitude 16 by the group parity rule.

Let $f$ be the difference of the two multiplicity functions, $y$ minus $z$, on the sixteen values. By section 1 its Fourier transform vanishes at every pair sum of frequencies within each group, including zero.

If there is a nonaffine group, it consists of two disjoint affine planes in the four-space. Their distinct direction planes intersect in a line, since complementary planes would intersect after any translation. Their pair sums consist of the six elements in the union of the two direction planes and the eight elements in the other coset of their span. Thus $f$ is a linear combination of at most two different nontrivial characters. For two such characters $\chi_a,\chi_b$, the magnitude of this combination is constant on each of the two eight-element levels of $\chi_{a+b}$, with the two signs occurring four times each on any nonzero level of the magnitude. This holds also for a single character by taking a zero coefficient. But $f$ takes value $-8$ somewhere, and the total negative mass is 32. Thus the entire other level has to vanish. Disjointness confines both supports to an affine three-space, violating affine spanning.

If all groups are affine, each $A_D$ is supported off zero only on its nonzero annihilator $n_D$. The four $n_D$ must be distinct, since otherwise the four pattern squares would sum to more than 256 at some value. The $z$ support consists of just the four values $\lambda_y+n_D$, with multiplicity eight each. The Fourier vanishing on each frequency three-space implies $f(v+n_D)=-f(v)$ everywhere. Their span has dimension at least three. On each coset where $f$ is nonzero, exactly half the positions are negative. There are just four negative positions, so a single coset of dimension three contains the two supports, again impossible. This proves the restriction.

### Returning to the geometry

Assume $r=28$, so $d_x\le16$ and $s_U\le10$ everywhere. Suppose $U$ is unwitnessed at $h\in U$ and $s_U=9$. Use either $x\in U-\{h\}$ as reference. For each $D\ne U$ at $x$, the argument of L, section 4, equation (7) gives
$$
                      J_D\cap J_U=0 .
$$
Only the two relations on $U$ and the unwitnessed hypothesis at $h$ are needed. Indeed, both projections of the relations to points other than $h$ are isomorphisms, since a kernel would give a link involving $h$. On the sector at $x$, the two sign classes at the other points determine the first label. Their first-sign product is balanced conditional on the two classes by Fourier inversion of the sixteen zero cross means. This persists at label $D$. The two bits of the class at $h$ and the product bit are independent modulo constants on $B_D(x)$, since $h$ is unwitnessed. They account for all three dimensions of $J_U$, while $J_D$ is constant there.

If $s_D=10$, all three flags of $D$ have $e=3$ and the evaluation maps on their respective quotients are injective, by $3\le e\le d_x-s_D-3\le3$. By section 4 all groups there must be entirely paired. But the $U$ group at $(x,D)$ has no cross-half repeat because $J_U$ injects and cross-half equality modulo $W_x$ would be an odd relation on $U$, excluded in R, section 3. Neither can the half at $h$ have an internal repeat. This contradicts entire pairing. Hence **all other lines at $x$ have rank at most nine**.

Suppose further that $x$ has no link on any of the four other lines. For such a $D$ one has $s_D=9$, since rank at most eight would give a link at $x$ by R, section 3. In $J_D$ the eight representative frequencies are distinct by absence of a link and of odd relations. They fill $J_D$, which injects into $Q/J_U$. For the next assertion we must distinguish this quotient from its evaluated image.

* If $e(x,U)=4$, the evaluation map is injective, all four groups are full affine three-spaces, and the four-variable argument proves there is no repeat at either other flag. Thus all three flags have $e=4$ and all three ball ranks are 16.
* If $e(x,U)=3$ and $d_x=15$, the evaluation map is also injective. Absence of a repeat contradicts section 4.
* If $e(x,U)=3$ and $d_x=16$, the kernel is a line. At least one of the four images of $J_D$ in $Q/J_U$ must contain this line, by section 4. Each group whose image contains the line has every frequency doubled. All others have no repeats. If one other point of $U$ has a repeat, the kernel lies in **all four** images by section 4.

In particular $d_x=16$ under the additional absence of links off $U$. The distinction in the last case matters. The intersection statement concerns subspaces before evaluation and by itself does not give injectivity on the branch.

## 7. Propagation when all balls have rank at most sixteen

In sections 7 through 9 assume $d_x\le16$ for every point. This holds at $r=28$. In particular $s_D\le10$. Call a flag fully paired if every group has all frequencies doubled.

**Three out of four.** Fix $D=\{x,a,b\}$. If the $D$ group is entirely paired at three of the four other flags at $x$, it is entirely paired at the fourth as well. Moreover the pairs in the fourth group are exactly the pairs occurring an odd number of times among the first three.

Indeed the seven off-diagonal product means for one fixed coordinate are a signed unit coordinate vector in each paired group, by the projection argument of section 3. Summed over the four groups these means vanish. For cross products this is (4). Within one half it is the uniform trace theorem at $a$ or $b$ on fixing the inward sign. Thus any odd entry among the first three forces a unit entry at the fourth. Two such entries in a row are impossible by the multiplicity bound. This proves the claim.

**A line of rank nine has either repeats at all three flags or repeats at none.** In the second case all three evaluation ranks are four and all three ball ranks are sixteen. In the first case every flag of evaluation rank three is fully paired.

To prove this, suppose $(x,U)$ has no repeat and $s_U=9$. We know $e(x,U)=4$. If none of its four groups were an affine three-space, every $J_D$ would have dimension at least four, since eight distinct frequencies inside a three-space fill it. Then all four lines $D\ne U$ through $x$ would have rank ten. Every rank-ten flag is fully paired by section 4, as all three evaluation ranks there are three. For any one of these lines $D$, the $D$ group is then entirely paired at the three other rank-ten flags. The preceding paragraph forces pairing at $(x,U)$, impossible. There is therefore an affine three-space group and section 6 applies. This proves the dichotomy, including its last assertion by section 4.

In particular, in the kernel case at the end of section 6, all four images contain the kernel line.

### A direction unwitnessed at one endpoint

Let $D=\{x,h,z\}$ be unwitnessed at $h$. If $s_D=9$ then **all four other flags at each of $x,z$ are defective**. Indeed, the balanced first-sign product conditional on the two classes in section 6 gives zero mean for every cross product on every fixed first label, since the label is determined by the classes. The half at $h$ has no internal repeat.

For $s_D=10$, **at least one of $x,z$ has all four other flags defective**. To see this, use the unique nonzero joint relation on $D$. It involves both $x$ and $z$ since $h$ has no link. In the $x$ sector it specifies a nonconstant affine bit of the first label from the two sign classes at $h,z$. Each bit value selects exactly two labels. Every cross product sums to zero on the union of the two selected sets. Indeed its conditional mean given the two classes vanishes by the sixteen-character argument of section 6. If there is a complete cross pairing at one label, then the other label of that bit has exactly the same assignment with all signs reversed. Now a complete group anywhere in the $z$ sector would contradict agreement in section 3, since it must assign distinct $h$ labels to those two $x$ labels. Thus at least one entire sector has no complete group. As always the half at $h$ has no internal repeat, proving the assertion.

In both conclusions the four defective flags cannot lie on rank-ten lines.

## 8. Four rank-ten lines cannot meet at a high point

Suppose on the contrary that $h$ is high and that four specified lines through it have rank ten. Denote their set by $\mathcal D$. Each corresponding flag is tight with $d_h=16$, so at $h$ we have $\dim Q=7$ and $\dim J_D=4$ for $D\in\mathcal D$. At all three flags of each such line $e=3$ and all the groups are paired. Also, evaluation at a rank-ten flag is injective on $Q/J_D$.

We first describe the intersection pattern at $h$. Apply the equality analysis of T, section 1, to each of the four lines. The two cases are as follows.

* In case I the images of all the other groups have dimension three, with an internal repeat in each half.
* In case C all four images have dimension two. In the three-space $N_D=J_D^\perp\subset Q^*$ the four annihilator labels of these images form an affine plane omitting zero. Any three are independent.

Since the dimensions of the $J_D$ for the four specified lines agree, the dimension of the image of $J_D$ modulo $J_U$ equals that of $J_U$ modulo $J_D$ for $D,U\in\mathcal D$. Thus all four cases are the same.

For a line $D=\{h,a,b\}\in\mathcal D$, write $P_a,P_b\subseteq J_D$ for the two direction spaces of the halves before passing to any other quotient. These are generated by the within-half pair sums. Each has dimension two unless $h$ is linked to its point, when its dimension is one. In fact a link gives a dependence, and dimension zero would give multiplicity four. Also
$$
                 \dim(P_a+P_b)=3
$$
since one cross sum completes them to $J_D$ and lies outside their span by exclusion of odd relations. Thus at most one of the two halves comes from a point linked to $h$.

### A common class on the four lines

We will prove that there is a nonzero class $v\in Q$ represented by a within-half pair sum in **each half unlinked to $h$** on all four lines. The class evaluates to a constant on each of the five branches at $h$.

Here is a fact used in both cases. Any nonzero within-half pair sum modulo $W_h$ belonging to all four $J_D$ evaluates to constants on the four corresponding branches. It also evaluates to a constant on the fifth branch. Indeed, take the representing pair in its own line $D$ and use the zero mean over the four branches off $D$. Three constant signs force the fourth to be constant. All classes in $Q$ constant on every branch form a space of dimension at most one, by the argument in T, section 2. Explicitly, the branch constants can be canceled by a row combination in $W_h$ since an odd parity of constants would give a bipartition of the outer graph after correction. The corrected representative vanishes through distance three, hence is constant on each of the at most two outer components. Their union has indicator $p_h\in W_h$.

**Case I.** For $D,U$ distinct in $\mathcal D$ the kernel $J_D\cap J_U$ has dimension one. It must reduce both half dimensions to one. For any half unlinked to $h$ its kernel is thus this very line. If both halves are unlinked, the line must be $P_a\cap P_b$, independent of $U$. There is at least one such $D$ since $h$ is high and has at most one witnessed direction. Fix that $D$. Its line of intersection is common to all four $J_U$. It follows that every pairwise intersection equals the same line, proving the assertion in case I.

**Case C.** For distinct $D,U$ in $\mathcal D$, the two-space $K_U=J_D\cap J_U$ in $J_D$ corresponds dually to a one-space $N_D\cap N_U$ in $Q^*$. The six nonzero edge labels on the four specified lines generate the sum of the four $N_D$, since the three labels at each vertex are independent. Consequently $T_0=\bigcap_{D\in\mathcal D}J_D$ has dimension at least one.

Fix a $D$ with both halves unlinked. In coordinates on $J_D$ written as four-bit integers with addition by exclusive-or, the eight coordinate offsets can be written
$$
                  (0,1,2,3)\quad\text{and}\quad(8,9,12,13).
$$
Indeed the common direction of the two planes is 1, their other generators may be called 2 and 4, and the cross translation is independent of their span. Quotienting by each $K_U$ pairs these eight entries perfectly. If $\dim T_0=1$, the three planes $K_U$ must be distinct. Otherwise some three of the four $J$ spaces would intersect in dimension two. The corresponding three $N$ spaces already contain all six edge labels, so their sum equals the full sum, a contradiction.

There are 35 two-spaces in the four-space and exactly 13 whose cosets pair the entries perfectly. Among triples of distinct such planes, 70 have a common nonzero element. In every one of the 70, the pairs occurring an odd number of times fail to be a perfect matching. This contradicts the three-out-of-four property. These small counts are verified by check_pencil.py, which tests for each offset $a$ that precisely two offsets $b$ satisfy $a+b\in K_U$, including $a$ itself.

It follows that $\dim T_0=2$ and all pairwise intersections are $T_0$. At the fixed $D$ any nonzero coordinate pair sum in $T_0$ is constant on every branch by the same three-out-of-four argument, using (4) also for cross sums. Thus there can be only one distinct nonzero pair sum in $T_0$. Of the 13 planes just enumerated, only $\{0,1,6,7\}$ has this property, and its unique such sum is 1. This gives the same nonzero class $v$ in the common direction of the two halves at each line with both halves unlinked. If one half is linked on some other line, that half already has a repeat, so its two duplicated frequencies exhaust their multiplicities in each quotient. The unlinked half must then have an internal repeat as well. Its nonzero pair sum in $T_0$ is constant on all branches, hence must again be $v$. This proves the assertion in case C.

### Why this class is impossible at a high point

Correct $v$ by $W_h$ to vanish through distance three. Its sign on the opposite points is now a component sign $\chi$ distinguishing two components, since a constant there would give the zero class. For any unlinked half at $a$ on $D=\{h,a,b\}$, its representing pair at $a$ vanishes on $B_D(h)$ and gives constant signs of zero total on the other four branches. Thus exactly two of those branches have negative signs. To cancel these constants one can add a neighbor row at $h$ in each of those two directions, since on branch $U$ a neighbor row is one exactly when its direction is different from $U$. The remaining ambiguity among corrections is $p_h$.

On opposites reached from $h$ through $a$, the original pair sum at $a$ is a balanced sign of the first line after $a$, since it tests membership in two of its four directions. Thus, up to an overall sign,
$$
                    \chi f_e=\text{a balanced sign of } F_D
$$
on that half. Here $e$ is the pair of correction directions, $f_e$ the product of their trace signs at $h$, and $F_D$ the line after the first neighbor along the geodesic. The complementary pair off $D$ has the same property by trace parity, since the $D$ sign is fixed on a half. This assigns one matching of color $D$ to that half.

Two halves of different colors cannot assign matchings sharing a pair. On the intersection of the selected halves the two line labels are independent uniform choices, by independence of the distance-two parents in different branches. The same $\chi f_e$ cannot be a balanced function of both. Choose one unlinked half from each of the four colors. Their four matchings use eight distinct pairs. Any alternative matching in one of these colors would have to avoid the other three matchings and is disjoint from the original matching of its color. The remaining two pairs cannot form such a matching. Indeed the four directions already used as colors each have degree three in the eight-pair graph and the fifth has degree four, so the two missing pairs have the fifth color.

Consequently on each line with two unlinked halves the two matchings agree. This gives a partition on that line, as follows. The balanced functions on the two halves supply the signs of the labels at $a,b$. On the exterior edge between their sectors the component sign stays fixed, and $f_e$ changes sign exactly if the $h$ label belongs to $e$. This supplies the third balanced sign and the required product one. There are at least three lines with both halves unlinked, as $h$ has at most one witnessed direction. This contradicts three_lines.md.

We have proved **at most three rank-ten lines through any high point**. Since there are at least four unwitnessed directions, at least one of them must have rank nine.

## 9. Counting when all balls have rank at most sixteen

Assume the octagon is nonclassical. Choose 26 high points as roots, and four unwitnessed directions at each root. A root of type $j$ has $j$ rank-ten lines among these four, with $0\le j\le3$ by section 8. Write $n_j$ for the type counts.

For each chosen rank-nine line take both other points as targets. For each chosen rank-ten line take one target as in section 7. All four flags off the selecting line at a target are defective. Thus rank-nine targets have no rank-ten line, and rank-ten targets have precisely one. The two target sets $X,Y$ are disjoint. Write $x=|X|$, $y=|Y|$, $c=x+y$. The total numbers of selections, with multiplicity, are
$$
                  p=\sum_j j n_j\quad\text{in }Y,\qquad m=208-2p\quad\text{in }X .
$$

A point in $Y$ is selected at most twice, on its unique rank-ten line. At most one of those selections can come from a root of type at least two. Indeed if two such roots select it, their common line is unwitnessed at both, and each has another rank-ten flag, hence fully paired. In the sector of each of the two roots the group for their common line at that other flag must be completely cross paired, as the other root is unwitnessed. But the relation on the common line has nonzero projection at each of the two roots, since neither is linked. Thus the pairing in the first sector occurs with the same assignment twice, excluding any pairing in the second sector by section 7. This proves
$$
           \max(\lceil p/2\rceil,p-n_1)\le y\le p,\qquad 10x\ge m.
$$

### Shared rank-nine targets

If two roots share a target in $X$ it is their only common neighbor. Fix one root. For each other root of type $j$ sharing a target in $X$, count the other root's targets off its line to the shared point. There are $6-2j$ of them in $X$ and $j$ in $Y$. They are disjoint from the first root's targets and from those contributed by all other sharing roots, by uniqueness of geodesics as in section 5. Counting an $X$ target with weight one and a $Y$ target with weight two gives exactly six in every such contribution. Each root itself has initial weight eight. Thus for $d(v)$ the number of selections of $v\in X$,
$$
            Q_0=\sum_{v\in X}d(v)(d(v)-1)\le
                B:=\left\lfloor\frac{26(x+2y-8)}6\right\rfloor.
$$

Write $L(k,x)=xt(t-1)+2tz$ where $k=tx+z$, $0\le z<x$. This is the minimum sum of $d(d-1)$ over $x$ nonnegative integers of sum $k$. We have $L(m,x)\le B$. For any interval of types $i\le j\le l$, take only roots in that interval and put
$$
              a=\sum_{j=i}^l n_j,\qquad b=\sum_{j=i}^l j n_j,\qquad k=8a-2b .
$$
The identical count, this time separating the two target sets, gives
$$
            k+(6-2l)L(k,x)\le ax,\qquad b+iL(k,x)\le ay.
$$

### From targets to strict inequalities

A point selected at least three times in $X$ must be selected via at least two different lines, so **all five** of its flags are defective. Let $u$ count such points. Then
$$
        \max(0,m-2x)^2 \le u\sum_{v\in X}(d(v)-2)^2
                          \le u(B-3m+4x)
$$
by Cauchy–Schwarz on the positive terms. The targets therefore carry at least $b_0=4c+u$ defective flags.

For each line compare the number of defective flags at targets with the number of flags having $e\ge4$ anywhere on the line. A deficit is possible only if all three flags are defective at targets and just two have $e\ge4$, by section 4. The deficit then equals one. Such a line has rank at most eight by section 7, and the two flags having $e\ge4$ are free of repeats, since a repeat at either would force full pairing at the rank-three flag. Their points cannot be on another line of rank at most eight. Indeed every such line gives a link at each point by R, section 3, and hence an internal repeat in its group at the original flag. Thus the two repeat-free points of each deficit line cannot serve in this role again.

So there are at least $b_0-\lfloor c/2\rfloor$ flags with $e\ge4$ and at least $\lceil b_0/3\rceil$ lines supporting such flags. The loop in check_pencil.py substitutes the least admissible $u$ from the displayed inequality and checks the following bounds.

| Quantity | Lower bound |
|---|---:|
| Distinct targets | 62 |
| Defective flags at targets | 274 |
| Flags with $e\ge4$ | 242 |
| Lines supporting such flags | 92 |

For $c\ge70$ all four bounds follow immediately from $u\ge0$. Below that threshold the loop tries all nonnegative $n_j$ of sum 26 and all $x,y$ in the indicated ranges. It uses integer arithmetic throughout. This proves the stated rank-28 bounds.

## 10. The outstanding case

The dichotomy in section 7 addresses repetitions on a rank-nine line. Its repeat-free alternative leaves an unresolved global compatibility question. For instance, at a point with five incident rank-nine lines, no links and an unwitnessed direction at each other endpoint on its line back to this point, section 6 gives five pairwise disjoint three-spaces $J_D$ inside $Q$. If $d_x=16$ then $\dim Q=7$. At a repeat-free flag the other four spaces project to hyperplanes in the four-dimensional quotient. There is no dimension contradiction here.

Indeed, as a test of the dimension conditions alone, put $Q=\mathbb F_8\oplus\mathbb F_8\oplus\mathbb F_2$ over $\mathbb F_2$, where $\mathbb F_8=\mathbb F_2[t]/(t^3+t+1)$. Take the three-spaces
$$
          J_a=\{(u,au,\ell_a(u)):u\in\mathbb F_8\}
$$
for five different $a$, with one $\ell_a$ any nonzero binary linear functional and the other four zero. Distinct graphs meet only at zero by the second coordinate. Two of the unmodified graphs span the first six dimensions, and the modified one supplies the seventh. Every other graph injects into the quotient by the chosen one. The example makes no claim to satisfy the sign, incidence, or global compatibility conditions. It shows why another argument is needed beyond the dimensions and pairwise intersections alone.

## Scope

These arguments constrain arbitrary higher ranks and give further conditions at rank 28. They supply neither a contradiction in every configuration at rank 28 nor an exclusion of larger even ranks. The accompanying calculations check the finite steps and test identities on the classical model. They do not enumerate generalized octagons.
