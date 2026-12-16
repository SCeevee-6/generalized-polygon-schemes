# Local pencils and an intermediate spectral bound for GO(2,4)

This note records the preliminary lemmas. The numerical bound in §§7–8 is superseded by the contradiction in GO24-rank28.md and is retained for its separate combinatorial argument. The later proof uses the notation and lemmas in §§1–3 and the calculation in §5.

**Theorem.** In a generalized octagon of order $(2,4)$ the following assertions hold.

1. At any point, two incident lines of neighborhood rank nine with no link have disjoint spaces $J$ (zero intersection). There is no hypothesis on the global rank in this assertion.
2. If every two-ball has binary rank at most 16, a pencil with at least four such lines has no repeat at any of its five flags. All five lines then have rank nine.
3. If the binary opposition rank is 28, at least **1,384 distinct lines are marked**, and at least **874 points** belong to the union of the lines $\mathcal L$ defined below. Each point in that union is incident with at least two lines having a link or having rank ten. In particular a rank-28 counterexample cannot have all lines of rank nine without links.

The last bound uses a finite rational calculation. Run `python3 check_bound.py` with assertions enabled. The proof is relative to the following results on [the pinned branch](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/dbca76822b6768d4e0340079b05f5d06701e2a51). Each reference below is to this revision.

* R = [opposition rank](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-opposition-rank.md), §§1–4.
* S = [signed transport](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-signed-transport.md), §§1–4 and 6–8.
* T = [tight flags](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-tight-flags.md), §1.
* M = [marked lines](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/bridge/GO24-marked-lines.md), §§1–3, including nonemptiness at rank 28 from [the preceding theorem](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/bridge/GO24-rank28-windows.md).
* F = [three lines](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/three_lines.md), the one-parent test and the independence of parents. Also used are the clean-root consequences recorded in §1 of [recognition at 26](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-rank26.md).

## 1. Local notation and a switch at two lines

Write $p_v$ for the binary row indicating the points opposite $v$, with $[p_v,p_w]=1_{d(v,w)=4}$. Distances are point distances. At $x$, let $W_x,T_x$ be the spans of the rows at distances at most one and two respectively. Let $R_x$ be the radical of $T_x$. For a line $A$ through $x$, put
$$
 S_A=\sum_{a\in A}W_a,\quad s_A=\dim S_A,\quad
 Q=R_x/W_x,\quad J_A=(R_x\cap S_A)/W_x .
$$
R gives $\dim Q=d_x-9$ for $d_x=\dim T_x$, $\dim J_A=s_A-6$, and
$s_A+6\le d_x\le r/2+2$, where $r$ is the binary rank of the full opposition matrix.

For $a\in A$ take the four lines at $a$ other than $A$. Choose one neighbor on each. An even subset of the four neighbor rows gives a sum modulo the span of the three point rows of $A$. Complementation has no effect, so a nonzero choice is a matching of the four lines. The joint relation space on $A$ consists of triples of these choices that sum to zero in this quotient. R proves its dimension is $11-s_A$ and excludes odd relations. A link is a nonzero relation omitting a point, and involves the other two points. Call $A$ good if $s_A=9$ and it has no link. On a good line projection of the two-dimensional relation space onto each matching space is bijective.

Write $B_U$ for the 128 points three steps from $x$ via $U$. Put $K_U\subset Q$ equal to the kernel of evaluating on $B_U$ modulo constants. This notation is local and distinct from the matrix of empty activity. Thus $J_U\subseteq K_U$ and $\dim K_U=d_x-9-e(x,U)$ with the evaluation rank $e$ of S. For each $A=\{x,a,a'\}\ne U$, choose one point on each of the four outward lines at $a$ and each of the four at $a'$, excluding the attachment. The eight rows, taken relative to one fixed row by adding it to each, give eight offsets in $J_A$. Their images modulo $K_U$ are the group frequencies at $(x,U)$. A repeat is a coincidence of two frequencies within a group. Every multiplicity is at most two by R and S. In $J_A$ before evaluation, a coincidence within one half is a link involving $x$, and a coincidence between halves would give an odd relation. Consequently if $s_A=9$ and $x$ has no link on $A$, the eight offsets fill $J_A$ exactly once.

### Which vectors can be constant?

For good $A$, a difference between the two halves cannot evaluate to a constant on any $B_U$. Here are the details of the conditional step from R §4. On the sector $\bigcup_{U\ne A}B_U$, the two four-sign classes at $a,a'$ determine the first label $U$ by the two relations, since their projection at $x$ has full rank. The product of the first sign from each half is balanced given both classes. Indeed its products with the sixteen characters of those two classes are, up to fixed signs, the sixteen single cross products of zero mean in R §3. Fourier inversion gives the assertion at each class pair of positive multiplicity. A cross product thus has zero mean at each label.

A nonzero vector of $J_A$ belonging to $K_B$, $B\ne A$, is therefore represented by a within-half pair at $a$ and also by one at $a'$. Denote actual row sums by $v_a,v_{a'}$. They differ by an element of $W_x$ encoding the matching at $x$ in their joint relation. On $B_A$ both evaluate to zero. On the four other branches their signs differ by the balanced sign of that matching up to an overall sign. Indeed a neighbor row of $x$ in direction $D$ has value $1_{U\ne D}$ on $B_U$.

Each of the two signs has sum zero over the four branches combined, by uniform trace parity at its own root with the inward sign fixed. Therefore the first sign has sum zero on the two branches of each pair of the matching separately, by adding and subtracting the two zero sums. Write $C$ for the partner of $B$ in the matching. If $v_a$ is constant on $B_B$, it is constant with the opposite bit on $B_C$, since the branches have equal size. This holds for $v_{a'}$ too.

For a fixed good $A$, all repeats of its group, wherever they occur at $x$, use a **single nonzero vector** of $J_A$. Indeed two distinct vectors would yield two distinct matchings at $x$. A pair from each of two different matchings of four labels intersects in one label. There two independent differences in the eight-element affine space would vanish, giving multiplicity at least four. In particular the number of flags off $A$ where this group repeats is $0,2$ or $4$.

### The four choices of the initial neighbors

Suppose a nonzero class lies in $J_A\cap J_B$ for two good lines. Use the representatives above and $v_b,v_{b'}$ for $B=\{x,b,b'\}$. The matching for $A$ pairs $B$ with $C$, and that for $B$ pairs $A$ with $C'$. The three directions outside $A,B$ form a set $I$.

For a row combination $w\in W_x$, write $t_D(w)$ for its bit on $B_D$. The five bits have even sum. At a point opposite $x$, the value of $w$ is, up to a constant, the sum of the trace bits with coefficients $t_D(w)$. To verify this choose one neighbor in each direction and take the opposition indicators of the chosen neighbors as the trace bits. With neighbor coefficients $u_D$ the branch coefficients are $u_D+\sum u_i$. The difference adds a multiple of the sum of the five trace bits, constant by uniform trace parity. The row $p_x$ contributes just a constant there.

For $i\in\{a,a'\},j\in\{b,b'\}$, the sum $v_i+v_j$ belongs to $W_x$. Its branch word restricted to $I$ has **nonzero** class in $\mathbb F_2^I/\langle111\rangle$. Otherwise the sum would be constant on opposites whose first two chosen neighbors in directions $A,B$ are $i,j$. On this event $v_i$ is the indicator of membership of the next line after $i$ in a prescribed two-set, since exactly the selected directions off that next line are opposite. The same calculation at $j$ gives another balanced bit. These two next lines are independent uniform choices by the parent count in F, even after fixing $i,j$. Their sum takes both values.

Switching $a$ to $a'$ adds the singleton class of $C$, and switching $b$ to $b'$ adds that of $C'$. Distinct singleton classes are independent in this quotient of dimension two. If $C\ne C'$ the four choices hit zero. If $C=C'$, put $w=v_a+v_b$. Then
$$
 t_A(w)=v_b(B_A),\quad t_B(w)=v_a(B_B),\quad
 t_C(w)=(1+v_a(B_B))+(1+v_b(B_A))=t_A(w)+t_B(w).
$$
Even parity makes the other two bits equal. The restricted class is zero or the singleton $C$, so one switch suffices to hit zero if needed. This proves $J_A\cap J_B=0$.

The four-choice argument also proves the following version used below. Two lines cannot share a nonzero class represented on **each** line by one within-half pair in **each** half, where on each line the relation between those representatives has nonzero projection at $x$. The argument following the choice of representatives used only those facts and constancy on the other line's branch.


## 2. Three groups with eight distinct frequencies

**Lemma.** Suppose $e(x,U)=4$ and three groups at $(x,U)$ are affine three-spaces of eight different frequencies. Neither of the other two flags of $U$ can have a repeat.

Use the real orthonormal lists of size 32 at the points $x,y,z$ of $U$, with spans $X,Y,Z$, from R §1. Every cross inner product has magnitude $1/8$. For $b$ in the $y$ or $z$ list its projection to $X$ has entries
$$
 8^{-1}\epsilon_D(b)c_i(-1)^{f_i\cdot\lambda(b)}
$$
in group $D$, with fixed signs $c_i$, frequencies $f_i\in\mathbb F_2^4$ and group sign $\epsilon_D(b)$. Values $\lambda$ on the two lists together span affinely. At a fixed value on a fixed list there are at most four group-sign patterns up to overall sign, with fixed product, each occurring at most twice. The four possible patterns are orthogonal in length four. These are the parity and norm facts of T §1 and S §4.

Assume a repeat at $y$, interchanging the names of the two other points if necessary. For a member $b_0$ of this pair, translate $\lambda$ so $\lambda(b_0)=0$. Write $\Pi$ for projection to $X$ and
$$
 L(b)=64\langle\Pi b_0,\Pi b\rangle
 =\sum_D \epsilon_D(b_0)\epsilon_D(b) A_D(\lambda(b)),\qquad
 A_D(w)=\sum_{i\in D}(-1)^{f_i\cdot w}.
$$
Here $i\in D$ indexes the eight coordinates of group $D$. The aligned pair sum lies in $X$ and $Z$, and the difference is perpendicular to both, by equality in the projection norm bound. Thus $|L|=8$ throughout the $z$ list. On the $y$ list it is zero off the pair, and has absolute value 32 on the pair, by taking inner products with the projected half-sum. In particular zero is absent from the $z$ support.

For each of the first three groups $A_D(w)$ is zero or $\pm8$, with support $\{0,n_D\}$, where $n_D$ spans the annihilator of its frequency directions. At every occurring value the fourth $A_D$ must also be divisible by eight by the equation for $L$. Its absolute value is at most eight, and is eight exactly on the annihilator $P$ of the span of its frequency differences. That span has dimension at least two because no frequency occurs more than twice. So $|P|\le4$.

The two supports are disjoint. At a given value the parity of $L/8$ is the parity of the number of nonzero terms, independent of signs. It is odd on the $z$ list and even on the $y$ list. Write $f$ for the multiplicity on $y$ minus that on $z$. For each of the first three groups
$$
                  f(u+n_D)=-f(u).
$$
Indeed the Fourier coefficients on its frequency direction space vanish by the equal product means on the two lists in S §1. These coefficients are the Fourier transform on the quotient by $\langle n_D\rangle$ of the sums over its two-element cosets. In particular each $n_D$ occurs on $z$ since $f(0)>0$.

If the three $n_D$ are distinct they are independent. A dependence would add three translations to zero and negate $f(0)$. The $z$ support is contained in the three normals and $P-\{0\}$, at most six values. Each nonzero coset of support under the three translations contributes four negative positions, so there is only one occupied coset. This confines the combined support to an affine three-space, a contradiction.

If a normal occurs twice, its position on $z$ requires a third contribution from $P$. If all three coincide, their common position on $z$ requires no contribution from $P$. In either case the $z$ support contains at most four values, since the even multiplicities cancel in the parity test. Each value has capacity eight, so all four must occur with all four patterns twice each. At the repeated normal exactly three terms have magnitude eight. Orthogonality of the four sign patterns gives a sum of four squared $L$ values of $4\cdot3\cdot64$, whereas $|L|=8$ gives $4\cdot64$. This contradiction proves the lemma, including when the fourth group is not affine.

## 3. Pencils with at least four good lines

Assume $d_x\le16$ at every point from here on. Let $\mathcal L$ consist of all lines of rank at most eight, all rank-ten lines and the rank-nine lines having a flag with a repeat. S §§4,7 gives the following facts.

* Rank-ten lines have fully paired groups at all flags. Each such flag has $e=3$ and $K_U=J_U$.
* A rank-nine line in $\mathcal L$ has repeats at all three flags. Every one of its flags with $e=3$ is fully paired. A rank-nine line outside $\mathcal L$ has $e=4$ at all flags, with no repeats.
* At a rank-nine flag with $e=4$ we have $K_U=J_U$, since $\dim Q\le7$ and $\dim J_U=3$. At $e=3$ we have $\dim K_U\le4$.

Suppose at least four lines at $x$ are good. Fix four of them and call the fifth $D$. If a chosen good $U$ has $e=4$, the other three chosen groups are injective affine three-spaces by §1. Section 2 excludes repeats at either other point of $U$, so $U$ is outside $\mathcal L$. Consequently every chosen member of $\mathcal L$ is fully paired.

There cannot be two such members $A,B$. The space $K_A\cap K_B$ has dimension at most two, because their sum contains the disjoint three-spaces $J_A,J_B$ and their individual dimensions are at most four. Each of the four chosen lines supplies a different nonzero element of this intersection. For $A$ take its repeating vector at $B$, and for $B$ take its repeating vector at $A$. Each of the other two supplies the same vector at both flags by §1. The four vectors are distinct by disjointness. A binary two-space has only three nonzero vectors.

If exactly one chosen line $A$ is a member, each other chosen group repeats there and must also repeat at $D$ by evenness. The $A$ group cannot repeat at $D$, since that would be its only repeat. No line through $x$ can have a link involving $x$, since that would force repeats at all four other flags. This excludes $s_D\le8$. Rank ten or rank nine with $e=3$ at the repeating flag of $D$ would force full pairing there. If $D$ has rank nine and $e=4$, a repeating chosen group $B$ gives $J_B\cap J_D\ne0$. The $D$ offsets fill $J_D$, so the $D$ group repeats at $B$, contradicting $B\notin\mathcal L$.

If none of the four chosen lines is a member, the $D$ flag cannot have any repeat, since any repeat would be the only one of a chosen group. Rank ten is impossible and rank at most eight would force a link involving $x$. Hence all five lines have rank nine and none belongs to $\mathcal L$.

In particular at every point of $N=\bigcup_{U\in\mathcal L}U$ at least two lines are not good. A line that is not good has a link or rank ten, by the joint relation dimension in R. At $r=28$, $N$ is nonempty by M. The proof below only needs nonemptiness and the two-ball bound.

## 4. Low degrees and rank ten

Use $j_0$ for the original number of lines of $\mathcal L$ through a point of $N$. From M §2, $j_0\ge2$. At $j_0=2$ both members have rank ten and links between their other two points, and all five lines are marked. At $j_0=3$ with no rank-ten line at least three incident lines are marked. Any link involving the point forces $j_0\ge4$.


For $j_0<5$ there are at most two fully paired flags at $x$. Indeed choose a line $E$ outside $\mathcal L$. If there were three fully paired flags, the remaining group other than those three and $E$ would be paired at three labels. S §7 would pair it at $E$, a contradiction. In particular there are at most two rank-ten lines.

Suppose $A,B$ have rank ten and $j_0$ is three or four. Every other member $C$ has rank nine. Rank at most eight would put a link involving $x$ on $C$ itself and thus put all five lines in $\mathcal L$. We have $e(x,C)=4$, since $e=3$ on a repeating rank-nine flag forces full pairing. Hence $K_C=J_C$. Also
$$
                    \dim(J_A\cap J_C)\le1 .
$$
Indeed the $C$ group at $A$ has four distinct frequencies, so its image in the quotient by $K_A=J_A$ spans at least two dimensions. Here $\dim J_C=3$.

If $A$ has no link, each pair of its group at $B$ recurs at some $C\in\mathcal L-\{A,B\}$. The internal case is the witness argument of M §1. In the cross case the unique relation on $A$ has nonzero projection at $x$. It determines a balanced bit of the first label from the two other classes. Each cross product has sum zero on the two labels of either bit by conditional Fourier cancellation as in §1. A constant product on one label forces the opposite sign on the other, which must belong to $\mathcal L$.

If $A$ is unmarked, all pairs are cross pairs and the second label $C$ is fixed by that bit, independent of the pair. All four differences therefore lie in $J_A\cap J_C$. They are nonzero by exclusion of odd relations, so they are equal. But then the four offsets of one half are a translate of those of the other. Each half is an affine plane and their union would span affinely at most three dimensions, whereas $\dim J_A=4$. Thus neither of the two rank-ten lines can be unmarked.

For $j_0=3$ there is a stronger conclusion. If both $A,B$ have no link, there is only one possible $C$ for every recurring pair on either line. All differences from $A$ at $B$ and from $B$ at $A$ lie in $J_A\cap J_B\cap J_C$, of dimension at most one. They are all nonzero because neither line has a link and odd relations are excluded. Hence they are all the same vector. Translation by this vector pairs the eight offsets on each line. If even one pair goes between halves, all do, since the cross translation is independent of the within-half directions by the exclusion of odd relations. This was just ruled out by the affine dimension. So on both lines the common vector is represented in both halves by internal pairs. The two representatives on each line give a joint relation with nonzero projection at $x$, since there is no link. The last assertion of §1 excludes this.

We have proved that at $j_0=3$ at most one rank-ten line lacks a link. At $j_0=3,4$ if a rank-ten line is present, at least four incident lines are marked. Indeed an unmarked line at the point must have rank ten by S §6, and two rank-ten lines there cannot include an unmarked one.


## 5. A restriction on a fully paired flag of evaluation rank three

Here is an additional obstruction that uses **both** sets of signs of a coordinate, including their relative sign.

Let $U=\{x,y,z\}$ have a fully paired flag at $y$ with $e(y,U)=3$. Suppose at least one group there has affine frequency image of dimension two. Then no group at $x$ or $z$ can be an affine three-space of eight distinct frequencies.

Use the notation $X,Y,Z$ for the three real spans. The sixteen aligned unit pair sums at $y$ span a common space $M$ in all three spans. Their inclusion follows by projecting one normalized pair sum to either other list and computing squared norm one. The total squared cross Gram norm for any two lists is $32^2/64=16$. Thus the parts of the three spans orthogonal to $M$ are pairwise orthogonal. In particular, for list members $u$ at $x$ and $v$ at $z$,
$$
                  \langle u,v\rangle=\langle\Pi_Y u,\Pi_Y v\rangle .
$$

We record the frequency structure explicitly. At $y$ let $\lambda$ have three bits. In a group, each of four distinct frequencies occurs twice. If the affine dimension is two, the sum $A_D$ in §2 has magnitude eight on the annihilator line and vanishes elsewhere. In dimension three, translate the four frequencies to $0,p,q,r$ with the three nonzero ones independent. The sum is twice $1+\chi_p+\chi_q+\chi_r$, so away from zero it has magnitude four at four arguments and vanishes at the other three. In each case $\sum_{w\ne0} A_D(w)^2=64$.

Let $S_X,S_Z$ be the two sets of $\lambda$ values. For fixed $u$ every $v$ gives $|64\langle\Pi_Yu,\Pi_Yv\rangle|=8$. Equal $\lambda$ is impossible since a sum of four signed eights is divisible by sixteen. For each nonzero difference $w$ at most four orthogonal group-sign patterns occur twice each, so summing the squared values over $v$ gives
$$
  2048\le 8\sum_D\sum_{w\ne0} A_D(w)^2=2048 .
$$
In particular $S_Z+\lambda(u)$ is exactly the set of nonzero arguments at which some $A_D$ is nonzero, since omitting one would lose positive energy. Each side has at least four values and they are disjoint in an eight-set, so each has four. All eight patterns counting multiplicity occur at every value. The subgroup generated by $S_X+S_X$ stabilizes $S_Z$, hence has order at most four, and it contains a translate of $S_X$, hence has order at least four. Therefore $S_X,S_Z$ are complementary cosets of a plane. At each of the four differences the four-pattern sum gives $\sum_D A_D(w)^2=64$. One group of dimension two contributes a full 64 at one of these positions. No dimension-three group can then occur, since it would contribute 16 at all four. Exactly one group contributes at each position.

Choose coordinates on the three bits so $S_X=\{(s,0)\}$ and $S_Z=\{(t,1)\}$ with $s,t\in\mathbb F_2^2$. Label the four groups at $y$ by $d\in\mathbb F_2^2$ so that the nonzero annihilator argument of group $d$ is $(d,1)$. In each group take its first coordinate as frequency zero, absorbing changes into the group sign. In the inner product of the projections of $u,v$ only group $d=s+t$ contributes, and its sign sum there before the two group signs is eight. Hence
$$
              8\langle u,v\rangle=\epsilon_{s+t}(u)\epsilon_{s+t}(v).
              \tag{1}
$$

Suppose an $x$ group is an affine three-space of eight different frequencies. Parameterize its coordinates $u$ by $a\in\mathbb F_2^3$. The sign exponents against the combined lists at $y,z$, normalized by the sign against one fixed coordinate at $y$, are affine functions of $a$. This follows from the frequency formula in §2 at $x$, since normalization removes the arbitrary sign of each $u$ and the group sign of each projected row contributes only a constant in $a$. Orient $u$ by this normalization. Then $s=s(a)$ is affine, since the within-group ratios at $y$ read the characters of $\lambda$ spanning all three bits. The exponents of $\epsilon_d(u)$ are affine too, by using the first coordinate of each $y$ group.

Let the linear part of $s$ have rank $q$ and kernel $H$, of dimension $3-q$. For $\delta\in H$, the changes of the four group-sign exponents are independent of $a$. The change at group zero is zero by normalization there. The changes have even sum because the parity of group signs is fixed on a given side at fixed $\lambda$ (R §4, T §1). On the four labels $d$ this means the change is $\eta_\delta\cdot d$ for some $\eta_\delta\in\mathbb F_2^2$. Indeed an even function vanishing at zero has its value at $(1,1)$ equal to the sum of its values at $(1,0),(0,1)$.

By (1) the sign change against a fixed $v$ has exponent $\eta_\delta\cdot(s(a)+t)$. It must be independent of $a$ by the affine dependence on the **combined** lists. Thus $\eta_\delta$ annihilates the direction space of $s$, of codimension $2-q$. The map $\delta\mapsto\eta_\delta$ is linear and injective. Zero change would give identical normalized signs on $Y$ and, by (1), on $Z$, contradicting distinctness of the original eight frequencies at $x$. This would embed a $(3-q)$-space in a $(2-q)$-space for $q=0,1$ or $2$, impossible. The argument with $X$ and $Z$ exchanged uses the same equation (1), with the first point of the chosen side playing the role of $u$.

## 6. Unmarked lines and the augmented incidence graph

A direction at a root is witnessed when a pair of trace signs off that direction has constant product on all 64 opposite descendants of some distance-two parent in the direction. A line is marked if it is witnessed at some point. This is the mark in M. A link marks its line. Let $\ell_x$ count incident lines with a link involving $x$, and $M_x$ count marked lines at $x$.

### Rank nine

Let $U\in\mathcal L$ be unmarked of rank nine. At every $x\in U$, S §§6–7 excludes incident rank ten, gives $J_U\cap J_D=0$ for every other $D$ and excludes any repeat of the $U$ group at another flag. This uses that $U$ is unwitnessed at **all three** points.

If $\ell_x\le1$, at least three other lines are unlinked at $x$ and have rank nine. At $e(x,U)=4$ they supply three affine three-spaces at $U$, by the intersection statement. Section 2 would contradict repeats on the two other flags. Hence $e(x,U)=3$ and the flag is fully paired. At least one group has image dimension two, because a full affine three-space with each image frequency occurring twice has that image dimension.

Suppose $x$ is also on an unmarked line $V\ne U$. This line has rank nine. Its group at $U$ has no repeat, so $e(x,U)=4$ and $\ell_x\ge2$. Its eight distinct frequencies fill an affine three-space. Section 5 now proves that neither other point of $U$ can have $\ell\le1$. As $\ell_x\ge2$ all five lines at $x$ belong to $\mathcal L$. Thus the argument applies with $V$ in the role of $U$ and $U$ in the role of $V$. All points on both lines have $\ell\ge2$.

Take $h\in U-\{x\}$ and $a\in V-\{x\}$. The point $h$ is clean since two different links there give two witnessed directions, excluded at a high point by F. At a clean point an unmarked direction gives only empty activity, because the signed correlations are constant on all descendants of a middle line. But $a$ has a linked partner $b$ off $V$. On $b,a,x,h$ there is activity by the link argument of the rank-26 note §5. The link fixes a pair product at $b$ throughout the sector through $a$ of first label $V$, so it is fixed on all outward neighbors of $h$ on this path. Transposition gives activity on $h,x,a,b$, a contradiction. Consequently **every unmarked rank-nine member of $\mathcal L$ has all four other lines at every one of its points marked**.

### Rank ten

Keep the point set $N$ and add to $\mathcal L$ all lines having a link whose three points are in $N$. Write $j$ for the new degree. No new points are included. A link involving $x$ forces all four other lines through $x$ into the original $\mathcal L$. Thus if $j<5$ a link involving $x$ can only be on a line still outside the enlarged family, with its third point outside $N$.

We claim that a point with $j<5$ on a rank-ten line has **all five lines marked**. By §4 and M §2 it suffices to consider exactly one rank-ten line $A$, assumed unmarked, with $j_0=3$ or 4. Choose an excluded line $E$ through the point, outside even the enlarged family. It has rank nine. Not both other points of $E$ can be linked to $x$, since then all three points would be in $N$ and $E$ would have been added.

At $A$ the $E$ group is fully paired. If $x$ is unlinked on $E$, all its differences between paired offsets are nonzero in $J_E$. If exactly one half has a link to $x$, that half already has its offsets doubled. Its partners exhaust multiplicity two, so the other half pairs internally with nonzero differences in $J_E$. In either case choose such a nonzero difference. M §1 gives a second position $B$ of that repeat, necessarily in $\mathcal L$. In the cross case this uses the nonzero projection of the rank-nine relation space at $x$ proved there. The line $B$ has rank nine since a member of rank at most eight would force $j_0=5$. At $e(x,B)=4$ the nonzero difference belongs to $J_E\cap J_B$. The $B$ offsets fill $J_B$ as $x$ has no link on an included line when $j<5$. This forces a repeat at $E$, impossible. So $B$ is fully paired of evaluation rank three.

The $A$ group at $B$ is completely cross paired because $A$ is unmarked. The unique relation on $A$ has nonzero projection at $x$. The same complete pairing occurs at the other label $C$ of its bit, by the cancellation in §4. As $A,B$ are fully paired there cannot be a third fully paired flag. Thus $s_C=9$, $e(x,C)=4$. The $C$ group at $A$ gives $\dim(J_A\cap J_C)\le1$ as before. All four cross differences of the $A$ group belong to this intersection, which again makes the two halves translates and contradicts $\dim J_A=4$.

## 7. Counting marks

Let $n=|N|$ and $m$ be the number of marked lines in the entire octagon. Use these six types, with $p_i$ their proportions in $N$. Let $d_i=2j_i$ be the degree in the point graph of the enlarged line family, and $b_i=j_i$ the number of included lines at a point.

| Type | $j$ | Rank ten present | $L_i$ | $r_{1i}$ | $r_{2i}$ |
|---|---:|---|---:|---:|---:|
| 1 | 2 | yes | 4 | 5 | 9 |
| 2 | 3 | no | 4 | 3 | 7 |
| 3 | 3 | yes | 2 | 5 | 7 |
| 4 | 4 | no | 2 | 4 | 6 |
| 5 | 4 | yes | 0 | 5 | 5 |
| 6 | 5 | either | $-5$ | $11/3$ | 0 |

At a point of type 1–5, for each line carrying a link between the other two points and no link involving the point itself, assign one incidence to each of those two points. The line is included since the linked points belong to $N$, and each recipient has $j=5$. Every receipt at $y$ uses a distinct line counted by $\ell_y$. Therefore $L\cdot p\le0$, as follows.

* Type 1 has both links of M §2. Type 2 has at least two linked lines by §3 and no link involving the point itself.
* Type 3 with $j_0=2$ has the two links of M. With $j_0=3$ at most one rank-ten line lacks a link by §4, so at least one of the two lines that are not good carries a link. None can involve the point itself.
* Type 4 has at least two linked lines by §3 and at most one link direction involving the point. Type 5 needs no assignment bound. Type 6 can receive at most five.

With $w=3m/n$, we have $w\ge r_1\cdot p$ and $w\ge r_2\cdot p$. To check the second row, start with $M_x$ and add assigned minus received incidences. At $j<5$ with rank ten, §6 gives $M_x=5$. Without rank ten, if some included line is unmarked it was in the original family, so $M_x\ge4$ by §6. If all included lines are marked then $M_x\ge j$. At $j=5$ the receipts are at most $\ell_x\le M_x$. Summing proves the second row as $\sum_{x\in N} M_x\le3m$.

For the first row begin afresh with $M_x$. Only points of degree five with rank ten need a transfer. No such point can have all five lines unmarked. If it did, every incident line would have rank ten by S §6. It cannot be high by S §8, and a clean point with all directions unmarked has no activity, contrary to the positive lower bound of [apartment trace counts](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/thin/apartment_trace_counts.md).

Use the transfer of M §3 with amount $1/3$. If $k\ge2$ lines are unmarked through a point with rank ten, each of these $k$ lines has rank ten, and its other two points have no other rank-ten line. Indeed the group of that line at the flag of a second rank-ten line must be completely cross paired. Its unique relation uses all three points. The other label of the bit therefore gives the same assignment with reversed signs. Agreement in S §3 excludes complete cross pairing in either other sector. Each of the $2k$ other points has exactly one unmarked line, has $j=5$ by §6, and can serve only one such receiving point. Transfer $1/3$ from each. The receiver has weight $5-k+2k/3=5-k/3\ge11/3$ since $k\le4$. A donor retains $4-1/3=11/3$. All other points with $j=5$ have at least four marks. This proves the first row.


## 8. A weighted spectral bound


Let $H$ be adjacency of the triangles of the enlarged family on $N$. Put $D_x=\deg_H(x)$ and $b'_x$ equal to the number of included lines containing $x$. Thus $D_x=d_i$ and $b'_x=b_i$ in type $i$. For every real vector $t$ on $N$,
$$
 t^THt=\sum_{\text{included lines }P}\left(\sum_{x\in P}t_x\right)^2
                    -\sum_x b'_x t_x^2\ \ge-\sum_x b'_x t_x^2 .
$$
The full point adjacency has principal eigenvalue 10 on constants and largest other eigenvalue 5. If $f\ge0$ on $N$, extend it by zero and use the fact that all edges of $H$ are actual edges. Then
$$
 f^THf\le 5\|f\|^2+\frac{1}{351}\left(\sum_x f_x\right)^2.
$$

Take $f_x=1+t_i$ on each type with $\sum_i p_it_i=0$. Set $h_i=p_i/(5+b_i)$, $c=(\sum h_i d_i)/\sum h_i$, and $t_i=(d_i-c)/(5+b_i)$. This gives the required zero mean. As $4\le c,d_i\le10$ and $5+b_i\ge7$, all $f_x$ are positive. There is no boundary-edge correction, since we used only whole lines.

Combining the two bounds gives
$$
\begin{aligned}
 n/351
 &\ge \sum_i p_i\{d_i-5+2d_it_i-(5+b_i)t_i^2\}\\
 &=\sum_i p_i d_i-5+\sum_i h_i d_i^2-
            \frac{(\sum_i h_i d_i)^2}{\sum_i h_i}=:F(p).
\end{aligned}
$$
In the expansion the constant and linear adjacency terms are $\sum_x D_x(1+2t_i)$. The final variance term is $\min_u\sum_i h_i(d_i-u)^2$, so $F$ is concave in $p$.

The feasible region uses $p\ge0$, $\sum p_i=1$, the cut of §7 and the two lower bounds on $w$. The verifier solves every choice of six active inequalities from the nine along with the normalization, using rational elimination. It discards singular systems, infeasible intersections and duplicates. The only unbounded direction is increasing $w$, which has no effect on $p$. Equivalently, subdivide the compact feasible $p$ polytope according to which of the two rows attains the maximum. Every vertex of each such cell lifts to a vertex of the lower boundary, because the chosen row is tight there and remains tight in any convex decomposition. Thus the finite vertex check suffices first for $F>0$ and then for both lower bounds. For the product, $\log F(p)+\log w$ is concave where both factors are positive.

The 84 active sets give 10 distinct feasible vertices. The exact minima are
$$
  n\ \ge\ \min 351 F(p)=\frac{67275}{77},\qquad
  m\ \ge\ \min 117 w F(p)=\frac{75396321}{54487}.
$$
For the second minimum the relaxed proportions are $p_2=11/23,p_6=12/23$, all others zero, $w=77/23$. This is an optimizer of the inequalities only. It supplies no octagon. Integer rounding gives the stated 874 and 1,384.

## Scope

The disjointness and three-group arguments in this note apply without a bound on the global rank. The pencil exclusion and the counting argument use $d_x\le16$ for every point. For the numerical conclusions they also use $N\ne\varnothing$, guaranteed at $r=28$ by M. These conditions do not follow here at higher ranks. The argument has no upper bound on marks below 1,384 and does not exclude all cases of rank 28.

