# Recognition at binary opposition rank 26 for GO(2,4)

## Statement

Let $\mathcal O$ be a generalized octagon of order $(2,4)$. Let $P_{xy}=1$ when $x,y$ are opposite points, and zero otherwise. Put $r=\operatorname{rank}_{\mathbb F_2}P$. Write $d_x$ for the binary rank of the rows at distance at most two from $x$, and $s_U$ for the rank of the rows at distance at most one from line $U$. Distances use the point graph.

**Theorem.** If $d_x\le15$ at every point, then $\mathcal O$ is Ree–Tits. In particular,
$$
    \mathcal O\cong O(2)\quad\Longleftrightarrow\quad r=26.
$$
Any second octagon must have a ball of rank at least 16 and $r\ge28$.

This strengthens the marked-line bound in GO24-opposition-rank.md, referred to as the rank note. It covers every number of marks. It does not exclude higher ranks. The other dependencies are three_lines.md and the [go24-uniqueness branch at 727b4a4](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac). The rank note, its checks and the three-line argument are included with this note.

## 1. Inputs

Here are the precise facts used from the preceding arguments.

* The binary row space carries the nondegenerate alternating form $[p_x,p_y]=P_{xy}$ on point rows. Denote by $W_x,T_x,S_U$ the spans for the radius-one ball, radius-two ball and line neighborhood, respectively. Put $R_x=\operatorname{rad}(T_x)$ and $H_U^x=S_U\cap R_x$ for $x\in U$. By sections 1–3 of the rank note,
$$
  \dim W_x=5,\quad \dim R_x=d_x-4,\quad \dim H_U^x=s_U-1,\qquad
            s_U+6\le d_x\le r/2+2 .
$$
  The subspace $W_x$ lies in $H_U^x$. In particular $s_U\le9$ under our hypothesis.
* Let $\mathcal L_U$ be the joint relations on the three pencils off $U$ modulo the two-dimensional span of $U$. Each pencil contributes a subset of its four directions modulo complementation. Every relation uses even subsets at all three points, giving three two-dimensional coordinate spaces, and $\dim\mathcal L_U=11-s_U$. No relation is supported on just one point.
* For $U=\{x,a,b\}$ the sector at $x$ consists of the 512 points reached in three steps off $U$ from $x$. On this sector the other two points $a,b$ are opposite the observer. Each has four signs off $U$ indicating which neighbor of the corresponding line is nearer the observer. Their product is fixed at each root. Modulo simultaneous negation, each set of four signs gives a class $u_a$ or $u_b$ in an affine plane of four points. Ratios to the first sign give the four characters, up to constants. The first direction $j$ at $x$ is also a four-valued label, and the even subsets at $x$ give its affine functions. A relation gives the corresponding affine equation in $j,u_a,u_b$. Each single sign at $a$ times a single sign at $b$ has mean zero on this sector, by the real inner-product calculation in section 3 of the rank note.
* We call the pair $x,a$ on $U$ linked if there is a nonzero relation omitting $b$. Equivalently $W_x\cap W_a$ is larger than the span of $U$. This forces a product of two signs at $x$ to be a function of the first direction throughout the sector of $a$, and conversely with the two points interchanged. Here and below a link only asserts these implications on those particular sectors.
* At a root $x$ a matching in direction $U$ is witnessed if a nontrivial product of two signs off $U$ is constant on the 64 opposite descendants of some distance-two parent through $U$. A direction is unwitnessed if there is no such product. Equivalently on **each** such parent the four-sign classes span their affine plane. A link at $x$ in direction $U$ gives a witness there.

We recall the activity facts from the branch. For points $x,h$ at distance three the four-by-four sign matrix has rows and columns indexed by the directions off the path at the two ends. A row pair is active if equal up to sign. The active row pairs are empty, a matching, or all six pairs, and the same type holds on transposition. The normalized signed correlation for a pair off the inward direction at $x$ is the mean of its sign product on the eight outward neighbors of $h$ relative to $x$. It is $0$ or $\pm1$. It agrees at siblings $h,h'$ by thin/apartment_trace_counts.md. In particular at the same two siblings the type is the same. This works at either end by transposition.

Call $x$ high if some apartment entry at $x$ exceeds 20. At a high point there are at least four unwitnessed directions, at most two lines admitting partitions and at least four directions with some varying signed correlation among the children of a parent. These are the one-parent and three-line conclusions of three_lines.md and the variance gap of thin/trace_gap.md. A partition here consists of balanced signs on the four directions at each point off the line, with product one on the three first directions of every opposite line.

At a point that is not high we use the following local consequences of thin/trace_upper_bound.md. For each pair $e$ and each direction $U$ off $e$, its signed correlation is constant on the sixteen distance-three descendants of any middle line $F$ reached through $U$. For fixed first neighbor the four resulting numbers, one per $F$, sum to zero. In particular a given pair is active on an even number of these four lines. Any activity there gives a witness. A pair active anywhere in one direction cannot be active in another direction, since parents from different directions can occur together at an opposite, which would give an entry above 20. Thus matching edges used in distinct directions are disjoint as sets of pairs in the pencil. These statements require only the hypothesis at that point.

## 2. A test at one line

Assume $d_x\le15$ everywhere. Fix $U=\{x,y,z\}$ with $s_U=9$. All three incident points have ball rank 15. We describe the line with $x$ as the reference point, and may change the reference cyclically.

Use the three orthonormal lists $\mathcal B_x,\mathcal B_y,\mathcal B_z$ of length 32 from section 1 of the rank note, with spans $E_x,E_y,E_z$ and orthogonal projections $\Pi_x,\Pi_y,\Pi_z$. Every cross inner product has absolute value $1/8$. The list at $x$ consists of four groups, indexed by $D=\{x,a,b\}\ne U$ through $x$. A group has two halves, one for $a$ and one for $b$. Its coordinates are indexed by choosing an outward line at $a$ or $b$, with a fixed choice $c$ of one of its two further points. The unit vector for this coordinate is the normalized difference of those two points in the real representation.

The 64 vectors of the other lists correspond to sibling pairs among the 128 points $B_U(x)$ reached in three steps from $x$ through $U$. A representative $h$ gives the projected row in $E_x$, with coordinates
$$
                           \pm (-1)^{[p_c,p_h]}/8
$$
up to a common sign. As in the rank note, within each group the ratios are characters up to constants of the three bits $\lambda(h)$ obtained by evaluating a basis of $R_x/H_U^x$. The values of $H_U^x$ are constant here. Sibling equality of the bits follows from $R_x$ annihilating the parent in $T_x$. The occurring values of $\lambda$ affinely span all of $\mathbb F_2^3$, since otherwise the two-variable contradiction of section 2 of the rank note applies. On **each** side $y,z$ at least four values occur, since each value contributes at most four dimensions and the projection has rank at least 16.

More explicitly, the eight signs of a group $D$, before division by eight, have the form
$$
              \epsilon_D(h)\, c_i\,(-1)^{f_i\cdot\lambda(h)},\qquad i=1,\ldots,8 ,
$$
where $c_i=\pm1$ are fixed and $f_i$ are frequencies in the three-dimensional binary dual space. The two halves are each an affine list $t,t+p,t+q,t+p+q$, by fixed parity on the four signs. The common sign $\epsilon_D$ can be taken to be the first sign. Call a group repeated if a frequency occurs at least twice. For a line of rank 9 call it split if at some choice of reference point none of the four groups is repeated. This use of “split” refers to the real spaces of the line, independently of the midpoint test in the repository.

### Split lines

Here we detail the exact hypothesis needed for the projection argument of section 4 of the rank note. If every group uses all eight frequencies, its signed eight-vectors at distinct values of $\lambda$ are orthogonal. At the same $\lambda$ the product of the four common signs reverses between the $y$ and $z$ sides. Indeed adding one chosen row from each group to a row through $y$ at distance two gives an element of $R_x$, and the last row distinguishes the sides. Consequently for $b_y\in\mathcal B_y,b_z\in\mathcal B_z$ their projected inner product is zero for distinct values and $\pm1/4$ for equal values.

The residual cross inner products have magnitude at least $1/8$. Bessel's inequality applied to $(I-\Pi_x)b_y$ gives a sum of 32 squares at most $1/2$, forcing equality. Thus the residual belongs to $E_z$, and conversely. The residual span from $E_y$ has dimension at least 16 and is contained in $E_z\cap E_x^\perp$ of dimension at most 16. All nonzero singular values of the residual projections are therefore one. The shared residual 16-space already exhausts the squared cross Gram norm 16. The other two projected spaces in $E_x$ are mutually orthogonal of dimension 16 each. In particular the three spaces have the form
$$
 E_x=M_{xy}\oplus M_{xz},\quad E_y=M_{xy}\oplus M_{yz},\quad
 E_z=M_{xz}\oplus M_{yz}
$$
with the three $M$ spaces mutually orthogonal. It follows that the combined 64-by-32 cross matrix at **every** reference point has orthonormal columns. Repeated frequencies are impossible at any of them.

### A repeat at one point tests both others

A frequency of multiplicity $m$ gives $m$ unit basis vectors with identical projections up to sign onto each of the other two spaces, with the same choice of sign on both sides. After aligning them the norm squared of the projection of their normalized sum is $m/2$, so $m\le2$. When $m=2$ their sum belongs to both spaces and their difference is orthogonal to both.

Suppose $U$ is not split. At reference $x$ choose a repeated pair in the list at $y$, which exists by definition applied with $y$ as reference. For one member $b_y$ of that pair and **all** $b_z$,
$$
             \langle\Pi_x b_y,\Pi_x b_z\rangle
                =\langle b_y,b_z\rangle=\pm1/8 .                        \tag{5}
$$
The sum and difference observation proves the equality. Put
$$
 A_D(d)=\sum_{i=1}^8(-1)^{f_i\cdot d},\qquad
 C_D=\sum_{d\ne0}|A_D(d)| .
$$
Multiplying (5) by 64 expresses $\pm8$ as the sum of the four $A_D(d)$ times group signs, at $d=\lambda(b_y)+\lambda(b_z)$. The value $d=0$ is impossible, since a sum of four signed eights is divisible by 16. The $z$ side gives at least four distinct values of $d$. Therefore
$$
                             \sum_{D\ne U} C_D\ge32 .                    \tag{6}
$$

Two elementary Fourier counts will be useful. If the two halves in a group have the same direction subspace in the frequency plane or line, then $C_D\le8$. If the two halves have disjoint frequency supports, then $C_D\le8j_D$ where $j_D$ counts halves with an internal repeat. When $C_D=16$ in this latter case its nonzero absolute terms away from zero are exactly four fours. To check the counts, each half contributes four up to sign on the annihilator of its direction subspace and zero elsewhere. A plane gives one nonzero argument besides zero and a line gives three. Coinciding direction subspaces give either the same plane twice, two parallel planes, or two disjoint parallel lines, by the multiplicity limit. A repeated line disjoint from a plane has direction in the plane, and the two contributions cancel on the common nonzero annihilator. Two nonparallel disjoint lines also cancel on their common nonzero annihilator. This gives the stated counts. The checker enumerates all possible affine lists as a separate check.

## 3. Propagating a split line

We say a point $x$ is unlinked on $D$ if it has no link there with either other point. A link between the other two is still allowed. For $D=\{x,a,b\}$, if $x$ is unlinked on $D$, then $s_D=9$ and the relation projections to $a,b$ are isomorphisms. Indeed either kernel would give a link with $x$, and the relation dimension is at least two. On the sector at $x$ we can therefore write
$$
                        u_b=L u_a+M j+e
$$
where $L$ is invertible. We do not need $M$ invertible here. The two halves of the $D$ group have the same direction subspace when restricted to any one first direction at $x$. This also follows algebraically because the even sums in the two halves generate the same subspace modulo $W_x$. Thus $C_D$ in such a restriction is at most eight. More precisely its terms away from zero are either all zero or a single term of absolute value eight. This follows by adding the two affine lists with common direction subspace, including the parallel-line case.

Suppose now $U$ is split. At each $x\in U$ and every other $D$ through $x$, $x$ is unlinked on $D$. A link involving $a$ and $x$ would give a constant pair product at $a$ throughout $B_U(x)$, which is a repeat. The same holds for $b$ and $x$.

Work modulo $W_x$ and set
$$
                        J_D=H_D^x/W_x\ \subset R_x/W_x .
$$
At $x$ the ambient quotient has dimension six and each $J_D$ for a rank-nine line has dimension three. The pairwise sums of the eight coordinate rows in the $D$ group generate $J_D$, since membership in $H_D^x$ requires even total size in that group and $S_D$ is generated by that group and $W_x$. The group uses eight distinct frequencies on $B_U(x)$, so $J_D$ maps onto the three-dimensional quotient by $J_U$. Thus $J_D\cap J_U=0$. Interchanging $D$ and $U$, the map from $J_U$ into the quotient by $J_D$ is likewise injective. In the $U$ group evaluated on $B_D(x)$, equal frequencies therefore correspond exactly to equal coordinate rows modulo $W_x$. The two halves are disjoint because a coincidence between halves would give an odd relation.

If $x$ is unlinked on $U$, there are no coincidences within the halves either. If $D$ were not split, (6) at $x$ for $D$ would require at least 32, but the $U$ group contributes zero and each of the other three contributes at most eight. Hence $D$ is split.

We must also consider a point $y$ on the split line $U$ having a link to exactly one of its other points. Work at $y$ and take any other $D$ through it. The same injectivity just proved shows that the $U$ group on $B_D(y)$ has one repeated half and one unrepeated half, with disjoint supports. A link with the corresponding point is exactly a pair sum in $W_y$, and multiplicity four is impossible. Thus $D$ is not split. But the $U$ group has two terms of absolute value four away from zero, and no other nonzero terms there. Each of the three other groups has at most one term of absolute value eight since $y$ is unlinked on their lines. The equation for (5) can hold only at those at most three arguments where one of these latter terms is nonzero. It requires at least four arguments. This contradiction excludes the point $y$.

Consequently a split line with even one unlinked point has no links at all. It gives split lines on every other direction at each of its points, each with an unlinked point. Connectivity now propagates splitting throughout the octagon.

In that case we get recognition. To justify using the agreement argument of the rank note without its unmarked-line hypothesis, fix $x\in U$. The 32 rows of either opposite list project onto $E_x$ with rank 16. The four-sign product rule and orthogonality of the projected spaces show the two sides have disjoint $\lambda$ supports. Each side has exactly four values, with four independent sign patterns up to negation at each value. Those four patterns of one parity are orthogonal, so the projection of squared length $1/2$ occurs twice up to sign for each pattern. Thus the rows of $\mathcal B_x$ are themselves paired by applying this argument at $y$. In such a pair the projections onto $E_y$ agree up to sign and those onto $E_z$ agree with the opposite sign, by the orthogonal splitting of the three spaces.

As in section 5 of the rank note, the pair lies in one group $D=\{x,a,b\}$, since a product of two different group signs varies across the four independent patterns. Its two members cannot be in the same half. Indeed their product would take opposite constant signs on the two halves of $B_U(x)$, in violation of the equal parent means on the two points of $U-\{x\}$ at root $a$ or $b$. This last equality is the sibling identity $MTg=Tg$ in thin/trace_upper_bound.md, valid before imposing its upper bound, by evaluating $(C-I)^2g=16g$ at distance two. Thus we have the required bijection between four coordinates at $a$ and four at $b$. Every unmatched product has zero mean after multiplication by the sign distinguishing the sides, by orthogonality of the columns. The label argument in section 5 of the rank note now gives all sibling agreements at every line. In particular two opposite lines have all six forks, which forces Ree–Tits.

## 4. Looking from the other end of an unwitnessed direction

Suppose there is a second octagon with all $d_x\le15$. By the branch upper-bound criterion there is a high point $x$. Let $\mathcal F$ be its set of unwitnessed directions, of size at least four. For $U=\{x,a,b\}\in\mathcal F$ there is no link at $x$. Hence the projections of $\mathcal L_U$ onto the coordinates at $a,b$ are injective. Since the dimension is at least two, it equals two, both projections are isomorphisms and $s_U=9$. Section 3 excludes a split line here.

We prove that each of $a,b$ is not high, has at least three witnessed matchings outside $U$, and has at least one link outside $U$. Use $a$ as reference at $U$, writing $J_D=H_D^a/W_a$ now. For **every** other $D$ through $a$ we claim
$$
                               J_D\cap J_U=0.                             \tag{7}
$$
Consider the $a$ sector of $U$ with classes $u_x,u_b$ and first label $j$. The two relations determine $j$ from $(u_x,u_b)$ by the isomorphism at $a$. Let $\rho$ be the product of the first signs at $x,b$. All sixteen products of $\rho$ by characters of $(u_x,u_b)$ have mean zero, since they are the single-sign products of section 1 up to constant signs. By Fourier inversion, at each occurring pair of classes the two values of $\rho$ occur equally often. This remains true after fixing $j=D$ since the classes determine $j$.

On $B_D(a)$, $u_x$ spans the affine plane by the unwitnessed hypothesis at $x$. Thus the two bits of $u_x$ and the bit of $\rho$ are independent modulo constants as binary functions there. These three functions belong to $J_U$ under evaluation modulo constants. They exhaust its dimension. Since $H_D^a$ evaluates to constants on $B_D(a)$, this proves (7), even if $s_D<9$.

In the grouping at $a$ relative to $U$, repeats in the $D$ group are therefore precisely the equalities of its coordinate rows modulo $W_a$. Indeed the pair sum is in $H_D^a$, and being constant on $B_U(a)$ means its frequency vanishes, since $\lambda$ spans affinely. Apply (7). The halves have disjoint supports, as an equality across them would give an odd relation on $D$. An internal repeat in the half at $c\in D-\{a\}$ gives a link $a,c$ and hence a witnessed matching at $a$ in direction $D$.

Let $m$ be the number of other lines at $a$ having such an internal repeat. By (6) and the disjoint-support count $m\ge2$. We show $m=2$ is impossible. If there are just two such groups, both must have $C_D=16$ and the total is exactly 32. For the fixed duplicated row used in (5) there are exactly four values of $\lambda$ on the other side, and on each corresponding difference both groups contribute terms of absolute value four. At each value the group sign patterns there span four dimensions, since the projection has rank at least 16. But two signed fours have sum of absolute value eight only if their signs agree. This fixes a ratio between two group signs across all these patterns, leaving dimension at most three. This contradiction proves $m\ge3$.

Consequently $a$ is not high and the same holds for $b$. At either of them at most **one** matching can be active anywhere in direction $U$. In fact two matchings of the same color would leave room for only two disjoint matchings of other colors, whereas we have at least three. To check this, take the color to be 0 and remove the pairs $12,34,13,24$. Every available matching of another color must use $14$ or $23$. This proves the assertion, including the exclusion of a full six-pair slot.

## 5. Returning to the high point

Take distinct $U=\{x,a,b\}$ and $V=\{x,d,e\}$ in $\mathcal F$. Choose a link from $a$ to $c$ on some line different from $U$, supplied by section 4. At root $c$, a sign product is fixed by the first direction throughout the sector of $a$ off their common line. In particular on the path
$$
                              c,\ a,\ x,\ d
$$
the distance-three matrix at $c,d$ has activity. Indeed each outer neighbor of $d$ relative to $c$ is reached through $a$ with first direction $U$ there. Transposition gives activity at $d,c$. Since $d$ is not high, this means the direction $V$ at $d$ is active through $x$ on middle line $U$.

Hold $V,d$ fixed and vary $U$ through $\mathcal F-\{V\}$. By section 4 only one matching can be used in direction $V$ at $d$. It occurs on at least three of the four middle lines through $x$, hence on all four by evenness. By symmetry this holds for **both** points other than $x$ of **every** line in $\mathcal F$, on the side through $x$.

There are now two possibilities for $U=\{x,a,b\}\in\mathcal F$.

1. **There is a link between $a,b$.** Then at $a$ the same unique matching in direction $U$ is also active on every middle line through $b$. Its character is determined by the first direction on each of the two sectors at $x,b$, by the constant nonzero signed correlations. Thus $U$ admits a partition. Explicitly the two sign functions at $x,b$ are balanced by their zero sums over four middle lines. On an exterior line their product is the multiplier of the character under the edge move, which is the balanced sign distinguishing the two directions of its pair at $a$ from the other two.
2. **There is no such link.** Then all projections of $\mathcal L_U$ are isomorphisms. In the sector at $b$ the classes $u_a,u_x$ are related by an invertible affine map for fixed first direction. On the descendants of each distance-two parent from $x$ through $b$, $u_x$ spans its affine plane, hence so does $u_a$. At $a$, which is not high, there can therefore be no activity on any middle line through $b$ in direction $U$, since activity would fix a character on those descendants. For every path $a,b,c,h$ of this form the matrix at $a,h$ is empty. Viewed from $h$, the points $a,x$ are siblings at distance three. Sibling equality and transposition give emptiness at $x,h$. Interchanging $a,b$ proves that the **entire direction $U$ at $x$ is empty**.

At a high point at least four directions exhibit variation, so at most one can be empty. At least three of the four or more members of $\mathcal F$ must therefore admit partitions. This contradicts the three-line theorem. It proves recognition under the radius-two rank bound.

The global conclusion follows from $2d_x-4\le r$, the evenness of the rank of an alternating form, and the classical rank computation in the rank note.

## Verification and limitation

The finite Fourier and matching cases in this proof can be checked by running the standard-library script check_rank26.py. The rank note gives the model and branch checks. In the accompanying copy of the rank note, the sentence on sibling equality of the quotient variables uses $R_x$ in place of $T_x$. It is the radical that vanishes on a distance-two parent. The quotient argument only uses that radical.

The first step that fails for a ball of rank 16 is the dimension restriction. A line of rank 10 can then have only one relation. Even on a line of rank 9 the quotient in section 2 can have dimension four, and eight distinct frequencies need no longer exhaust its characters. This proof gives no universal upper bound of 15 for the ball ranks.

