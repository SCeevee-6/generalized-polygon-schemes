# At least 256 marked lines at rank 28

**Theorem.** In a generalized octagon of order $(2,4)$ with binary opposition rank $28$, at least **256 distinct lines** are marked. A line is marked if at one of its points there is a distance-two parent through this line with at most four trace words among its 64 opposite descendants.

This uses the existence of a marked line proved in GO24-rank28-windows.md. The strengthening here uses incidence girth, local projection ranks, and the distinction between internal and cross pairings. Throughout, R denotes signed/GO24-opposition-rank.md and S denotes signed/GO24-signed-transport.md. Write $s_U$ for a line neighborhood rank and $d_z$ for the rank of a point two-ball. By R we have $s_U\le10$, $d_z\le16$.

## 1. A set of lines closed under a local condition

Use the following subset $\mathcal L$ of the lines.

* Include all lines with rank at most eight or rank ten.
* Include a rank-nine line if some flag on it has a repeat, meaning two sign coordinates in a group agree up to sign on the whole branch. By S, section 7, all three flags on such a line have a repeat.

In particular any flag with a repeat lies on a member. A line outside $\mathcal L$ has rank nine and no repeats at any flag. A rank-ten line has all three flags fully paired, meaning every group at the flag has all its frequencies doubled. This follows by the evaluation rank bound and S, section 4.

For clarity, for distinct lines $D,U$ at $z$, write $D=\{z,h,h'\}$. The $D$ group at $(z,U)$ consists of the four signs at $h$ off $D$ and the four at $h'$ off $D$, evaluated on the 128 leaves three steps from $z$ through $U$. They are the two halves of that group. Each half contributes four frequencies of the group in the notation of S. Products are unchanged on siblings.

A witness at $h$ through $z$ gives a repeat at $(z,U)$, where $U$ is the line after $z$ toward the witnessing parent. Indeed the mean on that parent is $\pm1$ and on its sibling is the same by the parent sibling identity $MTg=Tg$ in thin/trace_upper_bound.md. The two sets of 64 descendants are exactly the 128 leaves in question. Hence $\mathcal L$ is nonempty.

A link involving $z$ on $D$ gives an internal repeat in the $D$ group at **every** $(z,U)$ with $U\ne D$. The relation says a within-half pair sum belongs to $W_z$, the closed neighborhood span, which evaluates to constants on each branch. Thus $z$ belongs to at least four lines in $\mathcal L$ in this situation. A line of rank at most eight gives such a link at each of its three points by R, section 3.

### A second repeat from an individual one

We need the following fact when $s_D=9$. If a pair in the $D$ group at $(z,U)$ repeats, then $D$ is marked and another line $U'\ne D,U$ through $z$ belongs to $\mathcal L$.

**Internal pair.** A within-half repeat witnesses $D$ by definition. Write $e$ for that pair at $h$. The conditional trace product on every outward line of every parent in this direction equals its parent mean. To recall why, the lines in every other direction off $e$ have fibers meeting the witnessing parent by independence. Their correlations, if nonzero, can therefore only be the same sign as on the witness. Their total mean is zero, so all of them vanish. The projection equation of thin/trace_gap.md now gives $r_{e,D}=m_{e,D}$ as in three_lines.md. Each parent mean is $0$ or $\pm1$. Sibling means agree, and the four means, one per middle line through $z$ off $D$, sum to zero by $GTg=0$ in thin/trace_upper_bound.md. Since one is nonzero, another gives an internal repeat too.

**Cross pair.** On the sector of $D$ at $z$ write $j$ for the first line label, $u_h,u_{h'}$ for the two trace classes. As in R, section 4, any cross product has mean zero conditional on $(u_h,u_{h'})$. Indeed the sixteen products of one sign from each side sum individually to zero on this sector and are the first product times the sixteen class characters, up to signs. Fourier inversion gives the conditional assertion.

The two-dimensional relation space on $D$ projects with rank at least one to the matching space at $z$. Otherwise the two independent relations would both be between $h,h'$, projecting isomorphically at each. At $h$ all pair sums in the half from $h'$ would then be in $W_h$, so all four coordinates of this half would agree up to signs on any branch off $D$. This contradicts the multiplicity bound two of S, section 4.

If the projection at $z$ has rank two, the classes determine $j$, so every cross mean vanishes at each label, excluding the repeat. If it has rank one, its kernel gives a link between $h,h'$, marking $D$. The other relation determines a balanced bit of $j$ from the two classes. On the union of the two labels with a specified bit, the cross product has mean zero. A constant sign on one whole label therefore forces the opposite sign on the other label, since both have size 128. This gives the second repeat. This proof does not infer a witness from a cross product alone.

## 2. Point degrees

Take the incidence graph consisting of the lines in $\mathcal L$ and all their points. Write $j_z$ for a point's degree in this graph.

**Minimum degree two.** Suppose only $U$ through $z$ belongs to $\mathcal L$. It cannot have rank at most eight by the link argument. Its flag has a repeat, and the group $D$ supplying that repeat must have rank nine since $D$ lies outside $\mathcal L$. The second-repeat result gives another member through $z$, a contradiction.

**At degree two the other three lines are all marked.** Let $U,V$ be the two members through $z$. Neither can have rank at most eight, and there is no link involving $z$ on any line. If one has rank ten the flag there is fully paired. Otherwise both have rank nine. If either flag has evaluation rank three, it is fully paired by S, sections 4 and 7.

It remains to rule out evaluation rank four at both rank-nine flags in this last case. At $(z,U)$ choose a repeated group $D$. It cannot be $V$, since the second-repeat result would require a third member through $z$. Thus $D$ lies outside $\mathcal L$. In $Q=R_z/W_z$ use the three-spaces $J_D,J_U$ of R and S. Each list of eight frequencies before quotienting fills its three-space without repetition. In fact a within-half equality modulo $W_z$ gives a link involving $z$, and a cross equality would be an odd relation, excluded in R, section 3. At $(z,U)$ evaluation is injective on $Q/J_U$, since $4=e(z,U)\le d_z-12\le4$. Hence a repeated pair in the $D$ group gives a nonzero vector of $J_D\cap J_U$. Conversely this vector identifies two frequencies of the $U$ group modulo $J_D$, forcing a repeat at $(z,D)$ even before evaluation, a contradiction.

Thus in every degree-two case at least one of $(z,U),(z,V)$ is fully paired. For each of the three remaining lines $D$ its group at that flag has a repeat. Each such $D$ has rank nine, so the internal or cross argument in section 1 marks it.

**At degree two both members have rank ten and each of their other points has degree five.** The fully paired flag just obtained, say at $U$, has a repeat from the $V$ group. Thus $s_V\ne9$ by the second-repeat result. It must be ten, so it too has a fully paired flag at $z$. Interchanging the roles gives $s_U=10$.

Consider the repeat in the $V$ group at $(z,U)$. An internal repeat gives a third member through $z$, since the internal argument in section 1 applies without a rank assumption. Thus it is a cross repeat. The unique nonzero relation on $V$ must omit $z$, since a nonzero projection at $z$ would determine a balanced bit of the first label, and the same cross-mean cancellation of section 1 would give a third member. Hence the other two points on $V$ are linked to each other. Each of them has all four other lines in $\mathcal L$ by the link argument, in addition to $V$. The same holds on $U$. This proves the assertion. Both $U,V$ are marked by their links, so at degree two **all five** lines through the point are marked.

**At degree three with no rank-ten line, at least three incident lines are marked.** Indeed there is no link involving $z$ on any line. Every incident line then has rank nine. If a member $U$ were unmarked, S, section 6, gives $J_D\cap J_U=0$ at $z$ for every other line $D$. If $e(z,U)=4$, all four groups at the flag have no repeats since the quotient evaluation is injective and the eight frequencies of each group in $J_D$ are distinct. This contradicts membership. If $e(z,U)=3$, all four groups at this flag are fully paired. The two lines outside $\mathcal L$ then each supply a repeat and are marked, by section 1. The two other members likewise supply repeats, so all four lines off $U$ are marked.

**Other points with no rank-ten line.** Each point of the graph has at least one mark in this case. Otherwise the five lines are all unmarked of rank nine, and all groups inject on every other branch by the three-bit argument in GO24-rank28-windows.md, section 2. That leaves no member at the point.

## 3. Counting marked incidences at points with rank-ten lines

If $z$ has a rank-ten line, every unmarked line there has rank ten. Indeed ranks below nine force links, and an unmarked rank-nine line would exclude any rank-ten line by S, section 6. Thus with $k$ unmarked lines at this point, there are $5-k$ marked incidences.

For $k\ge2$ each of those $k$ lines $D$ has two other points whose only rank-ten line is $D$. To prove this, at $z$ the group from $D$ at the flag of another rank-ten line is fully paired and therefore completely cross paired, since $D$ is unmarked. The unique relation on $D$ involves all three points, as a link marks a line. The balanced bit argument for cross products in section 1 gives the same pairing with all signs reversed at the other label in the bit. By agreement of complete cross pairings in S, section 3, neither other sector can have any complete cross pairing. For otherwise a pairing there would have to send two different labels to the same label. In particular neither other point can have another rank-ten line, which would force exactly such a complete cross pairing.

These $2k$ other points are distinct for a fixed $z$ and disjoint between distinct such $z$. Each has just one rank-ten line, and on it at most one point has another rank-ten line. All $2k$ points are in the graph and have four marked incidences. For the count transfer half an incidence from each of them to $z$. Then $z$ has weight $5-k+k=5$ and each contributing point retains $7/2$. Neither a contributing point nor a receiving point can have degree two by section 2, which gave two marked rank-ten lines there and no unmarked lines. All remaining points with rank-ten lines have at least four marks unless they have already been counted in this transfer.

Write $n$ for the number of points of the graph, $\bar d$ for their average degree there, and $m$ for the number of marked lines in the octagon. The resulting weights are at least $5,3,1,1$ at degrees $2,3,4,5$ respectively. Summing weights and using the fact that a line has only three points gives
$$
                       3m\ge n\max(1,9-2\bar d).                     \tag{1}
$$
Moreover if $n_i$ counts the points of degree $i$, then $4n_2\le5n_5$. Indeed a degree-two point has four degree-five neighbors along its two members, and a degree-five point meets at most one such neighbor on each member by the degree-two result. Hence
$$
         n(\bar d-3)=-n_2+n_4+2n_5\ge0,                            \tag{2}
$$
with equality only when every degree is three.

## 4. The girth count

We give the expansion argument since the degrees on the point side can differ. Write $\bar d$ for the average point degree. Choose a uniform incident point-line edge in the graph. On the point side of this edge count the starting point and all extensions by $2,4,6$ incidence steps that never immediately reverse, avoiding this initial edge at the first step. On the line side count all extensions by $1,3,5,7$ steps under the same rule. All counted points are distinct by incidence girth at least sixteen. Paths from opposite sides meeting would make a cycle of length at most $6+1+7=14$. The same-side bound is at most fourteen too.

For the expected counts, a random walk using the available edges uniformly at each step preserves the uniform distribution on oriented edges in the current direction. Indeed each possible incoming edge at a vertex of degree $j$ contributes probability $1/(j-1)$ to each different outgoing choice, summing to one for a fixed outgoing edge. At a point the expected log of the number of choices is
$$
 \frac{\sum_z j_z\log(j_z-1)}{n\bar d}\ge\log(\bar d-1),
$$
by convexity of $t\log(t-1)$ on $[2,\infty)$, whose second derivative is $(t-2)/(t-1)^2$. At a line the number of choices is two. For each starting edge the expected product of the numbers of choices is the number of paths, since a path has probability the reciprocal of that product. Applying Jensen's inequality to the exponential after averaging over starting edges bounds the mean count below by the product of the corresponding geometric means. Thus
$$
                    n\ge 3\sum_{i=0}^3 [2(\bar d-1)]^i .             \tag{3}
$$

If $\bar d\ge4$, (1) and (3) give $m\ge1+6+36+216=259$. Otherwise put $z=\bar d-3\in[0,1]$. Then
$$
 m\ge (3-2z)\sum_{i=0}^3(4+2z)^i
      =255+z(172-72z-80z^2-16z^3)\ge255+4z .
$$
Thus $m\ge256$ unless $\bar d=3$ and $n=255$.

## 5. The cubic equality case

By (2) this case is cubic on both sides. The edge count gives 255 lines as well. The incidence graph has girth at least sixteen, and the point graph using only these lines has spheres of sizes $1,6,24,96$ through distance three. For a fixed root, the $96\cdot4=384$ outward point steps reach points at distance four, since a shorter path would violate girth. Each distance-four point can receive at most three such steps, one through each incident line. Indeed two different predecessors on one line would give two paths of length seven to that line in the incidence graph. The 128 points remaining must therefore all occur at distance four, each with exactly three predecessors. This works at every root.

The resulting intersection array is $\{6,4,4,4\,;\,1,1,1,3\}$. The distance recurrence for the adjacency matrix gives possible eigenvalues from the quotient
$$
 \begin{pmatrix}
 0&6&0&0&0\\
 1&1&4&0&0\\
 0&1&1&4&0\\
 0&0&1&1&4\\
 0&0&0&3&3
 \end{pmatrix},
$$
since the five distance matrices span an adjacency-invariant space containing the identity. Its characteristic polynomial is $(t-6)(t-1)(t+3)((t-1)^2-8)$. The multiplicity of 6 is one by connectivity. Write $a,b,c,c$ for those of $1,-3,1+\sqrt8,1-\sqrt8$ respectively, using conjugacy. The traces of powers zero, one and two give
$$
     1+a+b+2c=255,\quad 6+a-3b+2c=0,\quad 36+a+9b+18c=1530.
$$
Thus $(a,b,c)=(99,65,45)$. The third power trace would be $216+99-27\cdot65+50\cdot45=810$. But every vertex lies in three triangles and no others by girth, so the trace is $255\cdot6=1530$. This excludes equality and proves the bound.

The finite arithmetic in sections 3 through 5 is checked by check_marked.py. The theorem supplies a necessary condition at rank 28. It does not force two witnessed directions at one high point, or exclude the higher ranks.
