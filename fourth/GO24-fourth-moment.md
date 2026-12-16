# A fourth-degree identity for generalized octagons of order (2,4)

Distances are point distances. Write $C$ for point adjacency, $A_j$ for distance $j$ and $P=A_4\bmod 2$. This argument applies at every binary opposition rank. The only local inputs beyond the intersection array are the sign rules, the three activity types and the apartment-count formula from [apartment trace counts](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/thin/apartment_trace_counts.md) and [uniform trace parity](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/thin/uniform_trace_parity.md). For the rank inequality use [opposition rank, §7](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/dbca76822b6768d4e0340079b05f5d06701e2a51/signed/GO24-opposition-rank.md).

## 1. Statement

For ordered pairs $(x,h)$ with $d(x,h)=3$ let $F$ count the full pairs and $E$ the empty pairs. Let $K$ be the binary indicator matrix of the empty pairs, extended by zero to other distances. For each of the ten unordered direction pairs $e$ at $x$, let $a_{x,e}$ count the distance-three points where that pair is active. The slots in this count are points, including both siblings. Then
$$
 \boxed{\|\mathcal D\|^2=3456(2F-E)}
$$
for a real symmetric traceless fourth-order tensor $\mathcal D$ defined below. Consequently the mean of all apartment entries over the octagon is at least 20. If the mean is 20 then

* $a_{x,e}=128$ for every point and every direction pair,
* on each **oriented first step** $x,a$ the number of empty endpoints is twice the number of full endpoints,
* the full endpoints on that step use each of the four trace classes equally often. In particular the number of empty endpoints on a step is divisible by 16.

If $K$ has rank two or four, the mean is strictly greater than 20. In particular at opposition ranks 74, 76 and 78 equality forces $K=0$. At equality, $K=0$ implies that every distance-three pair is single. The calculation does not prove equality or the constancy of the apartment entries.

## 2. Polarization in the real representation

Use vectors $v_p$ in $\mathbb R^{78}$ with Gram matrix $G_{pq}=(-2)^{4-d(p,q)}$. The intersection array gives $G=360E_{-5}$, so $\sum_p v_p v_p^T=360I$. The three vectors of a line sum to zero since the squared norm of their sum is $3\cdot16-6\cdot8=0$. For $u$ in this real space put $\widehat u(p)=\langle u,v_p\rangle$. Products of functions below are pointwise. Put
$$
 A=C^2-25I=-15I+C+A_2,\qquad B(f,g)=f^T A g .
$$
Define the symmetric tensor by the polynomial
$$
 \mathcal D(u,u,u,u)=B(\widehat u^2,\widehat u^2)-4320\|u\|^4 .
$$
For its polarization $3\mathcal D(u,v,w,t)$ sum
$$
 B(\widehat u\widehat v,\widehat w\widehat t)
       -4320\langle u,v\rangle\langle w,t\rangle
$$
over the three pairings $uv|wt,uw|vt,ut|vw$. Norms of tensors are sums of squares of the entries over all **ordered** indices in an orthonormal basis.

For any orthonormal basis $(e_i)$ sum $3\mathcal D(u,u,e_i,e_i)$ over $i$. The first pairing contributes $16\cdot75\cdot360\|u\|^2$ before the Euclidean term since $A\mathbf1=75\mathbf1$. The other two contribute $2\widehat u^T(A\circ G)\widehat u$, where $\circ$ denotes entrywise multiplication. On the $-5$ eigenspace, $A_2=C^2-C-10I$ acts by $20$, so $A\circ G=-240I-8C+4A_2$ acts by $-120$. The total coefficient is
$$
 (16\cdot75-240)360-4320(78+2)=0.
$$
Polarizing in $u$ proves zero trace.

Write $q_a=\widehat v_a^2$ and $Q=G\circ G$. The value $Z_j=B(q_a,q_b)$ depends only on $j=d(a,b)$. Here is the complete arithmetic for those values. With rows ordered by eigenvalues $10,5,1,-3,-5$, the eigenvalues of $I,C,A_2,A_3,A_4$ are the columns of
$$
 R=\begin{pmatrix}
 1&10&80&640&1024\\1&5&10&0&-16\\1&1&-10&-8&16\\
 1&-3&2&16&-16\\1&-5&20&-80&64
 \end{pmatrix}.
$$
The columns follow from $A_2=C^2-C-10I$, $A_3=(C-I)A_2-8C$ and $A_4=J-I-C-A_2-A_3$. Apply $R$ to $(256,64,16,4,1)^T$ to get the eigenvalues $(5760,720,144,144,0)^T$ of $Q$. Those of $QAQ$ are their squares times $(75,0,-24,-16,0)^T$ entrywise. Multiplying the following vector by $R$ gives exactly this last result, so
$$
 Z=(1105920,1437696,1437696,1416960,1416960)^T .
$$
In particular $\mathcal D(v_a,v_a,v_a,v_a)=Z_0-4320\cdot256=0$. If $a,b,c$ form a line, $2\widehat v_a\widehat v_b=q_c-q_a-q_b$. Thus
$$
 B(\widehat v_a\widehat v_b,\widehat v_a\widehat v_b)
      =(3Z_0-2Z_1)/4 .
$$
This gives
$$
 3\mathcal D(v_a,v_a,v_b,v_b)
 = Z_1+(3Z_0-2Z_1)/2-4320(256+2\cdot64)=0.
$$

## 3. The ten direction pairs

Fix $x$. On line $i$ choose the order $a_i,b_i$ of the two neighbors and put $u_i=(v_{a_i}-v_{b_i})/3$. Then $\|u_i\|^2=48/9=16/3$ and $\langle u_i,u_j\rangle=0$ for $i\ne j$ because the four crossed distances are two. The functions $\widehat u_i$ are signs on the opposite shell $O$. Write these signs as $s_i$. In the ball of radius three, $\widehat u_i$ vanishes outside branch $i$ by the distances to its two neighbors. Hence $f_{ij}=\widehat u_i\widehat u_j$ is supported on $O$.

Write $g_{ij}=(C-I)f_{ij}$. It vanishes on $O$ because among the five outer neighbors two reverse $f_{ij}$ and three preserve it. Away from $O$ it is supported at distance three in branches other than $i,j$. It is zero on inactive points and has magnitude eight on active ones, where its sign equals the sign product on all eight outward neighbors. These are the local rules in the cited branch. In particular
$$
 B(f_{ij},f_{ij})=\|Cf_{ij}\|^2-25\|f_{ij}\|^2
      =64a_{x,ij}-24\cdot1024 .
$$
Since $9\widehat u_i^2=2q_{a_i}+2q_{b_i}-q_x$, for $i\ne j$,
$$
 B(\widehat u_i^2,\widehat u_j^2)
     =(16Z_2-8Z_1+Z_0)/81=155648.
$$
Combining terms gives
$$
 3\mathcal D(u_i,u_i,u_j,u_j)=155648+2(64a_{x,ij}-24576)
                    -4320(16/3)^2=128(a_{x,ij}-128).             \tag{1}
$$

## 4. Computing the squared norm without an inequality

Contract $\mathcal D$ against its defining tensor. Symmetry gives the same contraction for all three pairings, and its trace kills the Euclidean term. Thus
$$
 \|\mathcal D\|^2=\sum_{p,q}A_{pq}\mathcal D(v_p,v_p,v_q,v_q).
$$
The diagonal and neighbor terms vanish by §2. Every ordered pair at distance two has a unique middle $x$. In one branch
$$
 \sum_{p\in\{a_i,b_i\}}v_p^{\otimes2}
       =\tfrac12(v_x^{\otimes2}+9u_i^{\otimes2}).
$$
Indeed $v_{a_i}+v_{b_i}=-v_x$ and $v_{a_i}-v_{b_i}=3u_i$. Pairing this with $v_x^{\otimes2}$ in $\mathcal D$ gives zero by §2, so $\mathcal D(v_x,v_x,u_i,u_i)=0$. For each unordered $i,j$ the two orders of branches and four choices of endpoints contribute $(81/2)\mathcal D(u_i,u_i,u_j,u_j)$. By (1),
$$
 \|\mathcal D\|^2=1728\sum_{x,i<j}(a_{x,ij}-128).
$$
At $x$ a full point contributes six, a single point two and an empty point zero to the sum of $a_{x,ij}$. The baseline is $10\cdot128=2\cdot640$. Therefore the deviation summed over all roots is $4F-2E$, proving the formula.

The apartment count is $18+2n_{ij}(y)$ for $y\in O$, where $n$ counts active boundary neighbors. Each active boundary point contributes to eight such $y$. Thus the mean over all entries is
$$
 20+\frac{32(2F-E)}{1755\cdot10240}.
$$
The mean equals 20 exactly when $\mathcal D=0$, so (1) gives every asserted $a_{x,ij}=128$. This use of the tensor avoids assuming that the local means coincide.

## 5. What equality forces on every first step

Assume $\mathcal D=0$. Orient at $x$ so that $\prod_i s_i=1$, using uniform trace parity. For distinct pairs $e,d$ the sign functions $f_e,f_d$ are orthogonal, since the symmetric difference has size two or four and each even-parity word occurs equally often. Consequently
$$
 B(f_e,f_d)=\langle g_e,g_d\rangle
$$
by $Cf_e=f_e+g_e$ and disjoint supports of the two shells.

For distinct $i,j,k$, $B(\widehat u_i^2,f_{jk})=0$. Here is a direct justification. The function $\widehat u_i^2$ is constant on each shell in branch $i$ up to distance three, zero on the other branches up to that distance, zero at the root and one on $O$. Applying $C$ preserves the space of functions constant on these eight sets (root, the two parts of each of three intermediate shells, and $O$, eight sets in total). Indeed a point in an intermediate shell has a unique parent, one sibling in its branch and eight children. An outer point has one neighbor in each branch of the third shell and five outer neighbors. Thus $A\widehat u_i^2$ is constant on $O$ and $\sum_O f_{jk}=0$. Polarizing at $u_i,u_i,u_j,u_k$ gives $\langle g_{ij},g_{ik}\rangle=0$.

Fix $j,k$ and for each of the three remaining directions $l$ let $b_l$ sum $s_js_k$ over the full endpoints in branch $l$, taking the value at any outward neighbor of each endpoint. This is well defined by full activity. Simultaneous activity of $ij$ and $ik$ requires a full endpoint, since distinct pairs in a single matching have no common member. The last inner product equals $64\sum_{l\notin\{i,j,k\}}b_l$. Varying $i$ makes every sum of two of the three numbers zero. Adding the first two equations and subtracting the third gives twice the common-index number zero, and substitution gives the other two zeros.

For a fixed branch $l$ the complementary pair to $jk$ among the four off-branch indices has sign product $s_l s_js_k$. Its sum is zero too. Adding and subtracting now shows the $jk$ sums vanish separately on the two halves of this branch, distinguished by the first neighbor. On each half the four off-branch signs have fixed product. Modulo simultaneous reversal there are four classes. The three products of one designated sign with the three others, up to fixed factors, give the three nonconstant characters of the four classes. Their three vanishing sums force equal class counts by the four-by-four Hadamard matrix. Siblings have the same class by the signed sibling identity. Thus each half has a multiple of eight full endpoints.

For four distinct indices $i,j,k,m$ let $l$ be the fifth. The equation $3\mathcal D(u_i,u_j,u_k,u_m)=0$ sums the three inner products of $g$ for the three pairings of these indices. Both paired entries are active together just when that matching is active in branch $l$. Their product then equals $64s_l$. Each single endpoint in the branch contributes once and each full endpoint three times. Thus the two halves have the same value of $S+3F'$ for their own single and full counts $S,F'$.

Each nonempty matching at an endpoint, counted as three matchings in the full case, uses the index $l$ exactly once unless the endpoint is in branch $l$. There are $10\cdot128/2=640$ matchings counted over all branches, and $4\cdot128=512$ involving $l$. Hence $S+3F'=128$ on the branch and 64 on each half. Since $S+F'+E'=64$ on the half, the empty count there is $E'=2F'$, divisible by 16. In particular a half with any empty endpoints has at least 16 empty and eight full endpoints.

## 6. A rank gap for the empty matrix at equality

**Claim.** If $\mathcal D=0$ and $K\ne0$, then $\operatorname{rank}_2K\ge6$. Thus at opposition ranks $74,76,78$ equality entails that every distance-three pair is single.

Call $x,a$ supported when at least one empty pair starts with that step. Let $M$ consist of the middle points $a$ of these supported steps. If $x,a$ is supported then so is $x',a$ for the third point $x'$ on their line, by reversing the paths, using equality of types for siblings, then reversing back. In particular $M$ is nonempty. At least 24 endpoints $b$ on a supported step give an empty or a full path $x,a,c,b$. In either case $b,c$ is supported by transposition and §5. Each $c$ accounts for at most eight choices of $b$, so every $a\in M$ has at least three distinct neighbors in $M$.

We give the counting details for $|M|\ge18$. If no line contains three points in $M$, its induced point graph has girth at least eight, since any simple cycle of length below eight uses distinct lines and would yield an incidence cycle of length below sixteen. From an edge, expand to depth three at both ends without using the edge. There are at least $2(1+2+4+8)=30$ different vertices by girth. Otherwise start with a line of three points of $M$. From each point take all neighbors in $M$ off the line. There is at least one. If there is exactly one, it has at least two neighbors forward off its incoming line, and each of these has at least one more forward neighbor. This gives at least $1+1+2+2=6$ points per original point. If there are two or more, each has at least one forward neighbor and each such neighbor has at least one forward neighbor, giving at least $1+2+2+2=7$. These expansions are disjoint and have no repeated points since their incidence paths from the original line have lengths at most seven and the incidence girth is sixteen. This proves the lower bound.

A nonzero row of $K$ occurring at two or more distinct points can be used at only one middle point. To see this let $x,a$ be supported and let $z$ have the same row as $x$. Among at least 16 empty endpoints on the step choose two different penultimate points $c_1,c_2$ since each allows at most eight endpoints. For each $c_i$ one has a sibling pair of empty endpoints. Both are at distance three from $z$, so $c_i$ is at distance two by the unique nearest point on their line. If $c_1,c_2$ are collinear with $a$, the third point $a$ is nearest to $z$ and $z$ is adjacent to $a$. If their lines at $a$ differ, the paths from $z$ to $c_1,c_2$ of incidence length four and the path via $a$ of length four have union a tree since twelve is less than sixteen. Its three path lengths are all four, so the common branching point is the midpoint $a$ of the $c_1,c_2$ path, and $z$ is at incidence distance two from $a$. Thus all points carrying the row are neighbors of $a$. Two distinct points have at most one common neighbor in the point graph, either the third point of their line or their unique midpoint at distance two. This proves the assertion.

Suppose the binary rank were at most four. There would be at most 15 distinct nonzero rows, and at least 16 distinct points carrying nonzero rows by any supported step and transposition. Let $n$ be the number of nonzero row types occurring at exactly one point. We have $n\le14$. At most $15-n$ middle points have a supported step using a repeated row type by the previous paragraph. For each other middle point $a$, choose a supported $x,a$ and take the edge $\{x,x'\}$ on the set of the $n$ singleton points. Both rows there are singletons.
Distinct $a$ give distinct edges since the third point of each edge is determined by its ends. There are at least $18-(15-n)=n+3$ edges. Some vertex $x$ has degree at least three, so it has at least three supported first steps. They give disjoint sets of at least 24 endpoints carrying nonzero rows by §5 and transposition. This works even if two of the edges use the same line, since their third points differ. Counting also $x$ gives at least 73 points carrying nonzero rows. Each repeated row occurs at most ten times by the common neighbor calculation. Thus
$$
                       73\le n+10(15-n),\qquad n\le8.
$$
Consider the incidence graph on the $n$ singleton points and all lines containing at least two of them, keeping all those incidences. If it has a cycle, the cycle uses at least eight points, hence all eight. A line on the cycle cannot contain a third cycle point because that gives a chord. A line off the cycle joining two cycle points gives a path of length two between them, which together with the shorter cycle path has length at most ten. Thus the point graph then has only eight edges. If the incidence graph is acyclic, let $l_2,l_3$ count lines containing two or three chosen points. Its edge count gives $2l_2+3l_3\le n+l_2+l_3-1$, hence $l_2+2l_3\le n-1$. The number of point edges satisfies
$$
               l_2+3l_3\le n-1+\lfloor(n-1)/2\rfloor\le n+2.
$$
Both possibilities contradict the $n+3$ chosen edges. This proves rank greater than four, hence at least six because $K$ is symmetric with zero diagonal in characteristic two. The cited inequality $r+\operatorname{rank}_2 K\le78$ gives the claimed rank consequence.

