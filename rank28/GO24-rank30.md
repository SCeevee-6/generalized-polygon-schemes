# Opposition rank 30 and rank-eleven lines

**Proposition.** At binary opposition rank 30, no point lies on four lines of neighborhood rank eleven. In particular there are at most $1755$ such lines and at least $1170$ lines of rank at most ten.

Use R, S, T as in GO24-pencils.md. Put $r=30$. Then $d_x\le17$ for every point. If $s_U=11$, all three ball ranks on $U$ equal 17 by $d_x\ge s_U+6$. Every flag there has $e=3$, hence all three have repeats and are fully paired by S §4. Since $2\cdot17-4=30$, §§1–2 of GO24-rank-ten.md exclude case C. Every group is case I, with two pairs in each half and four affinely independent distinct frequencies.

Suppose four rank-eleven lines meet at $x$. Index these four by $i\in I$. We have $\dim Q=8$, and the four spaces $J_i$ have dimension five. At each of these four flags the evaluation kernel $K_i$ equals $J_i$. For distinct $i,j$ the image of $J_i$ modulo $J_j$ has dimension three by case I. Consequently
$$
                            \dim(J_i\cap J_j)=2.
$$

Fix $i$ and write $P_i^0,P_i^1$ for the two direction spaces of the halves of its offsets before evaluation. The rank-eleven relation space has dimension zero. Thus each direction space has dimension two, since there is no link. A cross translation is independent of their sum by the odd-relation exclusion. As they and that translation generate the five-space $J_i$, we have $P_i^0\cap P_i^1=0$. Modulo $J_j$, each half becomes a line. Put
$$
                       L_{ij}^h=P_i^h\cap J_j,\qquad h=0,1 .
$$
These are one-dimensional. Their sum is direct and has dimension two, so
$$
                           J_i\cap J_j=L_{ij}^0\oplus L_{ij}^1 .
$$

For fixed $i,h$, consider the three choices of $j\in I-\{i\}$. The corresponding three lines $L_{ij}^h$ cannot all differ. In that event a fixed coordinate of the half has three different partners across these positions, one for each nonzero direction in the binary plane. The three-out-of-four rule of S §7 would require all three partners in the fourth position, violating multiplicity at most two. The rule uses only the paired-group projection and the vanishing sector means. It is valid here independently of the ball bound used elsewhere in that section of S. Explicitly each of the three partners has product mean $\pm1$ with the coordinate in its own paired position and zero in the two others, since aligned sums lie in both other real spans and the differences are perpendicular to them. The sector total is zero, forcing three absolute means one in the fourth position.

Thus in each half the three lines agree throughout, or exactly two agree. Put $c=\dim\bigcap_{i\in I}J_i$. For fixed $i$ this common space is the intersection of the three direct sums above. The decomposition uses the same two disjoint planes for every $j$, so $c$ is exactly the number of halves with all three equal.

We have $c\le1$ by the component argument in T §2. For completeness, a common class is constant on the four corresponding branches. Each constant half supplies a basis vector of the common space represented by a within-half pair. Its other three constant signs off its own line force the last one constant by sector balance. Such a representative has even weight on the five branches. Neighbor rows cancel those constants, leaving a representative zero through distance three. It is then constant on each of at most two components of the opposite graph. The indicator of their union belongs to $W_x$, so the common space modulo $W_x$ has dimension at most one.

For fixed $i$ sum the dimensions of the three triple intersections containing it. Each half constant throughout contributes three and each other half exactly one, again by the fixed direct decomposition. Hence
$$
 \sum_{\{j,k\}\subset I-\{i\}}\dim(J_i\cap J_j\cap J_k)
                   =3c+(2-c)=2+2c .
$$
On summing over $i$ each triple is counted three times. Therefore $3$ divides $4(2+2c)$. For $c=0$ this is 8 and for $c=1$ it is 16. Neither is divisible by three. This excludes four chosen lines, including the possibility of five through the point. Summing at most three such incidences per point and dividing by three points per line gives the numerical assertion.

The rank-30 case with zero through three rank-eleven lines per point is outside this exclusion. In particular it gives no reason that a rank-eleven line must occur.

