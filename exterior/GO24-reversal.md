# A local sign reversal forces uniqueness in GO(2,4)

20 December 2026. Research proof for review. The sign reversal in the theorem is an additional hypothesis. Unrestricted uniqueness remains open.

The obstruction in [the saturation test](GO24-saturation.md) involving only the three residual projections on a line already suffices on its own. There is no need to control the signed frame operator or the five flag maps separately along this route.

## Statement

Use the real point representation of [GO24-support](GO24-support.md). Let $D_x$ be the span of the point vectors at distance at most two from $x$, with $R_x$ the orthogonal projection onto $D_x^\perp$. On a line $\ell=\{x,y,z\}$ write $d_\ell=\operatorname{tr}(R_x R_y R_z)$, independent of order by transposition and cyclicity.

**Theorem.** In every generalized octagon of order $(2,4)$ the following hold.

1. At a root $o$ and a fixed pair of directions $i,j$, let $t_{ij}(y)$ be the apartment count at the opposite $y$. Write $y_k$ for the outer neighbor of $y$ in color $k$. If
$$
                t_{ij}(y)+t_{ij}(y_k)=40
           \quad(y\text{ opposite }o,\ k=i,j),                       \tag{1}
$$
then $t_{ij}(y)=20$ for every opposite of this root. This implication needs no hypotheses on the other nine pairs or on any other root.
2. Each $d_\ell$ is nonnegative. If $\sum_\ell d_\ell\le 0$, the octagon is Ree–Tits. Equivalently it suffices to show that the mean of the following counts is at most **24,576**. For each line, take the three sets of 64 points whose minimum point distance to the line is two, grouped by nearest point. Count triples, one point in each set, with all three mutual distances equal to three. Every individual count is at least 24,576.
3. Thus a second octagon has some triple count above 24,576. It must also have a pair of adjacent opposites as in (1) giving a sum of at least **42**.

**Consequence for the explicit candidate.** It is enough to show that the five uncompressed skew contributions at each point in [GO24-flags](GO24-flags.md) agree, with at least one point of rank 32 on each line. Indeed agreement supplies support and zero line sums. By §§2–3 of that note, on every line the three residual projections then commute and have zero triple intersection, giving $d_\ell=0$. No normalization, nearby-pair test or separate exchange argument is required. The same conclusion holds for any supported skew assignment with zero line sums and this rank condition.

The proof of the first part uses a restriction on the $-3$ eigenspace of the graph of opposites. Sections 1–3 stay at one root. Sections 4–5 connect the result to an arbitrary line. The [earlier recognition theorem](../thin/trace_upper_bound.md) is used only after the apartment upper bound holds everywhere.

## 1. Functions at a single root

Let $C$ denote point adjacency. Use the following properties from [the apartment calculation](../thin/apartment_trace_counts.md), [uniform trace parity](../thin/uniform_trace_parity.md) and [the upper-bound note](../thin/trace_upper_bound.md). Write $O$ for the 1,024 points opposite $o$, $S$ for the 640 points at distance three, and $P$ for the 80 points at distance two. The five geodesics from $o$ to $y\in O$ are
$$
                       o,a_k,c_k,h_k,y .
$$
The direction $k$ at $o$ selects the first line. Its two possible neighbors $a_k$ give a sign $s_k(y)$. The outer neighbor $y_k$ is the third point on the line $h_k y$. Passing to $y_k$ fixes sign $k$ and reverses the other four. Every four signs are jointly uniform. Let $H$ denote adjacency on $O$, $B$ the $O$-by-$S$ adjacency block, and $T$ the $P$-by-$S$ matrix summing the eight children of each parent. Use $M$ and $U$ for the sibling swaps on $P$ and $S$, respectively.

For each $k$, $c_k$ takes 16 equally likely values, eight per choice of $a_k$. The line $L_k=c_k h_k$ takes four values per parent, giving 64 equally likely values in that direction. For $l\ne k$, $L_l$ is independent of $c_k$. Indeed the two parents are opposite with one geodesic via $o$. The other four geodesics have midpoints in $O$ and use the four different outward lines at the second parent. Each choice of $c_k,L_l$ therefore selects a unique $y$.

Fix $i,j$ and set $f=s_i s_j$. Define $n=(t_{ij}-18)/2$ and $r=n-1$. The apartment identities give
$$
         n=\sum_{k\notin\{i,j\}} I_k(L_k),\qquad
         H(f r)=f r,                                                \tag{2}
$$
where $I_k(L_k)$ is the indicator of $|\mathbb E(f\mid L_k)|=1$. If the indicator is zero the conditional mean is zero. The two siblings on $L_k$ have the same mean over their respective sets of eight outward neighbors. In directions $i,j$ the mean is always zero. In particular $n$ lies in $\{0,1,2,3\}$. The eigen-equation follows from $Hf=f$, $BB^t f=8fn$ and $HBB^t f=BB^t f$.

We also use the identity
$$
            \sum_{y\in O} r(y)^2=1024-64\sum_{c\in P} m_c^2,
       \qquad m_c=\mathbb E(f\mid c_k=c),                          \tag{3}
$$
where $k$ is the direction of $c$. This is the single-pair variance formula in [GO24-support §7](GO24-support.md), or follows by substituting $t=18+2n$ in equation (2) of the apartment calculation.

## 2. A restriction on the outer eigenvalue $-3$

**Lemma.** Suppose $u(y)=\sum_k v_k(L_k(y))$ for arbitrary real functions of the individual lines, and $Hu=-3u$. Then $u$ is a linear combination of the five signs $s_k$.

The sum of the means of the $v_k$ is zero by the eigen-equation. Subtract from each $v_k$ its conditional mean given $a_k$. The total subtracted function is a linear combination of the $s_k$, since the constants cancel, and $H s_k=-3s_k$. It suffices to prove $u=0$ after this centering. Write
$$
              b_c=\tfrac14\sum_{L\text{ outward at } c} v_k(L)
                          \quad(c\text{ in direction }k).
$$
The eight entries of $b$ below any fixed first neighbor sum to zero.

Extend $u$ by zero outside $O$ and write $w=(C+3I)u$. This is supported on $S$, with entries $B^t u$. The independence from §1 gives
$$
                              T w=64 b.                             \tag{4}
$$
Here the left hand side uses the restriction to $S$. Each opposite descending through $c$ is counted once.

For point vectors normalized by $\langle p,q\rangle=(-2)^{4-d(p,q)}$, the sum of the eight outward children of $h\in S$ is $-4h$. Summing on the two siblings of each $L_k$ therefore gives
$$
                    \sum_{y\in O} u(y)y=16\sum_{c\in P} b_c c.       \tag{5}
$$
The spectrum of $C$ is $10,5,1,-3,-5$, with the last projector $G/360$ for $G$ the point Gram matrix. Since $u$ has mean zero,
$$
                 (C-I)(C-5I)w=-120\,G u/360.
$$
Restrict to $P$. The block of $C^2$ from $S$ to $P$ is $MT+TU$ and $TU=T$. From (4) and (5) we get
$$
             64(M-5I)b=-\tfrac{16}{3}G_{PP}b.                      \tag{6}
$$
Within each group of eight parents below a single first neighbor, the Gram block has diagonal 16, sibling entries $-8$ and remaining entries 4. Blocks between groups are constant. On our centered vectors this gives $G_{PP}b=12(I-M)b$. Consequently (6) reduces to $-256 b=0$.

More generally, if the centered sum $u$ has no assumed outer eigenvalue, the same calculation gives
$
                  T B^t(H+3I)u=256 b .
$
Indeed the additional block of $w$ on $O$ contributes through the $P,O$ block of $C^2$, which is $TB^t$.

Returning to the eigenfunction, $Gu=0$ by (5). The extension of $u$ has Rayleigh quotient $-3$ if nonzero and is perpendicular to the $-5$ eigenspace, so it satisfies $Cu=-3u$. Hence $B^t u=0$. But $u$ on $O$ is in the column space of $B$, by assigning the value $v_k(L_k)$ to both siblings on each line. This proves the lemma.

## 3. From sign reversal to constant counts

Assume (1) for the fixed pair. It says that $r$ reverses on the two matchings $i,j$. In the equation $H(fr)=fr$, the sign $f$ reverses on exactly those two matchings. Consequently the other three neighbors have $r$-sum $-r$, and $Hr=-3r$. The lemma applies by (2), absorbing the constant in the summands.

In fact
$$
                 r=\sum_{k\notin\{i,j\}} \alpha_k s_k,
                 \qquad |\alpha_k|\le 1/2.
$$
Indeed the coefficients are half the differences of the two half-means of the individual indicators, by the centering in §2. All eight patterns on the three signs occur. Integrality of $r$ implies that each $2\alpha_k$ is integral, by changing one sign. The number of nonzero coefficients is even. In the only nonzero case, reverse orientations as necessary to get
$$
                          r=(s_k+s_l)/2 .
$$
The indicators in those two directions must equal one on their positive halves and zero on their negative halves, since their mean differences are one. The third indicator vanishes by (2).

Now take any parent in the positive half of $k$. Among its 64 descendants, the 32 with $s_l=1$ have zero total $f$. Indeed each positive-half line $L_l$ occurs once, $f$ is constant on its fiber, and the mean of $f$ on that half is zero by uniform signs. Thus $|m_c|\le1/2$. The same argument applies in the positive half of $l$, and all other parent means vanish by the indicator rule. We obtain $\sum_c m_c^2\le16/4=4$. Equation (3) gives $\sum r^2\ge768$, contradicting $\sum r^2=512$ for $(s_k+s_l)/2$. This proves part 1.

## 4. The residual projections on a line

For each line $\ell=\{x,y,z\}$ we have
$$
              6d_\ell=\sum_{\rm cyclic}
                      \|(R_x-R_y)(I-R_z)\|_F^2.                  \tag{7}
$$
Indeed $R_x$ has rank 32 and adjacent overlaps have trace 16 by the shell formulas. Each summand is $32-16-16+2d_\ell=2d_\ell$. Hence $d_\ell=0$ gives $R_x h=R_y h$ for every $h\in D_z$, and cyclically.

Suppose this holds for every line. At the root $o$ let $x\in O$ and choose the geodesic $o,a_i,c_i,h_i,x$. Use $\ell=\{x,y,h_i\}$ where $y=x_i$. Then $a_i\in D_{h_i}$, so $R_x a_i=R_y a_i$. On the other direction $j$ the nearer neighbor changes from $a_j$ to $a'_j=-o-a_j$. By [GO24-transport §5](GO24-transport.md),
$$
 \langle R_x a_i,a_j\rangle=\tfrac34(3-n(x)),\qquad
 \langle R_y a_i,a'_j\rangle=\tfrac34(3-n(y)).
$$
Their sum is $-\langle R_x a_i,o\rangle=3$, so $n(x)+n(y)=2$. Interchange $i,j$ to obtain the second reversal. Part 1 applies everywhere and the apartment upper-bound theorem proves recognition.

In a second octagon at least one reversal fails. If all the sums on the left of (1) were at most 40, the global mean apartment count would be at most 20 since the edge maps are permutations. The [fourth-moment identity](../fourth/GO24-fourth-moment.md) bounds this mean below by 20. Thus every sum would equal 40. Since the counts are even, some sum must be at least 42, proving part 3.

## 5. Counting triples at the line

For $x\in\ell$, take the 32 lines reached from $x$ by going to a neighbor off $\ell$ and then taking a line other than the one just used. Each has two outward children $p,p'$ in the 64-point sector at $x$. Form $B_x$ with columns $(p-p')/\sqrt{48}$ in arbitrary orientations. Use $B_y,B_z$ cyclically. These are orthonormal lists perpendicular to the common 14-space $U_x+U_y+U_z$, where $U_x$ is the one-ball span. The 14 dimensions consist of the line plane and twelve off-line differences at the three points. The orthogonal complement $V_0$ has dimension 64. On it
$$
                     R_x=I-P_x,\qquad P_x=B_x B_x^t .
$$
This follows from the two-ball basis in [GO24-exterior §1](GO24-exterior.md). The residual projections are zero on the common 14-space.

In a cross pair of lists the two corresponding lines are opposite. Two pairs of children are at distance three, forming a perfect matching. The other two distances are four. Write $S_{xy}$ for the sign matrix with $+1$ for matching the chosen first children and $-1$ for crossing. Thus $B_x^t B_y=-S_{xy}/8$, and similarly for the other pairs. See also [the middle-line Gram calculation](../octagon/line_exterior_rank.md).

There are $32^3$ triples of child pairs. Each has two choices of three mutually distance-three points if the three signs multiply to $+1$ and none otherwise. Hence the desired count is
$$
 \begin{aligned}
 N_\ell
   &=32^3+\operatorname{tr}(S_{xy}S_{yz}S_{zx})\\
   &=32768-512\operatorname{tr}(P_xP_yP_z)\\
   &=24576+512d_\ell .
 \end{aligned}
$$
In the last step expand on $V_0$, using $64-3\cdot32+3\cdot16=16$. In particular the proposed upper bound on the mean is sufficient.

For another description let $G_\ell$ be the $96$-by-$96$ Gram matrix of the combined lists. The nonzero spectrum is that of $P_x+P_y+P_z$ on its image. At $d_\ell=0$ the sum $R_x+R_y+R_z$ has eigenvalues 0 and 2, since the trace of $M(M-2I)^2$ for this sum $M$ is $6d_\ell$. Thus $G_\ell$ has spectrum $0^{(32)},1^{(48)},3^{(16)}$. Conversely this spectrum gives $d_\ell=0$. This establishes the relevance of the exact spectrum observed in [the middle-table experiments](../octagon/middle_flag_obstruction.md) without assuming the experimental tables arise from octagons.

## 6. Verification and scope

Run from the repository root with assertions enabled.

~~~sh
python3 exterior/reversal.py
python3 exterior/reversal.py --model
~~~

The first command checks the finite coefficient possibilities and the scalar identities. The second uses NumPy, SciPy and the graph construction in check.py. It tests the two directions of the count calculation on the model, enumerating the triples directly and computing the cross signs at all 2,925 lines. It also tests the geodesic fibers and the centered operator identity used in §2 at a representative root. See [the output](reversal.log).

The missing direction is an upper bound of 24,576 on the mean triple count, or an independent proof of (1). In particular, positivity in (7) points the other way. The argument makes no claim that a positive defect is impossible from the spectrum alone.
