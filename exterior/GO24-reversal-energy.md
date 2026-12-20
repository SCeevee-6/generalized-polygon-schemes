# Reversal energy and propagation through the five midpoints

20 December 2026. This strengthens the [triple gap](GO24-reversal-gap.md) on the unrestricted problem. All bounds below are for arbitrary generalized octagons of order $(2,4)$. The comparison with the known example uses its separate [enumeration](reversal.py).

**Theorem.** If the geometry is not Ree–Tits, at least **866** of its 1,755 roots have a nonconstant apartment table, and
$$
                    \sum_\ell N_\ell\ \ge\ 72\,915\,632 .
$$
Here $N_\ell$ counts triples from the three 64-point sectors of a line with mutual distances three. This is a gap of **1,030,832** above the Ree–Tits total of $71\,884\,800$. In particular a universal mean of at most **24,928** would prove uniqueness. The bound on this mean is still open.

We also give a two-sided comparison with apartment variance. The two errors in this comparison come from the sum and difference of two residual projections, evaluated along the same paths.

## 1. Conventions and inputs

Use [the reversal note, §§1–2](GO24-reversal.md). At root $o$, expectations are over a uniform opposite $y$. In color $k$ the path is $o,a_k,c_k,h_k,y$, with $L_k=c_kh_k$ the line. There are 16 equiprobable parents $c_k$, each with four equiprobable $L_k$. For different colors $k,l$, $c_k$ and $L_l$ are independent. The five signs $s_k$ select $a_k$, have product one with suitable orientations and are uniform subject to that condition. On the outer matching $y\mapsto y_k$ only $s_k$ stays unchanged. The sum of these five matching matrices is $H$.

For a pair $e=\{i,j\}$ put $f=s_i s_j$, and use the apartment entry $t_e=t_e(o,y)$ to define
$$
 r=(t_e-20)/2,\qquad D=\mathbb E r^2,\qquad \mu=\mathbb E r .
$$
For $k\notin e$ put $g_k=\mathbb E(f\mid L_k)$, $I_k=|g_k|$, $m_k=\mathbb E(f\mid c_k)$ and $v_k=g_k-m_k$. In the other two slots use zeros. We use the following [apartment identities](../thin/apartment_trace_counts.md) and [projection equation](../thin/trace_gap.md)
$$
 \begin{gathered}
 g_k\in\{0,1,-1\},\qquad g_k=fI_k,\qquad
 r=\sum_k I_k-1,\qquad H(fr)=fr,\\
 D=1-\sum_k\mathbb E m_k^2,\qquad
 \mathbb E(fr\mid L_k)=v_k\quad(k\notin e).                      \tag{1}
 \end{gathered}
$$
For the last equality write $fr=\sum_l g_l-f$. The other parent means have conditional mean zero, and the projection equation says $v_k=\mathbb E(\sum_{l\ne k}v_l\mid L_k)$.

At an opposite, each slot $k$ is empty, a matching, or full on the four indices off $k$, referring to the set of pairs with $I_k=1$. In particular these sets have sizes $0,2,6$. Regard the ten pairs as vertices of the Petersen graph. Two disjoint pairs constitute an edge of color $k$ when they omit $k$. Their $I_k$ coincide and their $g_k,m_k,v_k$ differ by the common factor $s_k$. A witnessed edge has $|m_k|=1$ somewhere. An edge is retained if $\mathbb E v_k^2>0$.

At a vertex the retained degree cannot be one, by the projection equation. A high root as defined below has a nonempty retained graph by the variance identity in [the trace gap](../thin/trace_gap.md).

Call a root **high** if some $r>0$, **clean** otherwise, and **exceptional** if some $r\ne0$. Let $E$ be the exceptional set. Write $b_j(o)$ for the number of points of $E$ at distance $j$, and $w=b_1+b_2$. We use three earlier results.

* A second geometry has a high root by [apartment recognition](../thin/trace_upper_bound.md). A constant table can only be the all-20 table by [the apartment calculation](../thin/apartment_trace_counts.md).
* At a high root there is at most one witnessed edge, and $b_1\ge6$ by [the three-line criterion](../signed/three_lines.md). A witness removes both endpoints from the retained graph. Indeed every other color's line fiber meets the witnessing parent, so nonzero means there could have only one sign and hence all vanish by balance. The projection equation removes the remaining variance at each endpoint.
* For fixed $o,y$, if $r_{ij}\ne0$ then **both** $[R_y,\Pi_{c_i}]$ and $[R_y,\Pi_{c_j}]$ are nonzero by [the transport calculation, §5](GO24-transport.md). Here $\Pi_c$ projects onto the one-ball span $U_c$, and $R_y$ onto the orthogonal complement of the two-ball at $y$. By [the compression and variance formulas, §7](GO24-support.md), noncommutation implies the midpoint is exceptional. The parent under test at that midpoint is $y$.

## 2. Exact reversal energy

Write $p_k=\mathbb E I_k$, $\alpha_k=\mathbb E(I_k s_k)$, $\rho=\sum_k\alpha_k^2$, and
$$
 Z=D+\mu^2-\rho,\qquad Z'=Z-\mu/4 .
$$
The following identity replaces the inequality used to estimate the outer operator in the previous gap argument.
$$
 \boxed{\ \mathcal E=\sum_{k\in e}\mathbb E(r(y)+r(y_k))^2
         =\langle r,(H+3I)r\rangle=4Z .\ }                         \tag{2}
$$
The middle equality follows from $H(fr)=fr$ since $f$ changes sign on just the two indicated matchings. The inner product on the outer shell uses uniform probability.

In fact for **any** sum $q=\sum_k q_k(L_k)$, with each summand centered within each first-neighbor half, we have
$$
                       \langle q,(H-I)q\rangle=0 .                 \tag{3}
$$
Use counting inner products for this calculation. Let $C$ be point adjacency, $A=C-I$, and $G$ the point Gram matrix with entries $(-2)^{4-d}$. Put $u$ on the third shell by giving both children of $L_k$ value $q_k(L_k)$, and zero elsewhere. Then $Au$ has just two blocks, $b$ on the second shell $P$ given by summing the eight children at each parent, and $q$ on the opposite shell. In particular $\langle u,Au\rangle=0$. Since $u$ has zero sum and $C$ has nonprincipal eigenvalues $5,1,-3,-5$ with last projector $G/360$,
$$
 \langle Au,A(Au)\rangle=\langle u,(A^3-16A)u\rangle
                         =-\tfrac13\langle u,Gu\rangle .
$$
The two child vectors of a line sum to minus the parent, so $\sum_h u(h)h=-\tfrac12\sum_c b(c)c$ in the point representation. The vector $b$ sums to zero under each first neighbor. Hence $G_{PP}b=12(I-M)b$ for the parent sibling swap $M$, by the entries $16,-8,4$ within each group and constant cross blocks. The right side is $\langle b,(M-I)b\rangle$. The left side is this same quantity plus $\langle q,(H-I)q\rangle$, proving (3).

Apply (3) to $q=r-\mu-\sum_k\alpha_k s_k$. Its summands are $I_k-p_k-\alpha_k s_k$, and it is orthogonal to all five signs by independence across colors. Constants and signs have $H$-eigenvalues $5,-3$ respectively. This proves (2). Polarizing (3) also gives
$$
                 \mathbb E((H-I)r\mid L_k)=4\mu-4\alpha_k s_k
$$
by testing all centered contrasts and then the two half means.

## 3. An upper and a lower comparison with the line total

Put $A_*=\sum_{o,e,y} r^2$, $Z_*=\sum_{o,e}Z$ and $\Delta=\sum_\ell (N_\ell-24576)$. We have
$$
 \boxed{\quad \tfrac{1024}{3}Z_* \ \le\ \Delta\
         \le\ \tfrac{1024}{3}Z_*+\tfrac23 A_* .\quad}              \tag{4}
$$
The lower bound follows at once from (2) and [the line charge](GO24-reversal-gap.md#3-charging-the-failures-to-the-lines). We prove both directions including the remainders.

Take the six ordered choices $x,y,z$ on each line $\ell$, and paths $o,a,c,z,x$ as in the line charge. Thus $a$ ranges over the 64 points in the sector at $z$, $o$ over its eight outward neighbors, and $j$ over the other four directions at $o$ besides the path direction $i$. For this paragraph $x,y$ are opposite **to $o$** and adjacent to one another. Set
$$
 u_x=(I-\Pi_c)R_x a,\qquad u_y=(I-\Pi_c)R_y a .
$$
By the calculation following (5) in [the transport note](GO24-transport.md),
$$
 r_{ij}(o,x)\ \pm\ r_{ij}(o,y)
       =-\tfrac43\langle u_x\mp u_y,a_j\rangle ,
$$
where $a_j$ is the nearer neighbor for $x$. The nearer neighbor for $y$ is $-o-a_j$.

Here $u_x$ is perpendicular to $U_c$ by construction and to $U_a$ as well. The common line is in $U_c$ and the four off-line differences at $a$ are perpendicular to $U_c$. Each difference pairs to zero with $R_x a$ since the two outward evaluations are both $-3$, by the line sum and the squared residual norms $6,15/2,15/2$ on the line. For the sibling $a'$ on $ca$, replacing $a$ by $a'$ negates $u_x$ because $R_x c=0$. Thus $u_x$ is also perpendicular to $U_{a'}$, and likewise for $u_y$. In particular, one must not discard $a'$ on the grounds that $R_x$ kills it. Its distance from $x$ is three.

For $u=u_x\mp u_y$, the [second-shell formula](GO24-exterior.md) now gives exactly
$$
                \sum_{o,j}\langle u,a_j\rangle^2
                    =12(\|u\|^2-\|R_a u\|^2).
$$
Indeed the two choices on each direction have opposite evaluations, and the omitted second-shell points through $c,a'$ have zero evaluations. Define $S_\pm=\sum_{\ell,x,y,z,a}\|R_a(u_x\pm u_y)\|^2$ over the ordered choices just described.

The compressions $\Pi_c R_x\Pi_c$ and $\Pi_c R_y\Pi_c$ agree. In the [four-class formula](GO24-support.md#7-another-test-using-only-the-one-ball-and-two-ball-projections) at $c$, the inward direction and first neighbor are the same. The six product means agree for sibling parents $x,y$ by $MTg=Tg$ in [the upper-bound calculation](../thin/trace_upper_bound.md). These determine the class masses in the same four-sign basis. Thus $u_x-u_y=(R_x-R_y)a$. Summing its squared norm on the sector gives $48d_\ell$, as $R_x-R_y$ kills $U_z$ and the omitted second-shell points through $x,y$, and (7) of [the reversal note](GO24-reversal.md) applies. Therefore
$$
                   4096 Z_*=12\Delta-\tfrac{64}{3}S_- .           \tag{5}
$$

For the other sign put $\delta(c,x)=\|(I-\Pi_c)R_x\Pi_c\|_F^2$. The same compression formula gives $A_*=128\sum_{d(c,x)=2}\delta(c,x)$ over ordered pairs. Each such pair determines $z$ and $y$. Summing $\|u_x\|^2$ over the eight choices of $a$ outward from $c$ gives $24\delta(c,x)$ by the four unit differences there, since $R_x$ kills $c,z$. Consequently
$$
 \sum_{\ell,x,y,z,a}(\|u_x+u_y\|^2+\|u_x-u_y\|^2)=96\sum_{c,x}\delta(c,x)=3A_*/4 .
$$
Summing the two squared apartment errors gives $8A_*$ on the left before applying the second-shell formula. Hence $S_-+S_+=3A_*/8$. Substitution in (5) gives (4), with upper remainder $16S_+/9$.

## 4. A conditional cap on a single pair

For distinct $k,l$ outside $e$, the following holds parent by parent
$$
                  |m_k|\le 1-p_l-|\alpha_l| .                        \tag{6}
$$
In fact $\mathbb E(f\mid c_k,s_l)=m_k$. To see this, $s_l$ is balanced given $c_k$ and $fs_l=s_k s_m$ for the remaining color $m$ off $e,k,l$. The latter product has mean zero given $c_k$. Now $fI_l=g_l$ is determined by $L_l$ and has zero mean on each $s_l$ half by uniform signs. Independence of $L_l$ and $c_k$ preserves these means and the two activity proportions $p_l\pm\alpha_l$ at the given parent. Only the inactive fraction can contribute, proving (6).

Here are the numerical consequences. Say a pair is unwitnessed when none of its three incident edges is witnessed.
$$
 \begin{array}{c|c}
 \text{hypothesis}&\text{bound}\\ \hline
 \text{none}&Z\ge D/2\\
 \text{unwitnessed}&Z'\ge5/16\\
 \text{unwitnessed},\ \mu=0&Z\ge11/32\\
 \text{all }|m_k|\le1/2,\ \mu=0&Z\ge3/8
 \end{array}                                                       \tag{7}
$$
For details of the finite proof, each $m_k$ is a multiple of $1/4$. Let $C_k$ be the largest multiple of $1/4$ at most the minimum in (6) over the other two colors, further capped at $3/4$ in the unwitnessed case or $1/2$ in the last row. As $|m_k|\le\mathbb E(I_k\mid c_k)$, we have on each half
$$
 \mathbb E(m_k^2\mid s_k=\pm1)\le C_k\min(C_k,p_k\pm\alpha_k).
$$
Subtract the sum of the three half-averaged upper bounds from one to get a lower bound for $D$. Each half has 32 lines, with an even number active since the $g_k$ sum to zero. Thus there are 153 possible unordered pairs of half proportions, and $\binom{155}{3}=608685$ unordered triples with repetition. The function `margins()` in [the checker](reversal_energy.py) substitutes the lower bound in (7) on every triple. The first row and (4) in particular give $A_*\le6\Delta$.

We will need a small refinement for a vertex of retained degree two with no incident witness. The two positive-variance slots $k,l$ have $v_k=v_l$ by the projection equation. Their common centered distribution is the same at every parent of either color by independence from the other line variable. The third slot is zero, since zero variance with positive activity would witness it. At each parent the list of four $g_k$ lies in $\{-1,0,1\}$.

* If all the lists in the two colors are identical as multisets, their mean is zero. Their common activity proportion is $1/2$ or $1$.
* Otherwise the lists are translates, necessarily using $\{-1,0\}$ and $\{0,1\}$. If the larger entry has proportion $t$ in each list then $t=1/4,1/2,3/4$. The means $t-1,t$ must average to zero in each color, so the activity proportion in each color is $2t(1-t)$. At $t=1/4$ or $3/4$ some parent has absolute mean $3/4$, violating (6) since the other activity proportion is $3/8$. Hence $t=1/2$.

In every case the activity proportion is constant across parents, so $\rho=0$. The possibilities $(D,\mu)$ are $(1,0),(1,1),(1/2,0)$, giving $Z'\ge1/2$.

## 5. How far exceptional roots must propagate

Write $P_i$ for the proportion of the 16 parents in direction $i$ which lie in $E$. For $e=\{i,j\}$, independence gives $\mathbb E(r\mid c_i)=\mu$. Thus $\mu\ne0$ forces $P_i=P_j=1$ by the midpoint test in §1.

For an unwitnessed pair we always have $P_i,P_j\ge1/2$. Assume $\mu=0$ since the other case is done. For $k\notin e$, condition on $L_k$. The fraction where $r\ne0$ is at most $P_i$, since $c_i$ stays uniform. On an inactive line, (1) and $|r|\le1$ give $|m_k|\le P_i$. On an active one, (1) gives
$$
                1-g_k m_k=\mathbb E(r\mid L_k)\le2P_i.              \tag{8}
$$
If $P_i<1/2$, all active lines at any parent have the same sign, and not all four can be active since there is no witness. The inactive bound then gives at most one active line per parent. This contradicts $\sum_k p_k=1$. Also, if $P_i<3/4$, then $|m_k|\le1/2$ everywhere. Indeed a mean of absolute value $3/4$ requires an inactive line by parity.

### High roots

We claim at every high root that
$$
 w\ge52,\qquad
 16\sum_e Z'_e\ge 50+\max(0,62-w).                                \tag{9}
$$
There are at least eight unwitnessed pairs, covering all five indices, so $b_2\ge40$. A witnessed pair has $r\in\{-1,0\}$ since the other colors vanish. Then $Z'\ge0$ by (7). If there is a witness of color $k$, consider the four pairs containing $k$. Each has an edge going to a witnessed endpoint, hence retained degree zero or two, since degree one violates the projection equation. At degree zero all three slots vanish and $r=-1$. At degree two use the last paragraph of §4. The four pairs together contribute at least $2$, and the four remaining unwitnessed pairs contribute at least $4\cdot5/16$. With no witness use $10\cdot5/16$. Thus in either case the left side in (9) is at least 50. If some $\mu_e\ne0$, two proportions are one, giving $w\ge6+56=62$ as required.

Suppose from now on all $\mu_e=0$ at this root. The activity probabilities on the Petersen edges then sum to one at each vertex. They sum to one in each color as well. Indeed the total edge weight is five and the four vertices containing $k$ account exactly once for each edge of color different from $k$.

**There is no witness.** A witness of color $k$ would have activity probability one since its endpoints have zero activity elsewhere. No other edge of that color could occur. A full slot in any other color contains a witnessed endpoint and is likewise impossible. With mean one matching per color, every slot is now single. The [single-activity argument, §§1–2](../fourth/GO24-single.md) rules out this fixed matching. For clarity, removing its endpoints and the other edges of its color leaves an eight-cycle. A nonempty retained graph must be this cycle. At each opposite, $v_l/f_e$ agrees throughout the cycle by equality at degree two and the common sign multiplier across an edge. It is positive at an active incidence, which exists at every opposite and has no witness. On any inactive line of a retained edge this common function would be $-m_l f_e$, which has mean zero on that fiber. Thus every retained edge would be active everywhere, impossible for two edges of a single color.

We distinguish two possibilities to improve the distance-two count.

**Case 1. Some full slot.** Fix its $L_k$. Let $T$ count indices other than $k$ appearing in some pair with $r_e\ne0$ at the sampled opposite. Then
$$
                  \sum_{e:\,k\notin e}r_e\le5T-8 .                \tag{10}
$$

**Case 2. No full slot.** The color means give single slots everywhere at this root. At any opposite, either every $r_e$ is zero or at least four indices occur in the nonzero pairs. Also $\sum_e r_e^2\le12$.

These two small combinatorial facts are checked by `slots()`. Choose independently one of the five allowed sets in every slot. Subtract one from the multiplicity of each pair, and count the indices in the nonzero pairs. The $5^5$ choices include every possibility.

In case 1 the conditional expectation of the left side of (10) is at least four. By (8) before the inequality, it is $6-\sum_{e:\,k\notin e}g_{e,k}m_{e,k}$. The sum of the six products is $2(4p-1)$ by the three nonconstant characters of the four trace classes, each used twice. Here $p$ is the mass at the parent of the class specified by this full line, and $p\le1/2$ by the compression formula. Thus $\mathbb E(T\mid L_k)\ge12/5$. This is at most $\sum_{i\ne k}P_i$ by the midpoint test and independence. Adding the eight exceptional parents guaranteed in color $k$ gives $b_2\ge47$ and $w\ge53$.

In case 2 we have $b_1\ge8$. We detail the use of [the single-activity proof, §§3–4](../fourth/GO24-single.md) here because the assumptions elsewhere in the geometry matter. Its at-most-one-missing-edge argument uses only the two sets of probability sums at this root, single activity here, absence of a witness, and the component and projection facts valid at every root. In particular degree-two vertices force probability $1/2$ on their incident positive edges by §4. Two missing edges cannot share a vertex or a color as this would force a fixed matching. Any other pair of missing edges would give two five-cycles by the finite elimination in [check_fourth.py](../fourth/check_fourth.py). The common ratio on each cycle is invariant on all outer matchings and constant on an active fiber meeting every component, contradicting the existence of an inactive fiber. Thus at most one edge is missing. A partition through this root would be direct, giving a witness, or twisted, giving a missing edge of its color. An ordinary neighbor supplies such a partition on the joining line. Consequently at most one line can have ordinary neighbors. This uses no single-activity assumption at the neighboring roots.

If $b_2\le43$ at most one $P_i$ is at least $3/4$. Thus for each pair the parent means have magnitude at most $1/2$. Since $\mathbb E m_k^2\le\tfrac12\mathbb E|m_k|\le p_k/2$ and $\sum p_k=1$, (1) gives $D_e\ge1/2$. Let $X$ count the exceptional midpoints of a uniform opposite, and $a=\sum_i P_i=b_2/16$. Case 2 and the midpoint test give
$$
 5\le\sum_e D_e\le12\Pr(X\ge4)
 \le2\mathbb E((X-1)(X-2))\le 2(4a^2/5-2a+2)<5.
$$
The penultimate inequality uses pairwise independence of parents in different branches and $\sum_i P_i^2\ge a^2/5$. The last holds for $40\le b_2\le43$. Thus $b_2\ge44$ and $w\ge52$.

To finish (9), let $j$ count the directions with $P_i\ge3/4$. Then $w\ge46+4j$. By (7) all ten pairs give $Z\ge3/8$ except possibly the $\binom j2$ pairs internal to those directions, where $11/32$ suffices. Therefore $16\sum_e Z'_e\ge60-\binom j2/2$. For $0\le j\le5$ and $w\ge\max(52,46+4j)$ this proves (9).

### Clean exceptional roots

At a clean root $r\in\{-1,0\}$ for each pair. By the [zero-variance identities](../thin/trace_upper_bound.md) each $g_k$ is constant under each middle line $a_k c_k$, with the four values through a fixed $a_k$ summing to zero. A full slot is impossible since the associated parent class would have mass one. Thus the slots at the parents are single or empty. A parent is noncommuting precisely in the empty case, by the compression formula. Moreover a pair can occur in at most one color, since any two parents of different colors occur together.

Call a direction deficient if some parent in it has empty slot. Each such direction has at least four empty parents. Indeed at a first neighbor, an even number of the four middle lines are single by summing the signed values for the three pairs containing a fixed off-path index modulo two. Each middle line accounts for two parents. Let $q$ be the number of empty parents over all directions. Then
$$
        \sum_e D_e=q/8,\qquad
        \sum_e Z'_e\ge5q/32 .                                     \tag{11}
$$
The first identity counts missing pairs, two per empty slot at an opposite. In particular an exceptional clean root has a deficient direction. For the second, $D_e=-\mu_e$ and $Z_e\ge D_e$ since in (2) the cross products are nonnegative for nonpositive $r$.

Fix a deficient direction $k$, one empty parent $c_k$, and any parent $c_i$ with $i\ne k$. At **all four** common opposites below these parents there is a missing pair involving $i$. Each of the other three slots off $i,k$ can cover at most one of the four pairs containing $i$. Thus $[R_y,\Pi_{c_i}]\ne0$ at each of these four opposites $y$, so $c_i$ is exceptional. If $c_i$ is clean, all four parents $y$ seen from $c_i$ must be empty there. They are reached in four distinct directions, precisely the four directions away from the path to $o$. Indeed the five geodesics between $c_i,c_k$ use all five first lines, with one geodesic through $o$.

Now if $c_i$ is clean, apply this last argument back from $c_i$ with any of those four deficient directions and the parent $o$. It forces four deficient directions at $o$ as well. This proves the following dichotomy.

* With one to three deficient directions, at least 64 distance-two points are **high**, and $16\sum_e Z'_e\ge10$. Call this class $L$.
* With four or five deficient directions, all 80 distance-two points are exceptional, and $16\sum_e Z'_e\ge40$. Call this class $J$.

## 6. Two spectral tests on the sizes

Write $n=1755$, $b=|E|$, $l=|L|$, $s=|J|$, $m=b-l$ and $h=m-s$ for the number of high roots. Assume a second octagon, hence $b>0$. Put $W=\sum_{o\in E}w(o)$. The matrix $C^2-10I=C+C_2$ has row sum 90 and nonprincipal maximum 15. Testing the exceptional indicator gives
$$
 52m+64l\le W\le W_0,\qquad
 W_0=2\left\lfloor (15b+75b^2/n)/2\right\rfloor.                    \tag{12}
$$
The evenness follows by counting both orientations. This already gives $b\ge866$.

The matrix $C^2-13I$ has row sum 87 and norm at most 12 off constants. Between the disjoint sets $L$ and the high roots its sum of entries is at least $64l$. Centering both indicators and using Cauchy gives
$$
                 64l\le 87hl/n+12\sqrt{hl(1-h/n)(1-l/n)} .         \tag{13}
$$
Let $h_0(l)$ be the least nonnegative integer satisfying (13). In particular $s\le m-h_0(l)$.

For $Y=16\sum_{o,e} Z'_{o,e}$ put $B=50m+10l$ and $t=62m+64l-W_0$. The local estimates give
$$
                    Y\ge B-10s+\max(0,t+18s).
$$
Indeed the high roots use at most $W_0-80s-64l$ of the total $W$. The two affine bounds on the right have slopes $-10,8$ in $s$. Use $0\le s\le m-h_0(l)$ on the separate bounds and take the convex combination with zero slope to obtain
$$
     9Y\ge\max\{9(B-10(m-h_0(l))),\ 9(B+t),\ 9B+5t\}.              \tag{14}
$$
The integer loop `totals()` checks all $0\le l\le b\le n$, $b>0$, satisfying (12) and $m\ge h_0(l)$. The minimum of the right side over these 276,185 size pairs is **434,880**. This is an optimization over necessary inequalities only.

Finally $\sum_{o,e}\mu_{o,e}\ge0$ by the [fourth-moment theorem](../fourth/GO24-fourth-moment.md). Thus $Z_*\ge\sum_{o,e} Z'_{o,e}\ge3020$. Equation (4) gives $\Delta\ge1024\cdot3020/3$. Every $N_\ell$ is divisible by eight. In [the three-sign trace formula](GO24-reversal.md#5-counting-triples-at-the-line), substitute $S=\mathbf1\mathbf1^t-2B$ with $B$ binary in each of the three factors. Every term with a free index has a factor 32 and the cubic term has a factor eight. Rounding up gives $\Delta\ge1\,030\,832$.

## Verification and remaining question

Run from the repository root with assertions enabled.

~~~sh
python3 signed/three_lines.py
python3 fourth/check_fourth.py
python3 exterior/reversal_energy.py
python3 exterior/reversal_energy.py --model
~~~

The first two replay the earlier Petersen calculations. The third uses integer and rational arithmetic, with no graph file. The optional last command additionally checks (3) on all $310^2$ ordered pairs of basic centered line contrasts at root zero in the supplied model. See [the log](reversal_energy.log). The [older verifier](reversal.py) independently counts the triples at every model line.

The upper side of (4) still depends on the unknown apartment data. In particular the two-sided comparison alone allows positive defect. A universal mean triple bound of 24,928, or any bound giving a total strictly below 72,915,632, would finish the argument. No such estimate is proved here.
