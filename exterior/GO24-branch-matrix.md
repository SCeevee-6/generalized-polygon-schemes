# A signed matrix on the third shell and an upper estimate for line triples

20 December 2026. This note concerns unrestricted generalized octagons of order $(2,4)$. The numerical upper bounds proposed as recognition tests are **open**. The identities and inequalities leading to the tests do not use the model.

Write $\Delta=\sum_\ell(N_\ell-24576)$ as in [the line count](GO24-reversal.md#5-counting-triples-at-the-line), and use
$$
 M=\sum_{o,e,w} r_e(o,w),\qquad r_e(o,w)=(t_e(o,w)-20)/2
$$
over roots, unordered direction pairs and opposites. This is a signed sum. In particular $M\ge0$ by [the fourth-moment theorem](../fourth/GO24-fourth-moment.md). If $f_3,e_3$ count ordered full and empty distance-three pairs, respectively, then $M=16(2f_3-e_3)$ by the slot counts $6,2,0$ and the eight outward neighbors per slot.

There are two results.

* The two matrices $K,T$ of §1, of order 320 at each root, satisfy
$$
 \boxed{\quad \sum_x\operatorname{tr}(K T^2)=\tfrac{15}{8}\Delta-2M,
      \qquad 0\le M\le\tfrac34\Delta .\quad}                    \tag{1}
$$
Thus $KT=0$ at every root suffices for recognition. Even a mean of at most **234** for $\operatorname{tr}(KT^2)$ suffices by the [quantitative gap](GO24-reversal-energy.md). The entries can be calculated using distances only.
* Fix a line $\{x,y,z\}$ and a path $x,a,u,t$ going out from $x$ off the line. Denote the other point of $ut$ by $t'$. Take the four midpoints for the opposite pair $y,t$ other than $a$, and the four for $z,t'$ other than $a$. Let $n_t$ count distance-three pairs between these two sets. Average over the three choices of $x$ per line and the 512 choices of $t$, using either order for $y,z$ on each flag. Then
$$
 \boxed{\quad \tfrac{33}{32}\Delta\le
             2\,246\,400(\overline n-4)+\tfrac32 M .\quad}          \tag{2}
$$
In particular, writing $\overline r=M/(1755\cdot10\cdot1024)$, any second geometry would have to satisfy
$$
            \overline n+\tfrac{181}{16}\overline r
              \ \ge\ 4+\tfrac{1\,063\,040}{2\,246\,400}>4.473 .
$$
Keeping the apartment term matters. The estimate does not prove a lower bound of $4.473$ for $\overline n$ alone.

## 1. The two matrices at a point

Use point vectors with $\langle v,w\rangle=(-2)^{4-d(v,w)}$. At root $x$ group the 80 distance-two parents $c$ into the five branches given by the first line from $x$. Each parent has four outward lines $cpp'$. Orient their child pairs arbitrarily. Let $A$ have the 320 columns $d_p=(p-p')/\sqrt{48}$, and $K=A^tA$. For two pairs $cpp',utt'$ in different branches set
$$
 T_{p,t}=\tfrac14(7-2d(p,u))(7-2d(t,c)).
$$
Set $T$ to zero within each branch. Reorienting a pair conjugates $K,T$ by the same diagonal sign matrix. We use $J$ for the part of $K-I$ within branches and
$$
                      F=4(K-I-J)+T .
$$
Every cross block of $F$ between two parents is a signed permutation. Indeed the four alternative geodesics from $c$ to $u$ besides the one through $x$ match their four outward lines. Orient $p,t$ towards the other parent. Then $T$ on this block is all $1/4$ and $K$ is $(4I-\mathbf1\mathbf1^t)/16$ in matched order by [the opposite-point Gram calculation](GO24-exterior.md#1-the-moment-of-an-exterior-square-operator). Thus the chosen entry of $F$ records the product of the two endpoint signs on a matched pair and is zero for an unmatched pair. This also proves
$$
 \operatorname{tr} KT=0,\qquad \operatorname{tr} T^2=5120.
$$
For the first identity the cross block of $K$ has zero row sums in matched orientations.

For a branch $i$ let $A_i$ be $A$ with all other columns zeroed out. The [shell formulas](GO24-support.md) imply
$$
             AA^t=4(I-\Pi_x)+R_x,\qquad
             \sum_i A_i^tA_i=I+J .                                \tag{3}
$$
Here $\Pi_x$ projects onto the one-ball span and $R_x$ onto the orthogonal complement of the two-ball span. Indeed each child pair contributes $24d_p d_p^t+cc^t/2$ to the third-shell dyad sum. So $24AA^t=W_3(x)-2W_2(x)$, giving (3).

## 2. Exchange between two lines at distance two

Fix $\ell=\{x,y,z\}$ and take $c$ adjacent to $y$ off $\ell$, with outward line $m=cpp'$ as above. Use $X,Y,Z$ for the three lists of 32 unit differences in [the line count](GO24-reversal.md#5-counting-triples-at-the-line). In particular $d_p$ is a column of $Y$. Put $P_X=XX^t$ and similarly for $Y,Z$. On the common 64-space perpendicular to $U_x+U_y+U_z$ we have $P_X=I-R_x$ and its cyclic variants. All three residuals kill the common 14-space. Define columns
$$
 B=(P_X-P_Z)d_p=(R_z-R_x)d_p,\qquad
 D=(R_p-R_{p'})(x-z)/\sqrt{48}.
$$
For each $x$ and $p$ the line and the other letters are determined, using $y$ for the first neighbor on the path to $p$. The following is a column identity
$$
                      (AT)_p=4(2D-B).                             \tag{4}
$$

To prove it, call the 512 points at distance three from $x$ with nearest line point $x$ the $X$ leaves. Define $Y,Z$ leaves likewise. Put $\sigma(v)=1,-1,0$ on the $Y$ leaves according as $v$ is under $p$, under $p'$, or neither. Write
$$
          L_X=\tfrac14\sum_v \sigma(v)\sum_{t\sim v,\ t\text{ an }X\text{ leaf}} t
$$
and similarly $L_Z$, with $v$ ranging over the $Y$ leaves. Each of the four exterior lines through $v$ contains one leaf of each sector. Their sums and the four outward line sums at each of $p,p'$ give
$$
                L_X+L_Z=4(p-p').
$$
For $w=x-z$ the projections at $v$ give
$$
             L_X-L_Z=-2\sum_v\sigma(v)\Pi_v w=2(R_p-R_{p'})w.
$$
Indeed the inward line plane at $v$ is perpendicular to $w$. On each exterior line the difference of the $X,Z$ leaves pairs to $-6$ with $w$, giving coefficient $-1/8$ for the unnormalized difference in $\Pi_v w$. For the second equality use
$24\sum_{v\sim p}\Pi_v=W_2(p)+10pp^t$ by counting neighbors. Since $w\perp U_p,U_{p'},U_c$, the sum on the eight outward neighbors of $p$ acts on $w$ as $I-R_p$, and similarly at $p'$.

The coefficient of an $X$ leaf $t$ in $L_X$ is $b_t=\tfrac14\sum_{v\sim t}\sigma(v)$, taking $\sigma$ zero elsewhere. Split the coefficients into even and odd parts on sibling pairs $t,t'$. For each of the 64 parents $u$ in the $X$ sector exactly one $X$ leaf under $u$ contributes, with sign $7-2d(u,p)$. Indeed the unique alternative geodesic from $u$ to $c$ using $m$ passes through this leaf. Its neighbor on the path to $c$ is a $Y$ leaf by uniqueness of geodesics below opposition. The even part therefore contributes
$$
 -\tfrac18\sum_u(7-2d(u,p))u=\sqrt{48}\,P_X d_p .
$$
Here the two signs are opposite on siblings $u,u'$, and $d_u^t d_p=-(7-2d(u,p))/8$. The odd part contributes $\sqrt{48}(AF)_p/8$ by the signed permutation description. Hence
$$
             (AF)_p=8\big((2I-P_X)d_p+D\big).
$$
By (3), $(AK)_p=(5I-P_X)d_p$ and $(AJ)_p=P_Zd_p$ since the two halves of the branch are $Y,Z$. Subtract $4A(K-I-J)$ to obtain (4).

Exchanging $x,z$ reverses both $B,D$. Exchanging $\ell,m$ interchanges $B,D$ up to a common sign, using $p,p'$ in place of $x,z$ and the pair $x,z$ in place of $p,p'$. In particular (4) tests both $2D-B$ and $2B-D$. This explains how the two line differences can be recovered even before summing the squares.

## 3. The mixed product is an apartment sum

Let $d_*=\sum_\ell\operatorname{tr}(R_xR_yR_z)=\Delta/512$. Sum over all roots $x$ and all columns, equivalently over all six orderings of each line and the 32 pairs at the second point. We have
$$
 \sum\|B\|^2=\sum\|D\|^2=12d_*,\qquad
                  \sum\langle B,D\rangle=M/32.                   \tag{5}
$$
The first follows from $\|(P_X-P_Z)Y\|^2=2d_\ell$ and the interchange just described. For the second, expand the product on a single pair of lines. Since $R_x c=R_z c=0$ and $R_p y=R_{p'}y=0$, it equals
$$
         -\tfrac1{12}\sum_{v\in\{x,z\},\ a\in\{p,p'\}}
                           \langle R_v a,R_a v\rangle .
$$
Every ordered distance-three pair occurs twice, the two choices of the root endpoint of the first line. It remains to prove
$$
             \sum_{d(v,a)=3}\langle R_v a,R_a v\rangle=-3M/16 .    \tag{6}
$$

Write the path as $v,y,c,a$. For $o$ one of the eight neighbors outward from $a$ put $i$ for its direction towards $a$. In each other direction $j$ at $o$ let $a_j$ be the neighbor nearer $v$ and $a'_j$ its sibling. Put $q=(I-\Pi_c)R_v a$. By [the transport formula](GO24-transport.md#5-what-a-single-commuting-parent-already-controls) and [the perpendicularities in the reversal calculation](GO24-reversal-energy.md#3-an-upper-and-a-lower-comparison-with-the-line-total),
$$
        r_{ij}(o,v)=-\tfrac43\langle q,a_j\rangle,\qquad
        q\perp U_c,U_a,U_{a'},
$$
where $a'$ is the third point of $ca$. In the two-ball expansion of $(I-R_a)v$ only the 32 differences $a_j-a'_j$ through these eight neighbors can contribute against $q$. Each pairs to $-3$ with $v$ and to $2\langle q,a_j\rangle$ with $q$. Thus
$$
 \sum_{o,j}\langle q,a_j\rangle
    =-8\langle q,(I-R_a)v\rangle=8\langle R_v a,R_a v\rangle .
$$
Indeed $q\perp v$ since $\Pi_c v=-y/2$, and $R_a$ kills $U_c$. Summing the apartment equation counts each unordered direction pair twice, proving (6).

Now Cauchy in (5) gives $M\le384d_*$, and squaring (4) gives (1). In particular $\operatorname{tr}(K T^2)=\|AT\|_F^2$ is nonnegative at each root. The [adjusted energy bound](GO24-reversal-energy.md#6-two-spectral-tests-on-the-sizes) gives, for a second octagon,
$$
                 \Delta-M/12\ge 1024\cdot3020/3 .
$$
Since $M\le3\Delta/4$, (1) is at least $\tfrac25(\Delta-M/12)$, which exceeds $1755\cdot234$. This proves the first quantitative test.

## 4. A second count and the exact slack

Return to the line and path in the statement. Write $Y(t)$ for the four specified midpoints of $y,t$. Each is the parent of one of the four $Y$ leaves adjacent to $t$ on exterior lines. Use $Z(t)$ similarly. Define
$$
     n_t=|\{(p,q)\in Y(t)\times Z(t'):d(p,q)=3\}|.
$$
Reversing $y,z$ exchanges $n_t,n_{t'}$. In contrast, between $Y(t)$ and $Z(t)$ exactly four pairs have distance three. Indeed the matched leaves share an exterior line, giving a length-three geodesic between their parents. Unmatched leaves use different lines through $t$, giving a nonbacktracking path of length four, geodesic by girth.

We claim that
$$
                \sum_x\operatorname{tr}(J F^2)=768\cdot2925(\overline n-4).
                                                                    \tag{7}
$$
For each $p$ in a midpoint set write $d_p$ oriented towards that midpoint. For the column indexed by $t,t'$ the $Y$ part of $AF$ is $\sum_{Y(t)}d_p-\sum_{Y(t')}d_p$ by the geodesic matching, and likewise for $Z$. Here the $Y$ part means retaining only indices in that half of the given branch. As $d_p^t d_q$ is $-1/8$ at distance three and $1/8$ at distance four, the two unswitched cross sums are each 1, and the switched sums are $2-n_t/4,2-n_{t'}/4$. The contribution to the trace, twice the inner product of these parts, is $(n_t+n_{t'})/2-4$. There are $256$ sibling pairs per flag. This proves (7).

For clarity the following traces are summed over roots, with $b=1755$. In a branch $J$ is off-diagonal with blocks $Y^tZ,Z^tY$. Thus $\sum\operatorname{tr}J^2=160b$, each $\operatorname{tr}J^3=0$, and $\operatorname{tr} JK=\operatorname{tr}J^2=\operatorname{tr}J^2K$. Put $Q=K-I-J$. From (3),
$$
 \sum\operatorname{tr} JK^2=5\cdot160b-(160b-6d_*),\qquad
 \sum\operatorname{tr} JQ^2=320b+6d_* .
$$
The subtracted term counts $\operatorname{tr}(P_XP_YP_Z)=16-d_\ell$ in each ordering of the line. By (4) and (5),
$$
 \sum\operatorname{tr} JQT=\sum\langle AJ,AT\rangle
     =4\sum\langle P_Z d_p,2D-B\rangle=24d_*-M/8 .
$$
Here $\sum\langle P_Z d_p,D\rangle=-M/64$ by swapping $x,z$, and $\sum\langle P_Z d_p,B\rangle=-6d_*$. Using $F=4Q+T$ and (3) now gives
$$
     \sum_{x,i}\|A_iT\|_F^2=\sum_x\operatorname{tr}(JF^2)-288d_*+M.
$$
In any column only four branches can contribute. Write $D_i$ for the diagonal selector of branch $i$ in the column space. Subtracting one quarter of (1) gives the exact identity
$$
 \boxed{\quad 768\cdot2925(\overline n-4)+\tfrac32 M-\tfrac{33}{32}\Delta
       =\sum_{x,i}\|A_i T-\tfrac14 AT(I-D_i)\|_F^2 .\quad}
$$
This proves (2) and the adjusted threshold in the statement. All three terms here are global sums. Nothing asserts the corresponding bound at an individual line or root.

## 5. Verification and limits

Run from the repository root with assertions enabled.

~~~sh
python3 exterior/branch_matrix.py
python3 exterior/branch_matrix.py --model
~~~

The first command checks local sign blocks, coefficient arithmetic, and the counting identities for every possible pair of switched cardinalities. The optional second command constructs the matrices from distances at zero in the supplied model. It checks the signed matching independently by incidence through the opposite shell and evaluates the two midpoint counts on each of the five flags there. See [the log](branch_matrix.log).

The known example has $KT=0$ and $n_t=4$ in these checks. A proof of the required upper bound on the signed trace or on the combined midpoint and apartment statistic for arbitrary octagons is missing. In particular positivity alone gives neither upper bound.
