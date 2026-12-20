# How far above 24,576 must the line counts go?

20 December 2026. This is a quantitative version of [the sign-reversal argument](GO24-reversal.md). It uses the same notation, the [earlier gap in apartment counts](../thin/trace_gap.md) and one small enumeration with integer arithmetic. It leaves unrestricted uniqueness open.

**Theorem.** Write $N_\ell$ for the number of triples of points, one from each of the three depth-five sectors of a line, with all mutual point distances three. A second octagon of order $(2,4)$ must have
$$
                    \sum_\ell N_\ell\ \ge\ 71\,888\,880.
$$
The model has $71\,884\,800$, so the gap is at least **4,080 triples**. In particular an upper bound strictly below the first number would suffice.

More precisely, let $r_{o,e}(y)=(t_e(o,y)-20)/2$ for a root $o$, an unordered direction pair $e$, and an opposite $y$. We prove
$$
            \sum_{o,e,y} r_{o,e}(y)^2
                    \le 48\sum_\ell (N_\ell-24576).                  \tag{1}
$$

## 1. A lower bound on failure of reversal

Fix $o,e$ and write $r=r_{o,e}$. Use uniform probability on the outer shell $O$. Inner products and squared norms in this section use sums divided by 1024, even for vectors extended by zero to the full graph or defined on the third shell. Put $D=\mathbb E r^2$. By the outer equation $H(fr)=fr$ with $f$ changing sign exactly on the two colors in $e$,
$$
     \mathcal E=\sum_{i\in e}\mathbb E\big(r(y)+r(y_i)\big)^2
                 =\langle r,(H+3I)r\rangle .
$$
We will prove $\mathcal E\ge (D+\max(0,\mu))/4$, where $\mu$ is the mean of $r$.

For the three colors $k\notin e$ let $I_k$ be the activity indicator on $L_k$. Write
$$
       p_k=\mathbb E I_k,\quad \alpha_k=\mathbb E I_k s_k,\quad
       \mu=\sum_k p_k-1,\qquad \rho=\sum_k\alpha_k^2 .
$$
Thus $\mu=\mathbb E r$ and $\alpha_k=\mathbb E r s_k$ by independence of a parent and any other color's line. Let $t_k=\mathbb E(I_k\mid c_k)$ and decompose
$$
     r=\mu+\sum_k\alpha_k s_k + b + v,\qquad
     b=\sum_k(t_k-p_k-\alpha_k s_k),\qquad v=\sum_k(I_k-t_k).
$$
The four terms are orthogonal by the same independence. The individual summands of $v$ need not be orthogonal to each other.

Put $A=H+3I$. This operator kills the signs and acts by 8 on constants. The centered identity in [GO24-reversal §2](GO24-reversal.md) gives $\mathbb E(A b\mid c_k)=4(t_k-p_k-\alpha_k s_k)$ and $\mathbb E(A v\mid c_k)=0$, since $TB^t$ sums over the 64 descendants of each parent. Therefore
$$
                  \mathcal E=8\mu^2+4\|b\|^2+\langle v,A v\rangle .
$$
Extend $v$ by zero. It is perpendicular to constants and to the $-5$ eigenspace by (5) of that note since its individual parent means vanish. The remaining eigenvalues of $C+3I$ are $0,4,8$. The outer and third-shell blocks of $(C+3I)v$ are $Av$ and $B^tv$. It follows that
$$
                \langle v,Av\rangle\ge\tfrac18\|B^t v\|^2.
$$
Write $v=Bw$ by putting $I_k-t_k$ on the two children of each $L_k$, and zero on the two omitted colors. Then $\|w\|^2=U/8$, where $U=\sum_k\mathbb E(I_k-t_k)^2$, since each $L_k$ accounts for 16 outer points and two children. Expanding $\|B^t v-4w\|^2\ge0$ gives
$$
            \tfrac18\|B^t v\|^2\ge\|v\|^2-U/4 .
$$
Substituting the orthogonal norm decomposition proves
$$
             \mathcal E\ge D+7\mu^2-\rho-U/4.                       \tag{2}
$$

## 2. Bounding the scalar terms

Write $m_k=\mathbb E(f\mid c_k)$ as a function of the parent. It is zero for the two omitted colors. In the other colors $|m_k|\le t_k$, since the mean of $f$ on each outward line is $0$ or $\pm1$ with absolute value $I_k$. The variance identity gives $D=1-\sum_k\mathbb E m_k^2$. Using also the two half-means $p_k\pm\alpha_k$ of $t_k$, we get
$$
   U=\sum_k(p_k-\mathbb E t_k^2)
        \le \min\left(D+\mu,\ X\right),\qquad X=\sum_k(p_k-p_k^2)-\rho.  \tag{3}
$$
We describe a lower bound $D_*$ for $D$ based only on the half-means. For $l\ne k$ in the three colors,
$$
                      |m_k|\le 1-p_l .
$$
Indeed $fI_l$ is constant on each fiber of $L_l$ with overall mean zero, so its conditional mean at each $c_k$ is zero. This leaves only the inactive fraction $1-p_l$.

Let $c$ be $1-\max_{l\ne k}p_l$ rounded down to a multiple of $1/4$. At a parent, $t_k=a/4$ for $0\le a\le4$, and $m_k=(2j-a)/4$ for $0\le j\le a$. Hence $|m_k|\le c$. The following concave function bounds $m_k^2$ at $x=t_k$:
$$
 F_c(x)=
 \begin{cases}
 cx & x\le c,\\
 c^2-\tfrac54(x-c)&x>c,\ c=3/4,\\
 c^2 & \text{otherwise}.
 \end{cases}
$$
The special case uses $|m_k|\le1/2$ at $x=1$ when $c=3/4$, by the parity of $2j-a$. Average over the two halves using Jensen, writing $c(k)$ for the cap just defined. Then
$$
 D\ge D_*=\max\left(
   |\mu|,\ \max_k|\alpha_k|,\ \mu^2+\rho,\
   1-\tfrac12\sum_{k,\pm}F_{c(k)}(p_k\pm\alpha_k)\right).
$$
The first two bounds use $|r|\le r^2$ by integrality, and the third uses orthogonality.

There are only 153 possible unordered pairs of half-means per color. Each half contains 32 equally likely lines. Their means of $f$ are in $\{0,1,-1\}$ and sum to zero, by uniform trace signs with $s_k$ fixed. Thus an even number of the lines are active. Taking three of these unordered pairs, allowing repeats and ignoring color order, gives $\binom{155}{3}=608685$ choices. The exact check in [reversal_gap.py](reversal_gap.py) verifies
$$
             3D_*+28\mu^2-4\rho-\min(D_*+\mu,X)\ \ge\ \max(0,\mu)              \tag{4}
$$
on all choices. The left side is increasing in $D_*$. Replacing $D_*$ by $D$ in (4) and using (2)–(3) yields the asserted $\mathcal E\ge (D+\max(0,\mu))/4$.

## 3. Charging the failures to the lines

Now use ordinary sums. Fix an oriented choice of two points $x,y$ on a line $\ell$ with third point $z$. In the expression $r(x)+r(x_i)$, consider the occurrences with $x_i=y$, so the geodesic from $o$ to $x$ has the form
$$
                         o,a,c,z,x.
$$
Here $a$ ranges over the 64 depth-five points on the $z$ side, $o$ over the eight outward neighbors of $a$, and $e=\{i,j\}$ over the four choices $j\ne i$. Conversely each such choice occurs, by the tree paths of incidence length at most eight. Put $v_a=(R_x-R_y)a$. By [GO24-transport §5](GO24-transport.md) and the same substitution as in the proof of reversal,
$$
                  r(x)+r(y)=-\tfrac43\langle v_a,a_j\rangle .
$$
Here $a_j$ is the nearer neighbor for $x$ on direction $j$ at $o$.

The vector $v_a$ is perpendicular to the one-ball at $a$. Indeed $\langle R_x a,a\rangle=\langle R_y a,a\rangle=6$ and $\langle R_x a,o\rangle=\langle R_y a,o\rangle=-3$ for each outward neighbor. On the inward line $ac$ both projections kill $c$. The other point is $-a-c$, hence also perpendicular to $v_a$ by the equality at $a$. Consequently the two neighbors at $o$ on direction $j$ have opposite evaluations on $v_a$. Over the eight choices of $o$ their pairs are disjoint subsets of the second shell of $a$. The shell formula for $W_2(a)$ in [GO24-exterior §1](GO24-exterior.md) gives
$$
              \sum_{o,j}\langle v_a,a_j\rangle^2
                     \le \tfrac12\langle v_a,W_2(a)v_a\rangle
                     \le 12\|v_a\|^2 .
$$
Also $R_x-R_y$ kills the one-ball at $z$. Summing over the 64 choices of $a$, then enlarging to the full second shell at $z$, gives
$$
           \sum_a\|v_a\|^2
           \le24\|(R_x-R_y)(I-R_z)\|_F^2=48d_\ell
$$
by (7) of the reversal note. Thus this oriented choice contributes at most $(16/9)\cdot12\cdot48d_\ell=1024d_\ell$ to the sum of squared reversal errors. The six orientations together contribute at most $6144d_\ell=12(N_\ell-24576)$. Summing and applying the lower bound $D/4$ proves (1).

## 4. The total gap

At a root $o$ let $N_j$ count its apartment entries equal to $j$, and put $W=N_{22}+3N_{24}$. For a fixed pair, $r$ takes values $-1,0,1,2$ at counts $18,20,22,24$. Thus
$$
       \sum_e 1024(D_e+\mu_e)=2W.
$$
By [the trace gap](../thin/trace_gap.md), at least 68 roots in a second octagon have some entry different from 20. At each such root the following estimates apply.

* If $W>0$, the same theorem gives $W\ge1440$. Our lower bound on $\mathcal E$ now gives total squared reversal error at least $W/2\ge720$ at this root.
* If $W=0$, all deviations are nonpositive. In this case $(r(y)+r(y_i))^2\ge r(y)^2+r(y_i)^2$, so $\mathcal E\ge4D$. At least 480 entries differ from 20 by the trace gap, giving total squared reversal error at least $4\cdot480=1920$ at this root.

In all cases a second octagon must therefore satisfy
$$
       12\sum_\ell (N_\ell-24576)\ge68\cdot720=48960 .
$$
This gives the claimed gap of 4,080. In terms of the mean per line, proving a universal upper bound of 24,577 would already suffice.

## Reproduction

Run `python3 exterior/reversal_gap.py` from the repository root with assertions enabled. The checker uses integer units of $1/64$ for linear data and $1/4096$ for squared data. It tests the envelope on all allowed parent values and checks (4) over the full set of half-means. See [the output](reversal_gap.log). The only enumeration in this note is over necessary numerical margins. No test of the known model is used to exclude other geometries.
