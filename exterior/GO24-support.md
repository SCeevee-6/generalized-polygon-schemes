# A nonzero alternating form would suffice for GO(2,4)

Research note for independent review, 19 December 2026. This strengthens the final criterion of the accompanying GO24-exterior.md. The existence question remains open.

## Result

Use the real least-eigenvalue space $V$ of the point graph of an arbitrary generalized octagon of order $(2,4)$. Identify points with vectors $x$ so that
$$
 \langle x,y\rangle=(-2)^{4-d(x,y)},\qquad \sum_x xx^t=360I,\qquad \dim V=78.
$$
All distances are point distances. Let
$$
 \mathfrak h=\{L\in\mathfrak{so}(V):\langle Lx,y\rangle=0
                       \text{ for }d(x,y)\le2\}.
$$
For a real subspace $W\le V$ of dimension $m$, write $s(W)=\dim(\mathfrak h\cap\Lambda^2W)$. These are the skew maps in the kernel which kill $W^\perp$. Then
$$
 \boxed{\displaystyle s(W)\le m-\frac{89}{8424}m(78-m).}             \tag{1}
$$
In particular $s(W)<m$ whenever $0<m<78$. The strict inequality also has a shorter proof in §3. For example, a nonzero member of $\mathfrak h$ has rank at least six, and at most 14 independent members can be supported on a common 30-space.

**Consequence.** Let $\omega$ be a real alternating three-form on $V$ with
$$
              \omega(x,y,u)=0 \quad(d(x,y)\le2,\ u\in V).          \tag{2}
$$
If $\omega\ne0$, then its contraction map is injective. Indeed take $W$ to be the orthogonal complement of the kernel of $u\mapsto\omega(u,\cdot,\cdot)$. Its image consists of $m$ independent members of $\mathfrak h$ supported on $W$ by alternation. Thus $m=78$ and $\dim\mathfrak h=78$. By §§2–6 of GO24-exterior.md this forces binary opposition rank 26 and the Ree–Tits geometry. The support inequality and injectivity argument themselves use no classification of Lie algebras and no binary rank exclusion.

Consequently the universal problem can be posed as a homogeneous linear system with $\binom{78}3=76076$ unknowns. It suffices to prove that its rank is **less than 76076** in every such octagon. The classical solution space has dimension one by §5. A second octagon would have zero solution space. Section 6 reduces existence to matching local skew maps at distance three. Universal existence is still open.

## 1. A directional second moment

Write $q_x=xx^t$, $W_j(x)=\sum_{d(x,y)=j}q_y$. Let $\Pi_x$ and $I-R_x$ be the orthogonal projections onto the spans $U_x,D_x$ of the one-ball and two-ball. The orthogonal difference basis in GO24-exterior.md gives
$$
 \Pi_x=(W_1-W_0)/24,\qquad R_x=I+(W_0+W_1-W_2)/24.
$$
Write $C$ for adjacency, $f_u(x)=\langle x,u\rangle$, and use the symmetric tensors
$$
 g(u^4)=\|u\|^4,\quad Q=\sum_x x^{\otimes4},\quad
 \mathcal D(u^4)=(f_u^2)^t(C^2-25I)f_u^2-4320\|u\|^4 .
$$
Here $u^4$ means four copies of $u$. The [fourth-moment note, §2](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/fourth/GO24-fourth-moment.md) proves $\mathcal D$ has zero trace and $\mathcal D(x^4)=0$ for every point. In fact $\mathcal D(x,x,x,u)=0$ for all $u$. In the polarized formula the coefficient of $f_u$ is radial around $x$, and the sum of the point vectors on each shell is a multiple of $x$. Evaluation at $u=x$ gives zero.

Use the wedge metric on bivectors, equivalently half the Frobenius metric on skew maps. Define
$$
 T=\sum_x\Lambda^2\Pi_x,\qquad H=I-T/9,\qquad
 \mathcal R_A(u)=\sum_j\|A(u\wedge e_j)\|^2
$$
for an orthonormal basis $(e_j)$ and an operator $A$ on bivectors. The kernel of $T$ is $\mathfrak h$. No projection property of $H$ is assumed. Use $\mathcal D_u$ for contraction of $\mathcal D$ in the first slot. Tensor norms sum over all ordered indices.

**Directional identity.**
$$
 \boxed{\mathcal R_H(u)+\|\mathcal D_u\|^2/17915904=2\|u\|^2.}            \tag{3}
$$

To prove it let $A_{ijkl}=\sum_x(\Pi_x)_{ij}(\Pi_x)_{kl}$ and let $S$ be its full symmetrization. Write $A_u,S_u$ for the first contractions. Then
$$
                   576 S=\mathcal D+4320g+16Q.                    \tag{4}
$$
Indeed $24\langle u,\Pi_x u\rangle=((C-I)f_u^2)(x)$. On a line the values of $f_u$ sum to zero, so the square of the sum of their squares is twice the sum of their fourth powers. Summing gives $(f_u^2)^t C f_u^2=5\sum f_u^4$. The replacement of $C^2-25I$ by $(C-I)^2$ adds $16\sum f_u^4$.

The following scalar calculations hold for every unit $u$:
$$
 \|A_u\|^2=10350,\qquad \|Q_u\|^2=3110400,\qquad
 \|g_u\|^2=80/3,\qquad \langle g_u,Q_u\rangle=5760.
$$
For the first, sum $\sum_{x,y}\operatorname{tr}(\Pi_x\Pi_y)\Pi_x\Pi_y$. The trace coefficient is radial with values $(6,2,1,1/2,3/8)$ by the two-neighborhood calculation in the exterior note. This matrix sum is scalar. To see this, expand both projections in the $q$ family. Its coefficients on $q_a q_b$ are radial because the distance matrices form an algebra. Now $q_a q_b=\langle a,b\rangle ab^t$ and any radial matrix acts by a scalar on the point coordinate functions. Taking the trace and dividing by 78 gives $1755(36+40+80+160+144)/78$. The $Q$ calculation uses the same radial argument with the fourth powers of the Gram entries in the trace. The last two follow by contracting $g_{ijkl}=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/3$.

The first contraction of $\mathcal D$ is orthogonal to both $g_u$ and $Q_u$ by trace and the triple-point vanishing. Equation (4) therefore gives $\|S_u\|^2=6300+\|\mathcal D_u\|^2/576^2$ for unit $u$. The three pairings of $A_u$ have equal norms and equal pairwise inner products, since they permute the three free indices. The difference of two pairings gives the matrix coefficients of $T$ on $u\wedge e_j$. Counting the output wedge once gives
$$
 \mathcal R_T(u)=\tfrac32(\|A_u\|^2-\|S_u\|^2).
$$
Finally $\sum_j\langle u\wedge e_j,T(u\wedge e_j)\rangle=5\sum_x\langle u,\Pi_x u\rangle=675$ for unit $u$, since $\sum_x\Pi_x=135I$. Expanding $H$ gives (3).

## 2. An invertible map on symmetric matrices

For self-adjoint $A$ on bivectors use the linear map defined by
$$
 \langle e_j,\Psi_A(uv^t)e_l\rangle=\langle A(u\wedge e_j),v\wedge e_l\rangle .
$$
It maps symmetric matrices to symmetric matrices. Use the Frobenius metric on these. For a fourth tensor use the paired indices to denote its action on symmetric matrices as well. Write $J(M)=\sum_x\operatorname{tr}(\Pi_x M)\Pi_x$ and $K(M)=\sum_x\Pi_x M\Pi_x$. Then
$$
 \Psi_H(M)=\operatorname{tr}(M)I-M-(J-K)(M)/9.
$$
Equation (4) has $3S=J+2K$, so
$$
 \Phi_0=\Psi_H-\mathcal D/3456
        =\tfrac{17}{12}\operatorname{tr}(\cdot)I-\tfrac16\mathrm{Id}-J/6+Q/216.
$$
Let $P$ be the orthogonal projector onto the image of the adjacency 1-eigenspace under $c\mapsto\sum_x c_x q_x$. Then
$$
 \boxed{\Phi_0(M)=\tfrac1{36}\operatorname{tr}(M)I-M/6+2P(M)/3.}   \tag{5}
$$
Indeed the Gram eigenvalues of the $q_x$ are $5760,720,144,144,0$ at adjacency eigenvalues $10,5,1,-3,-5$. On the images the multipliers of $J$ are the Gram eigenvalues times $(\theta-1)^2/576$. On the perpendicular complement $J,Q$ both vanish. This gives (5), with eigenvalues $2,1/2,-1/6$. In particular $\Phi_0$ has no kernel.

## 3. Strict bound without the numerical refinement

Take $B$ the orthogonal projection onto $\mathfrak h\cap\Lambda^2W$, of rank $s=s(W)$. Since $HB=BH=B$, writing $H'=H-B$ gives
$$
 \sum_{u\in\mathcal B_W}\left(\mathcal R_{H'}(u)+\|\mathcal D_u\|^2/17915904\right)=2(m-s),           \tag{6}
$$
where $\mathcal B_W$ is any orthonormal basis of $W$. Indeed $B$ is supported on $\Lambda^2W$ and the ordered wedge sum counts its rank twice.

If $m=s$, then for all $u\in W$ the first contraction $\mathcal D_u$ vanishes and $H'$ kills $u\wedge V$. For $v\perp W$ it follows that $\Psi_H(uv^t)=0$, since the image of $H$ on $u\wedge V$ lies in $\Lambda^2W$. Thus (5) kills $uv^t+vu^t$. If $W$ is nonzero and proper, choose nonzero $u,v$ to contradict invertibility. This proves the strict bound and the injectivity implication.

## 4. Quantitative refinement

Use $u$ in an orthonormal basis of $W$ and $v$ in one of $W^\perp$, and set $X_{uv}=(uv^t+vu^t)/\sqrt2$. We first show
$$
             \sum_{u,v}\|\Phi_0(X_{uv})\|^2\le 6(m-s).           \tag{7}
$$
The $B$ term vanishes on these arguments. With $u$ fixed, put $A_{jkl}=\langle H'(u\wedge e_j),e_k\wedge e_l\rangle$, so $\|A\|^2=2\mathcal R_{H'}(u)$. The symmetrization $A^+_{jkl}=(A_{jkl}+A_{lkj})/2$ has norm squared at most $3\|A\|^2/4$. Indeed the squared norm of the cyclic sum is $3\|A\|^2+6\sum A_{jkl}A_{ljk}\ge0$ and the last two slots are skew. Also $A^+$ is orthogonal to the fully symmetric $\mathcal D_u$. Extending the sum in $v$ to a full basis **after removing $B$**, the resulting squared norm is
$$
 2\|A^+-\mathcal D_u/3456\|^2
 \le 3\mathcal R_{H'}(u)+2\|\mathcal D_u\|^2/3456^2 .
$$
Since $2\cdot17915904=3\cdot3456^2$, (6) proves (7).

For a lower bound let $M_i$ be a Frobenius-orthonormal basis of the range of $P$ and $Y(Z)=\sum_i M_i Z M_i$. We need
$$
 Y(I)=25I/3,\qquad \langle Z,Y(Z)\rangle\le(25/12)\|Z\|^2
                       \quad(Z=Z^t,\ \operatorname{tr} Z=0).       \tag{8}
$$
In fact $Y=(25/12)\mathrm{Id}-K/4+Q/144$. To check this let $E$ be the adjacency 1-eigenprojector. Its radial coefficients are $(10/27,1/27,-5/108,-1/216,5/864)$. The coefficients on $q_x Z q_y$ in $Y$ are $E_{xy}/144$ by the Gram eigenvalue. In $K$ they are $((C-I)^2)_{xy}/576$. Subtracting the stated expression for $Y$ leaves coefficients $G_{xy}/41472$, using $\sum q_x=360I$. Their contribution is zero since $\sum x^{\otimes3}=0$, obtained by summing the cubed Gram entries. Substitution at $I$ proves the first identity of (8).

Put $a_x=x^t Z x/16$, a zero-sum function. In the orthonormal basis of $U_x$ consisting of $x/4$ and the five differences $(y-z)/\sqrt{48}$, keep the diagonal entries and the first row and column in the Frobenius norm. The other five diagonal entries are $(2a_y+2a_z-a_x)/3$ and the first row entries off the diagonal are $(a_z-a_y)/\sqrt3$. On each line the sum of the three squared difference-direction diagonals is the sum of the three $a$ squares. Thus
$$
 \langle Z,K(Z)\rangle\ge 6\|a\|^2+\tfrac23 a^t(10I-C)a
          \ge\tfrac{28}{3}\|a\|^2\ge \langle Z,Q(Z)\rangle/36.
$$
This proves (8).

With $N$ projection onto $W$, splitting off $mI/78$ from $N$ now gives
$$
 \sum_{u,v}\|P(X_{uv})\|^2=2\sum_i\|N M_i(I-N)\|^2
 =2\left(25m/3-\langle N,Y(N)\rangle\right)
 \ge\tfrac{25}{156}m(78-m).
$$
On traceless symmetric inputs (5) gives $\|\Phi_0(X)\|^2=\|X\|^2/36+2\|P(X)\|^2/9$. Apply (7) to obtain (1).

## 5. Dimension and local equations for a solution

Whenever there is a nonzero solution, the preceding argument and §§3–4 of the exterior note identify $V$ with a compact simple Lie algebra and $\mathfrak h$ with its adjoint algebra. Every solution thus has contractions $L_u=\operatorname{ad}(Au)$ for a linear $A$, with $\langle L_u v,w\rangle=\omega(u,v,w)$. Alternation implies $\operatorname{ad}(Au)=\operatorname{ad}(u)A$. For the Killing form the difference between the two pairings of $Au,v$ and $u,Av$ is
$$
 \operatorname{tr}(A[\operatorname{ad}(v),\operatorname{ad}(u)])
 =\operatorname{tr}(\operatorname{ad}(A[v,u]))=0.
$$
Thus $A$ is self-adjoint for the negative Killing metric. Taking adjoints shows $A$ commutes with all adjoint actions. Its eigenspaces are ideals, so $A$ is scalar. The solution space is therefore one-dimensional.

Here is a local constraint available **before** this identification. Even for an arbitrary matrix assignment satisfying
$$
             L_x=R_x L_x R_x,\qquad L_x+L_y+L_z=0\quad(x,y,z\text{ a line}),        \tag{9}
$$
we have, for $x\sim y$,
$$
              R_yL_x=-L_yR_x,\qquad R_yL_x=L_x R_y .             \tag{10}
$$
The contractions of (2) obey (9), since they are skew and kill $D_x$.

Indeed $\sum_{y\sim x}R_y=4I+R_x-4\Pi_x$. This follows by substituting the shell formulas and using $W_3=120I+5W_0-3W_1+W_2$ from $\sum_p q_p=360I$ and $\sum_p p^{\otimes3}=0$. On the range of $R_x$ this neighbor sum acts as five. Now sum
$$
                     \|R_y L_x+L_y R_x\|_F^2
$$
over ordered adjacent pairs. The two square terms give $10\sum_x\|L_x\|_F^2$. The inner product reduces to $\operatorname{tr}(L_x^t L_y)$ by (9), and the line sums give $\sum_{y\sim x}L_y=-5L_x$. Thus the total vanishes.

On the line $x,y,z$ the first identity gives $(R_y+R_z)L_x=L_x$. Set $B=R_yL_x=-L_y R_x$. Since $R_z L_x=(I-R_y)L_x$ and $R_z$ is a projection, $R_z B=0$. Also $(R_x+R_z)B=B$ by the formula at $y$. Thus $R_xB=B$. The same range argument for the transposed assignment gives $B R_y=B$ using $B^t=-R_xL_y^t$. Hence $R_yL_x=R_yL_x R_y$. Applying this last result to the transposes as well gives commutation. In particular the image of $L_x$ splits orthogonally as the images of $R_yL_x$ and $R_z L_x$ on every line. On the first part $L_y$ acts as $-L_x$ and $L_z$ vanishes, and likewise for the other part.

A useful exact procedure is to compute the local vector spaces
$$
 \mathcal K_x=\{A\in\mathfrak h:A=R_x A R_x,\quad [A,R_y]=0\ (y\sim x)\}.
$$
Look for $L_x\in\mathcal K_x$ with zero line sums and $L_x y=-L_y x$ for all point pairs. These linear conditions are equivalent to (2). Indeed each scalar coordinate of the assignment is a $-5$ eigenfunction by the line sums, hence a linear functional of $x$. Skew symmetry in the last two slots and the displayed antisymmetry then give a three-form. By injectivity, even **one** zero local space rules out (2) in that geometry.

## 6. Distance three alone suffices

There is a simpler existence test. Take one skew map per point, subject only to
$$
       L_x=R_x L_x R_x,\qquad L_x y=-L_y x\quad(d(x,y)=3).       \tag{11}
$$
There is **no** requirement here that $L_x$ belong to $\mathfrak h$, sum to zero on lines, or be linear in $x$. Every solution nevertheless comes from a form in (2). This is the main reduction for seeking a solution.

In fact use either sign $L_x y=\epsilon L_y x$ with $\epsilon=\pm1$. The equation holds for all distances at most three since both sides vanish through distance two. On a line $\ell$ put
$$
            S_\ell=\sum_{x\in\ell} L_x,\qquad
            P_\ell=\operatorname{proj}\bigcap_{x\in\ell}R_x V .
$$
For any point $t$ within distance two of some point of $\ell$, all three distances are at most three. Hence $S_\ell t=\epsilon L_t\sum_{x\in\ell} x=0$. Skew symmetry now gives $S_\ell=P_\ell S_\ell P_\ell$.

For the duration of this one line write $P=P_\ell$, $B_x=P L_x P$ and $A_x=L_x-B_x$. Then $A_x=R_x A_x R_x$ and $\sum_{x\in\ell} A_x=0$. With the sum over all six ordered distinct pairs on the line, expansion gives
$$
 0\le\sum_{x\ne y}\|R_y A_x+A_y R_x\|_F^2
      =2\sum_{x\ne y}\|R_y A_x\|_F^2-2\sum_{x\in\ell}\|A_x\|_F^2 .
$$
Since $R_y B_x=B_x$ and $P R_y A_x P=0$, this implies
$$
      \sum_{x\ne y\in\ell}\|R_y L_x\|_F^2
         \ \ge\ \sum_{x\in\ell}\big(\|L_x\|_F^2+\|P L_x P\|_F^2\big).
$$
Summing over all lines, the left side is exactly $5\sum_x\|L_x\|_F^2$ by the projection sum from §5. This is also the sum of the first terms on the right, because each point is on five lines. Thus every $P L_x P=0$, proving $S_\ell=0$ on every line.

It follows that the family extends linearly to $V$. For fixed $x$, the map $v\mapsto L_x v-\epsilon L_v x$ kills the three-ball, which spans $V$. Indeed $W_3(x)$ acts as 120 on $D_x^\perp$ by the formula in §5. Thus the exchange law holds everywhere. With sign $-1$ we obtain (2) by alternation and the support condition. With sign $+1$ the tensor is symmetric in its first two slots and skew in its last two, hence zero by applying the two decompositions of the transposition $(13)$ into adjacent swaps.

### A spectral version

On the orthogonal sum $\bigoplus_x\mathfrak{so}(R_x V)$ with the Frobenius metric define
$$
 (\mathcal B L)_x=-\frac1{120} R_x\,\operatorname{skew}
       \left(\sum_{d(x,y)=3}(L_y x)y^t\right) R_x ,
 \qquad \operatorname{skew}(M)=(M-M^t)/2 .
$$
The ordered pair sum shows self-adjointness. The shell formula gives $\sum_{d(x,y)=3}\|L_x y\|^2=120\|L_x\|_F^2$ for fixed $x$. Consequently
$$
 \langle L,(I\mp\mathcal B)L\rangle=
         \frac1{240}\sum_{x,y:\,d(x,y)=3}\|L_x y\pm L_y x\|^2.
$$
The spectrum is in $(-1,1]$. The eigenvalue $1$ is present precisely when (11) has a nonzero solution, and is then simple. In particular to force uniqueness it suffices to prove $\|\mathcal B\|\ge1$ for arbitrary octagons. The energy identity supplies the reverse inequality.

## 7. Another test using only the one-ball and two-ball projections

Fix a root $b$. For a point $c$ at distance two consider its 64 descendants opposite $b$. At the root remove the direction toward $c$ and take the other four nearest-neighbor signs modulo simultaneous reversal. There are four possible classes of fixed parity by [uniform parity](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/thin/uniform_trace_parity.md). Write $p_i$ for their proportions, including zeros. Let $t_e(b,y)$ be the apartment count at the pair of directions $e$ and opposite $y$.

On the off-path four-space in $U_b$, the eigenvalues of $\Pi_b R_c \Pi_b$ are
$$
                             1-2p_i\quad(i=1,2,3,4).             \tag{12}
$$
The remaining two directions in $U_b$ are killed. To see this, use normalized differences for the four off-path directions. In the difference basis for $D_c$ only the 32 second-shell differences reached by leaving $c$ away from $b$ can pair with this four-space. For all other basis vectors the two endpoints at $b$ are equidistant from each point used, by the tree distances. Each of the 32 differences pairs by a column $s/8$ up to sign, where $s$ is the four-sign vector for one of its two endpoints. Indeed these endpoints are opposite $b$ and their signs reverse on all four off-path directions. The differences of Gram entries are $\pm 6$ before division by 48. Each class contributes $32p_i$ such columns. The four class representatives are orthogonal of squared norm four, which proves (12). In particular $p_i\le1/2$.

The commutator vanishes exactly for the distribution $(1/2,1/2,0,0)$ up to permutation, since
$$
             \|[R_c,\Pi_b]\|_F^2=2\left(2-4\sum_i p_i^2\right).
$$
This is exactly the parent witness of [three lines](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/signed/three_lines.md). Consequently finding a commuting parent in each of two distinct directions at every root would suffice for uniqueness. A second octagon must have at least one root with at least 64 noncommuting parents.

In fact there is an exact variance formula
$$
 \boxed{\displaystyle\sum_{e,y}(t_e(b,y)-20)^2
          =256\sum_{d(b,c)=2}\|[R_c,\Pi_b]\|_F^2.}               \tag{13}
$$
For a direction pair $e$ let $m_{e,c}$ be the mean of its sign product on the 64 descendants. It is zero when $e$ includes the direction to $c$. Equation (2) of [apartment trace counts](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/thin/apartment_trace_counts.md) gives
$$
 \sum_y(t_e(b,y)-20)^2=4096-256\sum_c m_{e,c}^2
$$
because the child sum there equals $64m_{e,c}$. At a parent the six off-path products give the three nonconstant characters of the four classes, twice up to signs. Thus $\sum_e m_{e,c}^2=2(4\sum_i p_i^2-1)$. Summing over ten direction pairs and 80 parents proves (13).

### The third point on a middle line

For a path $x,a,t,y$ of length three between points at distance three, let $b$ be the third point on the line $at$. Define
$$
                         J_{xy}=U_b\cap R_x V\cap R_y V .
$$
This space is either zero or one-dimensional. It is one-dimensional exactly when the parents $x,y$ at $b$ both witness the **same matching** of the four off-path directions. Thus finding even one such path at a root $b$ gives two witnesses in the same direction with the two different first neighbors.

Indeed $U_b\cap R_x V$ is the eigenvalue-one space from (12), spanned by the absent classes, and likewise for $y$. Each has dimension at most two. The two four-sign bases have opposite parities, because the inward sign at $b$ is opposite on the two sets of descendants. Every inner product between normalized vectors of the two bases has magnitude $1/2$. A single vector in either basis cannot belong to a span of only two vectors in the other basis. Thus both parents must have exactly two present classes.

When two classes are present, the two sign positions on which their representatives agree and the two on which they disagree give the witnessed matching, independently of the choices of representatives. In coordinates $z_i$ of the off-path four-space, the orthogonal complement to the two present classes is specified on each matched pair by $z_i=\sigma_{ij}z_j$, with $\sigma_{ij}$ the negative of the constant product on that pair. The product of the two $\sigma$ values is the parity of the four signs. If the two matchings differ their union is a four-cycle with sign product $-1$, forcing all coordinates zero. If they agree then one pair has agreeing prescriptions and one has opposite prescriptions. This gives exactly one dimension.

For the classical model the checker finds $0\ne L_x y\in J_{xy}$ for every length-three geodesic starting at point zero. Transitivity and uniqueness up to scale of the form extend this to all starting points in that model. An arbitrary solution of (11) immediately gives $L_x y\in R_x V\cap R_y V$. The stronger middle-line property has only been tested here on the classical example. It is not used to justify (11) or to infer existence.

## 8. Verification and limits

Run from the extracted directory with Python 3.10 or later and assertions enabled. The model checks require NumPy and SciPy.

~~~sh
python3 verify.py
python3 verify.py --model
python3 check.py --model
~~~

The first command uses rational arithmetic to check the constants of §§1–4. The second uses the point generators and graph construction from the accompanying exterior note. It computes the projections on point evaluation columns by integer shell sums. It checks the compressed matrices for all 80 parents at point zero. The model has 32,32,0,0 descendants in the four classes after sorting.

At zero the five neighbor projection choices split the residual 32-space into sixteen orthogonal two-planes. A skew matrix supported there and commuting with all neighbors has one parameter per plane. The near-pair equations on these parameters have rank 15, checked by rational elimination on their Gram matrix. The code then takes the nonzero solution and transports it by permutations to all points. It checks all 2,925 line sums, verifies alternation on a basis of 78 point vectors, and tests (11) on all 1,123,200 ordered distance-three pairs. It also checks membership in $U_b$ and nonvanishing on the 640 paths from zero by the projection formula in §1. The basis and the rank of the contraction map have certificates by reduction modulo 101. The line sums guarantee linear extension as in §5. Transport by automorphisms preserves membership in $\mathfrak h$. This constructs the form in the classical model without using the Lie classification to find it.

The integer products are small. Columns under projection are evaluations of eight times the projections of point vectors and have absolute value at most 128. The two columns selected per plane are rescaled and checked to have entries of absolute value at most 12. Thus entries in the near-pair system have magnitude at most 288, with fewer than 80,000 rows. The Gram and transport calculations fit in signed 64-bit integers. The third command replays the older exterior checks.

The calculations test constants and the classical example. They do not establish (2) for a general octagon. An existence proof, or a direct argument giving two witnessed directions at every root, would still be needed to finish this approach.
