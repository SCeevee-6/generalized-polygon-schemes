# A noncancellation theorem and a scalar test for the explicit GO(2,4) candidate

20 December 2026. Research proof for review. The unrestricted uniqueness problem remains open.

We use the notation of [GO24-support](GO24-support.md), [GO24-transport](GO24-transport.md) and [GO24-flags](GO24-flags.md), at [ae28388](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/ae28388984925240af53b8a9403633f0631591cc/exterior). Points are vectors in the real 78-space $V$, with $x^ty=(-2)^{4-d(x,y)}$. All matrix norms are Frobenius unless explicitly stated. We identify bivectors with skew matrices using $u\wedge v=uv^t-vu^t$ and use the wedge metric on the domain of $F$.

There are two results.

1. **Noncancellation.** For any skew family with zero line sums and $-L_x^2=R_x$ at every point, the cyclic sum of its tensor cannot be zero. In fact the map $u\mapsto L_u$ always has rank at least 63, while cancellation would force rank at most 62. No exchange assumption is needed. If the maps also vanish in the wedge pairing on pairs at distance at most two, this proves existence of the desired three-form.
2. **A test using only lines and their incidences.** For the explicit candidate define $J_\ell$ by (1) below. Then
$$
 \boxed{\quad 5\sum_x\|L_x\|^2-\sum_\ell\operatorname{tr}J_\ell^4\ \le\ 140400.\quad}
$$
Equality forces recognition. The known octagon attains equality. In particular a reverse bound would suffice, without testing exchange on the distance-three pairs or excluding the fourth-tensor eigenvalue $-2880$. The proof below gives only the displayed direction.

## 1. The line inequality

Let $F$ be the frame operator of unit line bivectors. Use cyclic order $x,y,z$ on $\ell$ and put
$$
 J_\ell=\tfrac13\left(F(x\wedge y)-\tfrac32 x\wedge y\right),\quad
 M_\ell=R_x+R_y+R_z,\quad \Delta_{x,\ell}=R_y-R_z .              \tag{1}
$$
Here $R_x$ projects onto the orthogonal complement of the span $D_x$ of the two-ball at $x$. Write $U_x$ for the one-ball span, $\Pi_x$ for its projection and
$$
 C_{x,\ell}=R_x\operatorname{skew}(J_\ell\Delta_{x,\ell})R_x,
 \qquad L_x=\tfrac15\sum_{\ell\ni x} C_{x,\ell}.
$$
These $L_x$ are exactly the candidate in GO24-flags, since the plane of the line is killed by all three residual projections. Both signs in the product change upon reversing a line. The subtracted term in (1) removes the known action on the line plane.

Fix a line and abbreviate $J=J_\ell$, $M=M_\ell$, $D=J^tJ$. Put $b_\ell=\sum_{x\in\ell}\|C_{x,\ell}\|^2$. Dropping orthogonal projections and using $\|\Delta_{x,\ell}\|_{\rm op}\le1$ gives two bounds
$$
 b_\ell\le \sum_{x\in\ell}\|R_x J\|^2=\operatorname{tr}(DM),\qquad
 b_\ell\le \sum_{x\in\ell}\|J\Delta_{x,\ell}\|^2
        =\operatorname{tr}(D(3M-M^2)).
$$
In the first inequality take the skew part after compression, which gives the same result. The second uses the expansion of the three squared differences, valid without commutation. Averaging yields
$$
 b_\ell\le\operatorname{tr}(D W),\qquad
 W=2M-\tfrac12M^2=2I-\tfrac12(M-2I)^2 .
$$
Because $0\le M\le3I$, one has $0\le W\le2I$. The ranks 32 and pair overlaps 16 give $\operatorname{tr}M=96$, $\operatorname{tr}M^2=192$, and $\operatorname{tr}W=96$. Hence
$$
 b_\ell\le\operatorname{tr}(D^2)+\tfrac14\operatorname{tr}(W^2)
      \le \operatorname{tr}(J^4)+48.
$$
The first step uses $\|D-W/2\|^2\ge0$. Summing and using the five-term average proves the asserted bound. More explicitly, the difference of the right and left sides of the boxed inequality is
$$
 \sum_{\ell}\sum_{x\in\ell}\|C_{x,\ell}-L_x\|^2+
 \sum_\ell\left(\operatorname{tr}(D W)-b_\ell+
 \|D-W/2\|^2+\tfrac14\operatorname{tr}(W(2I-W))\right),           \tag{2}
$$
where $D,W$ inside the second sum are for the indicated line. Every term is nonnegative.

## 2. What equality forces

Equality requires $W^2=2W$, so $M$ has only eigenvalues 0 and 2. Write $M=2P$. Each $R_x$ on this line has range inside $P V$. The three projections $P-R_x$ sum to $P$, so their images are mutually orthogonal. Thus on $P V$ every direction belongs to exactly two residual spaces in their simultaneous orthogonal decomposition. In particular the $R_x$ commute on this line, their triple intersection is zero, and $\Delta_{x,\ell}^2=R_x$.

Also $J^tJ=W/2=P$, so $J$ vanishes on $P^\perp$ and is an orthogonal complex structure on $P V$. Both bounds averaged in §1 are equalities. Equality in the second makes every $J\Delta_{x,\ell}$ skew and supported on $R_x V$, as skew compression is an orthogonal projection. Therefore $J$ commutes with every $\Delta_{x,\ell}$, and with each $R_x$ since it commutes with their sum as well. The first sum in (2) now implies
$$
                  L_x=J_\ell\Delta_{x,\ell}\quad(x\in\ell).
$$
This proves zero line sums and $-L_x^2=R_x$ simultaneously. In particular the five uncompressed contributions at every point agree.

### Vanishing on nearby pairs

The family extends linearly to $V$ by the line sums, since each scalar coordinate on points is a $-5$ eigenfunction. Write
$$
 \langle u,b(p,q)\rangle=\langle L_u p,q\rangle .
$$
The argument in GO24-flags §3 applies. For clarity, support gives $b(p,q)\in R_p V\cap R_q V$ for point arguments. For fixed $q$ and neighbors $p,a$, projecting the three-term line sum for $b(\cdot,q)$ to the intersection of $R_p V,R_a V$ gives
$$
 R_a b(p,q)=-R_p b(a,q).
$$
Taking $a=q$ proves $b(p,q)=0$ for neighbors. For distance two with middle $a$ we obtain $b(p,q)\in D_a$.

We now verify the extra local condition that was left as equation (8) of GO24-flags. For $w$ at distance two from $a$, write $a,c,w$ for its path, $\ell=\{w,c,w'\}$. Let $e_i,e_j$ be normalized neighbor differences at $a$ on two distinct directions other than $ac$. Both are in $D_c$. On $D_c$, $L_w$ agrees with $\pm J_\ell$, since $D_c$ is the orthogonal sum of $P^\perp$ and the common image of $R_w,R_{w'}$ on this line. But
$$
                     \langle J_\ell e_i,e_j\rangle=0 .
$$
Indeed $c\perp e_i,e_j$, which takes care of the bare wedge in (1). For the other term use self-adjointness of $F$ and the unconditional identity of GO24-transport §6 that $(F-3I/4)(e_i\wedge e_j)$ belongs to $\Lambda^2 U_a^\perp$. Its pairing with $c\wedge w$ is zero because $c\in U_a$.

For $p,a,q$ as above, $b(p,q)$ is perpendicular to $U_a$ and the two whole second-shell branches towards $p,q$, since these are covered by $D_p,D_q$. In the other branches write $p,q$ as $-a/2$ plus signed multiples of $e_i,e_j$. Terms involving $a$ drop out by the adjacent vanishing. The preceding calculation kills all remaining second-shell coordinates. Thus $b(p,q)=0$ also at distance two. Equivalently $L_u\in\mathfrak h$ for all $u$, where $\mathfrak h$ is the skew kernel of the exterior note.

## 3. The cyclic sum cannot cancel

The rest of the proof concerns **any** skew family with zero line sums and $-L_x^2=R_x$ at every point. It does not assume the flag formula or the nearby-pair conclusion of §2. Use the linear extension and set
$$
 T(u,v,w)=\langle L_u v,w\rangle,\qquad
 \Omega(u,v,w)=T(u,v,w)+T(v,w,u)+T(w,u,v).
$$
This sum is alternating because $T$ is skew in its last two slots. Assume towards contradiction that $\Omega=0$. If $p,q$ are points at distance at most two then $L_p q=L_q p=0$, so cancellation itself implies $T(u,p,q)=0$. Thus all $L_u\in\mathfrak h$ under this assumption.

Write $m=\operatorname{rank}(u\mapsto L_u)$ and let $S_w$ be the symmetric matrix of the form
$$
             (u,v)\mapsto (T(u,v,w)+T(v,u,w))/2 .
$$
Let $s=\operatorname{rank}(w\mapsto S_w)$ and $n=78-s$. By GO24-flags §4 every $S_w$ is in the $-2880$ eigenspace of the fourth tensor $\mathcal D$. Summing (3) of GO24-support over a basis gives
$$
 m+\tfrac{25}{108}s\le78 .                                           \tag{3}
$$
Indeed the skew operator $H$ there is identity on $\mathfrak h$, the ordered wedge sum counts $2\|H\|_{\rm HS}^2$, and $\|\mathcal D\|^2\ge2880^2 s$ with $2880^2/(2\cdot17915904)=25/108$.

Take $W=(\ker L)^\perp$ and $N=\ker S$. Since $\sum_x q_x=360I$ and $\sum_x R_x=720I$, for an orthonormal basis $(e_i)$
$$
                         \sum_i L_{e_i}^t L_{e_i}=2I.                  \tag{4}
$$
For $w\in N$, the identity $S_w=0$ and cyclic cancellation give $L_w u=2L_u w$ for every $u$. Consequently $\|L_w\|^2=8\|w\|^2$ by (4). In particular $N\cap\ker L=0$. Each such $L_w$ kills both $\ker L$ and $N$, the latter by interchanging two members of $N$. The space $(N+\ker L)^\perp$ has dimension $m-n$. For each unit input $v$ the sum of $\|L_w v\|^2$ over an orthonormal basis of $N$ is at most two by (4). Summing on that $(m-n)$-space gives
$$
                       8n\le2(m-n),\qquad n\le m/5.
$$
Together with (3) this gives $m\le6474/103<63$.

## 4. A universal lower bound of 63 for the rank of a normalized family

Drop the assumption of cyclic cancellation for this section. Retain skew symmetry, zero line sums and $-L_x^2=R_x$.

On all real matrices define the operator $B(uv^t)=L_u^t L_v$. It preserves the symmetric and skew subspaces. For $A_i u=L_u e_i$ one has $B(Z)=\sum_i A_i Z A_i^t$, using skew symmetry of each $L_u$. Equation (4) gives $\langle A_i,A_j\rangle=2\delta_{ij}$, hence
$$
                          \|B\|_{\rm HS}^2=312 .
$$
The Hilbert–Schmidt metric here uses ordinary Frobenius norms throughout. Each $A_i$ has trace zero by $L_x x=0$ and the point frame. On symmetric matrices the operator trace is therefore
$$
 \operatorname{tr}B_{\rm sym}
  =\tfrac12\sum_i\big((\operatorname{tr}A_i)^2+\operatorname{tr}(A_i^2)\big)=39-\|\Omega\|^2/12\le39 .
$$
For the last equality, $\sum_i\operatorname{tr}(A_i^2)=\sum_{u,i,v} T_{uiv}T_{viu}$. Interchanging the last slots turns this into the negative inner product with a cyclic permutation. If $c$ is that cyclic inner product then $\|\Omega\|^2=3\|T\|^2+6c$, and $\|T\|^2=156$ by (4). Thus the trace is $-c/2$.

Put $\mathcal Q=\operatorname{span}\{q_x\}$ inside symmetric matrices. Its dimension is 1677. The identities $B(q_x)=R_x$ determine $B|_{\mathcal Q}$. On the scalar, 650-dimensional and remaining 1026-dimensional pieces of $\mathcal Q$ its eigenvalues are $2,1/2,-1/6$, respectively. This uses only $R_x=I+(W_0+W_1-W_2)/24$ and the Gram multipliers of the point dyads in GO24-support §2. In particular the restriction has trace 156.

All input rows of $B_{\rm sym}$, meaning the image of its adjoint, are supported in $\operatorname{Sym}^2 W$, of dimension $d=m(m+1)/2$. As $B$ is injective on $\mathcal Q$, orthogonal projection of $\mathcal Q$ to this space has rank 1677, giving $m\ge58$. We bound the squared row norms in four mutually orthogonal output spaces.

* The scalar output costs at least 4.
* Write $P$ for the 650-dimensional projector of GO24-support §2, and let $t$ be the sum of squared lengths of an orthonormal basis of its image after projection onto $\operatorname{Sym}^2 W$. Its output costs at least $325^2/t$. Indeed its diagonal trace 325 is the sum of row pairings with those projected vectors. Apply Cauchy.
* For the other 1026 outputs in $\mathcal Q$ the analogous trace is $-171$ and the projected mass is at most $d-t$. The cost is at least $171^2/(d-t)$.
* On $\mathcal Q^\perp$ the diagonal trace is at most $39-156=-117$. The rows lie in $\operatorname{Sym}^2 W\cap\mathcal Q^\perp$ because $B(\mathcal Q)\subset\mathcal Q$. This intersection has dimension $d-1677$, so these outputs cost at least $117^2/(d-1677)$.

If $N_W$ projects to $W$, then $t=\langle N_W,Y(N_W)\rangle$ for the operator $Y$ of GO24-support §4. Splitting off the scalar part and applying (8) there gives
$$
                 t\le t_m=\frac{25m^2}{3\cdot78}+\frac{25m(78-m)}{12\cdot78}.
$$
For $58\le m\le62$ this is below $325d/(325+171)$, so the sum of the two middle bounds decreases up to $t_m$. We obtain
$$
 312\ge\|B_{\rm sym}\|_{\rm HS}^2\ge
 4+\frac{325^2}{t_m}+\frac{171^2}{d-t_m}+\frac{117^2}{d-1677}>312 .
$$
The smallest lower bound in this range is $18815041535/59826404>314$ at $m=62$. Thus every normalized family has $m\ge63$. Combining this with §3 rules out cyclic cancellation.

Under equality in §1 the nearby-pair conclusion of §2 shows $\Omega$ vanishes whenever two point arguments are at distance at most two. Thus GO24-support §§1–3 give 78 independent contractions and GO24-exterior §§2–6 give recognition. The proof produces the alternating form by cyclic summation. It does not assume that the candidate is alternating in order to apply the rank contradiction.

## 5. Verification and remaining issue

Run from the repository root with assertions enabled.

~~~sh
python3 exterior/saturation.py
python3 exterior/saturation.py --model
~~~

The first command checks the numerical bounds in §§1, 3 and 4 over the rationals. The second requires NumPy and SciPy and uses the point generators and the graph and basis routines from check.py and verify.py. See [the output](saturation.log). The calculation does not read a previously solved contraction.

In the second command the initial columns are point evaluations on a basis certified by row reduction modulo 101. The checker evaluates $576J$ from the line determinants, using the Gram matrix and $576=3\cdot192$. The subtraction in (1) contributes $288$ times the bare wedge. The routine R evaluates $24R_x$. Dot products of evaluation columns give 360 times the vector inner product. Thus the identity $J^tJ=M/2$ on a line can be checked on the basis by a single integer Gram product. The checker also tests $MJ=2J$, commutation with all three projections and the agreement, skew symmetry, support and normalization of the five raw operators at zero. For example the crude bound on the absolute sums forming an entry of the first evaluation is $2\cdot2925\cdot192\cdot16^2+576\cdot16^2$. Subsequent Gram products use entries of absolute value at most $576\cdot16$, checked before multiplication, with at most 1755 summands. All fit in signed 64-bit integers.

Point transitivity and preservation of distances are checked. This transfers the tests to all flags, including all lines. Since $J^tJ=M/2$ and $MJ=2J$, we obtain $M^2=2M$, so each fourth trace is 48. The score in the model is therefore $5\cdot1755\cdot32-2925\cdot48=140400$.

The universal step still missing is to rule out a strictly positive total in (2). The model calculation cannot do that. In particular, the noncancellation theorem assumes normalized maps with zero line sums. The three raw summands on a line sum to zero automatically, but compression and averaging in the point formula need not preserve this by any argument given here.
