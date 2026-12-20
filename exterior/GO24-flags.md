# An explicit candidate for the distance-three exchange equations

20 December 2026. No recognition hypothesis is made in §§1–4. The formula and the identities in those sections apply to any generalized octagon of order $(2,4)$. The remaining tests of compatibility have been verified on Ree–Tits only.

Use the point vectors, one-ball projections $\Pi_x$ and residual projections $R_x$ of [the support note](GO24-support.md). Write $D_x=\ker R_x$ for the two-ball span. Identify $u\wedge v$ with the matrix $uv^t-vu^t$. As in [the transport note, §6](GO24-transport.md), let
$$
 z_\ell=\frac{a\wedge b}{\sqrt{192}},\qquad
 F=\sum_\ell z_\ell z_\ell^t
$$
where $a,b$ are two points in cyclic order on $\ell$ and the outer product in $F$ is taken on bivectors with their wedge metric. In particular $F(x\wedge y)$ below is a skew map on $V$.

## 1. A formula with no unknowns

For $\ell=\{x,y,z\}$ put
$$
 B_{x,\ell}=\tfrac13 F(x\wedge y)(R_y-R_z),\qquad
 A_{x,\ell}=\operatorname{skew}B_{x,\ell},\qquad
 \boxed{\displaystyle L_x=\tfrac15 R_x\left(\sum_{\ell\ni x} A_{x,\ell}\right)R_x.}       \tag{1}
$$
Here $\operatorname{skew}B=(B-B^t)/2$. Everything is determined by distances. Swapping $y,z$ reverses both signs. The formula commutes with every isomorphism of geometries. Signed opposition and the residual projections suffice for the computation. Indeed for the cyclic order $x,y,z$,
$$
 F(x\wedge y)=x\wedge y+\tfrac1{64}\sum_{m\text{ opposite }\ell} S_{m\ell}(a_m\wedge b_m),
$$
and $(x\wedge y)(R_y-R_z)=0$.

In particular (1) always gives a skew family supported as required by [equation (11)](GO24-support.md). The two remaining checks are that it is nonzero and that $L_x h+L_h x=0$ at distance three. Equivalently, for this explicit vector of the space of §6 of that note, one needs
$$
             \langle L,\mathcal B L\rangle\ \ge\ \|L\|^2>0 .
$$
The opposite weak inequality is automatic. By §5, the formula gives a nonzero solution in the known geometry. Thus using the earlier implication from a nonzero solution to recognition, this particular candidate succeeds whenever **any** nonzero solution exists. The formula by itself does not prove that it succeeds universally.

## 2. Line sums and support before the final projections

For each line the three maps $B_{x,\ell}$ sum to zero, since $x\wedge y=y\wedge z=z\wedge x$ and the residual differences telescope. So do the three $A_{x,\ell}$. Both $B_{x,\ell}$ and its transpose kill
$$
                                U_x+U_y+U_z .                         \tag{2}
$$
For $B$ this follows because all these points lie in the two-balls about $y,z$. We supply details for the transpose.

Let $J_p$ be defined by $F(p\wedge v)p=-J_p v$. If $P_m$ is projection to the plane of line $m$, the determinant formula gives
$$
 J_p=\sum_m\left(\langle p,P_m p\rangle P_m-P_m q_p P_m\right)
     =15I+9\Pi_p-\tfrac32 q_p,\qquad q_p=pp^t                         \tag{3}
$$
for point vectors $p$. To verify the second equality write $M_p=\sum_m\langle p,P_m p\rangle P_m$ and $Q_p=\sum_t\langle p,t\rangle^2q_t$. Since $P_m=\sum_{t\in m}q_t/24$, the three zero-sum evaluations on each line give
$$
 \sum_m \langle u,P_m u\rangle^2=\tfrac{10}{576}\sum_t\langle u,t\rangle^4.
$$
Polarization yields $M_p+2\sum_m P_m q_p P_m=30Q_p/576$. The coefficients of $M_p$ on $q_t$ are $((5I+C)f_p^2)(t)/576$, where $C$ is point adjacency and $f_p(t)=\langle p,t\rangle$. Thus $384J_p$ has coefficients $((C-5I)f_p^2)(t)$, namely $(-640,128,32,8,20)$ by distance. Their difference from the expansion of $384(15I+9\Pi_p-3q_p/2)$ using the point frame and the one-ball formula is $4f_p$. This contributes zero by $\sum_t t^{\otimes3}=0$.

Consequently $F(x\wedge y)$ acts as $3(x\wedge y)/2$ on the plane of $\ell$, by evaluating on both spanning points. It kills each unit difference $w$ on any other line through $x$. Indeed $J_xw=24w$ and $J_yw=J_zw=15w$, since $w$ is perpendicular to the other two one-balls. Writing $y=-x/2+\sqrt{12}\,e$ with $e$ the unit difference in the direction of $\ell$, we have
$$
 F(y\wedge w)x=12w
$$
by $F(e\wedge w)x=0$ from [§6 of the transport note](GO24-transport.md). Polarizing at $x+y=-z$ gives
$$
 F(x\wedge w)y+F(y\wedge w)x=(J_x+J_y-J_z)w=24w .
$$
The first Bianchi identity for $F=\sum_m\Lambda^2 P_m$ now gives $F(x\wedge y)w=0$. Apply the same proof cyclically. Hence $F(x\wedge y)$ sends (2) into the plane of $\ell$, killed by $R_y-R_z$. This proves the transpose assertion.

In particular if the five $A_{x,\ell}$ through each $x$ agree, their common value kills $D_x$, because (2) over those five lines spans $D_x$. It equals $L_x$ in (1), and we have **both** support and line sums. There is no need to test the raw $B$ for skew symmetry.

## 3. An automatic vanishing under a rank hypothesis

Take any skew family with
$$
                 L_x=R_x L_x R_x,\qquad \sum_{x\in\ell}L_x=0.          \tag{4}
$$
It extends linearly to $V$ by the least-eigenspace representation. Assume that **each line contains at least one point $p$ with $\operatorname{rank}L_p=32$**. The following deduction does not require exchange or the particular formula (1).

First, adjacent residual projections commute. Indeed for any line $p,q,r$ with $p$ as specified, equation (10) of the support note gives $[R_q,L_p]=[R_r,L_p]=0$ and $(R_q+R_r)L_p=L_p$. Hence $R_q,R_r$ preserve the entire image $R_p V$, acting there as complementary projections. Each has rank 16 there by $\operatorname{tr}(R_p R_q)=\operatorname{tr}(R_p R_r)=16$, the adjacent overlap from the shell formulas. On $D_p$ they still have rank 16 and their product has trace 16, since the product on $R_p V$ vanishes. Thus their restrictions to $D_p$ agree, proving the assertion. In particular the three pair intersections on that line are orthogonal, each of dimension 16, and the triple intersection is zero.

For any linear $M$ with $Mp\in R_p V$ at every point, we now have
$$
                         R_q Mp=-R_p Mq\qquad(p\sim q).                  \tag{5}
$$
In fact $R_p R_q$ is the projection to the common image, killing $R_r V$ by the line decomposition. Apply it to $Mp+Mq+Mr=0$. This step uses the commutation just proved.

Define $b(p,q)\in V$ by
$$
                         \langle u,b(p,q)\rangle=\langle L_u p,q\rangle .
$$
It is alternating in $p,q$. For point arguments, $b(p,q)\in R_p V\cap R_q V$ by (4), since all point vectors at distance at most two from either argument give zero. Hence, for fixed $q$, equation (5) applies to $M:p\mapsto b(p,q)$. Taking the adjacent pair $p,q$ itself gives
$$
              b(p,q)=R_q b(p,q)=-R_p b(q,q)=0\qquad(p\sim q).           \tag{6}
$$
Thus every $L_u$ annihilates incident bivectors in the wedge pairing. For a distance-two pair $p,a,q$, use (5) again to obtain
$$
                    R_a b(p,q)=-R_p b(a,q)=0.
$$
In particular
$$
              b(p,q)\in D_a\cap R_p V\cap R_q V.                        \tag{7}
$$
In the orthogonal two-ball basis at $a$, (7) leaves at most 24 coordinates. The one-ball and the two eight-coordinate branches towards $p,q$ are killed, since the branch through $p$ lies in $D_p$ and the branch through $q$ lies in $D_q$. All of (5)–(7) hold equally if the line decomposition is established directly.

## 4. Two ways to finish subject to explicit hypotheses

For (1), suppose the five skew parts agree at each point and the rank condition of §3 holds. By §§2–3 we have (4)–(7).

* At each $a$ take the five unit neighbor differences $e_i$. For each pair $i,j$ take the 24 second-shell differences $w$ in the other three branches. If
  $$
                         \langle L_w e_i,e_j\rangle=0                  \tag{8}
  $$
  in all these cases, then $b(p,q)=0$ for every distance-two pair. Indeed $p=-a/2\pm\sqrt{12}\,e_i$ and similarly for $q$, so (6) makes $b(p,q)=\pm12 b(e_i,e_j)$. Thus (8) exhausts (7). The trilinear tensor $T(u,v,w)=\langle L_u v,w\rangle$ now vanishes whenever **any** pair of point arguments has distance at most two. Its cyclic sum is alternating and retains these zeros. A single nonzero cyclic sum therefore supplies a nonzero solution of (11). This route tests 240 scalar entries per center after agreement and the rank hypothesis. It does not require the original tensor itself to be alternating.
* Alternatively, under (4) alone, even without the rank condition, the symmetric part in the first two slots has a spectral obstruction. For fixed $w$ let $M$ be the symmetric matrix of $(T(u,v,w)+T(v,u,w))/2$. It vanishes on all point pairs of distance at most two, so $\Pi_p M\Pi_p=0$ for every $p$. In particular $\operatorname{tr}M=0$ by the tight frame. The fourth tensor of [the support note, §§1–2](GO24-support.md) satisfies
  $$
                      \mathcal D(M)=-2880 M .                          \tag{9}
  $$
  Indeed $576 S=\mathcal D+4320g+16Q$ there and $3S=J+2K$. The operators $J,K,Q$ all kill $M$ and $g(M)=2M/3$. Thus if $-2880$ is absent from the fourth tensor on symmetric matrices, every nonzero family in (4) already gives (11). In particular this works if $\mathcal D=0$. No such spectral exclusion is assumed for an arbitrary geometry.

In the second test, having a $-2880$ eigenvalue is only a necessary condition for a nonzero exchange defect. In fact if the symmetric parts as $w$ varies span dimension $s$, the [fourth-moment formula](../fourth/GO24-fourth-moment.md) gives $2F_{\rm full}-E_{\rm empty}\ge 2400s$ on the ordered distance-three counts.

## 5. Exact check and open step

Run `python3 exterior/transport.py --model` from the repository root. At the five flags through zero, the checker uses integer determinants to evaluate the **raw** $B_{0,\ell}$ in (1), before skew symmetrization, compression or averaging. It compares them on a spanning set against the independently solved local map in [the transport note](GO24-transport.md). All five equal that map up to one common sign. The left coordinates span by a Gram minor certified modulo 101, and every point is used on the right. The factors in the comparison are 192 for the wedge denominators, 24 for the residual difference and 3 for the normalization in (1).

Point transitivity and equivariance of the formula transfer this comparison to all roots using the same transporting words as the exchange check. Thus (1) itself passes (11) in the model and squares to $-R_x$. Its nonzero tensor is alternating, so its cyclic sum is three times itself. These conclusions do not use a preselected global orientation of lines.

The outstanding issue is to prove (1) nonzero and compatible in an arbitrary octagon, either by the direct energy test or by sufficient conditions such as those in §4. The line sums in §2 leave agreement of the five contributions through a point unproved.
