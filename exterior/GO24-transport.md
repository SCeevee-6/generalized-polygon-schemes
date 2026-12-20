# Local transport and signed line opposition for GO(2,4)

20 December 2026. We work with an arbitrary generalized octagon of order $(2,4)$ and identify the model-specific checks in §7. The unrestricted existence problem remains open.

Use the point vectors, projections and notation of [the support note](GO24-support.md). Write $d$ for point distance, $U_c$ for the one-ball span, $\Pi_c$ for its projection and $R_x$ for the projection perpendicular to the two-ball about $x$. In particular $\dim R_xV=32$, $\langle u,v\rangle=(-2)^{4-d(u,v)}$ for points and $\sum_u uu^t=360I$.

There are two sufficient tests for existence in (11) of that note.

* At **each root separately**, a homogeneous linear system on **at most four real entries** must have a nonzero solution. The system uses no maps at other roots. Its construction is in §§1–4. Even before recognition, every nonzero solution is a scalar multiple of an orthogonal complex structure on $R_xV$.
* On the **2,925 lines**, take opposition signed by the parity of the projection between the two triples. Each of 17,550 explicit vectors with 1,024 nonzero entries must have Rayleigh quotient at most $-16$. The reverse inequality holds individually. Even an upper bound of $-16$ for their average suffices. See §6.

Both tests hold in the Ree–Tits model. The local implication uses the earlier apartment recognition theorem. Equality in the signed line bound produces the bracket before binary recognition. Neither proof assumes the solutions constructed in the model exist in another geometry.

## 1. A local consequence of the middle-line condition

Fix $x$. Call the 80 points $c$ at distance two its parents. Write $a(c)$ for their predecessor and $c^*$ for the other parent on $a(c)c$. A branch is specified by the line $xa(c)$ and has 16 parents. Two parents from different branches are opposite. Define $E_c$ to be the four-space in $U_c$ perpendicular to $c$ and $a(c)$. Use the four unit differences $(h-h')/\sqrt{48}$ on the outward lines through $c$ as its basis. Write $P_c$ for its projection and
$$
                         K_c=E_c\cap R_xV=U_c\cap R_xV .
$$
By the sign compression in [§7](GO24-support.md), $\dim K_c\le2$. The roles in that compression are important. The root there is $c$, and the distance-two parent seen there is $x$. In particular $\dim K_c=2$ exactly when $x$ witnesses a matching at $c$, equivalently $[R_x,\Pi_c]=0$.

Choose **one** opposite $o$ of $x$ and any two distinct geodesics to $o$. Let $h,k$ be their penultimate points. They are at mutual distance two. For a skew map $A$ impose the equations
$$
 A=R_x A R_x,\qquad A\Pi_c=\Pi_{c^*}A\quad (d(x,c)=2),
 \qquad \langle Ah,k\rangle=0.                              \tag{L}
$$
The middle condition is equivalent, under skew symmetry, to $A U_c\subset U_{c^*}$ for all $c$. Indeed the inclusion for $c^*$ gives the perpendicular inclusion for $c$ by adjunction. It is also equivalent to $AP_c=P_{c^*}A$ since the omitted two dimensions are in the two-ball.

For a path $x,a,c,h$ the third point on its middle line is $c^*$. If a solution of (11) has $L_x h\in U_{c^*}$ on every such path at $x$, then $A=L_x$ satisfies (L). The images of the outward neighbors suffice because $c,a$ are killed. The scalar equation follows from membership in the skew kernel by §6 of the support note. This observation does **not** assume that (11) by itself implies the extra middle-line condition by local reasoning.

**Local theorem.** A nonzero solution of (L) forces $[R_x,\Pi_c]=0$ at all 80 parents. The space of such solutions has dimension at most one, and a nonzero one satisfies $-A^2=\lambda R_x$ for some $\lambda>0$. In particular, any fixed choice of the single scalar equation works in the implication. Sections 2 and 3 give the proof.

## 2. Invariant subspaces and transport between opposite parents

For a subspace $W\subset R_xV$ invariant under every $\Pi_c$, put $W_c=\Pi_c W=W\cap U_c\subseteq K_c$. Then
$$
                     \sum_c \Pi_c|_W=5 I_W .                   \tag{1}
$$
Indeed on $R_xV$ only the 640 third-shell neighbors contribute to the formula $24\Pi_c=\sum_{y\sim c}yy^t-cc^t$. Each occurs once. Their dyads sum to $120I$ there by the third-shell formula of the support note.

For opposite parents $c,d$, the map $4\Pi_d:U_c\to U_d$ is an isometry by the cross Gram matrix in [the exterior note, §1](GO24-exterior.md). Its inverse is $4\Pi_c$. These maps therefore exchange $W_c,W_d$. The graph joining different branches is connected. Thus all $W_c$ have the same dimension $j\le2$, and taking traces gives
$$
                  \dim W=16j,\qquad j\in\{0,1,2\}.             \tag{2}
$$
In fact each branch gives an orthogonal decomposition of $W$. For a unit $v\in W_c$, the projections at $c$ and at the 64 parents outside its branch already account for $1+64/16=5$ in (1). All other projections vanish. This last calculation also applies to any $v\in K_c$ without assuming invariance, by using the sum on $R_xV$.

Here is the explicit isometry on the allowed input vectors. Orient the four differences at $c,d$ towards each other and order them by their geodesic correspondence. In these coordinates the cross Gram on the four directions is $(4I-J)/16$, with $J$ the all-ones matrix. An element of $K_c$ has coordinate sum zero in this orientation, since it is perpendicular to $d$. Hence $4\Pi_d$ simply copies its four coordinates to the corresponding directions at $d$. With fixed orientations this is a signed permutation. The correspondence pairs the two outward lines used along each of the four alternative geodesics between $c,d$, the fifth geodesic being through $x$.

**The case $j=1$.** Every unit generator $v_c$ of $W_c$ has all four coordinates of absolute value $1/2$.

To prove this, give an opposite $o$ of $x$ the absolute coordinate on the outward line used by any one of its five geodesics, read in the generator at its parent. It is independent of the geodesic by the preceding isometry. The value is unchanged across an edge in the opposite shell. In fact the two ends have the same penultimate point on the geodesic using the third point of that edge line. Moreover all eight outward neighbors of any fixed third-shell point have the same value.

Subtract the mean on the opposite shell and extend by zero to the other shells. This gives a mean-zero function $f$ with $\langle f,Cf\rangle=5\|f\|^2$ for point adjacency $C$, since the opposite graph is 5-regular. The second eigenvalue is 5, so $Cf=5f$. At a third-shell point the eigen-equation says eight times the common centered value is zero. Every outward line at every parent occurs. Thus the four absolute coordinates coincide, proving the assertion by normalization. No connectivity assumption on the opposite shell is needed.

## 3. A single scalar equation excludes rank 16

Assume first only the support and intertwining equations of (L). The image of $A$ is an invariant $W$ as in §2. If it has dimension 16, $A$ maps $W_c$ isomorphically to $W_{c^*}$ since $A$ is invertible on its image. For a child $h$ of $c$, its projection onto $W$ has length $\sqrt{12}/2=\sqrt3$ in $W_c$ by the equal absolute coordinates. For a child $k$ of any $d$ outside the branch, its projection onto $W$ has the same length in $W_d$. The two unit generators at $c^*,d$ have absolute inner product $1/4$. Hence $\langle Ah,k\rangle$ cannot vanish. This proves the rank exclusion in (L).

If $A\ne0$ satisfies all of (L), it follows that $W=R_xV$. Invariance and self-adjointness give $[R_x,\Pi_c]=0$ everywhere. We have $\dim K_c=2$ for all $c$.

Each positive eigenspace of $-A^2$ is invariant under every $\Pi_c$, since $A$ intertwines the sibling involution. If there were two distinct positive eigenvalues $\lambda_1,\lambda_2$, their eigenspaces would both have dimension 16. On each the contribution to $\langle Ah,k\rangle$ has magnitude $3\sqrt{\lambda_i}/4$ by the rank-16 calculation. The two contributions cannot cancel. Thus $-A^2=\lambda R_x$.

Finally any solution is determined by its restriction $K_c\to K_{c^*}$ at one parent, by transport and the branch decomposition. For the parent $c$ of the chosen $h$, the vector $R_x h$ in $K_c$ is nonzero. Its image must be perpendicular in the two-plane $K_{c^*}$ to the nonzero projection of $k$ there, by the same isometry between different branches. Thus the possible images of $h$ lie in one line. Evaluation at $h$ has trivial kernel by the full-rank conclusion. This proves the dimension assertion.

An alternative to the scalar equation is to require a nonzero value $Ah$ in $J_{xh}$ for just one child $h$. Such a vector has only two nonzero coordinates in $E_{c^*}$ by the middle-line calculation, excluding the equal absolute coordinates in rank 16. The scalar equation in (L) has the advantage of being homogeneous with no class choice.

## 4. Four scalar unknowns

Choose an orthonormal basis in each $K_c$, written as columns of $V_c$. An empty basis is allowed. We describe (L) by matrices $B_c$ of size $\dim K_{c^*}$ by $\dim K_c$. Extend each $B_c$ to a four-by-four matrix $\widetilde B_c:E_c\to E_{c^*}$ by inclusion on the output and by zero on the orthogonal complement of $K_c$ on the input. Let $S_{dc}:E_c\to E_d$ be the signed permutation of §2. Require
$$
 \widetilde B_{c^*}=-\widetilde B_c^t,\qquad
 \widetilde B_d=S_{d^*c^*}\widetilde B_c S_{dc}^{t}
                         \quad(c,d\text{ in different branches}).       \tag{3}
$$

For necessity take $B_c$ to represent $A$ from $K_c$ to $K_{c^*}$. The image of $A$ projects into $K_c$ at $c$ by intertwining, so $A$ kills $U_c\ominus K_c$ by skew symmetry. Its image in $E_c$ is $W_c=A U_{c^*}$. The permutation $S_{dc}$ maps $W_c$ onto $W_d$ by §2. On $W_c$ the transport identity in (3), evaluated after applying $S_{dc}$ to the input, is precisely $A\Pi_d=\Pi_{d^*}A$ applied to vectors of $W_c$, multiplied by four. Both sides of the transport equation vanish on the complementary input space.

Conversely let $W_c$ denote the image of $\widetilde B_{c^*}$ in $K_c$. Equation (3) gives $S_{dc}W_c=W_d$. Hence for $v\in W_c$, $\Pi_d v=S_{dc}v/4$ outside the branch and $\Pi_d v=0$ at every other parent of its branch by §2. In particular $W=\sum_c W_c$ is invariant. Use
$$
                         A=\tfrac15\sum_c V_{c^*}B_c V_c^t .              \tag{4}
$$
It is skew, supported in $W\subset R_xV$, and agrees with $\widetilde B_c$ on $W_c$. Indeed applied to $v\in W_c$, its summand indexed by $d$, before division by five, is $\Pi_{d^*}\widetilde B_c v$ by (3) and the projection formulas just given. Sum by (1). Since the transpose image of $\widetilde B_c$ is $W_c$, a nonzero block thus gives $A\ne0$. The projection rules on the spanning spaces $W_c$ give $A\Pi_d=\Pi_{d^*}A$ on $W$, and both sides vanish on $W^\perp$. Impose the last equation of (L) using (4).

Choose one $c_0$. Only $B_{c_0}$ needs to be unknown, with at most $2\cdot2=4$ entries. Propagate by (3) along a spanning tree of the complete five-partite graph, then check the image restrictions, all other edges, the sibling transpose rule and the scalar equation. This is linear, including when one of the allowed dimensions is zero. In the four-sign bases of the prescribed parity the signed permutations remain signed permutations. Indeed they send the inward trace class to the inward trace class and hence preserve the prescribed parities between the two pencils. The projections onto $K_c$ then just select absent classes.

If (L) has a nonzero solution at every $x$, the local theorem gives all the witnesses in [§7 of the support note](GO24-support.md). Its variance identity gives all apartment counts equal to 20. The [upper-bound theorem](../thin/trace_upper_bound.md) gives Ree–Tits. In that model §7 below constructs a solution of (11), so there is no remaining sign choice to prove for this implication. Conversely the construction satisfies (L) at every root. Thus existence in (11), using the recognition implication of the support and exterior notes, is equivalent to this family of separate local tests. The proof of sufficiency of the local tests uses neither the Lie algebra nor the binary rank route.

## 5. What a single commuting parent already controls

Take opposite points $x,o$ and index the geodesics $x,a_i,c_i,h_i,o$. At $o$ let $n_{ij}=(t_{ij}(o,x)-18)/2$, with directions towards $h_i,h_j$. Then
$$
       \langle R_x h_i,h_j\rangle=\tfrac34(3-n_{ij})\quad(i\ne j).
                                                                    \tag{5}
$$
If $[R_x,\Pi_{c_i}]=0$ then $n_{ij}=1$ for every $j\ne i$. Thus a deviation of an apartment count forces noncommutation at **both** indicated midpoints, with the orientation of the test reversed from the root of the count.

Here is a derivation. At $o$, orient the unit direction differences $e_i$ towards $x$, so $h_i=-o/2+\sqrt{12}\,e_i$. Write $f$ for the product of the two nearest-neighbor signs on the opposite shell of $o$, extended by zero. Then $\langle e_i,p\rangle\langle e_j,p\rangle=3 f(p)/16$ for every point $p$. The shell formula for $R_x$ and $C_2=C^2-C-10I$ give
$$
 \langle R_x e_i,e_j\rangle=
       ((12I-(C-I)^2)f)(x)/128=(3-2n_{ij})/32 .
$$
For the last equality use $f(x)=1$ and the [apartment identity](../thin/apartment_trace_counts.md), which gives $((C-I)^2 f)(x)=8n_{ij}$. Also $\langle R_x o,o\rangle=15/2$, $\langle R_x h_i,h_i\rangle=6$ and $\langle R_x h_i,o\rangle=-3$ by the three points on $oh_i$. Substitution proves (5).

Let $P_i$ project onto $E_{c_i}$, and $b$ be the unit difference on the line of $h_i$, with $h_i$ first. Then $P_i h_j=\sqrt{12}\,b/4$. Indeed $c_i$ is at distance three from $h_j$ via $h_i,o$, so the four direction differences have inner products $6/\sqrt{48},0,0,0$ with $h_j$. Since $\langle R_x h_i,b\rangle=6/\sqrt{12}$, we get
$$
 \langle (I-P_i)R_x h_i,h_j\rangle=\tfrac34(1-n_{ij}).
$$
When $R_x$ commutes with $\Pi_{c_i}$ the left side vanishes. This argument needs only that one commutator to vanish.

## 6. A one-sided bound on signed line opposition

This is an independent global test. It avoids choosing any directions consistently across pencils.

Orient each line $\ell$ by a cyclic ordering of its three points. For two consecutive points $a,b$ write $z_\ell=a\wedge b/\sqrt{192}$. This is a unit bivector independent of the starting point. Let $Z$ be the matrix of these columns. Define the symmetric matrix $S$ on the lines to have entry zero except on opposite pairs, where it is the sign of the geodesic projection bijection relative to the chosen orientations. Then
$$
                  Z^t Z=I+S/64,\qquad F=ZZ^t .
$$
For nonopposite distinct lines, the Gram block between their triples has rank one by tree distances. For opposite lines it is $J-3P$ for the permutation matrix of the bijection. Its two-by-two minor for the first two rows and columns is three times the sign, by the cofactor formula. In particular
$$
        \operatorname{tr}F=2925,\qquad
        \operatorname{tr}F^2=2925(1+2048/64^2)=8775/2 .
$$

Take one unit difference $e_i$ per direction at a point $x$ and write $w=e_i\wedge e_j$ for any two different directions. Define a column on the lines by
$$
                         v=\frac{64}{\sqrt3} Z^t w.
$$
It has exactly 1,024 nonzero entries, each $+1$ or $-1$. For a line with nearest point at distance at most two, all its points are in the three-ball and its projection on the two differences has rank at most one. Otherwise its nearest point $h$ is at distance three. A nonzero determinant occurs precisely when the branch of $h$ is $i$ or $j$. On this direction the absolute inner product at $h$ is $6/\sqrt{48}$ and on the other it is zero. Either opposite on the line has absolute inner product $3/\sqrt{48}$ in each direction. Thus the determinant before dividing by the area of the line is $3/8$ in absolute value. There are $2\cdot128\cdot4$ such lines. Equivalently compute each $v_\ell$ by the integer determinant against $a,b$ using the two unnormalized differences and dividing by 18.

Consequently $\langle w,Fw\rangle=3/4$, and direct expansion gives
$$
 \boxed{\quad v^t(S+16I)v=\frac{64^3}{3}\|(F-\tfrac34 I)w\|^2\ \ge0 .\quad}    \tag{6}
$$
Equality is equivalent to $Fw=3w/4$, and also to $Sv=-16v$, without a full column rank assumption on $Z$.

Here is why the reverse bound for the average would suffice. Let $D=\sum_w ww^t$ over the 17,550 direction pairs. On each $U_x$, the other five members of the standard wedge basis are the incident line bivectors up to sign. Therefore the operator of the exterior note is
$$
          T=3F+D,\qquad \operatorname{tr}(FD)=\tfrac34\,17550 .
$$
The universal bound $\operatorname{tr}(T^2)\le236925$ gives
$$
          \operatorname{tr}D^2\le236925-9\cdot8775/2-6\cdot\tfrac34\,17550
                      =236925/2 .
$$
It follows that $\operatorname{rank}D\ge17550^2/(236925/2)=2600$.

Now suppose the left side of (6) sums to at most zero. Then $\operatorname{im}D$ lies in the $3/4$ eigenspace of $F$, of dimension $r\ge2600$. There are at most $n=2925$ nonzero eigenvalues of $F$. Cauchy on the others gives
$$
 0\le (n-r)(8775/2-9r/16)-(n-3r/4)^2
       =\tfrac{9n}{16}(2600-r).
$$
Thus $r=2600$ and the remaining 325 nonzero eigenvalues are all 3. In particular $\operatorname{im}D\subset\operatorname{im}F$ and $\operatorname{rank}T=2925$. Equivalently the kernel has dimension 78. Sections 2–4 of the exterior note now give the compact bracket, hence a nonzero solution of (11) **before** the arithmetic recognition step. As a byproduct, $S$ then has eigenvalues $-16,128$ with multiplicities $2600,325$.

For a counting formulation, weight each unordered pair of opposite lines in the support of $v$ by $v_\ell S_{\ell m}v_m$. The number of negative pairs minus the number of positive pairs is **at most 8,192** by (6). To force existence it would suffice to prove the average is **at least 8,192**. There is no assumption here that the support induces a regular graph.

### The part of the eigenvector equation that is automatic

The error $(F-3I/4)w$ always belongs to $\Lambda^2 U_x^\perp$. In particular the coordinates of $(S+16I)v$ at lines at distance zero or one from $x$ vanish, before any bound on the counts.

To see this let $\alpha=3/\sqrt{48}$ and use $s_i(o)=\langle e_i,o\rangle/\alpha$ on opposites $o$ of $x$. Write $h_i(o)$ for the penultimate point in branch $i$. A line through $h_i$ towards $o$ has $\langle e_i,h_i\rangle=-2\alpha s_i(o)$ and $\langle e_j,h_i\rangle=0$. Counting the two opposite points on each such line gives
$$
  Fw=\frac1{1024}\sum_o s_i(o)s_j(o)(h_j(o)-h_i(o))\wedge o.       \tag{7}
$$

For any two distinct sign indices $l,m$, the sum $\sum_o s_l(o)s_m(o) h_i(o)$ vanishes in each specified branch $i$. Indeed let $g$ be the sum of $s_ls_m$ over the eight outward neighbors of a third-shell point. By the [sibling identities](../thin/trace_upper_bound.md) the function $g$ agrees on siblings, its child sums $g_2$ agree on second-shell siblings, and the child sums of $g_2$ vanish at every first neighbor. These three assertions precede the upper-bound hypothesis in that calculation. Sum first over the third-shell siblings, replacing their sum by minus the parent. This gives $-\frac12\sum_c g_2(c)c$ in branch $i$, zero by the same operation one level earlier. Products of three distinct signs are products of two signs up to one constant sign by uniform parity.

Now contract (7) with $x$ or any $e_k$ other than $e_i,e_j$. The result vanishes by the preceding sums. For contraction with $e_i$, use
$$
 \sum_o s_j(o)o=1024\alpha e_j,\qquad
 \sum_o s_j(o)h_i(o)=0,\qquad
 \sum_o s_j(o)h_j(o)=-2\sum_o s_j(o)o .
$$
The first follows from the shell formula $W_4(x)e_j=192e_j$. The others follow by flipping the outer edge of color $i$ or $j$ respectively. With $\iota_u(a\wedge b)=\langle u,a\rangle b-\langle u,b\rangle a$, the result is $4\alpha^2 e_j=3e_j/4$. Interchanging $i,j$ gives the last contraction. This proves the error assertion, since $(S+16I)v$ is a scalar multiple of $Z^t(F-3I/4)w$ and a line at distance at most one has a point in $U_x$.

## 7. Reproduction and limits

Run from this directory with assertions enabled.

~~~sh
python3 transport.py
python3 transport.py --model
~~~

The first command checks the dimension arithmetic and the four-sign calculation. The second needs NumPy, SciPy, check.py and generators.npy. It builds the graph from the supplied generators, checks distance preservation, transitivity and the intersection array, and uses integer Gram entries throughout. The signed line test verifies the eigenvector equation at all ten pairs at zero. Transitivity handles the other roots, since reversing line orientations conjugates the operator and changes the test vectors by the same signs.

The local calculation starts from the absent classes at the 80 parents. In the model they give two orthonormal columns per parent and one branch gives a basis of the residual 32-space. Between branches the normalized two-by-two transport matrices are signed permutations, checked by their exact Gram entries. Propagating four entries, imposing the consistency and skew equations and a single scalar equation gives rank three over the rationals. The resulting map squares to $-R_0$. The verifier also compares (5) with all 10,240 apartment counts ending at zero. It checks all near-pair values and the 640 middle-line conditions after solving. It then transports this solution by words in the generators and verifies (11) on all 1,123,200 ordered pairs on 78 test coordinates certified independent modulo 101. This construction does not use the contraction found by verify.py.

These checks show attainment in the known geometry. For arbitrary octagons, neither the existence of a nonzero local seed in §4 nor the reverse count in §6 has been proved.
