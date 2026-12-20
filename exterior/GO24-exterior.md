# A real rank criterion for the generalized octagon of order (2,4)

Research proof for independent review, 19 December 2026. The branch used is [go24-uniqueness at 9728959](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/972895947910e8bbfea70590156a92b2137f7b19). The result below leaves the unrestricted problem open.

## Statement

Let $C$ be point adjacency, $P$ the binary opposition matrix, and $v_p$ the vectors in the real least-eigenvalue representation $V$ of dimension 78, with Gram matrix $G_{pq}=(-2)^{4-d(p,q)}$. Write $r=\operatorname{rank}_2P$. Define
$$
 \mathfrak h=\{L\in\mathfrak{so}(V):\langle L v_p,v_q\rangle=0
                       \text{ if }d(p,q)\le2\},\qquad k=\dim_{\mathbb R}\mathfrak h.
$$

**Claim.** Always $k\le78$. Equality implies $r\le27$, hence $r=26$ and Ree–Tits by the branch recognition theorem. The known model attains equality. In particular a second octagon, at **any** binary rank, would have to satisfy
$$
   \dim_{\mathbb R}\operatorname{span}\{v_p\wedge v_q:d(p,q)\le2\}\ge2926.
$$
There is no reliance on the rank-28 exclusion for this implication. To close the problem by this method it suffices to prove a universal upper bound of **2925** on this last dimension. The moment inequality proved here goes in the opposite direction.

The geometric inputs are the intersection array, the distance-three sign matrix alternatives and [fourth-moment identity](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/fourth/GO24-fourth-moment.md), and for the last recognition step the [rank-26 theorem](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/signed/GO24-rank26.md) and [rank lower bound](https://github.com/SCeevee-6/generalized-polygon-schemes/blob/972895947910e8bbfea70590156a92b2137f7b19/signed/GO24-opposition-rank.md). We use standard compact Lie theory, the classification of complex simple Lie algebras, highest weight theory and the Weyl dimension formula. A reference for the background is [Etingof, Lie Groups and Lie Algebras I and II](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-i-ii-spring-2024/mit18_755_s24_lec_full.pdf). The small representation calculations are reproduced in check.py.

## 1. The moment of an exterior-square operator

Use the wedge metric on skew matrices, half the Frobenius inner product. For symmetric matrices use the ordinary Frobenius metric. In formulas a point letter also denotes its vector, $q_x=xx^t$, and $W_j(x)=\sum_{d(x,p)=j}q_p$. We have $\sum q_x=360I$ and the three vectors of a line sum to zero. Write $U_x$ for the span of the closed neighborhood and $D_x$ for the span of the two-ball. Let $\Pi_x$ project onto $U_x$ and $R_x$ onto $D_x^\perp$.

An orthogonal basis of $D_x$ consists of $x$, the five differences between the neighbors on a line, and the 40 differences between children on the same line at distance two. Orthogonality follows from the tree distances, and the squared norms are 16 and 48 respectively. In this decomposition $W_0,W_1,W_2$ act by the triples $(16,0,0),(40,24,0),(80,48,24)$ respectively, by summing the two child dyads on each line. In particular
$$
 \Pi_x=(W_1-W_0)/24,\qquad R_x=I+(W_0+W_1-W_2)/24.
$$

Set $T=\sum_x\Lambda^2\Pi_x$ on the 3003-space $\Lambda^2 V$. It is positive semidefinite with kernel $\mathfrak h$, since two points of a closed neighborhood are at distance at most two and all such pairs occur. Its trace is $1755\cdot15=26325$.

For two neighborhoods the trace contribution to $T^2$ is the second elementary symmetric polynomial in the squared singular values of their cross Gram matrix in orthonormal bases. The nonzero squared singular values are as follows.

| Distance | Values |
|---|---|
| 0 | six ones |
| 1 | two ones |
| 2 | a single 1 |
| 3 | $1/4$ and $m$ copies of $1/(4m)$ |
| 4 | six copies of $1/16$ |

Here $m=1,2,4$ for full, single, empty activity. For distances one and two split off the span of the common line or the common neighbor. All other inner products of residuals vanish by the tree Gram rule. At distance three the two planes of inward lines pair through their nearer points, of normalized inner product $-1/2$. The four off-path differences on each side pair by the sign matrix divided by eight, perpendicular across to the inward planes. Its $m$ row classes are orthogonal with multiplicity $4/m$. At distance four orient all five differences toward the other point and order by the geodesic correspondence. In the basis of the normalized point followed by those differences the cross block is
$$
 \frac1{16}\begin{pmatrix}1&-\sqrt3\,{\bf1}^t\\
 -\sqrt3\,{\bf1}&4I-J\end{pmatrix}.
$$
Indeed corresponding near endpoints are at distance two, the other three distances for that pair of lines are three, three and four. For distinct directions the far-far distance is three and the remaining three are four, by the unique inward geodesic below opposition. The displayed matrix has square $I/16$.

With $F,E$ counting ordered full and empty distance-three pairs, this gives
$$
 \operatorname{tr}T^2=1755(15+10+640\cdot5/64+1024\cdot15/256)
                   -(2F-E)/128
             =236925-(2F-E)/128 .
$$
The fourth-moment identity gives $2F-E\ge0$. Cauchy on the nonzero eigenvalues gives rank at least $26325^2/236925=2925$. Hence $k\le78$. From now on assume equality. Then $2F=E$, the branch fourth tensor vanishes, and
$$
 H=I-T/9
$$
is the orthogonal projection onto $\mathfrak h$.

## 2. The Jacobi operators and the matrix map

Let $L_1,\ldots,L_{78}$ be a wedge-orthonormal basis of $\mathfrak h$. Define
$$
 \Phi(M)=\sum_i L_i M L_i^t,\qquad
 B_u w=(\langle L_i u,w\rangle)_i .
$$
Identify the coefficient space with $\mathfrak h$. The curvature tensor of $H$ satisfies the first Bianchi identity because each summand $\Lambda^2\Pi$ does, by the two-by-two determinant formula for a symmetric $\Pi$. In detail the cyclic sum over $a,b,c$ of $\langle B_a b,B_c d\rangle$ is zero. Consequently
$$
 B_u^t B_v=\Phi(uv^t),\qquad
 \Phi|_{\mathfrak{so}(V)}=H.
$$
For the second identity, evaluate $\Phi(uv^t-vu^t)$ between $s,t$. The difference $\langle B_u s,B_v t\rangle-\langle B_v s,B_u t\rangle$ equals $\langle B_u v,B_s t\rangle$ by that cyclic identity, precisely the projection formula.

We need the stronger formula
$$
                     \Phi(q_x)=B_x^tB_x=R_x.                    \tag{1}
$$
Here are details to avoid assuming any Lie structure. Write $f_u(p)=\langle u,v_p\rangle$, $Q_x=\sum_p G_{xp}^2 q_p$,
$$
 J_x=\sum_p\langle x,\Pi_p x\rangle\Pi_p,\qquad
 K_x=\sum_p\Pi_p q_x\Pi_p .
$$
The determinant formula for $H$ gives $\Phi(q_x)=16I-q_x-(J_x-K_x)/9$. Also
$$
 576(J_x+2K_x)=4320(16I+2q_x)+48 Q_x .
$$
Indeed $24\langle u,\Pi_p v\rangle=((C-I)(f_u f_v))_p$. Polarize the vanishing fourth tensor at $x,x,u,u$ and replace $C^2-25I$ by $(C-I)^2$. This adds $26I-2C$ in each pairing. On a line, any zero-sum triple $f$ satisfies $(\sum f^2)^2=2\sum f^4$. Thus $(f^2)^t C f^2=5\sum f^4$ for a function summing to zero on all lines. The added diagonal polynomial is $16\sum f^4$ before multiplying by three for the three pairings.

For explicit arithmetic let $C_j$ be the distance matrices, $C_1=C$. On the point index of the family $q_x$, the families $Q_x,J_x$ are obtained by applying
$$
 \sum (256,64,16,4,1)_j C_j,\qquad
 (C-I)\sum(16,16,4,1,1)_j C_j/24
$$
respectively. The second formula follows from $\langle x,\Pi_p x\rangle$ by distance. The first operator is the Gram matrix of the $q_x$, with eigenvalues $5760,720,144,144,0$ at $10,5,1,-3,-5$. Substitution into the preceding formulas gives (1) with multipliers $2,-1/6,1/2,-1/6$ on the four surviving eigenspaces. The distance recurrence and these substitutions are checked in check.py. Their multiplicities are $1,351,650,675$.

The self-adjoint $\Phi$ has trace zero and squared Hilbert–Schmidt norm $4\cdot78$ on all matrices, since every $L_i$ is traceless and $\operatorname{tr}L_i^tL_j=2\delta_{ij}$. The skew restriction contributes 78 to each. On the remaining $3081-1677=1404$ symmetric dimensions the trace and squared norm are $-234$ and $39$. Thus all remaining eigenvalues are $-1/6$ by equality in Cauchy. In particular on traceless symmetric matrices
$$
                    \Phi^2=\Phi/3+I/12 .                       \tag{2}
$$

## 3. Why the kernel is closed under commutators

This step uses the projection property of $H$. Fix $x$ and set $R=R_x$. By (1), $B_x$ is a partial isometry with initial projection $R$ and image projection $R'_x=B_xB_x^t$. Both ranks are 32.

Take $y$ in the range of $R$ with norm one. Let $D=B_x^t B_y$. Its image is in the range of $R$. For $M=(xy^t+yx^t)/2$ one has $\|M\|_F^2=8$ and
$$
 \langle M,\Phi M\rangle=-\tfrac12\|B_x y\|^2=-1/2.
$$
Thus (2) gives $\|\operatorname{sym} D\|_F^2=1/2$. Also $\|D-D^t\|_F^2=2\|B_x y\|^2=2$ since the skew restriction is the wedge projection. Hence $\operatorname{tr}D^2=0$.

Let $e_i$ run through an orthonormal basis of the range of $R$. Set $N_{ijk}=\langle B_x e_i,B_{e_j}e_k\rangle$. It is skew in the last two indices with cyclic sum zero by Bianchi. Since $D$ has image in this range, summing the last trace identity for $y=e_j$ gives
$$
 0=\sum_{ijk}N_{ijk}N_{kji}=\tfrac12\sum_{ijk}N_{ijk}^2.
$$
The second equality follows by squaring the cyclic sum and using skew symmetry. Thus every $L$ in the image of $B_x$ has zero block on $R V$. Its block on $D_x$ vanishes too. For $p$ in the two-ball the matrix $B_x^tB_p$ is symmetric since $H(x\wedge p)=0$. It has image in $R V$, so it kills $D_x$. Pairing with arbitrary vectors gives $\langle Lp,w\rangle=0$ for $w\in D_x$ and $L\in\operatorname{im}B_x$. Such $p$ span $D_x$. Therefore these $L$ are purely off-diagonal for $D_x\oplus R V$.

For $d(x,p)\le2$ we now have
$$
  \operatorname{tr}R'_xR'_p=\|B_x^tB_p\|_F^2
       \le\dim(R_x V\cap R_p V)\le\operatorname{tr}R_xR_p.        \tag{3}
$$
Indeed the symmetric matrix has image in both ranges and norm at most one in operator norm. The last trace is 16 at distance one and 12 at distance two. This follows from (1) and the Gram multipliers in §2, or by expanding $R_x,R_p$ in the distance matrices.

At distance one write the third point as $z=-x-p$. Then $2B_x^tB_p=R_z-R_x-R_p$, whose squared Frobenius norm is $3\cdot32-2\cdot16=64$. Thus (3) is tight.

Sum (3) on the distance-two shell. For a wedge-orthonormal basis $L$ of $\operatorname{im} B_x$, summing also over that basis, the left side is $\sum_L\operatorname{tr}(L^tL W_2)$. We have $W_2=24(I-R_x)+W_0+W_1$. Each such $L$ has Frobenius norm squared two and is purely off-diagonal, so the first term gives $24\cdot32$. The other two give $32+10\cdot16$ from $R'_x$ and its adjacent overlaps. The total is $960=80\cdot12$. Consequently (3) is tight for each pair.

Finally
$$
 \sum_{i,j}|\langle x,[L_i,L_j]p\rangle|^2
       =2\left(\operatorname{tr}R_xR_p-\operatorname{tr}R'_xR'_p\right)
       \quad(d(x,p)\le2).
$$
Expand the squared skew part of $B_xB_p^t$ and use symmetry of $B_x^tB_p$. Thus the commutator of any two members of $\mathfrak h$ is in $\mathfrak h$.

## 4. The compact Lie algebra

The operator $-\sum_i [L_i,[L_i,M]]$ equals $4M-2\Phi(M)$ since $\Phi(I)=2I$. Its kernel is precisely the scalar matrices, by the spectra above. This proves complex irreducibility on $V_{\mathbb C}$ by complete reducibility. On $\mathfrak h$ the operator equals twice the identity, so the compact Lie algebra has zero center. Two distinct simple ideals are impossible. For $A,B$ in distinct ideals the product $AB$ is symmetric, and the double commutator operator has value $4AB$ by using an orthonormal basis adapted to the ideals. This eigenvalue is absent on the symmetric part. Hence every such product is zero, which contradicts irreducibility since the span of the images of any nonzero ideal is a nonzero invariant space and must be all of $V$.

The complex simple types of dimension 78 are $B_6,C_6,E_6$. In each the unique irreducible of dimension 78 is the adjoint, by the Weyl dimension check. Thus the real orthogonal representation is the compact adjoint with the wedge metric. Indeed an intertwiner exists over the reals by taking a nonzero real or imaginary part, then rescaling by irreducibility. Identify $V$ isometrically with $\mathfrak h$ by such a map. Invariance of the metric gives
$$
 -\operatorname{ad}(x)^2=R_x,\qquad
 \langle [u,v],[s,t]\rangle=\langle H(u\wedge v),s\wedge t\rangle .
$$
In particular nearby points at distance at most two commute. In a Cartan containing $x$ the real root values (eigenvalues after multiplying the infinitesimal action by $i$) are $0,\pm1$, with 32 nonzero roots. For $B_6$ the roots $e_j,e_j\pm e_k$ and their negatives allow at most one nonzero coordinate, giving only 22 nonzero roots. For $C_6$, the roots $2e_j$ and $e_j\pm e_k$ force all six coordinates to have absolute value $1/2$ if any is nonzero, giving 42. This leaves $E_6$.

## 5. The arithmetic of the bracket

We give the details because a small complex Gram rank alone would give no comparable binary rank bound. Let $\mathcal L$ be the integer span of the point vectors with its integral Gram form. It is a lattice since their Gram matrix is rational of rank 78. The rational span of the skew kernel is defined by rational equations on $\mathcal L$. The map $u\mapsto\operatorname{ad}(u)$ into that kernel is an intertwiner for its action and the commutator action. The linear equations for an intertwiner are rational and their solution space is one-dimensional by complex irreducibility. Thus the bracket is a real scalar times a rational map. The scalar has rational square by the metric identity of §4, so write
$$
                  [V_{\mathbb Q},V_{\mathbb Q}]\subset\sqrt{d}\,V_{\mathbb Q}
$$
with $d$ positive squarefree.

We prove $d\in\{1,2\}$. Localize at any odd prime $\ell$. Each $R_x$ preserves $\mathcal L$ over $\mathbb Z_{(\ell)}$. The denominator 24 in §1 only requires checking 3. Modulo 3 all $G_{pq}$ are 1, so $(W_0+W_1-W_2)v_p$ is congruent in the lattice to $(1-5-20)x=-24x$ using the shell vector sums. This proves the assertion.

We need a nondegenerate form on residual subspaces at these primes. If $\ell\ne3$ the two-ball basis in §1 has unit norms over the localization (meaning invertible squared lengths). Hence every vector in the radical of the lattice modulo $\ell$ is fixed by $R_x$ for every $x$. This is impossible for a nonzero vector. Indeed, on a line $x,y,z$ the projections commute and $R_x R_y R_z=0$ since three numbers in $\{0,1,-1\}$ summing to zero cannot all be nonzero.

At 3 the reduced form has rank one. Let $D$ be its radical modulo 3. On $D$ use the form induced by $\langle u,v\rangle/3\bmod3$ on lifts. It is well-defined because both arguments are in the radical modulo 3. Each $R_x$ acts self-adjointly on $D$ and its entire reduced image lies in $D$, by orthogonality to $x$. If a lift $u$ represents an element in the radical of this new form then its pairing with $x$ is divisible by 3 and with each of the 45 differences of §1 is divisible by 9. The differences belong to $D$ modulo 3. The two-ball projection coefficients are therefore all divisible by 3 by the stated norms. Again $R_x u=u$ modulo 3 for every $x$, impossible unless the class vanishes. This proves nondegeneracy on $D$.

At a fixed root $x$ the six-space $U_x$ is a Cartan subalgebra, being abelian of the full rank. Choose a real root plane on which $R_x$ acts as one. Its orthogonal projector is a product of $R_x$ and factors $R_a$ or $I-R_a$ for the ten neighbors $a$. Indeed normalize the sign of the root to value one at $x$. Each neighbor value is zero or minus one by the line sum, so its square determines it. These evaluations determine the root on the Cartan. Thus the simultaneous eigenspace is just the one real plane.

The projector splits off a rational rank-two summand of the local lattice. Its determinant is a unit at $\ell\ne3$ by the nondegenerate reduction. At 3 the determinant of its Gram form divided **entrywise** by 3 is a unit, since its image is in $D$ and the projector is self-adjoint there. More explicitly the image on $D$ equals the full reduced image since the projection is idempotent. Thus at every odd prime the valuation of the plane determinant is even.

For a nonzero rational vector $u$ in this plane the vectors $u,[x,u]/\sqrt d$ are a rational orthogonal basis with squared lengths $\|u\|^2,\|u\|^2/d$. Its determinant has square class $d$. Hence no odd prime divides $d$.

## 6. A rank-27 Gram matrix and reduction at two

Choose one of the two complex irreducible representations $\rho$ of dimension 27 of the compact algebra. Use a unitary realization and write $h_u=i\rho(u)$. For the chosen starting point $x$, select the representation giving the eigenvalues
$$
     4/3\ (1),\qquad 1/3\ (16),\qquad -2/3\ (10)
$$
of $h_x$, where parentheses give multiplicities. The opposite representation gives the negatives. These alternatives for every point follow from the chamber and weight calculation in check.py. The choice works at every point because matrices on a line commute and sum to zero. In a simultaneous eigenbasis the entries for each point are all congruent to $1/3$ or all to $-1/3$ modulo the integers. The three signs must agree to sum to zero modulo the integers. Use connectivity.

Write $p_x$ for the rank-one projector for $4/3$. For all real $u$ we have
$$
 \operatorname{tr}(p_x h_u)=\langle x,u\rangle/12,\qquad
 \operatorname{tr}(p_x h_u^2)-\operatorname{tr}(p_x h_u)^2
                    =\langle u,R_x u\rangle/24 .
$$
For the first, the functional is invariant under the centralizer of $x$. Its center is the line of $x$ since exactly one simple root is nonzero in the chamber calculation. The coefficient follows by setting $u=x$. For the second, let $\xi$ span $p_x$ with norm one and diagonalize $h_x$. The part commuting with $x$ preserves this line. If $u$ is in $R_x V$, the commutator with $h_x$ has squared action one on $h_u$, so $h_u\xi$ is entirely at eigenvalue $1/3$. In particular $[h_x,h_u]\xi=-h_u\xi$. Hence
$$
 2\|h_u\xi\|^2
   =\langle \xi,[h_u,[h_u,h_x]]\xi\rangle
   =-\langle x,[u,[u,x]]\rangle/12=\|u\|^2/12 .
$$
Orthogonal decomposition proves the second identity.

For $j=d(x,y)$ one has $\langle y,R_x y\rangle=(0,0,0,6,15/2)_j$ by the shell formula in §1. Since $p_y=(h_y-I/3)(h_y+2I/3)/2$, substitution gives
$$
 \operatorname{tr}(p_xp_y)
 =\tfrac12\left[(G_{xy}/12-1/3)(G_{xy}/12+2/3)+\langle y,R_x y\rangle/24\right]
 =\begin{cases}
  1&x=y,\\
  0&1\le j\le3,\\
  1/16&j=4 .
 \end{cases}
$$

Every trace of a word in the $p_x$ belongs to $K=\mathbb Q(\sqrt{-d})$. To see this, express the $h_u$ on a rational basis of $V$ with the matrix commutator as bracket. Their structure constants are in $K$ by §5. Applying any field automorphism of $\mathbb C$ fixing $K$ to the entries gives another irreducible representation of the same complex algebra. Irreducibility is preserved by transporting subspaces. This representation has the same spectrum on $h_x$ and therefore is equivalent to the original one, as the other 27-dimensional representation has opposite spectrum. Simultaneous conjugacy preserves the traces of all the words in the projectors. The fixed field is $K$ (extend embeddings of algebraic extensions or permutations of a transcendence basis).

Choose unit vectors $\xi_x$ on the projector lines. The matrix with entries $4\langle\xi_x,\xi_y\rangle$ has rank at most 27, diagonal 4 and off-diagonal entries zero or of modulus one, supported on opposition. Adjust phases along a spanning forest of the opposition graph so forest entries equal one. Every other nonzero off-diagonal entry is then a product along a closed walk, hence a power of four times a trace of a word in the projectors, up to conjugation. It belongs to $K$.

Every norm-one element $a+b\sqrt{-d}$ of $K$, for $d=1,2$, reduces to one in $\mathbb F_2$ at the ramified prime over two. Directly, write the equation $A^2+dB^2=C^2$ with relatively prime integers. If $C$ were even, reduction modulo four would force both $A,B$ even. Reduce with $\sqrt{-1}\mapsto1$ or $\sqrt{-2}\mapsto0$. The norm equation forces residue one. Thus the scaled Gram matrix reduces to $P$. Its order-28 minors still vanish, so $r\le27$. Evenness, the branch lower bound and recognition at rank 26 give the claim.

## 7. Reproduction and remaining question

Run from the extracted folder with Python 3.10 or later and assertions enabled.

~~~sh
python3 check.py
python3 check.py --model
~~~

The first command checks coefficients, small dimensions by Weyl's product on positive coroots, and the two chamber choices and weight orbits. The second also requires NumPy and SciPy. It uses the point generators in generators.npy from the branch model and the graph builder from the project model check. For each ordered pair with first point zero and distance one or two, it verifies
$$
 T(v_0\wedge v_y)=9v_0\wedge v_y
$$
by evaluating on 78 independent test coordinates, certified modulo 101. The exterior-square identity uses integer matrix products. The largest bound needed for a cross product before subtraction is $1755(11\cdot16^2)^2<2^{34}$. Point transitivity covers all remaining pairs. They span the range of $T$, so this check and the trace establish $k=78$ in the model.

The scripts do not prove the paper deductions. The unresolved direction is to force the nullity bound $k\ge78$ for **arbitrary** octagons. Equivalently one can aim to prove $T^2=9T$ on them. A necessary first test is the fourth-tensor equality. The scalar moment alone does not force the operator identity. The proof does not assume or establish that the candidate Lie algebra exists for a hypothetical counterexample.


## 8. An equivalent target using only distant triples

Here is a scalar version of the missing bound, useful for a counting approach. Write $A_x=\Lambda^2\Pi_x$ and sum over ordered triples
$$
 X=\sum_{\substack{x,y,z\\d(x,y),d(y,z),d(z,x)\ge3}}\operatorname{tr}(A_x A_y A_z).
$$
All summands can be computed using matrices of size six. If $M_{xy}$ is the cross Gram matrix of orthonormal bases of $U_x,U_y$, put $M=M_{xy}M_{yz}M_{zx}$. The summand is $((\operatorname{tr}M)^2-\operatorname{tr}(M^2))/2$.

The exact identity is
$$
 \boxed{\,X-1140750+15(2F-E)/128=\operatorname{tr}\big(T(T-9I)^2\big)\ge0.\,}
$$
Equality is equivalent to the rank criterion. Thus a second octagon would have a strictly positive left side. An **upper** bound of zero would finish the rank problem.

For the proof, triples with a repetition contribute $3\operatorname{tr}T^2-2\operatorname{tr}T$. Any pair at distance two makes the contribution zero by §1. At distance one the product $A_xA_y$ is the rank-one projection onto the bivector of the line $L=xy$. For a point $z$, its trace against $A_z$ is $1,0,0,1/256$ respectively at distances $0,1,2,3$ from $L$. Indeed the determinant of the projected Gram matrix of two points of $L$ must be divided by $16^2-8^2=192$. The three projected squared lengths along $L$ are $(16,16,16),(16,4,4),(4,1,1),(1,1,1)$ by the neighborhood calculation, and determine that determinant by the line sum. The shell sizes are $3,24,192,1536$ by the tree count. Thus the sum over $z$ is nine per ordered adjacent pair, seven with $z$ distinct from $x,y$. In counting all distinct triples containing an adjacent pair, the only nonzero overcount occurs for a collinear triple, counted three times instead of once. Hence their contribution is $(3\cdot7-2)\cdot17550$. Substitute
$$
 \operatorname{tr} T^3=3\operatorname{tr}T^2-2\operatorname{tr}T+19\cdot17550+X
$$
and use §1.

A separate construction target is an alternating three-form $\omega$ on $V$ whose contraction map $u\mapsto\omega(u,\cdot,\cdot)$ is injective and which vanishes whenever two arguments are point vectors at distance at most two. Its 78 contractions would supply the required kernel. Conversely §4 constructs precisely such a form at equality, using $\omega(u,v,w)=\langle [u,v],w\rangle$. Injectivity follows from the zero center. Mere nonvanishing without the injectivity argument would not suffice.

