# A local equality case for generalized octagons of order (2,4)

Let $P$ be the binary point opposition matrix. Write $d_x$ for the binary rank of its rows in the ball of point radius two about $x$, and $s_U$ for the rank of the rows within point distance one of a line $U$. A flag $x\in U$ is **tight** if $d_x=s_U+6$. The inequality $d_x\ge s_U+6$ is unconditional.

**Theorem.** In any generalized octagon of order $(2,4)$ other than Ree–Tits, at least **57 flags on at least 29 different lines** satisfy
$$
                         d_x\ge s_U+7.
$$
More precisely at least 85 points either have such a flag themselves or are on a line where the other two points both have such flags. In particular equality at every flag implies uniqueness, even without an upper bound on the binary rank.

Together with the rank-26 theorem, at binary opposition rank 28 a second octagon would have some ball of rank 16, no ball of higher rank, and at least 29 lines of rank at most 9. The theorem does not exclude mixed local ranks.

## Inputs

All distances are in the point graph. We use the previous notes GO24-opposition-rank.md (abbreviated R), GO24-rank26.md (abbreviated L), three_lines.md, and the [pinned branch](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac). The new argument uses their local facts, without the rank hypothesis of L. We list exactly what is needed.

* Write $p_c$ for a binary row, $[p_c,p_h]=P_{ch}$ for the symplectic pairing, $W_x,T_x,S_U$ for the spans on the point ball of radius one, the point ball of radius two, and the line neighborhood. Put $R_x=\operatorname{rad}(T_x)$, $H_U^x=R_x\cap S_U$, $Q=R_x/W_x$, $J_U=H_U^x/W_x$. At any fixed point $x$,
$$
              \dim Q=d_x-9,\qquad \dim J_U=s_U-6.
$$
The quotient $Q/J_U$ thus has dimension three at a tight flag. These statements and the inequality above are in R, sections 1–3.
* A point $h$ is high when some apartment entry exceeds 20. A second octagon has at least 26 high points by thin/trace_gap.md. At each high point at least four directions are unwitnessed, by three_lines.md. For such a line $D$ through $h$, $s_D\ge9$. The four signs of $h$ off $D$, evaluated on the 64 opposite descendants through **each** distance-two parent reached via $D$, span all four classes affinely after quotient by simultaneous negation. Equivalently no fixed pair product of the signs is constant there.
* In a second octagon no opposite line pair gives five forks, by R, sections 5–6 and its finite check. We will only use the following implication of the label argument there. Suppose at two or more points of a line, in the respective first directions of the arms toward its opposite partner, the sign coordinates in the two halves of the relevant group are bijectively paired with products equal to the side sign up to constants. Assume every unmatched product times the side sign has mean zero. Then there are forks on the corresponding arms at the far end. R proves this using the three exterior matchings. The opposite orientation works as well.
* At a point the graph induced on its opposites has at most two connected components, neither bipartite. See octagon/component_moment.md and the least-eigenvalue bound $-13/3$ there. The point graph has 1,755 vertices and nonprincipal eigenvalues $5,1,-3,-5$. There are 2,925 lines, each opposite 2,048 lines.

## 1. A test at a tight flag

Fix $U=\{x,y,z\}$ with $x$ tight there. The three real lists of 32 unit vectors of R, section 1 are denoted by $\mathcal B_x,\mathcal B_y,\mathcal B_z$. Each list is orthonormal, and all cross inner products have absolute value $1/8$. Write $E_x,E_y,E_z$ for their spans and $\Pi_x,\Pi_y,\Pi_z$ for orthogonal projection.

At $x$ there are four groups of eight coordinates indexed by the other lines $D=\{x,a,b\}$ through $x$. Each half consists of one coordinate per outward line at $a$ or $b$. The two projections onto $E_x$ use the sibling pairs in $B_U(x)$, the 128 points at distance three from $x$ via $U$. Call the two lists of 32 projections the two sides. For a projected row represented by $h$, each group's coordinates have the form
$$
          \frac18\,\epsilon_D(h)c_i(-1)^{f_i\cdot\lambda(h)}
                    \qquad(1\le i\le8).
$$
Here $\epsilon_D$ is a group sign, $c_i$ fixed signs, and $\lambda$ is evaluation on three binary variables for $Q/J_U$. The frequencies $f_i$ are in $Q/J_U$ after a choice of basis. More explicitly they are the pair sums of the coordinate point rows with one fixed coordinate row in the group, reduced modulo $H_U^x$. We take the fixed coordinate as frequency zero. The two halves are affine lists $t,t+p,t+q,t+p+q$, possibly with repetitions. The frequencies in group $D$ span the image of $J_D$ in $Q/J_U$, since even sums of coordinates generate $H_D^x$ modulo $W_x$. This representation is local to $x$, as in L, section 2.

At fixed $\lambda$ and side there are four possible group sign patterns up to overall negation, all of one parity. Indeed summing one selected distance-two row in each group and one through $y$ along $U$ gives a radical vector. The last row distinguishes the sides. This also shows the sign parities on opposite sides at equal $\lambda$ differ. The four patterns are mutually orthogonal as vectors of length four. Each pattern occurs at most twice at that value on that side, since identical projected vectors up to sign have squared length $1/2$ and the original list is orthonormal. Thus each side has at least four distinct values.

Call the line split when its three spaces are orthogonal sums of three mutually orthogonal 16-spaces $M_{xy},M_{xz},M_{yz}$, with $E_x=M_{xy}\oplus M_{xz}$ and likewise at the other ends. At a tight flag, absence of repeated frequencies implies splitting. Indeed the eight characters of each group then give zero projected cross inner product at distinct values and $\pm1/4$ at equal values. Bessel's inequality on residuals gives the splitting, exactly as in L, section 2. Conversely splitting gives orthonormal columns in the combined projection matrix and forbids repeats at any tight flag.

A repeated frequency at one point gives a pair of coordinates whose aligned normalized sum belongs to all three spaces and whose difference is orthogonal to the other two. This follows by projecting the sum onto either other space and computing its norm. The same calculation bounds multiplicity by two.

### The equality in the sum of squares

Suppose $y$ is also tight on $U$ and that $U$ is not split. Take a member $b_y$ of a repeated pair at $y$. For every $b_z\in\mathcal B_z$,
$$
            \langle \Pi_x b_y,\Pi_x b_z\rangle=\langle b_y,b_z\rangle=\pm1/8.
$$
This follows from the sum and difference just described. Write
$$
 A_D(d)=\sum_{i=1}^8(-1)^{f_i\cdot d},\qquad
 L(b_y,b_z)=64\langle\Pi_x b_y,\Pi_x b_z\rangle
        =\sum_D\epsilon_D(b_y)\epsilon_D(b_z) A_D(\lambda_y+\lambda_z).
$$
The value $d=0$ is impossible as a sum of four signed eights cannot be $\pm8$. For fixed $d\ne0$, sum the squares over the four possible patterns at $z$, taking the parity determined by the value and the side. This gives $4\sum_D A_D(d)^2$ by orthogonality. Each pattern can occur at most twice. Thus, with $m_D(f)$ the multiplicity of frequency $f$,
$$
\begin{aligned}
 2048 &= \sum_{b_z} L(b_y,b_z)^2\\
      &\le 8\sum_D\sum_{d\ne0} A_D(d)^2\\
      &=8\sum_D\left(8\sum_f m_D(f)^2-64\right)
        \le 8\cdot4\cdot64=2048.
\end{aligned}
$$
The equality in the third line is character orthogonality. All multiplicities are zero or two. Thus the 16 normalized pair sums at $x$ span a subspace common to $E_x,E_y,E_z$. For each two of the three lists their total squared cross Gram norm is 16, already exhausted by the common subspace. Their remaining parts are pairwise orthogonal. It follows that $|L(b_y,b_z)|=8$ for **every** $b_y,b_z$.

Let $Y,Z$ be the two supports of $\lambda$ at $x$, and let $A$ be the set of nonzero $d$ for which some $A_D(d)\ne0$. For each $u\in Y$,
$$
                            u+Z=A.
$$
Inclusion in $A$ follows from $|L|=8$. Equality follows from the sum-of-squares calculation for that row, since omission of a whole such value would lose positive energy. Therefore the subgroup generated by $Y+Y$ stabilizes $Z$. It has at least four elements. It cannot be all eight since $Y,Z$ are disjoint. Consequently $Y,Z$ are complementary cosets of a plane. Each has all four patterns twice at each of its four values. Also $A$ is the coset omitting zero.

At each $d\in A$, summing the four pattern squares now gives $\sum_D A_D(d)^2=64$. Each $A_D(d)$ is four times an integer since frequencies occur in pairs, so the absolute values are either $8,0,0,0$ in some order or $4,4,4,4$.

Each group has four distinct frequencies, doubled. If they span dimension two, they form a plane and give a single nonzero absolute value eight off zero. If they span dimension three, they form an affinely independent set and give four absolute values four off zero. The latter follows by choosing the three nonzero frequencies as a basis. In this case the two halves must each have an internal repeat. A half with four distinct frequencies would be a plane containing all distinct frequencies. Thus there are just two cases at $x$ on a nonsplit line.

* In **case C** all four images of $J_D$ in $Q/J_U$ have dimension two. Their annihilators have four distinct nonzero generators in the dual three-space, forming an affine plane omitting zero.
* In **case I** all four images have dimension three and both halves of every group have an internal repeat.

Indeed a group of dimension three uses all four arguments in $A$ and forces all other groups to do so too. We denote the split case by S. In S all four images have dimension three.

### The pairings in case S

At either tight point of a split line the two supports of $\lambda$ are disjoint, since equality of values would give a nonzero projected cross inner product. Thus each side has four values and all four patterns twice per value. Applying this at the other tight point pairs the 32 vectors at $x$ so their projections to one other list agree up to sign and their projections to the third agree with the opposite sign. The latter assertion uses their orthogonality and the splitting.

Within each pair the two coordinates belong to the same group by variation over the four patterns at $x$. They cannot lie in the same half, since their sign product would have opposite constant values on the two sides. The equal parent means $MTg=Tg$ at the root of that half forbid this, as in L, section 3. Therefore in every group there is a bijection of the two halves giving sign products equal up to fixed signs to the side sign. Every unmatched product times the side sign has mean zero by orthogonality of the combined columns. This proves the hypotheses of the fork argument for each such flag.

## 2. All five lines through a point

Call a point $x$ regular here if each of its five flags is tight and for each such flag at least one other point on the line is tight there. This refers only to the five ranks and the neighboring flags. At a regular point all $s_U$ are equal, so the $J_U$ have equal dimension. For two lines $D,U$ through it,
$$
       \dim((J_D+J_U)/J_U)=\dim((J_D+J_U)/J_D).
$$
Consequently one case C forces all five to be C.

If there is no C, fix $D=\{x,a,b\}$. On each $B_U(x)$ for $U\ne D$, consider the four signs at $a$ off $D$. In case S every pair product has mean zero there. In fact the eight frequencies in the group are distinct and the combined columns are orthonormal. In case I there is one matching with pair products constant, and the others have mean zero. To see this, the two halves have two distinct frequencies each, appearing twice. The values of $\lambda$ are uniform over all eight values on the combined lists. Distinct characters therefore give zero mean. Passing from sibling representatives to both points preserves pair products.

Over the union of the four $B_U(x)$ each pair product also has mean zero by the uniform trace theorem at $a$ with its inward sign fixed. Thus, for each of the three possible matchings, the number of groups of first directions $U$ that fix it is even. It follows that the number of I lines among the four other lines is even for every choice of $D$. This forces all five lines to be S or all five to be I.

### The bound in case C

Suppose all five lines are C. We claim $\dim Q\le6$. For $U$ let $N_U$ be the annihilator of $J_U$ in $Q^*$. It has dimension three. For distinct $U,D$ the intersection $N_U\cap N_D$ is one-dimensional. Label the edge $UD$ of the complete graph on the five directions by its nonzero vector $w_{UD}$. The four labels at each vertex are the four nonzero arguments described in C. They sum to zero and span $N_U$.

Put $N=\sum N_U$. First,
$$
                 \dim Q-\dim N=\dim\bigcap_U J_U\le1.
$$
Indeed take a representative in $R_x$ of a class in this intersection. It vanishes on the ball of radius two and takes a constant binary value $b_U$ on each $B_U(x)$, by membership in $H_U^x$. On the outer graph its value changes by $b_U$ along an edge of color $U$, since the point rows on a line sum to zero. The vectors of the five constants supplied by $W_x$ are all even words, generated by the five words with just one zero. If the constants had odd weight we could add a row combination from $W_x$ to obtain change one on every edge, contradicting nonbipartiteness. So after adding from $W_x$ we can make the representative vanish through distance three. It is then constant on each of at most two components, and $p_x\in W_x$ is the indicator of their union. This proves the bound.

We next show $\dim N\le5$. Fix $D=\{x,a,b\}$. Evaluate any element of $J_D$ on the edge labels. Its values on the four edges through $D$ are zero. The other six values give an even-degree edge set on the remaining four vertices by the zero sums at the vertices. Such a set is empty, a triangle or a four-cycle.

Take the sum of a coordinate point row in the half at $a$ and one in the half at $b$, viewed in $J_D$. For each $U\ne D$ its two corresponding signs have product of mean zero on $B_U(x)$ unless the two frequencies coincide, when the product is constant $\pm1$. This is character orthogonality with uniform $\lambda$. Coincidence means precisely that the class is in $J_U$, so that its edge set vanishes on the star at $U$. A triangle would make this happen for exactly one of the four choices of $U$. This contradicts the zero mean of the product of one sign at $a$ with one at $b$ on the whole sector at $x$ (R, section 3).

These cross-half sums generate $J_D$, as two within-half rows can be added using the same auxiliary row in the other half. The three four-cycles and zero form a two-dimensional space. Hence the restriction of $N$ to $J_D$ has rank at most two. Its kernel is $N_D$ of dimension three, giving $\dim N\le5$ as claimed. It follows that $d_x\le15$ and all $s_U\le9$ in case C.

### Neighbors of a high point

At a regular point of type I each other point on every incident line witnesses a matching on that line. Indeed the internal repeat in its half fixes a sign product on all of $B_U(x)$ for any other $U$, which includes a whole parent fiber as seen from that point.

At a regular point of type C the same conclusion holds. Suppose instead $D$ is unwitnessed at $h\in D-\{x\}$. Then $s_D\ge9$, so $s_D=9$. Write $D=\{x,h,b\}$. The argument for (7) of L, section 4, shows that $J_D$ maps injectively into $Q/J_U$ for every other $U$ through $x$. For clarity, the two independent relations on $D$ project isomorphically onto the coordinates at $x,b$, since otherwise there would be a link at $h$. Thus the two classes at $h,b$ determine the first direction at $x$. The product of the first signs at $h,b$ is balanced at each occurring pair of classes by Fourier inversion of the sixteen zero single-sign cross means. This persists on fixing first direction $U$. The class at $h$ spans its two bits there by the unwitnessed hypothesis, so these bits and the product bit give three independent functions modulo constants. They come from $J_D$, while $J_U$ evaluates to constants on that branch. This proves injectivity and contradicts the dimension two in C.

## 3. Counting exceptional flags

Suppose now the octagon is nonclassical. Let $B$ be the points that are not regular, $S$ the regular points of type S, and $T=B\cup S$. Use lower-case letters for sizes. We have proved two facts.

1. Every neighbor of a member of $S$ lies in $T$, as splitting is a property of the line itself.
2. For every high point, the eight neighbors in any four unwitnessed directions all lie in $T$, by the preceding section.

We first give a bound on $s$. If $s>1170$, counting the $5s$ incidences gives a line all of whose points are in $S$. Each of its 2,048 opposite lines then has at most one point in $S$, since otherwise the pairing argument gives three forks in one orientation and at least two in the other. This yields $5s\le2048+3(2925-2048)=4679$, a contradiction.

Suppose $b\le84$. Since $A1_S$ is supported in $T$ for point adjacency $A$, the spectrum and Cauchy–Schwarz give
$$
       100s^2\le t\|A1_S\|^2\le(s+84)(25s+75s^2/1755).
$$
For $31\le s\le1170$ this fails. After cancellation the excluded inequality is $2340s\le(s+84)(585+s)$, which fails at both endpoints and throughout by convexity. Thus $s\le30$.

Take a set of $n=\max(s,26)$ distinct roots consisting of $S$ and, if needed, additional high points. For each root $h$ select a set $P_h\subseteq T$ of neighbors in whole lines, all ten for a root in $S$ and eight as in fact 2 otherwise. Let $e=8n+2s$ and $d(v)=|\{h:v\in P_h\}|$. Put
$$
               q_h=\sum_{v\in P_h}(d(v)-1),\qquad Q_0=\sum_h q_h.
$$
Two different roots have at most one common neighbor. In particular $q_h$ counts distinct other roots.

For each other root $h'$ meeting $P_h$ at $v\in P_{h'}$, count the members of $P_{h'}$ off the line $h'v$. This gives $|P_{h'}|-2$ points. For fixed $h$ these sets are disjoint from one another and from $P_h$. Indeed if $h,h',v$ lie on one line, the points are outward children of $h'$ at distance two from $h$. Otherwise $h,v,h'$ is the unique geodesic to $h'$ and the points are its outward children at distance three. The rooted incidence tree has no overlaps at these depths by girth sixteen.

Consequently $t\ge |P_h|+6q_h$, and on summing with the extra two children when $h'\in S$ we have
$$
              nt\ge e+6Q_0+2\sum_{h\in S}q_h .
$$
Write $e=dt+r$, $0\le r<t$. Balancing the integers $d(v)$ gives
$$
 Q_0=\sum_{v\in T}d(v)(d(v)-1)\ge L:=td(d-1)+2dr .
$$
Put $c=(n-s)\lfloor(t-8)/6\rfloor$. The resulting necessary inequalities are
$$
 L\le c+s\lfloor(t-10)/6\rfloor,\qquad
 nt\ge e+6L+2\max(0,L-c).
$$
For $0\le s\le30$ and $\max(s,8)\le t\le s+84$ (also $t\ge10$ when $s>0$), there is no solution. The integer loop in check_tight.py verifies this. Hence $b\ge85$.

On a line with one nontight flag only its own point can fail regularity for this line. With two or three such flags at most three points can fail. Thus the total number of nontight flags is at least $\lceil2b/3\rceil\ge57$ and the number of lines supporting them at least $\lceil b/3\rceil\ge29$. This proves the theorem.

## Scope and checks

Run check_tight.py with assertions enabled to check the character cases, the four-vertex cycle calculation and the final bounds. The archive includes the dependencies and reproduction instructions for the earlier results. These are mathematical arguments with finite checks, not a formal verification of the whole proof.

For a flag with $d_x=s_U+7$ the characters may have four binary variables. With eight different frequencies Parseval gives $16\cdot8-64=64$ off zero in each group, whereas eight distinct frequencies in three variables give zero. Even the first additional dimension removes the equality used in section 1. No conclusion here forces the number of such flags below 57.
