# Propagation from points meeting every line

20 December 2026. This note applies to an arbitrary generalized octagon of order $(2,4)$. It strengthens some of the sufficient conditions in [GO24-flags](GO24-flags.md) and [GO24-saturation](GO24-saturation.md). Unrestricted uniqueness remains open.

Use the point graph, its adjacency $C$, and the real least-eigenspace vectors $x$ of [GO24-support](GO24-support.md). Let $D_x$ be the span of the closed two-ball at $x$ and $R_x$ project onto $D_x^\perp$. Write $H$ for **any set of points meeting every line**. In particular $H$ can depend on the assignment being tested.

## 1. A determination lemma

Suppose $v_x$ is a vector at every point with
$$
          v_x\in R_x V, \qquad \sum_{x\in\ell} v_x=0 \quad(\text{all lines}).
$$
**The values on $H$ determine the whole assignment.** No skew symmetry, rank or normalization is involved.

First, two nonempty point sets $A,B$ each inducing minimum degree at least five cannot be at mutual distance at least three. Otherwise take $f=|B|\mathbf1_A-|A|\mathbf1_B$. This is perpendicular to constants and has Rayleigh quotient at least five, since there are no edges between the sets. The second eigenvalue is five, so $Cf=5f$. Take a shortest path between the sets. Its first point outside $A$ has a neighbor in $A$ and none in $B$, contradicting the eigen-equation there.

Apply this to the difference of two assignments agreeing on $H$. If nonzero, let $A$ be a connected component of its nonzero set. On each line through a point in $A$, one of the other values is zero and the other is the negative of the first value. Thus $A$ is 5-regular and all its vectors equal $\pm v$ for one fixed nonzero $v$. The set $B=\{p:\langle v,p\rangle\ne0\}$ is nonempty since the points span $V$. On each line through a member of $B$ at least one other point belongs to $B$, by the line sum of the point vectors. Thus $B$ has minimum degree at least five. Yet $v\in R_xV$ at every $x\in A$ places $B$ at distance at least three from $A$. This proves the lemma.

In particular the values on $H$ determine every matrix assignment with zero line sums and images in $R_xV$, by applying the lemma to each column. Equivalently, every nonzero such assignment is nonzero on **all three** points of some line.

## 2. Exchange from selected starting points

Let $L_x$ be skew and assume only
$$
               L_x=R_x L_x R_x,\qquad \sum_{x\in\ell}L_x=0.       \tag{1}
$$
Extend linearly to $V$ as in the support note. The following check suffices for full exchange:
$$
              L_x y+L_y x=0\quad(x\in H,\ d(x,y)=3).             \tag{2}
$$
Indeed for fixed $x\in H$ the identity holds automatically through distance two. The three-ball spans $V$, so $L_x u=-L_u x$ for all $u$. Define $b$ by
$$
               \langle b(x,w),u\rangle=\langle L_u x,w\rangle .
$$
For fixed $w$ the vectors $b(x,w)$ have zero line sums in $x$, and lie in $R_xV$ because $L_p x=0$ on the two-ball at $x$. At $x\in H$, exchange and skew symmetry give $b(x,w)=L_x w$. The two assignments coincide everywhere by §1. Pairing with arbitrary $u$ now gives full exchange. Using $b$ matters here, since the image condition on the naive defect $L_x u+L_u x$ has not been assumed.

Thus even the set of starting points where the exchange test fails must contain an entire line if it is nonempty. One can also test different sets $H$ for different columns of $b(x,w)-L_xw$.

## 3. Rank and normalization from a single point on each line

Continue to assume (1). Suppose each line contains at least one point of rank 32. **Every point then has rank 32.** For any fixed $\lambda>0$, if each line contains one point satisfying $-L_x^2=\lambda R_x$, then every point satisfies it with that same $\lambda$.

Here are the details. By [GO24-flags §3](GO24-flags.md), the rank hypothesis on one point per line implies the orthogonal decomposition on that line. Explicitly its three residual images are the sums of the three pairs of spaces
$$
       E_{xy}=R_xV\cap R_yV,\quad E_{yz}=R_yV\cap R_zV,\quad
       E_{zx}=R_zV\cap R_xV
$$
of dimension 16 each. By [GO24-support §5](GO24-support.md), each $L_x$ preserves the summands, and on $E_{xy}$ one has $L_x=-L_y$ and $L_z=0$.

For any fixed set $I\subset[0,\infty)$ let $P_x$ be the spectral projection of $-L_x^2$ **within $R_xV$** onto the eigenvalues in $I$, extended by zero outside $R_xV$. On $E_{xy}$ the projections for $x,y$ agree and the third is zero. If every line contains a point where $P_x=0$, the other two projections on that line coincide, since they are supported on their common summand.

If $P_x$ is ever nonzero, take a connected component $A$ of the nonzero set. It is 5-regular, and all its projections are identical. A fixed nonzero vector $v$ in their common image gives the same impossible pair $A,B$ as in §1. Thus all $P_x=0$. Take $I=\{0\}$ for the rank assertion and $I=[0,\infty)\setminus\{\lambda\}$ for the normalization assertion. More generally, each squared singular value that occurs on any residual space must occur on every point of some line.

## 4. A normalization procedure

Under the rank hypothesis of §3, form on $R_xV$
$$
                 K_x=L_x(-L_x^2)^{-1/2},
$$
and set it to zero on $D_x$. These maps are real skew with $-K_x^2=R_x$. On $E_{xy}$ the two operators $-L_x^2$ and $-L_y^2$ agree, so $K_x=-K_y$ there. The line sums therefore survive normalization. The noncancellation theorem of [GO24-saturation §§3–4](GO24-saturation.md) applies. The linear extension $u\mapsto K_u$ has rank at least 63 and the cyclic sum of $\langle K_u v,w\rangle$ is nonzero.

For recognition by this route it now suffices to prove the nearby-pair vanishing for **the normalized maps**. By [GO24-flags §§3–4](GO24-flags.md) this reduces to the local entries in its equation (8). No preservation of those entries under taking a polar factor is asserted here. Alternatively one can use (2) directly for any nonzero family satisfying (1).

For the explicit formula, agreement of the five uncompressed skew contributions at each point would supply (1) by [GO24-flags §2](GO24-flags.md). This note proves neither that agreement nor a universal starting set for (2). The spectral argument controls propagation once the stated hypotheses hold.
