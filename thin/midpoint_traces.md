# A test on four alternative midpoints

Fix a point $x$ of a generalized octagon of order $(2,4)$. Select **any two** of its five directions $k,l$. There are 16 points $c$ at distance two in direction $k$ and 16 points $d$ at distance two in direction $l$. Each pair $c,d$ is opposite, with five geodesic midpoints. One is $x$. Each of the other four is opposite $x$.

For an opposite $y$ of $x$, the trace at $x$ records the five neighbors of $x$ at distance three from $y$. Call $(c,d)$ split at $x$ if the other four midpoints do not all have the same trace at $x$. Let $D_{kl}(x)$ count the split pairs among the 256 choices.

**Theorem.** If any apartment count at $x$ exceeds 20, then
$$
                  D_{kl}(x)\ge64\quad\text{for all ten pairs }k,l.
$$
If all counts at $x$ are 20, all ten numbers are zero. In particular the following test characterizes Ree–Tits among generalized octagons of this order.

* At every point one can choose two directions, possibly different at every point, for which at least 193 of the 256 pairs give four identical traces.

In any second octagon at least 26 points fail this test in every direction pair, by the [global trace gap](trace_gap.md). Thus there must be at least 16,640 split pairs counted with their distinguished midpoint. The argument leaves open how to exclude these splits. It uses no assumption that the other four midpoints agree on the actual paths beyond their first steps.

## From signed variation to splits

Use the notation and [projection equation (2)](trace_gap.md#a-projection-equation-on-the-petersen-graph) at $x$. For a pair $e$ of directions and $k\notin e$ define
$$
 R_{e,k}=\frac1{16}\sum_c\left(\max_{L\mid c}r_{e,k}(L)-\min_{L\mid c}r_{e,k}(L)\right).
$$
Here $L$ runs over the four outward lines at $c$ and $r$ is the conditional mean of the sign product $f_e$ given $L$. The two endpoints of a Petersen edge of color $k$ give the same range, since their values differ by a sign constant at each $c$.

For **any** $l\ne k$,
$$
                   D_{kl}(x)\ \ge\ 128 R_{e,k}.                      \tag{1}
$$
To see this, fix $c$. Across the 16 choices of $d$, the alternative midpoint using a specified $L$ runs through all 16 opposites of $x$ using that $L$, once each. Indeed each of the four other paths from $c$ to $d$ uses a different outward line at $c$, and a midpoint determines its unique distance-two parent in direction $l$ from $x$. Take lines attaining the maximum and minimum at $c$ and compare their two sign products for each $d$. The difference is at most two and is zero on an unsplit pair. Averaging first over $d$ and then over $c$ proves (1).

Suppose $W(x)>0$. By the [Petersen graph argument](trace_gap.md), the positive edges use at least four colors. Hence at least one of $k,l$ occurs. Choose a positive edge of that color. Exactly one endpoint $e$ avoids both $k$ and $l$. At this vertex the three possible colors are $k,l,m$.

* If $m$ is present, choose a parent in branch $m$ where the four values vary. Their range is at least one since they are integers. In the projection equation for $v_{e,m}$, subtract the values at two lines attaining this range. The contribution from $k$ is at most $R_{e,k}$ since its parent stays uniform under either conditioning. The same holds for $l$. Thus $R_{e,k}+R_{e,l}\ge1$.
* If $m$ is absent, $k,l$ are both present by the minimum degree bound. The projection equation gives $v_{e,k}=v_{e,l}$. The common function has the same distribution at every parent of $k$, by independence of $L_l$ and $c_k$. Its positive variance forces variation at every parent of $k$, so $R_{e,k}\ge1$. Likewise $R_{e,l}\ge1$. In this case (1) even gives 128 splits.

One of the two ranges is therefore at least $1/2$, proving the claim.

## The converse at a root with all counts 20

At such a root, the [five fixed matchings](apartment_trace_counts.md#what-equality-at-a-single-one-parity-root-forces) partition the ten pairs of directions. Each pair in the matching assigned to $k$ has sign product determined by $c_k$. In the four alternative midpoints of $c,d$ the signs $s_k,s_l$ are already fixed. The partner $i$ of $l$ in the matching assigned to $k$ has fixed sign because $s_i s_l$ is fixed. The partner $j$ of $k$ in the matching assigned to $l$ likewise has fixed sign. These partners are distinct, since otherwise the two matchings would share the pair on the remaining two directions. [Uniform parity](uniform_trace_parity.md) fixes the fifth sign.

If every root passes the 193-pair test, the first part forces $W=0$ everywhere. The [upper-bound theorem](trace_upper_bound.md) gives recognition. Conversely the model check below proves the test throughout Ree–Tits by point transitivity.

## Checks

Run `python thin/midpoint_traces.py`. The finite checks verify the comparison of means for every binary pattern on 16 choices, the matching implication and the 2,560 midpoint sets at a model root. The last check is model-specific. The universal implication uses the projection equation, independently of model data.
