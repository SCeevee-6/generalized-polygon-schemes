# No 256-point opposite component

**Theorem.** At every point of a generalized octagon of order $(2,4)$,
the graph of collinearity on the opposite points is either connected
on 1,024 vertices or has two components of 512 vertices each.

The [boundary count](README.md) gives component sizes divisible by 256.
We exclude size 256. This excludes size 768 as well, since its complement
would be a 256-point component. In particular the
[boundary Gram rank](boundary_span.md) takes only the values 349 and 350.

## The least eigenvalue required by the ambient octagon

Suppose $C$ is a component of size 256 at a point $p$. Write $H$ for
its adjacency matrix, $A$ for ambient point adjacency, and $S$ for
the 640 points at point distance three from $p$. Each $b\in S$ is
on exactly $|C|/256=1$ outward line with endpoints in $C$. Thus
incidence between $S$ and $C$ is the unsigned edge-by-vertex matrix
$N$ of $C$, and $N^TN=5I+H$. The graph induced on $S$ is the matching
of sibling pairs on their inward lines. Denote its adjacency matrix
by $M$, so $M^2=I$.

Let $g$ be a real unit eigenvector of $H$ with eigenvalue $t\ne5$.
Extend it by zero to $f$ on all ambient points. Then $f\perp\mathbf1$.
The vector $Af$ is $tg$ on $C$, is $Ng$ on $S$, and vanishes elsewhere.
Put $s=\|Ng\|^2=5+t$ and $h=\langle Ng,MNg\rangle$, so $h\ge-s$.
The first three ambient moments of $f$ are
\[
 \langle f,Af\rangle=t,\qquad \langle f,A^2f\rangle=t^2+s,
 \qquad \langle f,A^3f\rangle=t^3+2ts+h .
\]
The last equality comes from evaluating $\langle Af,A(Af)\rangle$
on the two sets supporting $Af$.

On $\mathbf1^\perp$, the spectrum of $A$ is $-5,-3,1,5$.
Consequently $P(A)\preceq0$ there for $P(x)=(x+5)(x+3)(x-5)$.
The moment formulas give
\[
 0\ \ge\ \langle f,P(A)f\rangle
 =P(t)+(2t+3)s+h
 \ \ge\ P(t)+(2t+2)(t+5)
 =(t+5)(t^2-13).
\]
Every outer component already has least eigenvalue at least $-13/3$ by
the [outer-shell frame bound](regular256/PROOF.md#an-unconditional-spectral-bound).
In particular $t+5>0$, so **every nonprincipal eigenvalue of $C$
lies in $[-\sqrt{13},\sqrt{13}]$**.

## The eigenvalue forced by 256 vertices

The component $C$ is a 5-regular cover of the 16-vertex Clebsch trace
graph. The functions constant on each trace fibre form an invariant
16-dimensional subspace. Its eigenvalues are $5,1,-3$ with
multiplicities $1,10,5$. For example the base graph on even five-bit
words has as generators the five translations of weight four.
Its characters of weights zero, one and two (up to complementation)
give eigenvalues $5,-3,1$, respectively. The orthogonal complement
has dimension 240 and contains only nonprincipal eigenvalues since
$C$ is connected.

The girth of $C$ is at least eight. Indeed each edge is an outer line
with two opposite points and a boundary point, so a simple cycle of
length less than eight would give an incidence cycle of length less
than sixteen. Closed-walk counts based at any vertex through length
seven therefore agree with those in the 5-regular tree. For lengths
zero through seven they are $1,0,5,0,45,0,485,0$.

Subtract the trace-fibre subspace from the moments of $H$. The power
sums $m_k$ of the 240 remaining eigenvalues are
\[
 (m_0,\ldots,m_7)=(240,0,1200,0,10480,-1920,104880,-67200).
\]
Take $q(x)=2x^3-3x^2-11x+6$. Summing over these eigenvalues with
multiplicity gives
\[
 \sum q(t)^2=186400,\qquad \sum t\,q(t)^2=-675360 .
\]
Thus at least one eigenvalue is at most their weighted mean
$-4221/1165$. This is strictly below $-\sqrt{13}$, as
$4221^2>13\cdot1165^2$. This contradicts the ambient bound and proves
the theorem. The argument covers arbitrary trace monodromy.

The [integer check](component_moment.py) computes the tree returns
by radial recurrence and subtracts the traces of the actual 16-by-16
Clebsch adjacency powers before evaluating both polynomial sums.

    python octagon/component_moment.py

A disconnected shell now supplies a 512-point component. Recognizing
an arbitrary such component, or forcing a grid when all shells are
connected, remains open. The [folded square criterion](folded_cube.md)
recognizes either case as soon as one of its five matching contractions
contains a square.
