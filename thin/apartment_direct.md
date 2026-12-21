# A direct weighted count on every individual line

This is a second way to verify the seventh-point lemma in [the marked apartment proof](apartment_compatibility.md). It uses the same discovery calculation. The weights are rescaled and rounded, and the check is a new implementation. It needs no matrix construction, orbit multiplicities, LP solver or data from an octagon.

## The identity

Use the two diagrams and the marking convention of §§1–2 of the proof. Suppose no opposite-line pair admits a seventh point. Write $P$ for a diagram on two opposite points and $L$ for one on two opposite lines. Use every labelled diagram equally often within its kind. Averages over the two kinds are denoted by $E_P$ and $E_L$.

In either diagram let $p(z)$ be the word of point distances from an observer point $z$ to the named points. For any named target $a$ at incidence distance strictly between zero and eight from $z$, let $I(z,H,a)$ indicate that $H$ is the first line on the geodesic from $z$ to $a$. In particular if $a$ is a line through $z$ then $I(z,H,a)=[H=a]$.

Give the pair $(p(z),a)$ any weight $w(p(z),a)$, using zero for the excluded distances. These weights can be different on the two diagrams. For an observer line $H$ form the sum
$$
 U(H)=\sum_{z\in H}\sum_a w(p(z),a)\big(5 I(z,H,a)-1\big).
$$
Summing over the 2,925 choices of $H$ gives zero **on each diagram separately**. For every allowed $z,a$ one of the five terms has factor four and the other four have factor minus one.

Let $F(\tau)$ be a single weight function on multisets of three eight-letter words. Each word lists the distances from one point of $H$ to the points of the marked apartment in order. In $P$ take the 20 ordered pairs of arms with the first endpoint $x$ fixed. In $L$ take both choices of initial end line and all six ordered pairs of arms, hence twelve markings. In the following sums each choice contributes, including repeated patterns.
$$
\begin{aligned}
 S_P(H)&=U(H)+600\,000\,000\,[x\in H]+600\sum_{20} F(\tau(H)),\\
 S_L(H)&=U(H)-1000\sum_{12} F(\tau(H)).
\end{aligned}
$$
Since both markings sample the same uniform ordered apartment and $20\cdot600=12\cdot1000$, the pattern terms cancel in expectation. The point $x$ is on five lines. Thus
$$
 E_P\sum_H S_P(H)+E_L\sum_H S_L(H)=3\,000\,000\,000.           \tag{1}
$$

## The bounds

The [C++17 checker](apartment_direct.cpp) with [integer weights](apartment_weights.txt) proves the following upper bounds by exhaustive enumeration. Each triple is an unordered multiset of three fully labelled point profiles. No quotient by permutation of the arms is taken.

| Count or maximum | Point diagram | Line diagram |
|---|---:|---:|
| Point words | 44,205 | 756 |
| Candidate triples | 2,352,200 | 9,007 |
| Point words surviving the star test | 42,155 | 753 |
| Triples scored | 2,110,720 | 8,982 |
| Maximum score on one line | 3,288 | 3,720 |

Consequently the left side of (1) is at most
$$
                2925(3288+3720)=20\,498\,400.
$$
This contradicts (1) and proves the lemma.

## How to verify the bounds

Run from the repository root, for example with GCC and signed overflow checking enabled.

~~~sh
g++ -std=c++17 -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all thin/apartment_direct.cpp -o /tmp/apartment_direct
/tmp/apartment_direct < thin/apartment_weights.txt
~~~

[Recorded output](apartment_direct.log). The replay uses only the C++ standard library. Assertions must be enabled.

The enumeration uses the necessary conditions of [§3](apartment_compatibility.md). Here are details for auditing it separately.

* On the point side, `point_words` fills the two endpoints, then generates **ordered** lists of five arms. Each arm has its three internal distances followed by the four spare distances in path order. The two-arm restrictions must pass the apartment test. All five first lines at each endpoint are present, so at endpoint distances one through three exactly one leads inwards.
* On the line side, `line_words` first generates the distances on each end line, then fills the three arms independently. An arm has entries $a_j,l_j,r_j,b_j,u_j,t_j,w_j$ in the notation of §2. An observer with all six end-spare distances equal to three is excluded by hypothesis.
* For the apartment and the line diagram, `Diagram` computes distances on the core by shortest paths. Travel through a spare vertex cannot shorten a core path since the two core neighbors on that line are adjacent. Distances from each core point to the spare points, then between spare points, follow by the third-distance rule. No vector representation is needed. The tests in `possible` are triangle inequalities, at most one inward line at a named point below opposition and the four-vertex test. Here that last test is used on both diagrams.
* `triples` loops over all word pairs $i\le j$, computes the forced third word and accepts its index $k$ only if $j\le k$. It tests the number of points nearer to every target from the observer line, using zero when the target is that line itself. Line targets are used only on the point side. The five-line cover test `prune` retains every actual triple, since actual lines supply the required disjoint inward sets at each of their points, inductively at each deletion round.
* `check` computes the two scores exactly. The choice of weights is immaterial to (1). Only their values in the finite upper bound matter. Neither the completeness of a list of symmetry representatives nor any relation between weights at different profiles is needed.

### Weight file

The first integer times 120 gives the constant for $x\in H$. A row beginning with `T` gives three eight-digit distance words sorted in increasing order and the value of $F$. Omitted patterns have weight zero. A row beginning with `P` or `L` gives a point word and a list of target index and integer weight pairs. Indices start at zero, using the point word order above. In $P$ the 20 line targets follow the 37 point targets, four per arm in path order.

To specify the table compactly, each `P` row is added with all 120 permutations of the five arms, permuting targets along with coordinates. Each `L` row is added with the six arm permutations and both choices of end order, each with factor ten. Contributions are added with repetitions. All unspecified entries start at zero. The program checks that every weight used is on an allowed target. These expansions just define the weights.

For the origin of the numbers, the inward and pattern multipliers of the matrix proof were divided by 10,000 and rounded. The degree multipliers are unnecessary here because the factor $5I-1$ already makes the sum zero. The direct verifier never reads the matrix certificate.

The program bounds each expanded weight by $4.8\cdot10^{12}$ and each pattern weight by $4\cdot10^{10}$ in absolute value. Even allowing $3\cdot57$ incidence terms with factor six, 20 pattern terms with factor 1,000 and the constant, all partial sums fit in signed 64-bit arithmetic. The final product is bounded separately before multiplication.

## Separate verification of the grid step

The [C++20 grid checker](grid_direct.cpp) tests **all 19,683 labelled assignments**. It uses the same necessary conditions as [the short-path proof](grid_path_closure.md). The C++ implementation needs no Python files. Run

~~~sh
g++ -std=c++20 -O3 thin/grid_direct.cpp -o /tmp/grid_direct
/tmp/grid_direct
~~~

The [output](grid_direct.log) gives 14,179 exclusions by the middle-line lemma, 4,698 by the initial lines and 806 after forced paths.

At a tip, list the four cells outside its row and column in row-major order. Number them from zero. Exclusive-or with 1, 2 or 3 pairs them by rows, by columns or diagonally. The nine digits of the word select these matchings. The function `seed` builds the six neighbor profiles at each tip and forces the third point on each of the other 18 middle lines by completing each distance triple. If this puts three tips at distance two, the middle-line lemma excludes the assignment. Otherwise the program checks the 81 profiles are distinct.

The line-pair domains consist of the 39 possibilities from the short-path proof. A distance of zero between different labels is allowed unless distinctness is already forced. The checker constructs the incidence distances for every ordered triple of squares and uses the triangle and four-vertex conditions to record compatible triples. `possible` intersects the domains with the point-distance constraints in both directions and removes any square on $AC$ without a compatible choice on $AB,BC$ for some $B$. An actual realization retains all its distances and squares after each operation. Thus an empty domain is a contradiction.

The [26 path recipes](grid_path_certificates.json) are included in the source. `expand_hints` relabels requests to suggest which paths to try on other words. It never transports an exclusion. Every word is built and tested separately. `extend` checks each requested distance is already forced to be two or three before adding any constraints from that batch. It reuses a known point only at forced complementary distances from the two endpoints. Otherwise a new label is free to coincide with other labels. It imposes the path distances and includes a full line along each edge. Each surviving word must then fail another application of `possible`.

The argument in [§6 of the marked apartment proof](apartment_compatibility.md) now constructs the thin suboctagon and applies De Bruyn's recognition theorem.
