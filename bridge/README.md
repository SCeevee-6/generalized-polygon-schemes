# GO(2,4) at binary opposition rank 28

A necessary condition at rank 28 is at least **256 marked lines**. On each such line some point has a distance-two parent through that line whose 64 opposite descendants realize at most four trace words. Neither the existence of a rank-28 octagon with this many marks nor its impossibility is established. Higher ranks are not eliminated.

Read the three new notes in the following order.

1. [GO24-windows.md](GO24-windows.md) proves transport across a pair of overlapping three-step paths and a counting inequality using six integer certificates.
2. [GO24-rank28-windows.md](GO24-rank28-windows.md) uses the symplectic pairing on radius-two balls to rule out the case of no marked lines at rank 28. Its section 5 is a separate count independent of that contradiction.
3. [GO24-marked-lines.md](GO24-marked-lines.md) uses the incidence graph of lines selected by their ranks and repeated sign coordinates to prove the bound of 256. The cubic equality case fails by a trace computation.

The [signed directory](../signed) supplies the earlier rank notes, sign identities, code and tests. The conclusions in those earlier notes refer to their own stage of the argument.

## Reproduction

The new finite checks use the Python standard library. From the directory containing bridge run

~~~sh
python3 bridge/check_windows.py
python3 bridge/check_branch.py
python3 bridge/check_marked.py
~~~

The full replay uses the branch files from the [pinned checkout](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/727b4a41aa93462ef30a51db2ae6ffffb47cd3ac). Use Python 3.10 or later, NumPy and SciPy. From the checkout root run

~~~sh
sh bridge/replay.sh
~~~

The log is bridge/replay.log. Finite checks include the integer dual multipliers in check_windows.py, all branch words and degree patterns used in the auxiliary count, and the characteristic polynomial and trace calculation in check_marked.py. The analytical arguments are given in the notes. The checks do not constitute a formal verification of those arguments or enumerate arbitrary incidence structures.
