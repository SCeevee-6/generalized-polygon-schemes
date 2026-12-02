# Exact opposite-pair census check

This archive tests a proposed argument for uniqueness of the generalized octagon of order (2,4). It supplies a rational solution to the counting equations in the accompanying map. It does not describe an incidence geometry.

Use Python 3 with NumPy and SciPy, and a checkout of [SCeevee-6/generalized-polygon-schemes at 3f38431](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/3f38431c0df9cace560075bd437b0e20c8343c2e). From the extracted archive, run the following command with assertions enabled.

```sh
python verify.py /path/to/generalized-polygon-schemes
```

The verifier reads the common denominator and positive numerators from `witness.json`. The 36-point metric is matched against the repository's exhaustive failed-pair enumeration. Four 21-point seed labels identify the central pair and its three neighbors.

For every ambient point profile the 36 digits give point-graph distances in the supplied order. Its weight is its expected multiplicity at a root pair. The verifier tests all named point and line two-anchor marginals with point observers. It checks the cubic least-eigenspace identities, geodesic-tree zeros, the archived vector counts for seven collinear-pair types and for (2,2,2), and the two additional universal distance-three counts. When an edge is reversed, its two charts, including their cross distances, are ordered together. The two endpoint-line labels on each side can be exchanged independently.

The second dictionary contains the positive weights of the repository's 2,625-row system for the original seed. In this projection its point, line and star variables are indexed exactly as in `thin/theta_star_margins.py`. The final equalities tie its point populations to the 36-coordinate populations. The check of arithmetic uses arbitrary-precision integers. No optimization solver runs.

The expected final counts are 3,285 positive point profiles, 951 positive star-system variables and 66 coarse point-profile orbits with fractional totals after scaling by 2,995,200 root pairs. This last check rules out the supplied weights as actual octagon counts. It leaves the integral realization problem open.
