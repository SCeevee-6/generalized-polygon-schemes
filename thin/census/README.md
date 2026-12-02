# Opposite-pair census

The [project map](GO24_uniqueness_map.md) records the state at commit 3f38431. The [rational witness](rational/README.md) is superseded for the coarse integrality test by the [integral witness verifier](integral/verify.py). Its weighted local counts satisfy the distance margins, edge reversals and star-system identities. All tested coarse profile totals become integers when scaled by the number of root pairs. Geometric realization remains open.

From the repository root run the following commands with Python, NumPy and SciPy.

    python thin/census/rational/verify.py .
    python thin/census/integral/verify.py .

The [search sources and logs](search_sources.zip) preserve the exploratory calculations, including the exact vector exported to the integral certificate. These scripts used a scratch working directory with the project checkout named `repo`. The independent verifiers above work directly from the published witnesses.
