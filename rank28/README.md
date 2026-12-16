# Proof files and replay instructions

These files are a research proof for review against [go24-uniqueness at dbca768](https://github.com/SCeevee-6/generalized-polygon-schemes/tree/dbca76822b6768d4e0340079b05f5d06701e2a51). They concern the rank of the point opposition matrix over the field of two elements. The main claim excludes rank 28. The rank-30 result concerns the incidence of rank-eleven lines only.

## Reading order

1. [GO24-pencils.md](GO24-pencils.md) gives the source key and definitions in §1, the projection test for three groups in §2, the list of local consequences at the start of §3, and the three-variable calculation in §5. The additional spectral bound is independent of the rank-28 contradiction and can be skipped.
2. [GO24-rank-ten.md](GO24-rank-ten.md) gives the alternating-form obstruction at a maximal ball. It excludes rank-ten lines when the opposition rank is 28.
3. [GO24-rank28.md](GO24-rank28.md) proves that the family of lines with repeats cannot have a boundary and derives the high-point contradiction.
4. [GO24-rank30.md](GO24-rank30.md) bounds the number of rank-eleven lines through any point at opposition rank 30.

## Reproduction

Use Python 3.10 or later with assertions enabled. No model data or third-party library is required for these four commands. Run them from this folder.

```sh
python3 check_block.py
python3 check_two.py
python3 replay.py
python3 check_bound.py
```

The last command only checks the separate preliminary bound. [checks.log](checks.log) contains the output in this order.

## Audit details

* The block calculation has two possible twists and includes singular alternating forms. The second implementation generates forms as exterior products. Every alternating form of rank two is the pullback of the alternating area form on its two-dimensional quotient, so this generates all such forms. It counts kernel elements directly, solving the first block for the middle variable. Mode 2 is a negative control using another mixed block. It has exactly one rank-six solution and is excluded from the two required twists.
* The support test deletes positions only when an occupied coset could no longer have both signs. The second implementation uses no such deletion. A line annihilator forces the two points in any occupied coset to have opposite multiplicities of the same magnitude. Consequently any support is a union of full cosets of the span of the first two normals. The replay enumerates every such union containing zero. It also checks the cases with three and four cubes. For two cubes it gives the same 24 supports before identification by basis changes.
* The rank-30 replay checks the local count for all 441 ordered pairs of permissible three-position assignments. The global divisibility argument is in the note.
* The proof uses geometric results at the pinned commit. The scripts verify the finite reductions. They do not verify the incidence-geometric deductions or the cited theorems mechanically. In particular the final exclusion uses the one-parent and three-line results, the existence of a marked line at rank 28, and the signed transport identities.

## First gap beyond rank 28

At rank 30 a ball can have dimension 17. A rank-ten line can then have evaluation rank four, so it need not admit the three-variable description in GO24-rank-ten.md. Even if every ball has dimension at most 16, a ball of dimension 16 only gives the bound eight in §1 there. Twenty choices of diagonal blocks per twist attain eight. Also the dimension of the alternating quotient at a rank-nine line becomes twelve, so the equality of the perpendicular and the radical in §3 of GO24-rank28.md no longer follows from that dimension count.

