# n = 12: block transports

**Records:** eight n = 12 records on 29 and 30 November: [W-0235](https://superpermutations.com/w/W-0235),
[W-0240](https://superpermutations.com/w/W-0240), [W-0241](https://superpermutations.com/w/W-0241),
[W-0242](https://superpermutations.com/w/W-0242), [W-0244](https://superpermutations.com/w/W-0244),
[W-0249](https://superpermutations.com/w/W-0249), [W-0257](https://superpermutations.com/w/W-0257) and
[W-0261](https://superpermutations.com/w/W-0261).

The n = 12 record words of the time all share the block structure of Stefan Djokovic's W-0194: 47 relabelled copies of
one block. The copies were written with different efficiency, from 381 to 396 letters each. So we relabelled each new
record word into W-0194's frame and copied the best-written stretch of one block onto others (*block transports*). We
also re-optimised the neighbouring connector runs exactly (*compound moves*) and re-chose two neighbouring blocks
jointly (*pair moves*). W-0242 and W-0244 came from running Jakub Halfar's published polishing passes on a rebuilt base
of W-0240 (for W-0244, after making 35 frozen small trails movable); those tools are his and are not included.

## Files

| File | What it does |
|---|---|
| [`recover12.cpp`](recover12.cpp) | Recovers the selection of any word built with Pantone's construction (n ≤ 16) from the word alone |
| [`segs.cpp`](segs.cpp) | Splits a word into segments, one per run of a single closed trail |
| [`findmap.py`](findmap.py) | Finds the letter map from a new record word into W-0194's frame by aligning its giant pieces |
| [`transport2.py`](transport2.py) | Block transports: replaces a block's stretches by a relabelled copy of another block's, over all 28 symmetries |
| [`compound2.py`](compound2.py) | A transport plus exact re-optimisation of the connector runs on both sides |
| [`pairmove2.py`](pairmove2.py) | Joint transport of two neighbouring blocks with the run between them re-optimised exactly |
| [`build.py`](build.py) | Writes the word of a plan with maximal overlaps between items |

The input words are on the [Almanac](https://superpermutations.com) and are not included.
