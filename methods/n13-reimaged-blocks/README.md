# n = 13: re-imaged blocks

**Record:** [W-0275](https://superpermutations.com/w/W-0275) (6,747,691,154 letters, 5,146 below William Echols's
W-0272), the n = 13 record for 4 days 8 hours.

Most holes of the selection behind W-0272 are filled with Jakub Halfar's 720-loop block, which has one walk through 666
loops, one through 52, and 2 loops on their own. We rotated or relabelled 979 of these blocks so that each block's big
walk joins a neighbouring *carrier* walk at no extra cost. The selection is only 326 letters cheaper, but it has about
half as many closed trails (3,688 instead of 6,958), so far less is spent cutting trails open and joining them. The
saving then came in stages, each an exact optimisation of where the small pieces go and where they are cut:

| Step | Letters below W-0272 |
|---|---:|
| new selection, fitted into W-0272's word | 946 |
| each block's two leftover loops inserted together at the cheapest junction | 2,243 |
| global re-order of all pieces (assignment + patching) | 3,718 |
| leftover loops cut so they chain onto each other ("ring turns") | 4,367 |
| exact choice of where to cut every small trail | 4,921 |
| exact piece order, then re-cutting and re-ordering until nothing improved | 5,146 |

## Files

| File | What it does |
|---|---|
| [`absglob.py`](absglob.py) | Global re-imaging plan: for each hole, which block image and which exchanges absorb its walks into carrier walks, solved with CP-SAT one connected component at a time |
| [`mkA.py`](mkA.py) | Writes the resulting selection with an exact recount |
| [`ringruns.py`](ringruns.py) | Rebuilds the leftover loops as ring-turn runs that chain onto each other |
| [`rldp.py`](rldp.py) | Exact (Viterbi) choice of the cut of every loop in a run of leftover loops |
| [`splitopt13b.cpp`](splitopt13b.cpp) | Exact split points for trails written in several pieces |
| [`relocut13t.cpp`](relocut13t.cpp), [`relocut2.py`](relocut2.py) | Joint re-open-and-move of whole closed trails and of leftover loops |
| [`atspx.py`](atspx.py) | Exact piece order for fixed cuts, as an asymmetric travelling-salesman problem (HiGHS) |
| [`assemble13.py`](assemble13.py) | Turns a placement of pieces into a build plan |
| [`sel13.h`](sel13.h) | Shared C++ header: loads a selection and lists its closed trails and their letters |
| [`n13.sh`](n13.sh) | The whole loop: optimisation rounds until nothing improves, then build, check and file the word |

The word itself was written by spell13b, the speller that
[`../n14-native-holes/spell14b.cpp`](../n14-native-holes/spell14b.cpp) extends to n = 14 scale, and streamed into
[`tools/detour_stream.cpp`](../../tools/detour_stream.cpp). `absglob.py` imports `gcore.py` from
[Jakub Halfar's repository](https://github.com/jhalfar/superpermutations), which is not included. The inputs
(W-0272, the selections and piece files) are not included either.
