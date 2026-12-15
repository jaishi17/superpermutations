# Exact re-cutting of fresh records

**Records:** [W-0348](https://superpermutations.com/w/W-0348) (n = 11, −2),
[W-0301](https://superpermutations.com/w/W-0301) (n = 12, −1) and
[W-0305](https://superpermutations.com/w/W-0305) (n = 13, −84).

A word built with Pantone's construction is a sequence of pieces of closed trails, and each closed trail can be cut
open at many places. When another researcher posted a new record, we loaded the word into our own piece format and
chose all the cut points jointly with an exact dynamic program (a Viterbi pass over the whole word), then re-ordered
the pieces exactly. Local searches that move one piece at a time do not see these changes.

- **W-0348 (n = 11).** In Jay Pantone's W-0342, the 12 closed trails at the start were re-opened at other points
  (−1). Moving the largest trail to another gap was a tie, and re-cutting in that new order gave one more letter.
- **W-0301 (n = 12).** In Jakub Halfar's W-0289, one run of 10 consecutive pieces re-cut together saves 1 letter:
  the pieces get 6 letters shorter and the junctions 5 letters heavier.
- **W-0305 (n = 13).** Karl Mielnicki's W-0298 descends, through Halfar's W-0290, from our W-0275. Recovering its
  relabelling let our n = 13 tools run on it: an in-order Viterbi re-cut, 490 whole trails made re-cuttable, an exact
  re-order for fixed cuts ([`../n13-reimaged-blocks/atspx.py`](../n13-reimaged-blocks/atspx.py)) and further
  rounds, −84 in all.

## Files

| File | What it does |
|---|---|
| [`pseg.cpp`](pseg.cpp) | Reads any word into a piece model (permutation windows, step weights, closed pieces) without needing its selection |
| [`wv313.cpp`](wv313.cpp) | Exact Viterbi re-cut of every closed piece over a fixed piece order (n = 11; W-0348) |
| [`giantw.cpp`](giantw.cpp) | Exact relocation and re-cut of one giant closed trail over every gap (W-0348) |
| [`wvit.cpp`](wvit.cpp) | The n = 12 Viterbi re-cut (W-0301) |
| [`recover13b.cpp`](recover13b.cpp) | Recovers the selection and letter roles of a foreign n = 13 word, so our tools can read it (W-0305) |
| [`wvit13.cpp`](wvit13.cpp) | Whole-word exact in-order re-cut at n = 13 (W-0305) |

The other researchers' words are on the [Almanac](https://superpermutations.com) and are not included.
