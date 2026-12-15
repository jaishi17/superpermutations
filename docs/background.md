# Pantone and Halfar: short superpermutations, intuitively

## The goal
A superpermutation on n symbols is a word containing all n! permutations as
substrings. Writing them with maximal overlap costs about
F₃(n) = n! + (n−1)! + (n−2)! letters; the whole game is the excess above that.

## The building blocks
- **1-cycle:** the n rotations of one permutation, written cheaply (1 new letter each).
- **2-loop:** a chain of 1-cycles where one marker letter steps through the gaps
  of a cyclic order of the others (2 new letters per hop).
- **Slice:** a run of consecutive 1-cycles from one 2-loop. **Full** = the whole loop,
  **short** = skips 2 classes.
- **Head / tail:** the first/last n−3 letters of a slice. Slices chain when a tail
  equals the next head.

## Pantone's idea: build n from n−1 (the 43/80 construction)
1. **Selection:** on n−1 letters, pick one slice per 2-loop so that heads and tails
   balance. The slices then form closed trails.
2. **Completion:** insert the new letter z everywhere. Each old slice becomes
   n−2 "inserted" slices. Each class an old short slice skipped gets a **repair** slice.
   Result: every permutation on n letters is covered exactly once.
3. **Cost:** length = F₃(n) + Q + (merging cost) + n − 3,
   where **Q** = number of skipped classes (2 per short slice).
4. **Trail count:** an old trail with f full and t short slices completes to
   gcd(n−3, f−t) trails, because z's position shifts by −1 per full slice and
   +1 per short one. Short slices therefore both cost Q and *merge* trails.
5. **Transport:** lift a selection from k to k+1 letters keeping the ratios. One
   good base selection then works for every large n.
6. **Connector cycles** merge the leftover trails.

**Trade-off:** short slices (cost Q) and connectors (cost per trail) are the two ways
to pay for merging. Pantone's balance gives (43/80)·(n−3)! of excess.
At n = 8 his selection is one trail with gcd 1: 46,181 letters.

## Halfar's ideas: same framework, smarter choices
**Lever 1: better selections**
- Rows of *any* length, not just full or short (cost = classes skipped).
- **Blocks:** re-solve the regions above Pantone's left-over loops, accepting a larger
  Q for far fewer trails.
- Count **units** (chains of trails), not trails, because chain ends are what cost letters.
- n = 8: four copies of a 27-slice walk plus 12 rowless loops.
  Q = 64, join cost 25, total **46,174** (Theo H. tuned it to 46,173).

**Lever 2: better plans** (how the trails are cut open and ordered)
- Cutting costs 0 to 2 letters. Each join costs (n−3) − overlap, at least 1 per extra trail.
- Tools: exact recut DP, relocation, segment insertion, loop moves, local kicks,
  and lifting plans from n to n+1.

**Asymptotics (Lean-proved)**
- The (n−3)! coefficient comes down from 43/80 to 1771/3456, then ≈0.4017,
  then **→ 0**. This uses nested blocks and the "caterpillar" walk, which completes
  to a single trail.
- Pantone then showed the next term is exactly 2(n−4)!:
  L(n) = F₃(n) + 2(n−4)! + smaller terms.

**Lower bounds**
- Lean proofs: L(6) = 872; L(8) ≥ 46,134; L(7) ≥ 5,899 / 5,900.
- L(7) ≥ 5,901 is computer-assisted, not fully verified.

## Caveats
Almost none of this is peer-reviewed, and Halfar's work is largely AI-assisted.
The words themselves are easy to check (the Superpermutation Almanac verifies them).
Several structural claims are "computed, not proved".