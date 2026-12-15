# Shorter superpermutations

**16 records on the [Superpermutation Almanac](https://superpermutations.com) for n = 9, 11, 12, 13 and 14
(November–December 2026), the ideas and code that found them, and the tools that check them.**

A *superpermutation* on n symbols is a string that contains every permutation of the symbols as a contiguous
substring: `123121321` contains all six permutations of `123`. The shortest possible length is known exactly only
for n ≤ 6. For larger n, researchers compete to find shorter strings. Since October 2026 Jay Pantone's
Superpermutation Almanac has checked and listed the shortest known superpermutation for every n up to 14. Fifteen
people, me among them, have set records there since November, often within hours of each other. This repository
holds my contributions, made in conjunction with Claude.

## At a glance

- **16 records.** Each word in [`records/`](records) was the shortest known superpermutation for its n when it was
  submitted to the Almanac.
- **Two large improvements from new constructions:** n = 14 by **56,161 letters**
  ([W-0278](https://superpermutations.com/w/W-0278), the record for 3 days 19 hours) and n = 13 by **5,146 letters**
  ([W-0275](https://superpermutations.com/w/W-0275), the record for 4 days 8 hours).
- **Built on by others.** 22 later records by five other researchers, including Jay Pantone, name one of these words
  in their Almanac notes as their starting point, an ancestor or the source of an idea
  ([list](records/README.md#later-records-that-build-on-these-words)).
- **Five ideas, 159 experiments.** The five ideas that set records are explained in [`methods/`](methods) with
  their key code; the main other lines are [listed below](#other-ideas-tried).
- **Checked.** The Almanac checked every word in full when it was submitted. Here, the 11 words with n ≤ 12 were
  re-checked against the Almanac's SHA-256 and for every permutation with this project's own checker
  ([verify them yourself](#verify-the-records)).

## Records

Dates are when the Almanac received the word (UTC). "Saved" is the number of letters below the record it beat.
[`records/README.md`](records/README.md) explains each construction in more detail.

| Date | n | Word | Length | Saved | How it was made |
|---|---:|---|---:|---:|---|
| 27 Nov | 9 | [W-0205](https://superpermutations.com/w/W-0205) | 408,699 | 3 | new selection (a walk shortcut) derived from Jay Pantone's W-0202 |
| 29 Nov | 12 | [W-0235](https://superpermutations.com/w/W-0235) | 522,735,996 | 6 | block transports on Derek Mahoney's W-0234 |
| 29 Nov | 12 | [W-0240](https://superpermutations.com/w/W-0240) | 522,735,987 | 2 | compound moves on Derek Mahoney's W-0236 |
| 29 Nov | 12 | [W-0241](https://superpermutations.com/w/W-0241) | 522,735,985 | 2 | joint move of two blocks on W-0240 |
| 29 Nov | 12 | [W-0242](https://superpermutations.com/w/W-0242) | 522,735,984 | 1 | polishing passes on a rebuilt base of W-0240 |
| 29 Nov | 12 | [W-0244](https://superpermutations.com/w/W-0244) | 522,735,967 | 17 | the same, with 35 frozen trails made movable |
| 30 Nov | 12 | [W-0249](https://superpermutations.com/w/W-0249) | 522,735,937 | 3 | pair and compound moves on Jakub Halfar's W-0246 |
| 30 Nov | 12 | [W-0257](https://superpermutations.com/w/W-0257) | 522,735,905 | 1 | pair move on Jakub Halfar's W-0253 |
| 30 Nov | 12 | [W-0261](https://superpermutations.com/w/W-0261) | 522,735,898 | 1 | pair move on Jakub Halfar's W-0260 |
| 5 Dec | 13 | [W-0275](https://superpermutations.com/w/W-0275) | 6,747,691,154 | **5,146** | **new selection:** 979 blocks re-imaged to join carrier walks, halving the closed trails |
| 5 Dec | 14 | [W-0278](https://superpermutations.com/w/W-0278) | 93,903,254,384 | **56,161** | **new construction layer:** native holes at level 9 on Stefan Djokovic's selection |
| 9 Dec | 14 | [W-0292](https://superpermutations.com/w/W-0292) | 93,903,242,083 | **11,461** | 17 more level-9 units |
| 10 Dec | 14 | [W-0300](https://superpermutations.com/w/W-0300) | 93,903,240,112 | 1,213 | 10 more units, re-wired region by region with exact CP-SAT |
| 10 Dec | 12 | [W-0301](https://superpermutations.com/w/W-0301) | 522,735,836 | 1 | exact joint re-cut of Jakub Halfar's W-0289 |
| 11 Dec | 13 | [W-0305](https://superpermutations.com/w/W-0305) | 6,747,689,925 | 84 | exact re-cut and re-order of Karl Mielnicki's W-0298 |
| 12 Dec | 11 | [W-0348](https://superpermutations.com/w/W-0348) | 43,930,301 | 2 | exact re-cut of Jay Pantone's W-0342 |

None of these is a record today. The race moved on, often starting from these words; the current records are on
the [Almanac's front page](https://superpermutations.com).

## How the records were found

All of these words use Jay Pantone's construction ([background](docs/background.md)). It picks a *selection* of
cycles on fewer letters, lifts it to n letters, and then cuts the resulting closed *trails* open and joins them into
one word. The length is a fixed term, plus the cost of the selection, plus the cost of the cuts and joins. So a word
gets shorter either through a cheaper selection or through a cheaper writing of the same one. Each idea below has a
folder in [`methods/`](methods) with an explanation and its key programs.

- **[n = 14: a second layer of native holes](methods/n14-native-holes)** (W-0278, W-0292, W-0300). Lifting a
  selection by one letter turns every short row into a zero-length arc one level up. Stefan Djokovic's 8-letter base
  removes those arcs with *native holes*, which are filled by separately solved blocks. We showed that the same trick
  works again one level higher, at 9 letters, where each native hole becomes a block of 990 loops at n = 14. Adding
  79 such units to his selection gave W-0278, 56,161 letters shorter. Each of these words has 94 billion letters and
  was built on a 16 GB laptop by streaming it straight into the Almanac's compressed format.
- **[n = 13: re-imaged blocks](methods/n13-reimaged-blocks)** (W-0275). William Echols's selection fills most holes
  with Jakub Halfar's 720-loop block. We rotated or relabelled 979 of those blocks so that each block's big walk joins
  a neighbouring carrier walk at no cost. That halves the number of closed trails (6,958 → 3,688). Exact optimisation
  of where the small pieces go and where they are cut then saved 5,146 letters in all.
- **[Exact re-cutting of fresh records](methods/exact-recuts)** (W-0301, W-0305, W-0348). Our dynamic programs choose
  the cut points of a whole run of pieces jointly, which local searches that move one piece at a time do not reach.
  This gave three records (n = 11, 12 and 13), each an exact re-cut of the record it beat.
- **[n = 12: block transports](methods/n12-block-transports)** (W-0235 to W-0261). The n = 12 records of late
  November repeat one block 47 times, written at different costs. Copying the best-written stretch onto other copies,
  and re-solving the runs around it exactly, gave six records in two days; Halfar's polishing passes on a rebuilt
  base gave two more.
- **[n = 9: a walk shortcut](methods/n09-walk-shortcut)** (W-0205). We recovered the selection of Jay Pantone's
  W-0202 from its word, shortened one walk, and moved the word onto the new selection.

## Other ideas tried

The other experiments did not produce a record. The main lines, with what they showed ("exact" means solved to proven
optimality by a solver or by exhaustive search inside the stated model; these are computer-checked results, not
formal proofs):

- **Optimality checks of record writings** (n = 9–12): fixing a record's selection and solving its arrangement
  exactly in ever larger models found no gain; several record writings are optimal within those models.
- **New base selections** (n = 9–13): hole-free, periodic, square-first, long-arc and A5-symmetric designs on 7 or 8
  letters. None beats a record, and the A5 design fails an exact merge test.
- **Group- and geometry-symmetric designs** (n = 9–12): PSL(2,7), M10, PΓL(2,8), AG(2,3), F42-point designs and
  inversive planes. All are ruled out by exact bounds, except PSL(2,9) (undecided) and one class with only search
  evidence.
- **New transports** (n = 9–12): lifting rows of any length, twisted lifts, double completion. A new hole-routed
  transport was built and verified, but no design using it wins.
- **Block redesign** (n = 11–13): no block cheaper than Djokovic's (7,2) and (8,3) blocks or Halfar's E block was
  found, several of these searches exact.
- **A mixed n = 12 base built as real words**: a price model predicted −1,319 letters, but the real words came out
  +3,199, which showed that the model's calibration was wrong.
- **Re-routing inside the newest record structure** (n = 11, 12): switch squares, ports and chains, closed exactly
  except for one chain region.
- **The record ideas at other n**: block transplants at n = 10, 11, 13 and 14 and hole re-imaging at n = 9–12 found
  no gain, and level-9 native holes are worth exactly 0 at n = 13 in their placement model.
- **Small n and kernel insertions** (n = 7–12): no 5,904-letter word for n = 7 in kernel models, and no word below
  the n = 8 record in any framework model tested.
- **Theory**: merge, port-loss, winding and parity laws, which closed many of the lines above; Fourier and Lovász-θ
  bounds; no new lower bound.
- **Geometric selections by a second team** (n = 8–12): ChatGPT agents tried selections from finite geometry (the
  Fano plane, PG(2,3), PG(1,8), PG(1,9), S6's outer automorphism). Their best checked word, for n = 10, was 11 letters
  longer than the record of the time.

## How this work was done

This work was done in conjunction with Claude. I directed the project: I set the goals and the research direction,
decided which ideas to pursue or drop, and submitted the words. The searches themselves were run by AI agents:
- **Claude, as Claude Code agents.** An orchestrating agent ran many specialised agents in parallel, each on one idea
  with its own lab notebook, a shared registry of every result, and separate *critic* agents that re-checked
  candidate words independently. They wrote most of the code in [`tools/`](tools) and [`methods/`](methods).
- **ChatGPT agents.** For the last three days, a separate team explored geometry-based selections (no record).

Several other researchers in the race also work with AI models; their Almanac notes and repositories credit
Claude, Codex and others.

## Verify the records

```sh
make -C tools                       # C++17; builds the checker and the Detour decoder
tools/verify_records.sh             # n ≤ 12: SHA-256 vs. the Almanac + every permutation present (a few minutes)
tools/verify_records.sh --all       # adds n = 13 (6.7 billion letters each) and the n = 14 hashes
```

The decoder was written from the Almanac's published [format description](https://superpermutations.com/format.txt),
and the checker marks each of the n! permutations in a bitset as it streams the word. Checking all 14! permutations
of an n = 14 word needs the multi-pass `tools/detourcheck` (macOS, 4.5 to 7 hours on a 16 GB laptop).

## Repository layout

```
records/             the 16 record words (Almanac Detour format) + records.csv (hashes, dates, records beaten)
methods/             one folder per record idea: an explanation and its key programs
tools/               checker, Detour decoder and encoders, multi-pass checkers
docs/background.md   the construction all of the words use, explained briefly
early/               the first programs (kernel-framework builder, independent checker)
```

The programs in `methods/` show how each record was made. Their inputs (other researchers' words, selections,
intermediate plans) are not included, so they do not run as is. The programs in `tools/` do run; see
[Verify the records](#verify-the-records).

## Credits

All of these words are built with Jay Pantone's 43/80 construction, and many start from record words by others:
Derek Mahoney, Jakub Halfar, William Echols, Stefan Djokovic, Karl Mielnicki and Jay Pantone. Each row of the table
names the word it starts from, and [`NOTICE`](NOTICE) lists the provenance in full. Jakub Halfar's published tools
were used for some of the polishing. The Almanac's data is published under CC BY 4.0.

## License

Code and text: MIT ([`LICENSE`](LICENSE)). No third-party code is included; [`NOTICE`](NOTICE) names the published
code of others that some programs in `methods/` import or follow. The record words are also on the Almanac under
CC BY 4.0.
