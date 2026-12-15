# n = 14: a second layer of native holes

**Records:** [W-0278](https://superpermutations.com/w/W-0278) (93,903,254,384 letters, 56,161 below the previous
record), [W-0292](https://superpermutations.com/w/W-0292) (−11,461) and
[W-0300](https://superpermutations.com/w/W-0300) (−1,213).

Jay Pantone's *transport* lifts a selection one letter at a time, and each lift turns every short row into a
zero-length arc one level up. Stefan Djokovic's 8-letter base removes those arcs by replacing them with pairs of
*native holes*, each filled by a separately solved block. We showed that the same trick works again one level higher,
at 9 letters, where each native hole becomes a block of 9 × 10 × 11 = 990 loops at n = 14.

- **W-0278** adds 79 such level-9 units to the selection of Djokovic's W-0273.
- **W-0292** adds 17 more.
- **W-0300** re-wires 10 more units region by region with an exact CP-SAT model.

Each word has 94 billion letters. They were built on a 16 GB laptop by streaming the letters straight into the
Almanac's compressed Detour format ([`tools/detour_stream.cpp`](../../tools/detour_stream.cpp)), so no word was ever
stored. W-0292 and W-0300 were checked for all 14! permutations with
[`tools/detourcheck.cpp`](../../tools/detourcheck.cpp).

## How a word is made

1. **Choose the units.** A fast search over level-9 squares and flips on the recovered 12-letter selection proposes
   units. Each is priced from the exact cost, walks and closed trails of the changed selection.
2. **Fill the new holes.** Each new native fill gets an exact cover of its holes by "ring turns", with entry costs
   and a turn order, solved with CP-SAT.
3. **Re-wire regions** (W-0300 only): each region is re-solved exactly with CP-SAT and kept if it lowers the price.
4. **Assemble** the word from the record's segments and the new pieces.
5. **Spell and stream:** the closed trails are written out letter by letter and piped into the streaming encoder.

## Files

| File | What it does |
|---|---|
| [`sq12f.cpp`](sq12f.cpp) | Fast square and flip search for level-9 units on a 12-letter selection (step 1) |
| [`mod12.cpp`](mod12.cpp) | Exact walks and closed trails of the selection after a level-9 change is transported up to 12 letters (step 1) |
| [`fillcover14b.py`](fillcover14b.py) | Exact ring-turn cover of the holes of every native fill, with entry costs and a turn order (CP-SAT, step 2) |
| [`regfix.py`](regfix.py) | Exact CP-SAT re-wiring of one region at a time (step 3) |
| [`asm14.py`](asm14.py) | Global assembly of an n = 14 word for the new selection from the record's segments (step 4) |
| [`spell14b.cpp`](spell14b.cpp) | Spells the closed trails of a selection at n = 14 scale (hash-map window lookup, per-trail checkpoints) (step 5) |

The inputs (Djokovic's W-0273, the recovered selections, the solved fills) are not included, so these programs show
the method rather than run as is.
