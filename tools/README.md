# Tools

Command-line tools written for this project to check superpermutations and read and write the Superpermutation
Almanac's [Detour format](https://superpermutations.com/format.txt). They are independent of the Almanac's own
encoder and of other researchers' tools: the Detour reader and writer were written from the published format
description, and the encoder reproduced the Almanac's own token streams byte for byte on every record word it was
compared with (W-0062, W-0082, W-0183, W-0289).

```sh
make                                   # builds everything this system supports (C++17)
./verify_records.sh                    # checks the record words in ../records (see below)
```

| Tool | What it does |
|---|---|
| `spcheck N [FILE\|-]` | Streaming checker: reads a word and reports its length and how many of the n! permutations occur (one bit per permutation, so n = 13 needs 0.8 GB). Exit code 0 if and only if every permutation occurs. |
| `detour_decode` | Decodes a Detour token stream: `xz -dc W.detour \| detour_decode > word.txt`. Prints the length and the SHA-256 stored in the file's trailer. |
| `detour_encode N` | Canonical Detour encoder: `detour_encode N < word.txt \| xz --format=xz --lzma2=preset=9e,lc=0,lp=0,pb=0 > W.detour`. |
| `detour_stream N` | The same encoder with the same output, streaming: it keeps a 4 MB ring of letters instead of the whole word, so a program can write an n = 13 or n = 14 word straight into a Detour file without the word ever being stored. |
| `detourstat N FILE` | Step statistics of a Detour file without decoding any letters. |
| `delstream N "CMD"` | Finds letters that can be deleted without losing a permutation, reading the word from a command twice (no word file). |
| `spcheckp check N "CMD" K P` | Low-memory multi-pass checker: splits the permutations into K classes and checks P per pass (macOS). |
| `detourcheck check N FILE K P` | The same, read straight from a Detour file; also checks the decoded word against the trailer's SHA-256. Used for the full check of W-0292 and W-0300 (14 passes over 94 billion letters, 4.5 to 7 hours on a laptop; macOS). |

## `verify_records.sh`

For every word in [`../records/records.csv`](../records/records.csv) it decodes the file, compares the SHA-256 of the
word with the hash the Almanac lists for it, and checks that every permutation occurs.

- Default: n = 9, 11 and 12 (11 words, a few minutes).
- `--all`: also the two n = 13 words (6.7 billion letters each) and the SHA-256 of the three n = 14 words.

The n = 14 coverage check needs `detourcheck` (macOS): `./detourcheck check 14 ../records/n14/W-0300.detour 14 1`.
