# Record words

Each word in this folder was the shortest known superpermutation for its n on the
[Superpermutation Almanac](https://superpermutations.com) when it was submitted. The Almanac checks every word it
accepts. Files are named by Almanac number; [`records.csv`](records.csv) has the full data (SHA-256 of each word,
the record it beat, when it was superseded). The `.detour` files are xz-compressed token streams in the Almanac's
[Detour format](https://superpermutations.com/format.txt): `xz -dc W-0300.detour | ../tools/detour_decode > word.txt`.

| Submitted (UTC) | n | Word | Length | Record it beat | Letters saved |
|---|---:|---|---:|---|---:|
| 2026-11-27 00:46 | 9 | [W-0205](https://superpermutations.com/w/W-0205) | 408,699 | [W-0202](https://superpermutations.com/w/W-0202), Jay Pantone | 3 |
| 2026-11-29 02:55 | 12 | [W-0235](https://superpermutations.com/w/W-0235) | 522,735,996 | [W-0234](https://superpermutations.com/w/W-0234), Derek Mahoney | 6 |
| 2026-11-29 14:26 | 12 | [W-0240](https://superpermutations.com/w/W-0240) | 522,735,987 | [W-0236](https://superpermutations.com/w/W-0236), Derek Mahoney | 2 |
| 2026-11-29 14:42 | 12 | [W-0241](https://superpermutations.com/w/W-0241) | 522,735,985 | W-0240 (this project) | 2 |
| 2026-11-29 15:14 | 12 | [W-0242](https://superpermutations.com/w/W-0242) | 522,735,984 | W-0241 (this project) | 1 |
| 2026-11-29 22:06 | 12 | [W-0244](https://superpermutations.com/w/W-0244) | 522,735,967 | W-0242 (this project) | 17 |
| 2026-11-30 01:19 | 12 | [W-0249](https://superpermutations.com/w/W-0249) | 522,735,937 | [W-0246](https://superpermutations.com/w/W-0246), Jakub Halfar | 3 |
| 2026-11-30 14:25 | 12 | [W-0257](https://superpermutations.com/w/W-0257) | 522,735,905 | [W-0253](https://superpermutations.com/w/W-0253), Jakub Halfar | 1 |
| 2026-11-30 20:25 | 12 | [W-0261](https://superpermutations.com/w/W-0261) | 522,735,898 | [W-0260](https://superpermutations.com/w/W-0260), Jakub Halfar | 1 |
| 2026-12-05 01:07 | 13 | [W-0275](https://superpermutations.com/w/W-0275) | 6,747,691,154 | [W-0272](https://superpermutations.com/w/W-0272), William Echols | **5,146** |
| 2026-12-05 14:17 | 14 | [W-0278](https://superpermutations.com/w/W-0278) | 93,903,254,384 | [W-0273](https://superpermutations.com/w/W-0273), Stefan Djokovic | **56,161** |
| 2026-12-09 14:56 | 14 | [W-0292](https://superpermutations.com/w/W-0292) | 93,903,242,083 | [W-0291](https://superpermutations.com/w/W-0291), Jakub Halfar | **11,461** |
| 2026-12-10 23:10 | 14 | [W-0300](https://superpermutations.com/w/W-0300) | 93,903,240,112 | [W-0299](https://superpermutations.com/w/W-0299), Karl Mielnicki | 1,213 |
| 2026-12-10 23:12 | 12 | [W-0301](https://superpermutations.com/w/W-0301) | 522,735,836 | [W-0289](https://superpermutations.com/w/W-0289), Jakub Halfar | 1 |
| 2026-12-11 17:01 | 13 | [W-0305](https://superpermutations.com/w/W-0305) | 6,747,689,925 | [W-0298](https://superpermutations.com/w/W-0298), Karl Mielnicki | 84 |
| 2026-12-12 15:00 | 11 | [W-0348](https://superpermutations.com/w/W-0348) | 43,930,301 | [W-0342](https://superpermutations.com/w/W-0342), Jay Pantone | 2 |

The longest-standing were W-0275 (the n = 13 record for 4 days 8 hours) and W-0278 (the n = 14 record for 3 days
19 hours). The others were superseded within a day, often by researchers who started from them (see below). None
is a record today: the current records are on the [Almanac's front page](https://superpermutations.com).

## How each word was made

All of the words use Jay Pantone's construction ([background](../docs/background.md)). Each idea has its own folder
with an explanation and its key programs:
[n = 14 native holes](../methods/n14-native-holes),
[n = 13 re-imaged blocks](../methods/n13-reimaged-blocks),
[exact re-cuts](../methods/exact-recuts) (n = 11, 12 and 13),
[n = 12 block transports](../methods/n12-block-transports) and
[the n = 9 walk shortcut](../methods/n09-walk-shortcut).

## Later records that build on these words

These 22 later records by five other researchers name one of the words above in their Almanac notes, as their
starting point, an ancestor or the source of an idea. Each was itself a record when submitted.

| Later record(s) | n | Researcher | From its Almanac note |
|---|---:|---|---|
| [W-0206](https://superpermutations.com/w/W-0206) | 9 | Stefan Djokovic | built by analysing W-0205 and transferring its layout |
| [W-0236](https://superpermutations.com/w/W-0236) | 12 | Derek Mahoney | starts from W-0235 |
| [W-0246](https://superpermutations.com/w/W-0246) | 12 | Jakub Halfar | started from W-0242 |
| [W-0252](https://superpermutations.com/w/W-0252) | 12 | Derek Mahoney | starts from W-0249 |
| [W-0253](https://superpermutations.com/w/W-0253) | 12 | Jakub Halfar | started from W-0249 |
| [W-0259](https://superpermutations.com/w/W-0259), [W-0260](https://superpermutations.com/w/W-0260), [W-0263](https://superpermutations.com/w/W-0263), [W-0266](https://superpermutations.com/w/W-0266), [W-0289](https://superpermutations.com/w/W-0289) | 12 | Jakub Halfar | a line of searches that builds on W-0257 |
| [W-0290](https://superpermutations.com/w/W-0290) | 13 | Jakub Halfar | started from W-0275 |
| [W-0291](https://superpermutations.com/w/W-0291) | 14 | Jakub Halfar | started from W-0278 |
| [W-0293](https://superpermutations.com/w/W-0293) to [W-0297](https://superpermutations.com/w/W-0297) (5 words) | 14 | Karl Mielnicki | start from or descend from W-0292 |
| [W-0302](https://superpermutations.com/w/W-0302), [W-0303](https://superpermutations.com/w/W-0303) | 14 | Karl Mielnicki | start from W-0300 |
| [W-0310](https://superpermutations.com/w/W-0310) | 14 | Jay Pantone | recovers fillings from W-0303, which descends from W-0300 |
| [W-0350](https://superpermutations.com/w/W-0350), [W-0351](https://superpermutations.com/w/W-0351) | 11 | Jay Pantone | adopt W-0348's openings at both eight- and nine-letter overlaps |

## Checks

- **The Almanac** checks every submitted word (decoding, length, every permutation present) before listing it.
- **Here**, `../tools/verify_records.sh` decodes each file and compares its SHA-256 with the Almanac's. For n ≤ 13
  it also checks every permutation with this project's own checker. On 2026-12-14 all 11 words with n ≤ 12 passed
  both checks.
- **n = 14:** W-0292 and W-0300 passed a full 14-pass check of all 14! permutations with `tools/detourcheck` before
  submission. For W-0278 only part of that check was run here before submission; the Almanac checked it in full.
