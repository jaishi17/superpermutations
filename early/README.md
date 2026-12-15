# Early experiments (24–26 November 2026)

The project's first programs, written before the record attempts began.

- [`sp.c`](sp.c): builds superpermutations of length n! + (n−1)! + (n−2)! + (n−3)! + n − 4 in the kernel framework
  of Williams, Egan and Houston. It grows and repairs a set of 2-cycles that meets the kernel like a spanning
  hypertree (`sp search`), then compiles that certificate into a word (`sp build`).
  [`cert6.txt`](cert6.txt) and [`word6.txt`](word6.txt) are its certificate and word for n = 6: 872 letters, the
  minimum for n = 6.
- [`verify.c`](verify.c): an independent superpermutation checker. It checks that every one of the n! permutations
  occurs as a substring.

The record attempts that followed use Pantone's 43/80 construction instead ([background](../docs/background.md)).
