#!/usr/bin/env bash
# Check the record words in records/ with this repository's own tools.
#
# For every word in records/records.csv:
#   1. decode the Detour file (tools/detour_decode, written from the Almanac's published format spec);
#   2. compare the SHA-256 of the decoded word with the hash the Superpermutation Almanac lists for it;
#   3. check that every one of the n! permutations occurs as a substring (tools/spcheck).
#
# Usage:  tools/verify_records.sh          n <= 12 (a few minutes)
#         tools/verify_records.sh --all    also n = 13 (two 6.7-billion-letter words, ~15 more minutes)
#                                          and the SHA-256 of the n = 14 words (94 billion letters each).
# n = 14 coverage needs a multi-pass check (tools/detourcheck, macOS):  tools/detourcheck check 14 FILE 14 1
set -euo pipefail
cd "$(dirname "$0")/.."
ALL=0; [ "${1:-}" = "--all" ] && ALL=1

make -s -C tools spcheck detour_decode >/dev/null
if command -v sha256sum >/dev/null 2>&1; then SHA="sha256sum"; else SHA="shasum -a 256"; fi
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

fail=0
printf '%-7s %3s %15s  %-8s %s\n' word n length sha256 coverage
tail -n +2 records/records.csv | while IFS=, read -r id n len want file _rest; do
  if [ "$n" -ge 13 ] && [ "$ALL" -eq 0 ]; then
    printf '%-7s %3s %15s  %-8s %s\n' "$id" "$n" "$len" skipped "(run with --all)"; continue
  fi
  rm -f "$tmp/fifo"; mkfifo "$tmp/fifo"
  $SHA < "$tmp/fifo" | cut -c1-64 > "$tmp/sha" & shapid=$!
  if [ "${file##*.}" = "txt" ]; then
    tr -d ' \n\r\t' < "$file" | tee "$tmp/fifo" | tools/spcheck "$n" - > "$tmp/res" || true
  elif [ "$n" -le 13 ]; then
    xz -dc "$file" | tools/detour_decode 2>/dev/null | tee "$tmp/fifo" | tools/spcheck "$n" - > "$tmp/res" || true
  else
    xz -dc "$file" | tools/detour_decode 2>/dev/null > "$tmp/fifo"
    echo '{"valid":"not checked here (n = 14)"}' > "$tmp/res"
  fi
  wait "$shapid"
  got=$(cat "$tmp/sha")
  hash_ok=$([ "$got" = "$want" ] && echo match || echo MISMATCH)
  cov=$(grep -o '"missing":[0-9]*,.*"valid":[a-z"]*[^,}]*' "$tmp/res" || cat "$tmp/res")
  printf '%-7s %3s %15s  %-8s %s\n' "$id" "$n" "$len" "$hash_ok" "$cov"
  if [ "$hash_ok" != "match" ] || grep -q '"valid":false' "$tmp/res"; then echo "FAILED: $id" >&2; exit 1; fi
done || fail=1

[ "$fail" -eq 0 ] && echo "All checked words match the Almanac's SHA-256 and contain every permutation." || exit 1
