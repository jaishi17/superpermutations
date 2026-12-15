#!/bin/bash
# n13.sh - run the n = 13 polish -> build -> verify -> deletable check -> file pipeline from the terminal (no agents).
#
#   ./n13.sh start [MAXROUNDS]   run everything in the background (survives closing the terminal / VS Code)
#   ./n13.sh status              best length so far, current stage, whether the job is running
#   ./n13.sh log                 follow the main log (Ctrl-C stops watching, not the job)
#   ./n13.sh stop                stop the background job (only this script's processes)
#   ./n13.sh run [MAXROUNDS]     the same as start, in the foreground
#   single stages: ./n13.sh polish [MAXROUNDS] | build | del | file
#
# Stages (all exact; nothing is ever submitted anywhere):
#   polish  rounds of ring13/src/recpipe4.sh from the best pieces file:  rldp (rowless cuts) -> split points ->
#           joint re-cut + move (relocut13t + relocut2) -> exact order (atspx) -> assemble13 (exact length).
#           A round that does not shorten the word is followed by one round with re-openings at every step weight
#           (MINW = 1); if that also gives nothing, polishing has converged.  Every round is ~15-30 min.
#   build   spell the best plan into a Detour file (no word file, ~0.5 GB) and check that every permutation occurs
#           (bin/spcheckp, 4 passes of 240 MB) and that the decoded word is the built one (sha256): ~40 min.
#   del     deletable-letter check (bin/detourcheck del, ~200 MB, ~25 min); a deletable letter would be a free
#           shortening (none so far).
#   file    copy the verified Detour file + a README to verified/ and add a line to registry/attempts.log.
# State, logs and the best files live in ring13/term13/.  Memory stays below ~1 GB; 1-2 CPU cores.
set -u
CA=research/record-search
PY=$CA/venv/bin/python
ST=$CA/ring13/term13
KEPT=$CA/ring13/work/A1k3.kept
REC=6747696300                     # W-0272, the n = 13 record when this was written
MAINLOG=$ST/main.log
mkdir -p $ST

say() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a $MAINLOG; }
exactlen() {   # exact length of a pieces file (assemble13), prints the length
  (cd $CA/build13 && $PY src/assemble13.py work/W0272.align ../reimage13/work/W0272b.segs $KEPT "$1" $ST/tmp_len.plan 2>/dev/null | tail -1) \
    | grep -o 'length [0-9]*' | awk '{print $2}'
}
others_running() { pgrep -fl 'recpipe[234]\.sh' | grep -v term13 || true; }   # polish pipelines not started by this script

init_best() {
  [ -s $ST/best.pcs ] && [ -s $ST/best.len ] && return 0
  say "choosing the starting pieces file (exact lengths):"
  local best="" bl=99999999999 f l
  for f in $CA/ring13/work/AP6_0.pcs $CA/ring13/work/AP6_f.pcs $CA/ring13/work/AP5t.pcs $CA/ring13/work/AP4_rc2.pcs; do
    [ -s "$f" ] || continue
    l=$(exactlen "$f"); [ -n "$l" ] || continue
    say "  $f: $l ($((l - REC)))"
    if [ "$l" -lt "$bl" ]; then bl=$l; best=$f; fi
  done
  [ -n "$best" ] || { say "ERROR: no starting pieces file found"; exit 1; }
  cp "$best" $ST/best.pcs; echo $bl > $ST/best.len
  (cd $CA/build13 && $PY src/assemble13.py work/W0272.align ../reimage13/work/W0272b.segs $KEPT $ST/best.pcs $ST/best.plan >/dev/null 2>&1)
  say "start: $best, length $bl ($((bl - REC)) vs the record)"
}

polish() {
  local MAXR=${1:-40} k zero=0 minw=2 L B
  init_best
  if [ -n "$(others_running)" ]; then
    say "another polish pipeline is running - wait for it or stop it first:"; others_running | tee -a $MAINLOG; exit 1
  fi
  k=$(ls $ST/R*.log 2>/dev/null | sed 's/.*\/R\([0-9]*\)\.log/\1/' | sort -n | tail -1); k=${k:-0}
  for ((r = 1; r <= MAXR; r++)); do
    k=$((k + 1)); B=$(cat $ST/best.len)
    echo polish > $ST/stage
    say "polish round $k (MINW $minw) from $B ($((B - REC)))"
    if ! bash $CA/ring13/src/recpipe4.sh A1 $ST/best.pcs $KEPT $ST/R$k 1 60 $minw > $ST/R$k.log 2>&1; then
      say "ERROR in round $k - see $ST/R$k.log"; tail -n 5 $ST/R$k.log | tee -a $MAINLOG; exit 1
    fi
    L=$(grep -A1 'ROUND 1 exact' $ST/R$k.log | grep -o 'length [0-9]*' | awk '{print $2}')
    [ -n "$L" ] || { say "ERROR: no exact length in round $k"; exit 1; }
    echo "$(date '+%F %T') round $k minw $minw length $L diff $((L - REC))" >> $ST/history.txt
    if [ "$L" -lt "$B" ]; then
      cp $ST/R${k}_f.pcs $ST/best.pcs; cp $ST/R${k}_f.plan $ST/best.plan; echo $L > $ST/best.len
      say "round $k: $L ($((L - REC))), gained $((B - L))"; zero=0; minw=2
    else
      say "round $k: $L, no gain"
      zero=$((zero + 1))
      if [ $minw -eq 2 ]; then minw=1; else rm -f $ST/R${k}_*; break; fi
    fi
    rm -f $ST/R${k}_*                                   # round files (the best ones were copied)
  done
  say "polish done: best $(cat $ST/best.len) ($(( $(cat $ST/best.len) - REC )))"
}

build() {
  init_best
  local L=$(cat $ST/best.len); local N=T13_$L
  echo build > $ST/stage
  if [ -s $CA/ring13/work/$N.verified ]; then say "build: $N already verified"; echo $N > $ST/built; return 0; fi
  say "build + verify $N (length $L): ~40 min"
  cp $ST/best.plan $CA/ring13/work/$N.plan
  bash $CA/ring13/src/buildverlow.sh $N 13 4 > $ST/build_$N.log 2>&1
  if grep -q 'DECODE MATCH' $ST/build_$N.log && grep -q '^VALID' $ST/build_$N.log; then
    grep -o '"length":[0-9]*' $CA/ring13/work/$N.spcheckp.json | head -1 > $CA/ring13/work/$N.verified
    say "build: $N VALID and DECODE MATCH ($CA/ring13/work/$N.detour.xz)"; echo $N > $ST/built
  else
    say "build: $N FAILED - see $ST/build_$N.log"; tail -n 8 $ST/build_$N.log | tee -a $MAINLOG; exit 1
  fi
}

del() {
  local N=$(cat $ST/built 2>/dev/null); [ -n "$N" ] || { say "del: nothing built yet (run ./n13.sh build)"; exit 1; }
  echo del > $ST/stage
  say "deletable-letter check of $N: ~25 min"
  $CA/bin/detourcheck del 13 $CA/ring13/work/$N.detour.xz 13 2 $CA/ring13/work/$N.delpos > $ST/del_$N.log 2>&1
  local D=$(grep -o '"deletable":[0-9]*' $ST/del_$N.log | cut -d: -f2)
  if [ -z "$D" ]; then say "del: check failed - see $ST/del_$N.log"; exit 1; fi
  echo $D > $CA/ring13/work/$N.deletable
  if [ "$D" -gt 0 ]; then say "del: $D DELETABLE LETTERS in $N (positions in $CA/ring13/work/$N.delpos) - a shorter word exists!"
  else say "del: no deletable letters in $N"; fi
}

file() {
  local N=$(cat $ST/built 2>/dev/null); [ -n "$N" ] || { say "file: nothing built yet"; exit 1; }
  echo file > $ST/stage
  local L=${N#T13_}; local OUT=$CA/verified/n13-$L-ring13_term
  if [ -s $OUT.detour.xz ]; then say "file: $OUT.detour.xz already exists"; return 0; fi
  cp $CA/ring13/work/$N.detour.xz $OUT.detour.xz
  local SHA=$(grep -o '"sha256":"[0-9a-f]*"' $CA/ring13/work/$N.spcheckp.json | head -1 | cut -d'"' -f4)
  {
    echo "n = 13 superpermutation, length $L  (record at build time: W-0272 = $REC; difference $((L - REC)))"
    echo "File: $(basename $OUT.detour.xz)  (Detour token stream, build13/src/detour_stream; xz)"
    echo "NOT SUBMITTED. Submission to the Almanac only with the user's explicit go-ahead."
    echo
    echo "Verification (streaming, no word file): bin/spcheckp check 13, K 13, P 4:"
    sed 's/^/  /' $CA/ring13/work/$N.spcheckp.json
    echo "  build: $(grep -o 'length [0-9]* sha256 [0-9a-f]*' $CA/ring13/work/$N.build.log | head -1)"
    echo "  decoded sha256 $SHA -> DECODE MATCH"
    echo "  deletable letters (bin/detourcheck del): $(cat $CA/ring13/work/$N.deletable 2>/dev/null || echo 'not checked')"
    echo
    echo "Construction: selection A1 (979 Halfar hubs, ring13), pieces $ST/best.pcs, plan ring13/work/$N.plan;"
    echo "polished by n13.sh (ring13/src/recpipe4.sh rounds: rldp rowless cuts, split points, joint re-cut + move of"
    echo "rowless pieces and whole trails (build13/src/relocut13t + ring13/atsp/relocut2.py), exact order"
    echo "(ring13/atsp/atspx.py), exact length by build13/src/assemble13.py).  History: $ST/history.txt"
  } > $OUT.README.txt
  echo "$(date '+%Y-%m-%d %H:%M') | n13.sh | 13 | VERIFIED n=13 word $L ($((L - REC)) vs W-0272), spcheckp valid + decode match, deletable $(cat $CA/ring13/work/$N.deletable 2>/dev/null || echo '?'); verified/$(basename $OUT).detour.xz; NOT submitted" >> $CA/registry/attempts.log
  say "file: $OUT.detour.xz + README written; registry line added (NOT submitted)"
}

runall() {
  say "=== n13.sh run (pid $$) ==="
  polish "${1:-40}" && build && del && file
  echo done > $ST/stage
  say "=== all done: best verified $(cat $ST/built 2>/dev/null) ==="
}

status() {
  local L=$(cat $ST/best.len 2>/dev/null)
  echo "best exact length: ${L:-none}${L:+ ($((L - REC)) vs the record $REC)}"
  echo "stage: $(cat $ST/stage 2>/dev/null || echo 'not started')"
  local P=$(cat $ST/pid 2>/dev/null)
  if [ -n "$P" ] && kill -0 $P 2>/dev/null; then echo "background job: RUNNING (pid $P)"; else echo "background job: not running"; fi
  [ -s $ST/built ] && echo "last verified build: $(cat $ST/built)"
  [ -s $ST/history.txt ] && { echo "last rounds:"; tail -n 5 $ST/history.txt | sed 's/^/  /'; }
  [ -s $MAINLOG ] && { echo "log (last 5 lines):"; tail -n 5 $MAINLOG | sed 's/^/  /'; }
  local O=$(others_running); [ -n "$O" ] && { echo "other polish pipelines running:"; echo "$O" | sed 's/^/  /'; }
  return 0
}

case "${1:-help}" in
  start)
    P=$(cat $ST/pid 2>/dev/null)
    if [ -n "$P" ] && kill -0 $P 2>/dev/null; then echo "already running (pid $P); ./n13.sh status"; exit 1; fi
    if [ -n "$(others_running)" ]; then echo "another polish pipeline is running:"; others_running; exit 1; fi
    P=$($PY $CA/bin/detach.py $ST/job.out /bin/bash $CA/n13.sh run ${2:-40})
    echo $P > $ST/pid
    echo "started in the background (pid $P).  Watch: ./n13.sh status   or   ./n13.sh log" ;;
  run)    runall "${2:-40}" ;;
  polish) polish "${2:-40}" ;;
  build)  build ;;
  del)    del ;;
  file)   file ;;
  status) status ;;
  log)    touch $MAINLOG; tail -n 20 -f $MAINLOG ;;
  stop)
    P=$(cat $ST/pid 2>/dev/null)
    if [ -n "$P" ] && kill -0 $P 2>/dev/null; then kill -TERM -- -$P 2>/dev/null || kill -TERM $P; echo "stopped (process group $P)"; echo stopped > $ST/stage
    else echo "no background job running"; fi ;;
  *) sed -n 2,9p $0 ;;
esac
