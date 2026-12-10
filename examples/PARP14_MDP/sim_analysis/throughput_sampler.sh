#!/bin/bash
# Snapshot every LIVE replicate's DCD size every 30 min so a sustained rate can
# be computed later from any two rows. Append-only. Supersedes the FL-only
# sampler: a set is discovered from the running run.py processes, so newly
# launched tiers are picked up without editing this file.
BASE=/home/sbali/CALVADOS/examples/PARP14_MDP
OUT=$BASE/throughput_samples.tsv
[ -f "$OUT" ] || printf "epoch\tset\trep\tbytes\tload1\n" > "$OUT"
while true; do
  NOW=$(date +%s)
  LOAD=$(awk '{print $1}' /proc/loadavg)
  for pid in $(pgrep -u sbali -f "[r]un\.py"); do
    d=$(readlink /proc/$pid/cwd 2>/dev/null) || continue
    [ -d "$d" ] || continue
    rep=$(basename "$d"); set=$(basename "$(dirname "$d")")
    [ "$set" = "PARP14_MDP" ] && continue
    f=$(ls "$d"/*.dcd 2>/dev/null | grep -v backup | head -1)
    [ -n "$f" ] || continue
    printf "%s\t%s\t%s\t%s\t%s\n" "$NOW" "$set" "$rep" "$(stat -c %s "$f")" "$LOAD" >> "$OUT"
  done
  sleep 1800
done
