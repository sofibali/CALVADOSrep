#!/bin/bash
# Snapshot FL replicate DCD sizes every 30 min so a sustained rate can be
# computed later from any two rows. Append-only; one row per file per sample.
BASE=~/CALVADOS/examples/PARP14_MDP
OUT=$BASE/fl_throughput_samples.tsv
[ -f "$OUT" ] || echo -e "epoch\tset\trep\tbytes\tload1" > "$OUT"
while true; do
  T=$(date +%s)
  L=$(awk '{print $1}' /proc/loadavg)
  for s in fl_full_go fl_full_go_khr; do
    for d in "$BASE"/$s/seed-*_sample-*/; do
      f="$d/parp14_$s.dcd"
      [ -f "$f" ] && printf "%s\t%s\t%s\t%s\t%s\n" "$T" "$s" "$(basename $d)" "$(stat -c %s "$f")" "$L" >> "$OUT"
    done
  done
  sleep 1800
done
