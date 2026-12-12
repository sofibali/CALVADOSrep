#!/bin/bash
# Launch the HyRes PARP14 arms on castor once the CALVADOS campaign on pollux
# is finished.
#
# NOTE, because it changes whether this script is needed at all: the two
# campaigns do NOT contend. CALVADOS runs on pollux CPU, HyRes on castor GPUs.
# Waiting costs wall clock and buys nothing technical; it is here because it
# was asked for, and because it keeps one person's attention on one campaign
# at a time.
#
# Two guard rails, both from REBOOT_RESTART_PLAN.md 0.3 ("do not re-arm an
# auto-chaining watcher" -- the last one fired 40 replicates unattended):
#   * it launches exactly 10 runs (2 arms x 5 replicates) and then stops;
#   * it refuses to launch if fewer than MIN_GPUS GPUs are idle, rather than
#     piling onto someone else's work.
# The fold gate and every downstream analysis stay manual.
set -u
BASE=/home/sbali/CALVADOS/examples/PARP14_MDP
HY=$BASE/complex/hyres/runs
LOG=$BASE/complex/hyres/queue.log
CASTOR=castor.fraserlab.com
PY=/home/sbali/miniconda3/envs/hyres/bin/python
ARMS=(hy_fl_noweld hy_fl_weld)
REPS=5
MIN_GPUS=3
POLL=600          # 10 min; the campaign ETA is ~0.7 d, so this is not a busy loop
MAX_IDLE_PCT=25   # a GPU counts as free below this utilisation

say(){ echo "$(date -Is) $*" | tee -a "$LOG"; }

# --- 1. wait for CALVADOS ------------------------------------------------
# Resolve identity from /proc, never `pgrep -f <pattern>`: the pattern matches
# this script's own command line and the ssh that carries it.
calvados_running(){
  local n=0 p d
  for p in $(ls /proc | grep -E '^[0-9]+$'); do
    d=$(readlink "/proc/$p/cwd" 2>/dev/null) || continue
    case "$d" in
      # Match the EXECUTABLE, not the whole command line: three stale
      # `bash -c ... run.py ...` launch shells also live under $BASE, and a
      # substring test counts them forever, so the queue never fires.
      "$BASE"/*)
        read -r -d '' -a av < <(tr '\0' '\n' < "/proc/$p/cmdline"; printf '\0') || true
        case "${av[0]:-}" in
          */python|*/python3) [ "${av[1]:-}" = "run.py" ] && n=$((n+1)) ;;
        esac ;;
    esac
  done
  echo "$n"
}

say "queue armed; waiting for the CALVADOS campaign to finish"
while :; do
  n=$(calvados_running)
  [ "$n" -eq 0 ] && break
  say "  $n CALVADOS replicates still running; sleeping ${POLL}s"
  sleep "$POLL"
done
say "CALVADOS campaign is finished"

# --- 2. is castor free enough? ------------------------------------------
mapfile -t FREE < <(ssh -o ConnectTimeout=20 "$CASTOR" \
  "nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader,nounits" \
  | awk -F', ' -v m=$MAX_IDLE_PCT '$2 < m {print $1}')
say "idle GPUs on castor: ${FREE[*]:-none}"
if [ "${#FREE[@]}" -lt "$MIN_GPUS" ]; then
  say "fewer than $MIN_GPUS idle GPUs -- NOT launching. Re-run this script when castor frees up."
  exit 1
fi

# --- 3. launch, one arm at a time ---------------------------------------
for arm in "${ARMS[@]}"; do
  d=$HY/$arm
  for f in start.pdb parp14.psf restraints.txt run_matched.py _ff_body.py \
           top_hyres_GPU.inp param_hyres_GPU.inp; do
    [ -f "$d/$f" ] || { say "MISSING $d/$f -- run prepare_hyres_parp14.py first"; exit 1; }
  done
  say "launching $arm: $REPS replicates"
  cmds=""
  for r in $(seq 1 $REPS); do
    g=${FREE[$(( (r-1) % ${#FREE[@]} ))]}
    rd=$d/rep$r
    cmds+="mkdir -p '$rd'; cp '$d'/{start.pdb,parp14.psf,restraints.txt,run_matched.py,_ff_body.py,top_hyres_GPU.inp,param_hyres_GPU.inp} '$rd'/; "
    cmds+="( cd '$rd' && CUDA_VISIBLE_DEVICES=$g nohup $PY run_matched.py start.pdb parp14.psf restraints.txt 0 $((2000+r)) > run.log 2>&1 ) & "
  done
  ssh -o ConnectTimeout=20 "$CASTOR" "bash -lc \"$cmds wait\"" >> "$LOG" 2>&1
  say "$arm finished (all $REPS replicates)"
done

say "all arms done. NEXT, BY HAND:"
say "  python complex/hyres_fold_gate.py --run hy_fl_noweld --stride 40"
say "  python complex/hyres_weld_geometry.py   # arm A vs arm B, the measurement"
