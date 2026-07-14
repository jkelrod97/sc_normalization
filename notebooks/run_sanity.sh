#!/usr/bin/env bash
#
# run_sanity.sh — run Sanity over a set of downsampled count matrices.
#
# Handoff with your R pipeline:
#   1. In R, keep the "Save counts as txt" block so one <prop>.txt count
#      file per proportion lands in $SANITY_DIR.
#   2. Run this script (inside tmux — see notes at the bottom).
#   3. Back in R, keep the "Read in Sanity output" block to load results.
#
# Portable to bash 3.2 (default /bin/bash on macOS) and to Linux.

set -uo pipefail

# ------------------------- Config: edit these --------------------------
SANITY_BIN="/Users/juliaelrod/Sanity/bin/Sanity_macOS"   
PROJECT_PATH="/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"         
N_THREADS=4                        # threads per Sanity run   (-n)
EXTENDED=1                         # 1 = extended output (delta, mu, ...)  (-e)
N_PARALLEL=1                       # how many Sanity runs to launch at once
# -----------------------------------------------------------------------

SANITY_DIR="${PROJECT_PATH}/data/jSSc_515/sanity"
OUT_DIR="${SANITY_DIR}/output"
LOG_DIR="${SANITY_DIR}/logs"

# --- sanity checks (pun intended) ---
if [ "$PROJECT_PATH" = "__SET_ME__" ]; then
  echo "ERROR: set PROJECT_PATH at the top of the script." >&2; exit 1
fi
if [ ! -x "$SANITY_BIN" ]; then
  echo "ERROR: Sanity binary missing or not executable: $SANITY_BIN" >&2; exit 1
fi
if [ ! -d "$SANITY_DIR" ]; then
  echo "ERROR: input dir not found: $SANITY_DIR" >&2; exit 1
fi

mkdir -p "$OUT_DIR" "$LOG_DIR"
FAIL_DIR="$(mktemp -d)"

run_one() {
  f="$1"
  prop="$(basename "$f" .txt)"
  dest="${OUT_DIR}/${prop}"
  mkdir -p "$dest"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] START  prop=${prop}"
  if "$SANITY_BIN" -f "$f" -d "$dest" -n "$N_THREADS" -e "$EXTENDED" \
        > "${LOG_DIR}/${prop}.log" 2>&1; then
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] DONE   prop=${prop}"
  else
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] FAILED prop=${prop}  (see ${LOG_DIR}/${prop}.log)" >&2
    : > "${FAIL_DIR}/${prop}"
  fi
}

# Auto-discover the count files R wrote (one per proportion).
# To restrict to specific proportions instead, replace the loop target with e.g.:
#   for prop in 0.1 0.25 0.5 0.75 1; do f="${SANITY_DIR}/${prop}.txt"; ...
count=0
for f in "$SANITY_DIR"/*.txt; do
  [ -e "$f" ] || { echo "No .txt count files in $SANITY_DIR" >&2; exit 1; }
  run_one "$f" &
  count=$((count + 1))
  # Launch N_PARALLEL at a time, then wait for the batch to finish.
  if [ $((count % N_PARALLEL)) -eq 0 ]; then
    wait
  fi
done
wait

n_fail=$(find "$FAIL_DIR" -type f | wc -l | tr -d ' ')
rmdir "$FAIL_DIR" 2>/dev/null || rm -rf "$FAIL_DIR"

echo "-----------------------------------------------------------"
echo "Finished ${count} run(s); ${n_fail} failed."
echo "Output: ${OUT_DIR}"
echo "Logs:   ${LOG_DIR}"
[ "$n_fail" -eq 0 ]   # non-zero exit if anything failed
