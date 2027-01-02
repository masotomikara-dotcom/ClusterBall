#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/ClusterBall"
BIN="$PWD/build/clusterball"
TMP_DIR="$(mktemp -d)"
LOG="$PWD/workload.log"
STATE_FILE="$TMP_DIR/state.bin"
START_PID=""
export CLUSTERBALL_STATE_FILE="$STATE_FILE"
cleanup() {
    if [[ -n "$START_PID" ]] && kill -0 "$START_PID" 2>/dev/null; then
        "$BIN" stop >>"$LOG" 2>&1 || true
        wait "$START_PID" 2>/dev/null || true
    fi
    rm -rf "$TMP_DIR"
}
trap cleanup EXIT INT TERM
if [[ ! -x "$BIN" ]]; then
    printf "no: executable not found: %s\n" "$BIN"
    exit 1
fi
: > "$LOG"
run() {
    printf '\n$ clusterball' >>"$LOG"
    printf ' %q' "$@" >>"$LOG"
    printf '\n' >>"$LOG"
    "$BIN" "$@" >>"$LOG" 2>&1
}
fail() {
    printf "no: %s\n" "$1" | tee -a "$LOG"
    tail -n 30 "$LOG"
    exit 1
}
# Stable isotope neutron numbers for Z = 1..26.
ISOTOPES=(
    "0 1"
    "1 2"
    "3 4"
    "5"
    "5 6"
    "6 7"
    "7 8"
    "8 9 10"
    "10"
    "10 11 12"
    "12"
    "12 13 14"
    "14"
    "14 15 16"
    "16"
    "16 17 18"
    "18 20"
    "18 20 22"
    "20 22"
    "20 22 23 24"
    "24"
    "26 27 28 29 30"
    "28"
    "26 28 29 30"
    "30"
    "28 30 31 32"
)
printf "Adding 500 atoms...\n"
for ((i = 0; i < 500; ++i)); do
    z=$((RANDOM % 26 + 1))
    read -r -a neutron_values <<< "${ISOTOPES[$((z - 1))]}"
    n=${neutron_values[$((RANDOM % ${#neutron_values[@]}))]}
    x=$((i % 10 * 4))
    y=$(((i / 10) % 10 * 4))
    pos_z=$((i / 100 * 4))
    run add "$z" "$n" "$x" "$y" "$pos_z" || fail "add failed at atom $((i + 1))"
done
run status || fail "status failed after adding"
run init --temperature 10 --seed 7 || fail "initialization failed"
printf "Starting simulation...\n"
"$BIN" start 0.001 >>"$LOG" 2>&1 &
START_PID=$!
running=0
for ((i = 0; i < 100; ++i)); do
    if grep -q "State: Running" "$LOG"; then
        running=1
        break
    fi
    if ! kill -0 "$START_PID" 2>/dev/null; then
        break
    fi
    sleep 0.1
done
(( running == 1 )) || fail "simulation did not start"
sleep 1
run pause || fail "pause request failed"
if ! wait "$START_PID"; then
    START_PID=""
    fail "simulation process failed after pause"
fi
START_PID=""
run status || fail "status after pause failed"
run remove --range 101:150 || fail "range removal failed"
run status || fail "status after removal failed"
printf "Restarting simulation...\n"
"$BIN" start 0.001 >>"$LOG" 2>&1 &
START_PID=$!
sleep 1
run stop || fail "stop request failed"
if ! wait "$START_PID"; then
    START_PID=""
    fail "simulation process failed after stop"
fi
START_PID=""
run status || fail "final status failed"
printf "ok: workload completed\n"
printf "Log: %s\n" "$LOG"