#!/usr/bin/env bash
set -euo pipefail
BIN="${1:-./build/clusterball}"
if [[ "$BIN" != /* ]]; then BIN="$PWD/$BIN"; fi
if [[ ! -x "$BIN" ]]; then
    printf "no executable: %s\n" "$BIN" >&2
    exit 1
fi
TMP_DIR="$(mktemp -d)"
STATE_FILE="$TMP_DIR/state.bin"
trap 'rm -rf "$TMP_DIR"' EXIT
run() {
    CLUSTERBALL_STATE_FILE="$STATE_FILE" "$BIN" "$@"
}
fail() {
    printf "no: %s\n" "$1" >&2
    exit 1
}
assert_atoms() {
    local expected="$1"
    local output
    output="$(run status)"
    if ! grep -Eq "^Atoms: ${expected} \|" <<< "$output"; then
        printf "%s\n" "$output" >&2
        fail "expected ${expected} atoms"
    fi
}
printf "Adding 40 atoms...\n"
for ((i = 0; i < 40; ++i)); do
    x=$((i % 5 * 4))
    y=$(((i / 5) % 4 * 4))
    z=$((i / 20 * 4))
    run add 1 0 "$x" "$y" "$z" >/dev/null
done
assert_atoms 40
printf "ok: added 40 atoms\n"
run remove 10 >/dev/null
assert_atoms 39
printf "ok: single atom removal\n"
run init --temperature 0 --seed 7 >"$TMP_DIR/init.log"
grep -q "Initialized at" "$TMP_DIR/init.log" || fail "initialization failed"
printf "ok: initialization\n"
run step 0.000001 10 >"$TMP_DIR/step.log"
grep -q "Advanced 10 steps" "$TMP_DIR/step.log" || fail "integration failed"
printf "ok: 10 integration steps\n"
run remove --range 5:15 >"$TMP_DIR/remove.log"
grep -q "Removed: 10 atoms | missing Ids: 1" "$TMP_DIR/remove.log" || fail "range removal result mismatch"
assert_atoms 29
printf "ok: range removal with one missing ID\n"
if run remove --range 13:3 >"$TMP_DIR/invalid.log" 2>&1; then
    fail "reversed range was accepted"
fi
grep -q "Invalid Id range" "$TMP_DIR/invalid.log" || fail "invalid range error missing"
if run remove 100 >"$TMP_DIR/missing.log" 2>&1; then
    fail "nonexistent atom ID was accepted"
fi
grep -q "No atoms found" "$TMP_DIR/missing.log" || fail "missing ID error absent"
assert_atoms 29
printf "ok: invalid input handling\n"
printf "ok: all CLI integration tests passed\n"