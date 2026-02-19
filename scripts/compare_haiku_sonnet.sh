#!/bin/bash
# Compare Haiku (pass1) vs Sonnet (pass2) spec counts from log files
# Outputs output/haiku_sonnet_comparison.csv

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"
LOG_DIR="$REPO_ROOT/output/spec_count_logs"
OUT_CSV="$REPO_ROOT/output/haiku_sonnet_comparison.csv"

# Integer parser: strict match, then fallback to last int on last non-empty line
parse_int() {
    local LOG="$1"
    local N
    N=$(tr -d '\r' < "$LOG" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -xE '[0-9]+' | tail -1)
    if [[ -z "$N" ]]; then
        N=$(tr -d '\r' < "$LOG" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -v '^$' | tail -1 | grep -oE '[0-9]+' | tail -1)
    fi
    echo "$N"
}

echo "paper,model,prompt_id,run_number,haiku_count,sonnet_count,agree" > "$OUT_CSV"

COUNT=0
DISAGREE=0

for PASS2_LOG in "$LOG_DIR"/*_pass2.log; do
    [[ ! -f "$PASS2_LOG" ]] && continue

    BASENAME=$(basename "$PASS2_LOG")
    # Pass1 log: same name without _pass2
    PASS1_LOG="$LOG_DIR/${BASENAME/_pass2.log/.log}"

    if [[ ! -f "$PASS1_LOG" ]]; then
        echo "WARNING: No pass1 log for $BASENAME" >&2
        continue
    fi

    # Parse metadata from filename: {PAPER}_{MODEL}_{PROMPT_ID}_run{N}_pass2.log
    # MODEL is "claude" or "codex", so split on that
    NOEXT="${BASENAME%_pass2.log}"
    RUN_NUMBER="${NOEXT##*_run}"
    REST="${NOEXT%_run*}"

    if [[ "$REST" == *_claude_* ]]; then
        MODEL="claude"
        PAPER="${REST%%_claude_*}"
        PROMPT_ID="${REST#*_claude_}"
    elif [[ "$REST" == *_codex_* ]]; then
        MODEL="codex"
        PAPER="${REST%%_codex_*}"
        PROMPT_ID="${REST#*_codex_}"
    else
        echo "WARNING: Cannot parse model from $BASENAME" >&2
        continue
    fi

    HAIKU_N=$(parse_int "$PASS1_LOG")
    SONNET_N=$(parse_int "$PASS2_LOG")

    [[ -z "$HAIKU_N" ]] && HAIKU_N="NA"
    [[ -z "$SONNET_N" ]] && SONNET_N="NA"

    if [[ "$HAIKU_N" == "$SONNET_N" ]]; then
        AGREE="yes"
    else
        AGREE="no"
        DISAGREE=$((DISAGREE + 1))
    fi

    echo "${PAPER},${MODEL},${PROMPT_ID},${RUN_NUMBER},${HAIKU_N},${SONNET_N},${AGREE}" >> "$OUT_CSV"
    COUNT=$((COUNT + 1))
done

echo "Wrote $COUNT rows to output/haiku_sonnet_comparison.csv"
echo "Disagreements: $DISAGREE / $COUNT"
