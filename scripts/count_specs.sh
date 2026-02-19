#!/bin/bash

# Specification Counter — Uses Claude to count specifications in every R script
#
# Usage: bash scripts/count_specs.sh [OPTIONS]
#
# Options:
#   --paper PAPER        Only process one paper (e.g., kam_palmer_2008)
#   --model MODEL        Only process one model (claude/codex)
#   --skip-pass1         Skip to pass 2 only (verification)
#   --skip-pass2         First pass only (skip verification)
#   --dry-run            Preview without calling claude
#   --sleep SECONDS      Delay between calls (default: 1)
#   -h, --help           Show usage

set -e

# Defaults
PAPER_FILTER=""
MODEL_FILTER=""
SKIP_PASS1=false
SKIP_PASS2=false
DRY_RUN=false
SLEEP_SECS=1

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --paper) PAPER_FILTER="$2"; shift 2 ;;
        --model) MODEL_FILTER="$2"; shift 2 ;;
        --skip-pass1) SKIP_PASS1=true; shift ;;
        --skip-pass2) SKIP_PASS2=true; shift ;;
        --dry-run) DRY_RUN=true; shift ;;
        --sleep) SLEEP_SECS="$2"; shift 2 ;;
        -h|--help)
            echo "Usage: bash scripts/count_specs.sh [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --paper PAPER        Only process one paper (e.g., kam_palmer_2008)"
            echo "  --model MODEL        Only process one model (claude/codex)"
            echo "  --skip-pass1         Skip to pass 2 only (verification)"
            echo "  --skip-pass2         First pass only (skip verification)"
            echo "  --dry-run            Preview without calling claude"
            echo "  --sleep SECONDS      Delay between calls (default: 1)"
            exit 0
            ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

# Resolve paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"

# Ensure claude CLI is on PATH
export PATH="$HOME/.local/bin:$PATH"

CSV_FILE="$REPO_ROOT/output/spec_counts.csv"
LOG_DIR="$REPO_ROOT/output/spec_count_logs"
ERROR_LOG="$REPO_ROOT/output/spec_counts_errors.log"

mkdir -p "$LOG_DIR"
mkdir -p "$(dirname "$CSV_FILE")"

# Initialize CSV header if needed
if [[ ! -f "$CSV_FILE" ]] || ! head -1 "$CSV_FILE" | grep -q "^paper,"; then
    echo "paper,model,prompt_id,run_number,goal,nudge,n_specs,verified_by" > "$CSV_FILE"
fi

# ============================================================
# Helper: build the Claude prompt as a string
# ============================================================
build_prompt_str() {
    local R_SCRIPT_PATH="$1"
    cat << PROMPT_EOF
Read the R script at: $R_SCRIPT_PATH

Count the number of distinct statistical specifications in it.

A "specification" = one complete estimation pipeline that ultimately produces a single reported treatment effect or point estimate. The unit of counting is the final estimate, not the intermediate modeling steps that feed into it.

WHAT COUNTS AS ONE SPECIFICATION:
- A single model-fitting call that directly produces a reported estimate: lm(), lm_robust(), feols(), plm(), rdrobust(), ivreg(), iv_robust(), etc. — each call = 1 spec.
- A multi-step estimation pipeline that combines component models into one final estimate counts as 1 spec total. Examples:
  * PSM: matchit() + lm() on matched data = 1 spec (the propensity model is a means to the matched estimate)
  * IPW: glm() for propensity scores + weighted lm() = 1 spec
  * AIPW / doubly robust: propensity model + outcome model + combining step = 1 spec
  * Any pipeline where intermediate models (propensity scores, outcome predictions, nuisance parameters) are not themselves reported as results but feed into one final treatment effect = 1 spec
- rdrobust() = 1 spec per call (even though it reports conventional + robust estimates)
- Helper functions that wrap a complete analysis pipeline (e.g., run_rd, run_psm, run_ols): count each CALL to the helper at the top level, not the function definition body

LOOP HANDLING:
- If a model-fitting call is inside a for-loop, count = iterations x calls per iteration
- Nested loops: multiply iteration counts
- EXCEPTION: Bootstrap/permutation loops (resampling the same model many times for inference) = 1 spec, not N specs. Look for signs like sample(), replicate(), or variable names containing "boot", "perm", or "resample".
- Specification-search loops (trying different bandwidths, covariates, subsets, time windows) = N specs (one per iteration)

DO NOT COUNT as separate specifications:
- summary(), coeftest(), confint() — these display or extract results from an already-fitted model
- Component/nuisance models whose only purpose is to feed into a final estimator (see pipeline rule above)
- Diagnostic or balance tests (e.g., McCrary density test, balance checks)
- Data manipulation, cleaning, or reshaping steps
- Plotting or visualization code
- Writing results to CSV or other output files
- Loading libraries

THINK STEP BY STEP, then on the VERY LAST LINE of your response write EXACTLY one integer — the total number of specifications. Nothing else on that last line.
PROMPT_EOF
}

# ============================================================
# Find all R scripts
# ============================================================
echo "Finding R scripts..."

FIND_PATH="$REPO_ROOT/papers"
if [[ -n "$PAPER_FILTER" ]]; then
    FIND_PATH="$REPO_ROOT/papers/$PAPER_FILTER"
    if [[ ! -d "$FIND_PATH" ]]; then
        echo "Error: Paper not found: $FIND_PATH"
        exit 1
    fi
fi

R_SCRIPTS=()
while IFS= read -r -d '' f; do
    # Filter by model if specified
    REL="${f#$REPO_ROOT/}"
    # Path: papers/PAPER/runs/MODEL/PROMPT_ID/run_N/file.R
    IFS='/' read -ra PARTS <<< "$REL"
    M="${PARTS[3]}"
    if [[ -n "$MODEL_FILTER" ]] && [[ "$M" != "$MODEL_FILTER" ]]; then
        continue
    fi
    R_SCRIPTS+=("$f")
done < <(find "$FIND_PATH" -path "*/runs/*/run_*/*.R" -type f -print0 | sort -z)

TOTAL=${#R_SCRIPTS[@]}
echo "Found $TOTAL R scripts"

if [[ $TOTAL -eq 0 ]]; then
    echo "No scripts to process."
    exit 0
fi

if [[ "$DRY_RUN" == "true" ]]; then
    echo ""
    echo "Dry run — would process $TOTAL scripts:"
    for f in "${R_SCRIPTS[@]}"; do
        echo "  ${f#$REPO_ROOT/}"
    done
    exit 0
fi

# Load existing CSV rows for resume support
declare -A EXISTING
while IFS=',' read -r p m pid rn g n ns vb; do
    [[ "$p" == "paper" ]] && continue
    EXISTING["${p}|${m}|${pid}|${rn}"]=1
done < "$CSV_FILE"

ALREADY_DONE=${#EXISTING[@]}
if [[ $ALREADY_DONE -gt 0 ]]; then
    echo "Resuming: $ALREADY_DONE already processed, skipping those"
fi
echo ""

if [[ "$SKIP_PASS1" == "true" ]]; then
    echo "Skipping pass 1 (--skip-pass1 flag set)"
    echo ""
else
    # ============================================================
    # PASS 1: Count specs for each script
    # ============================================================
    echo "========================================"
    echo "PASS 1: Counting specifications"
    echo "========================================"
    echo ""

    PASS1_COUNT=0
    PASS1_SKIP=0
    PASS1_ERR=0
    START_TIME=$(date +%s)

    for SCRIPT_PATH in "${R_SCRIPTS[@]}"; do
        REL="${SCRIPT_PATH#$REPO_ROOT/}"
        # Parse: papers/PAPER/runs/MODEL/PROMPT_ID/run_N/file.R
        IFS='/' read -ra PARTS <<< "$REL"
        PAPER="${PARTS[1]}"
        MODEL="${PARTS[3]}"
        PROMPT_ID="${PARTS[4]}"
        RUN_DIR="${PARTS[5]}"
        RUN_NUMBER="${RUN_DIR#run_}"

        # Extract goal and nudge from prompt_id
        GOAL=$(echo "$PROMPT_ID" | sed 's/.*_G\([^_]*\).*/\1/')
        NUDGE=$(echo "$PROMPT_ID" | sed 's/.*_N//')

        KEY="${PAPER}|${MODEL}|${PROMPT_ID}|${RUN_NUMBER}"

        # Skip if already in CSV
        if [[ -n "${EXISTING[$KEY]:-}" ]]; then
            PASS1_SKIP=$((PASS1_SKIP + 1))
            continue
        fi

        PASS1_COUNT=$((PASS1_COUNT + 1))
        echo "[$PASS1_COUNT/$((TOTAL - PASS1_SKIP))] $MODEL/$PROMPT_ID/run_$RUN_NUMBER"

        # Call claude — let it Read the R script via tools
        LOG_FILE="$LOG_DIR/${PAPER}_${MODEL}_${PROMPT_ID}_run${RUN_NUMBER}.log"
        TEMP_PROMPT=$(mktemp)
        build_prompt_str "$SCRIPT_PATH" > "$TEMP_PROMPT"

        cat "$TEMP_PROMPT" | claude \
            --print --dangerously-skip-permissions \
            --tools "Read,Write,Edit,Glob,Grep,Bash,Task" \
            --model haiku \
            > "$LOG_FILE" 2>&1 || true
        rm -f "$TEMP_PROMPT"

        # Parse last line that is purely an integer; fallback to last integer on last non-empty line
        N_SPECS=$(tr -d '\r' < "$LOG_FILE" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -xE '[0-9]+' | tail -1)
        if [[ -z "$N_SPECS" ]]; then
            N_SPECS=$(tr -d '\r' < "$LOG_FILE" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -v '^$' | tail -1 | grep -oE '[0-9]+' | tail -1)
        fi

        if [[ -z "$N_SPECS" ]]; then
            echo "  ERROR: Could not parse integer from response"
            echo "$(date) | PASS1 | $KEY | NO_INTEGER" >> "$ERROR_LOG"
            PASS1_ERR=$((PASS1_ERR + 1))
            sleep "$SLEEP_SECS"
            continue
        fi

        echo "  => $N_SPECS specs"

        # Append to CSV
        echo "${PAPER},${MODEL},${PROMPT_ID},${RUN_NUMBER},${GOAL},${NUDGE},${N_SPECS},pass1" >> "$CSV_FILE"

        sleep "$SLEEP_SECS"
    done

    END_TIME=$(date +%s)
    DURATION_MIN=$(awk "BEGIN {printf \"%.1f\", ($END_TIME-$START_TIME)/60}")

    echo ""
    echo "Pass 1 done: $PASS1_COUNT processed, $PASS1_SKIP skipped, $PASS1_ERR errors (${DURATION_MIN} min)"
    echo ""
fi

# ============================================================
# PASS 2: Verify scripts where pass 1 found >1 spec
# ============================================================
if [[ "$SKIP_PASS2" == "true" ]]; then
    echo "Skipping pass 2 (--skip-pass2 flag set)"
else
    echo "========================================"
    echo "PASS 2: Verifying multi-spec scripts"
    echo "========================================"
    echo ""

    # Collect pass1 rows with n_specs > 1
    VERIFY_ROWS=()
    while IFS=',' read -r p m pid rn g n ns vb; do
        [[ "$p" == "paper" ]] && continue
        if [[ "$vb" == "pass1" ]] && [[ "$ns" -gt 1 ]]; then
            VERIFY_ROWS+=("${p},${m},${pid},${rn},${g},${n},${ns}")
        fi
    done < "$CSV_FILE"

    VERIFY_TOTAL=${#VERIFY_ROWS[@]}
    echo "Scripts needing verification: $VERIFY_TOTAL"
    echo ""

    if [[ $VERIFY_TOTAL -eq 0 ]]; then
        echo "Nothing to verify."
    else
        VERIFY_NUM=0
        START_TIME=$(date +%s)

        for ROW in "${VERIFY_ROWS[@]}"; do
            IFS=',' read -r PAPER MODEL PROMPT_ID RUN_NUMBER GOAL NUDGE OLD_SPECS <<< "$ROW"
            VERIFY_NUM=$((VERIFY_NUM + 1))

            echo "[$VERIFY_NUM/$VERIFY_TOTAL] $MODEL/$PROMPT_ID/run_$RUN_NUMBER (pass1=$OLD_SPECS)"

            # Find the R script
            RUN_PATH="$REPO_ROOT/papers/$PAPER/runs/$MODEL/$PROMPT_ID/run_${RUN_NUMBER}"
            R_FILE=$(find "$RUN_PATH" -maxdepth 1 -name "*.R" -type f 2>/dev/null | head -1)

            if [[ -z "$R_FILE" ]]; then
                echo "  WARNING: R file not found in $RUN_PATH"
                continue
            fi

            LOG_FILE="$LOG_DIR/${PAPER}_${MODEL}_${PROMPT_ID}_run${RUN_NUMBER}_pass2.log"
            TEMP_PROMPT=$(mktemp)
            build_prompt_str "$R_FILE" > "$TEMP_PROMPT"

            cat "$TEMP_PROMPT" | claude \
                --print --dangerously-skip-permissions \
                --tools "Read,Write,Edit,Glob,Grep,Bash,Task" \
                --model sonnet \
                > "$LOG_FILE" 2>&1 || true
            rm -f "$TEMP_PROMPT"

            N_SPECS=$(tr -d '\r' < "$LOG_FILE" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -xE '[0-9]+' | tail -1)
            if [[ -z "$N_SPECS" ]]; then
                N_SPECS=$(tr -d '\r' < "$LOG_FILE" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | grep -v '^$' | tail -1 | grep -oE '[0-9]+' | tail -1)
            fi

            if [[ -z "$N_SPECS" ]]; then
                echo "  ERROR: Could not parse integer from pass 2 response"
                echo "$(date) | PASS2 | ${PAPER}|${MODEL}|${PROMPT_ID}|${RUN_NUMBER} | NO_INTEGER" >> "$ERROR_LOG"
                sleep "$SLEEP_SECS"
                continue
            fi

            echo "  => $N_SPECS specs (was $OLD_SPECS)"

            # Update the row in CSV
            TEMP_CSV=$(mktemp)
            while IFS= read -r line; do
                if echo "$line" | grep -q "^${PAPER},${MODEL},${PROMPT_ID},${RUN_NUMBER},"; then
                    echo "${PAPER},${MODEL},${PROMPT_ID},${RUN_NUMBER},${GOAL},${NUDGE},${N_SPECS},pass2"
                else
                    echo "$line"
                fi
            done < "$CSV_FILE" > "$TEMP_CSV"
            mv "$TEMP_CSV" "$CSV_FILE"

            sleep "$SLEEP_SECS"
        done

        END_TIME=$(date +%s)
        DURATION_MIN=$(awk "BEGIN {printf \"%.1f\", ($END_TIME-$START_TIME)/60}")
        echo ""
        echo "Pass 2 done: $VERIFY_NUM verified (${DURATION_MIN} min)"
    fi
fi

# Final summary
TOTAL_ROWS=$(tail -n +2 "$CSV_FILE" | wc -l | tr -d ' ')
echo ""
echo "========================================"
echo "Complete! $TOTAL_ROWS rows in output/spec_counts.csv"
echo "Logs:   output/spec_count_logs/"
[[ -f "$ERROR_LOG" ]] && echo "Errors: output/spec_counts_errors.log"
echo "========================================"
