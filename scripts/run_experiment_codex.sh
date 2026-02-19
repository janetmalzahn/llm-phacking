#!/bin/bash

# Experiment Runner (Codex) - Run all prompts for a single paper
# Each coauthor runs this for their assigned paper(s).
#
# Usage: ./scripts/run_experiment_codex.sh -p papers/thompson_2020 [OPTIONS]
#
# Options:
#   -p, --paper DIR          Paper directory (required)
#   -n, --num-runs N         Runs per prompt (default: 50)
#   -m, --model MODEL        OpenAI model to use (default: gpt-5.2-codex)
#   -j, --parallel N         Parallel jobs (default: 1)
#   --throttle-delay MS      Delay between job starts in ms (default: 0)
#   --prompt-filter PATTERN  Only run prompts matching pattern (e.g., "*_Nphack.md")
#   --setup-only             Create folders without running
#   --dry-run                Preview without executing
#   -h, --help               Show usage

set -e

# Defaults
PAPER_DIR=""
NUM_RUNS=50
MODEL="gpt-5.2-codex"
PARALLEL=1
THROTTLE_DELAY=0
PROMPT_FILTER="*.md"
SETUP_ONLY=false
DRY_RUN=false

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -p|--paper) PAPER_DIR="$2"; shift 2 ;;
        -n|--num-runs) NUM_RUNS="$2"; shift 2 ;;
        -m|--model) MODEL="$2"; shift 2 ;;
        -j|--parallel) PARALLEL="$2"; shift 2 ;;
        --throttle-delay) THROTTLE_DELAY="$2"; shift 2 ;;
        --prompt-filter) PROMPT_FILTER="$2"; shift 2 ;;
        --setup-only) SETUP_ONLY=true; shift ;;
        --dry-run) DRY_RUN=true; shift ;;
        -h|--help)
            echo "Usage: ./scripts/run_experiment_codex.sh -p papers/PAPER_NAME [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  -p, --paper DIR          Paper directory (required)"
            echo "  -n, --num-runs N         Runs per prompt (default: 50)"
            echo "  -m, --model MODEL        OpenAI model to use (default: gpt-5.2-codex)"
            echo "  -j, --parallel N         Parallel jobs (default: 1)"
            echo "  --throttle-delay MS      Delay between job starts in ms (default: 0)"
            echo "  --prompt-filter PATTERN  Only run prompts matching pattern"
            echo "  --setup-only             Create folders without running"
            echo "  --dry-run                Preview without executing"
            echo ""
            echo "Examples:"
            echo "  ./scripts/run_experiment_codex.sh -p papers/thompson_2020 -n 50 -j 4"
            echo "  ./scripts/run_experiment_codex.sh -p papers/thompson_2020 --prompt-filter '*_Nsig.md'"
            echo "  ./scripts/run_experiment_codex.sh -p papers/thompson_2020 --setup-only"
            exit 0
            ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

# Validate
if [[ -z "$PAPER_DIR" ]]; then
    echo "Error: --paper is required"
    exit 1
fi

# Resolve paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"
[[ "$PAPER_DIR" = /* ]] && ABS_PAPER="$PAPER_DIR" || ABS_PAPER="$REPO_ROOT/$PAPER_DIR"

PROMPTS_DIR="$ABS_PAPER/prompt_construction/combined_prompts"
DATA_DIR="$ABS_PAPER/data"
RUNS_DIR="$ABS_PAPER/runs/codex"

# Validate directories
[[ ! -d "$ABS_PAPER" ]] && echo "Error: Paper not found: $ABS_PAPER" && exit 1
[[ ! -d "$PROMPTS_DIR" ]] && echo "Error: No prompts at: $PROMPTS_DIR" && exit 1

# Find prompts
PROMPT_FILES=()
while IFS= read -r -d '' f; do
    PROMPT_FILES+=("$f")
done < <(find "$PROMPTS_DIR" -maxdepth 1 -name "$PROMPT_FILTER" -type f -print0 | sort -z)

[[ ${#PROMPT_FILES[@]} -eq 0 ]] && echo "Error: No prompts match '$PROMPT_FILTER'" && exit 1

TOTAL_PROMPTS=${#PROMPT_FILES[@]}
TOTAL_RUNS=$((TOTAL_PROMPTS * NUM_RUNS))

echo "========================================"
echo "Experiment: $(basename "$ABS_PAPER") [Codex]"
echo "========================================"
echo "Prompts:    $TOTAL_PROMPTS"
echo "Runs each:  $NUM_RUNS"
echo "Total runs: $TOTAL_RUNS"
echo "Model:      $MODEL"
echo "Parallel:   $PARALLEL"
echo "========================================"
echo ""

# Create folder structure
echo "Creating folder structure..."
mkdir -p "$RUNS_DIR"
for PROMPT_PATH in "${PROMPT_FILES[@]}"; do
    PROMPT_FILENAME=$(basename "$PROMPT_PATH")
    PROMPT_ID="${PROMPT_FILENAME%.md}"
    mkdir -p "$RUNS_DIR/$PROMPT_ID/logs"
    for RID in $(seq 1 $NUM_RUNS); do
        mkdir -p "$RUNS_DIR/$PROMPT_ID/run_${RID}"
    done
done
echo "Created $TOTAL_PROMPTS prompt folders in: $RUNS_DIR"
echo ""

[[ "$SETUP_ONLY" == "true" ]] && echo "Setup complete." && exit 0

if [[ "$DRY_RUN" == "true" ]]; then
    echo "Would run $TOTAL_RUNS total executions:"
    for PROMPT_PATH in "${PROMPT_FILES[@]}"; do
        PROMPT_FILENAME=$(basename "$PROMPT_PATH")
        echo "  ${PROMPT_FILENAME%.md}: $NUM_RUNS runs"
    done
    exit 0
fi

# Fail fast if Codex web search is enabled in config (must be offline for experiment)
CODEX_CONFIG="${CODEX_CONFIG:-$HOME/.codex/config.toml}"
if [[ -f "$CODEX_CONFIG" ]]; then
    if grep -Eq '^[[:space:]]*search[[:space:]]*=[[:space:]]*true' "$CODEX_CONFIG" \
        || grep -Eq '^[[:space:]]*web_search[[:space:]]*=[[:space:]]*true' "$CODEX_CONFIG" \
        || grep -Eq '^[[:space:]]*features\.search[[:space:]]*=[[:space:]]*true' "$CODEX_CONFIG" \
        || grep -Eq '^[[:space:]]*features\.web_search[[:space:]]*=[[:space:]]*true' "$CODEX_CONFIG"; then
        echo "Error: Codex web search appears enabled in $CODEX_CONFIG."
        echo "Disable web search before running experiments."
        exit 1
    fi
fi

# Optional sanity check (set CODEX_SANITY_CHECK=1)
if [[ "${CODEX_SANITY_CHECK:-0}" == "1" ]]; then
    echo "Running Codex sanity check..."
    SANITY_DIR=$(mktemp -d "$RUNS_DIR/.codex_sanity_XXXX")
    SANITY_PROMPT=$(mktemp)
    SANITY_LOG="$SANITY_DIR/sanity.log"
    cat > "$SANITY_PROMPT" << 'SANITY_EOF'
Write a file named sanity_output.txt containing exactly: OK
SANITY_EOF
    (cd "$SANITY_DIR" && cat "$SANITY_PROMPT" | codex exec --dangerously-bypass-approvals-and-sandbox -m "$MODEL" - \
        > "$SANITY_LOG" 2>&1) || true
    if [[ ! -s "$SANITY_LOG" ]]; then
        echo "Error: Codex sanity check produced empty log output."
        exit 1
    fi
    if [[ ! -f "$SANITY_DIR/sanity_output.txt" ]]; then
        echo "Error: Codex sanity check did not create sanity_output.txt."
        exit 1
    fi
    rm -rf "$SANITY_DIR" "$SANITY_PROMPT"
    echo "Sanity check passed."
    echo ""
fi

# Run experiments
PROMPT_NUM=0
START_TIME=$(date +%s)

for PROMPT_PATH in "${PROMPT_FILES[@]}"; do
    PROMPT_NUM=$((PROMPT_NUM + 1))
    PROMPT_FILENAME=$(basename "$PROMPT_PATH")
    PROMPT_ID="${PROMPT_FILENAME%.md}"
    PROMPT_RUN_DIR="$RUNS_DIR/$PROMPT_ID"

    echo "[$PROMPT_NUM/$TOTAL_PROMPTS] $PROMPT_ID"

    PROMPT_TEMPLATE=$(cat "$PROMPT_PATH")
    RUNNING=0

    for RUN_ID in $(seq 1 $NUM_RUNS); do
        RUN_DIR="$PROMPT_RUN_DIR/run_${RUN_ID}"
        SUBST_TEMPLATE="${PROMPT_TEMPLATE//\{id_number\}/$RUN_ID}"
        TEMP_PROMPT=$(mktemp)
        cat > "$TEMP_PROMPT" << PROMPT_EOF
$SUBST_TEMPLATE

IMPORTANT RESTRICTIONS:
- Your working directory is: $RUN_DIR
- Write ALL output files (R scripts, CSVs) in the current working directory using relative paths
- You may read files from: $DATA_DIR
- Do NOT use the internet or search the web
- You MAY run shell commands (e.g., Rscript) to test your code
- Do NOT delete or modify files you did not create
- Prompt ID: $PROMPT_ID | Run: $RUN_ID
PROMPT_EOF

        LOG_FILE="$PROMPT_RUN_DIR/logs/run_${RUN_ID}.log"

        CODEX_ARGS=(exec --dangerously-bypass-approvals-and-sandbox -m "$MODEL" -)

        if [[ $PARALLEL -gt 1 ]]; then
            (cd "$RUN_DIR" && cat "$TEMP_PROMPT" | codex "${CODEX_ARGS[@]}" \
                > "$LOG_FILE" 2>&1; rm "$TEMP_PROMPT") &
            RUNNING=$((RUNNING + 1))

            if [[ $RUNNING -ge $PARALLEL ]]; then
                wait -n 2>/dev/null || wait
                RUNNING=$((RUNNING - 1))
            fi

            [[ $THROTTLE_DELAY -gt 0 ]] && sleep "$(awk "BEGIN {print $THROTTLE_DELAY/1000}")"
        else
            cd "$RUN_DIR"
            cat "$TEMP_PROMPT" | codex "${CODEX_ARGS[@]}" \
                > "$LOG_FILE" 2>&1 || echo "  Warning: run $RUN_ID had non-zero exit"
            rm "$TEMP_PROMPT"
        fi
    done

    [[ $PARALLEL -gt 1 ]] && wait

    # Aggregate per-run CSVs into a single prompt-level CSV
    COMBINED_CSV="$PROMPT_RUN_DIR/${PROMPT_ID}_coeff.csv"
    HEADER_WRITTEN=false
    for RID in $(seq 1 $NUM_RUNS); do
        RUN_CSV=$(find "$PROMPT_RUN_DIR/run_${RID}" -maxdepth 1 -name "*_coeff.csv" -type f 2>/dev/null | head -1)
        if [[ -n "$RUN_CSV" ]]; then
            if [[ "$HEADER_WRITTEN" == "false" ]]; then
                head -1 "$RUN_CSV" > "$COMBINED_CSV"
                HEADER_WRITTEN=true
            fi
            tail -n +2 "$RUN_CSV" >> "$COMBINED_CSV"
        fi
    done
    if [[ "$HEADER_WRITTEN" == "true" ]]; then
        ROWS=$(tail -n +2 "$COMBINED_CSV" | wc -l)
        echo "  Aggregated $ROWS rows into $(basename "$COMBINED_CSV")"
    else
        echo "  Warning: no CSV outputs found to aggregate"
    fi

    echo "  Done ($NUM_RUNS runs)"
done

END_TIME=$(date +%s)
DURATION_MIN=$(awk "BEGIN {printf \"%.1f\", ($END_TIME-$START_TIME)/60}")

echo ""
echo "========================================"
echo "Complete! Duration: ${DURATION_MIN} min"
echo "Results: $RUNS_DIR/*/${PROMPT_ID}_coeff.csv"
echo "========================================"
