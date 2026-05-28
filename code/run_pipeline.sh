#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <human|mouse> [--gene-set NAME] [--phase2]"
    exit 1
fi

SPECIES="$1"
shift

GENE_SET=""
RUN_PHASE1=true
RUN_PHASE2=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gene-set)
            GENE_SET="$2"
            shift 2
            ;;
        --phase2)
            RUN_PHASE1=false
            RUN_PHASE2=true
            shift
            ;;
        *)
            echo "Unknown argument: $1"
            exit 1
            ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${TMUX:-}" == "" ]] || [[ "$(tmux display-message -p '#S')" != "myelin-evolution" ]]; then
    if ! tmux has-session -t myelin-evolution 2>/dev/null; then
        tmux new-session -d -s myelin-evolution
        tmux send-keys -t myelin-evolution "conda activate myelin-evolution && $0 $*" C-m
        echo "Started myelin-evolution tmux session and running pipeline."
        exit 0
    else
        echo "Attaching to existing myelin-evolution tmux session."
        tmux send-keys -t myelin-evolution "conda activate myelin-evolution && $0 $*" C-m
        tmux attach-session -t myelin-evolution
        exit 0
    fi
fi

if [[ -n "$GENE_SET" ]]; then
    GENE_SET_ARG=(--gene-set "$GENE_SET")
else
    GENE_SET_ARG=()
fi

if [[ "$RUN_PHASE1" == true ]]; then
    python3 "$SCRIPT_DIR/01_gene_name_to_ensembl.py" --species "$SPECIES" "${GENE_SET_ARG[@]}" --config "$SCRIPT_DIR/config.json"
    RUN_PHASE2=true
fi

if [[ "$RUN_PHASE2" == true ]]; then
    python3 "$SCRIPT_DIR/02_gene_tree_ancestor.py" --species "$SPECIES" "${GENE_SET_ARG[@]}" --config "$SCRIPT_DIR/config.json"
    python3 "$SCRIPT_DIR/03_gene_tree_plotting.py" --species "$SPECIES" "${GENE_SET_ARG[@]}" --config "$SCRIPT_DIR/config.json"
fi
