#!/bin/bash
# Dataset reduzido às regiões de um modelo treinado (train.sh ou benchmark.sh):
# um FASTA por classe, com os mesmos nomes, em OUTDIR, mais GREAC/regions_<GROUPNAME>.bed
#
# Uso: $0 <MODEL> <GROUPNAME> [INPUT] [OUTDIR]
#   sem INPUT só grava o BED; OUTDIR padrão: <INPUT>_reduced
set -euo pipefail

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 2 ]; then
    echo "Uso: $0 <MODEL> <GROUPNAME> [INPUT] [OUTDIR]" >&2
    exit 1
fi

MODEL=$(realpath "$1")
GROUPNAME=$2

ARGS=(--model "$MODEL")
if [ -n "${3:-}" ]; then ARGS+=(-i "$(realpath "$3")"); fi
if [ -n "${4:-}" ]; then ARGS+=(-o "$(realpath -m "$4")"); fi

cd "$PROJECTHOME" && julia --project src/GREAC.jl --group-name "$GROUPNAME" fasta-regions "${ARGS[@]}"
