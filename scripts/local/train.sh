#!/bin/bash
# Etapa 2 (train): regiões + modelo treinado, num arquivo .jls identificado por
# grupo, k, janela, threshold, rf e treino. A etapa 1 vem de um Parquet do
# extract-kmers.sh ou, com um número de k, é reusada/extraída automaticamente.
# A última linha impressa é o caminho do modelo:
#   MODEL=$(./train.sh ~/data/hbv/train hbv 0.002 "$KMERS" 0.7 | tail -1)
#
# Uso: $0 <TRAIN> <GROUPNAME> <WINDOW> <KMER|KMERS.parquet> <THRESHOLD> [OUTDIR]
#   OUTDIR padrão: ~/.project_cache/<GROUPNAME>/models
# Ambiente: THREADS, CLASSIFIER=0 (sem random forest), NO_CACHE=1 (treina de novo)
set -euo pipefail

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 5 ]; then
    echo "Uso: $0 <TRAIN> <GROUPNAME> <WINDOW> <KMER|KMERS.parquet> <THRESHOLD> [OUTDIR]" >&2
    exit 1
fi

TRAIN=$(realpath "$1")
GROUPNAME=$2
WINDOW=$3
THRESHOLD=$5

GLOBAL=(--group-name "$GROUPNAME" -w "$WINDOW")
if [ "${NO_CACHE:-0}" = 1 ]; then GLOBAL+=(--no-cache); fi
ARGS=(--train-dir "$TRAIN" --threshold "$THRESHOLD")
if [[ $4 =~ ^[0-9]+$ ]]; then ARGS+=(-k "$4"); else ARGS+=(--kmers "$(realpath "$4")"); fi
if [ "${CLASSIFIER:-1}" = 1 ]; then ARGS+=(--classifier); fi
if [ -n "${6:-}" ]; then ARGS+=(-o "$(realpath -m "$6")"); fi

cd "$PROJECTHOME" && julia -t "${THREADS:-${JULIA_NUM_THREADS:-auto}}" --project src/GREAC.jl \
    "${GLOBAL[@]}" train "${ARGS[@]}"
