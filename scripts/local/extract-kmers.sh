#!/bin/bash
# Etapa 1 (extract-kmers): k-mers exclusivos do treino, numa tabela Parquet.
# Reusa o arquivo se já existir para o mesmo treino (conteúdo) e k.
# A última linha impressa é o caminho do arquivo:
#   KMERS=$(./extract-kmers.sh ~/data/hbv/train hbv 7 | tail -1)
#
# Uso: $0 <TRAIN> <GROUPNAME> <KMER> [OUTDIR]
#   OUTDIR padrão: ~/.project_cache/<GROUPNAME>/kmers
# Ambiente: THREADS (padrão JULIA_NUM_THREADS ou auto), NO_CACHE=1 extrai de novo
set -euo pipefail

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 3 ]; then
    echo "Uso: $0 <TRAIN> <GROUPNAME> <KMER> [OUTDIR]" >&2
    exit 1
fi

TRAIN=$(realpath "$1")
GROUPNAME=$2
KMER=$3

GLOBAL=(--group-name "$GROUPNAME")
if [ "${NO_CACHE:-0}" = 1 ]; then GLOBAL+=(--no-cache); fi
ARGS=(--train-dir "$TRAIN" -k "$KMER")
if [ -n "${4:-}" ]; then ARGS+=(-o "$(realpath -m "$4")"); fi

cd "$PROJECTHOME" && julia -t "${THREADS:-${JULIA_NUM_THREADS:-auto}}" --project src/GREAC.jl \
    "${GLOBAL[@]}" extract-kmers "${ARGS[@]}"
