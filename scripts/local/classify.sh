#!/bin/bash
# Etapa 3 (classify) com um modelo treinado (train.sh ou benchmark.sh).
#   diretório (um FASTA por classe, mesmos nomes do treino): avalia e grava
#       benchmark_results_/benchmark_summary_/classifications_<GROUPNAME>.csv
#   arquivo FASTA sem rótulo: grava predictions_<GROUPNAME>_<nome do FASTA>.csv
#
# Uso: $0 <MODEL> <GROUPNAME> <TESTDIR|FASTA> [OUTDIR] [METRIC]
#   OUTDIR padrão: GREAC/output-classify-<GROUPNAME>
# Ambiente: THREADS, CLASSIFIER=0 (membership gaussiana em vez do random forest), REP
set -euo pipefail

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 3 ]; then
    echo "Uso: $0 <MODEL> <GROUPNAME> <TESTDIR|FASTA> [OUTDIR] [METRIC]" >&2
    exit 1
fi

MODEL=$(realpath "$1")
GROUPNAME=$2
INPUT=$(realpath "$3")
OUTDIR=$(realpath -m "${4:-$PROJECTHOME/output-classify-$GROUPNAME}")
METRIC=${5:-manhattan}

ARGS=(--model "$MODEL" -m "$METRIC" -o "$OUTDIR")
if [ -d "$INPUT" ]; then
    ARGS+=(--test-dir "$INPUT" --rep "${REP:-1}")
else
    ARGS+=(--file "$INPUT")
fi
if [ "${CLASSIFIER:-1}" = 1 ]; then ARGS+=(--classifier); fi

cd "$PROJECTHOME" && julia -t "${THREADS:-${JULIA_NUM_THREADS:-auto}}" --project src/GREAC.jl \
    --group-name "$GROUPNAME" classify "${ARGS[@]}"
