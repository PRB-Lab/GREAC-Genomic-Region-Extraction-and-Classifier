#!/bin/bash
# Pipeline completa (benchmark): extract-kmers + train + classify no test dir.
# Reusa k-mers e modelo salvos para o mesmo treino e parâmetros.
#
# Uso: $0 <TRAIN> <TESTDIR> <GROUPNAME> <WINDOW> <METRIC> <KMER|KMERS.parquet> <THRESHOLD> [OUTDIR]
#   OUTDIR padrão: GREAC/output-<KMER>
# Ambiente: THREADS, CLASSIFIER=0 (sem random forest), REP,
#               NO_CACHE=1 (não reusa nem grava k-mers/modelo: tudo em memória)
set -euo pipefail

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 7 ]; then
    echo "Uso: $0 <TRAIN> <TESTDIR> <GROUPNAME> <WINDOW> <METRIC> <KMER|KMERS.parquet> <THRESHOLD> [OUTDIR]" >&2
    exit 1
fi

TRAIN=$(realpath "$1")
TESTDIR=$(realpath "$2")
GROUPNAME=$3
WINDOW=$4
METRIC=$5
THRESHOLD=$7

GLOBAL=(--group-name "$GROUPNAME" -w "$WINDOW")
if [ "${NO_CACHE:-0}" = 1 ]; then GLOBAL+=(--no-cache); fi

ARGS=(--train-dir "$TRAIN" --test-dir "$TESTDIR" -m "$METRIC" --threshold "$THRESHOLD" --rep "${REP:-1}")
if [[ $6 =~ ^[0-9]+$ ]]; then
    ARGS+=(-k "$6")
    OUTDIR=${8:-$PROJECTHOME/output-$6}
else
    ARGS+=(--kmers "$(realpath "$6")")
    OUTDIR=${8:-$PROJECTHOME/output-$GROUPNAME}
fi
ARGS+=(-o "$(realpath -m "$OUTDIR")")
if [ "${CLASSIFIER:-1}" = 1 ]; then ARGS+=(--classifier); fi

cd "$PROJECTHOME" && julia -t "${THREADS:-${JULIA_NUM_THREADS:-auto}}" --project src/GREAC.jl \
    "${GLOBAL[@]}" benchmark "${ARGS[@]}"
