#!/bin/bash
# Sweep completo (k x window x threshold) via fit-parameters: os k-mers saem uma
# vez por k e os histogramas uma vez por (k, janela).
# Relatórios em GREAC/output-sweep-<GROUPNAME>/
#
# Uso: $0 <TRAIN> <TESTDIR> <GROUPNAME> <WINDOW> [K_LIST] [WMAX] [WSTEP] [TMIN] [TMAX] [TSTEP] [REP]
# Ambiente: THREADS, CLASSIFIER=0 (sem random forest),
#           NO_CACHE=0 reusa/grava os k-mers no cache (padrão 1: cada repetição
#           do kmer_sweep.sh é um split novo, então não há o que reusar)
set -u

PROJECTHOME=~/Desktop/GREAC/GREAC

if [ $# -lt 4 ]; then
    echo "Uso: $0 <TRAIN> <TESTDIR> <GROUPNAME> <WINDOW> [K_LIST] [WMAX] [WSTEP] [TMIN] [TMAX] [TSTEP] [REP]" >&2
    exit 1
fi

TRAIN=$(realpath "$1") || exit 1
TESTDIR=$(realpath "$2") || exit 1
GROUPNAME=$3
WINDOW=$4
K_LIST=${5:-"5 6 7 8 9 10 11"}  # k ≤ 32 (codificação de 2 bits)
WINDOW_MAX=${6:-0.003}
WINDOW_STEP=${7:-0.0005}
THRESHOLD_MIN=${8:-0.5}
THRESHOLD_MAX=${9:-0.8}
THRESHOLD_STEP=${10:-0.05}
REP=${11:-1}

GLOBAL=(--group-name "$GROUPNAME" -w "$WINDOW")
if [ "${NO_CACHE:-1}" = 1 ]; then GLOBAL+=(--no-cache); fi
EXTRA=()
if [ "${CLASSIFIER:-1}" = 1 ]; then EXTRA+=(--classifier); fi

# K_LIST sem aspas de propósito: vira um argumento por k
cd "$PROJECTHOME" && julia -t "${THREADS:-${JULIA_NUM_THREADS:-auto}}" --project src/GREAC.jl \
   "${GLOBAL[@]}" fit-parameters \
   --train-dir "$TRAIN" \
   --test-dir "$TESTDIR" \
   -k $K_LIST \
   --window-max "$WINDOW_MAX" \
   --window-step "$WINDOW_STEP" \
   --threshold-min "$THRESHOLD_MIN" \
   --threshold-max "$THRESHOLD_MAX" \
   --threshold-step "$THRESHOLD_STEP" \
   --rep "$REP" \
   "${EXTRA[@]}"
