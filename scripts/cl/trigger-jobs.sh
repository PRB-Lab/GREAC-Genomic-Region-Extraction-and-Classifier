#!/bin/bash

# echo "Trigger $1"

# qsub -q node17.q -v REPEATS=100 ./kmer_sweep.sh sars

qsub -q highfreq.q -v REPEATS=1 ./kmer_sweep.sh bees1

#qsub -q node14.q -v REPEATS=10,REPEAT_START=1 ./kmer_sweep.sh mkpx

# qsub -q node20.q -v REPEATS=20,REPEAT_START=auto ./kmer_sweep.sh sars
# qsub -q node17.q -v REPEATS=20,REPEAT_START=65 ./kmer_sweep.sh sars

# qsub -q node20.q -v REPEATS=20,REPEAT_START=auto ./kmer_sweep.sh mkpx
# #qsub -q node18.q -v REPEATS=20,REPEAT_START=31 ./kmer_sweep.sh mkpx


# qsub -q node20.q -v REPEAT_START=auto,REPEATS=100,WINDOW=0.001,KMER=10,THRESHOLD=0.5 ./batch_benchmark.sh sars


# qsub -q node20.q -v REPEAT_START=auto,REPEATS=100,WINDOW=0.00005,KMER=8,THRESHOLD=0.75 ./batch_benchmark.sh mkpx

### TESTES TEMPO

# qsub -q node21.q -v REPEAT_START=auto,REPEATS=20,WINDOW=0.001,KMER=10,THRESHOLD=0.5 ./batch_benchmark.sh sars
# qsub -q node21.q -v REPEAT_START=auto,REPEATS=15,WINDOW=0.00005,KMER=8,THRESHOLD=0.75 ./batch_benchmark.sh mkpx
# qsub -q node21.q -v REPEAT_START=auto,REPEATS=20,WINDOW=0.002,KMER=8,THRESHOLD=0.6 ./batch_benchmark.sh denv
# qsub -q node21.q -v REPEAT_START=auto,REPEATS=20,WINDOW=0.003,KMER=9,THRESHOLD=0.8 ./batch_benchmark.sh hbv
# qsub -q node21.q -v REPEAT_START=auto,REPEATS=20,WINDOW=0.002,KMER=8,THRESHOLD=0.7 ./batch_benchmark.sh hiv

