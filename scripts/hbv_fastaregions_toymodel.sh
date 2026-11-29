#!/bin/sh
# Treina o modelo no HBV do tutorial (train) e reduz o test às regiões dele
# (fasta-regions): HBV_tutorial/test_reduced/<classe>.fasta + GREAC/regions_hbv_tutorial.bed

PROJECTHOME=../GREAC

TUTORIAL_DATA=../study-cases/HBV/HBV_tutorial.tar.gz

rm -rf HBV_tutorial
mkdir HBV_tutorial
tar -xf $TUTORIAL_DATA -C HBV_tutorial

# O tarball traz o layout antigo (train/kmers/<C>/<C>.fasta): um FASTA por classe
mkdir -p HBV_tutorial/train/data
for d in HBV_tutorial/train/kmers/*/; do
    c=$(basename "$d")
    cp "$d/$c.fasta" HBV_tutorial/train/data/
done

GROUPNAME=hbv_tutorial  # não sobrescreve o regions_hbv.bed nem os modelos do hbv
WINDOW=0.002
KMERSIZE=7
THRESHOLD=0.7

TRAIN=../scripts/HBV_tutorial/train/data
TESTDIR=../scripts/HBV_tutorial/test

cd $PROJECTHOME || exit 1
MODEL=$(julia --project src/GREAC.jl --group-name $GROUPNAME -w $WINDOW train \
    --train-dir $TRAIN \
    -k $KMERSIZE \
    --threshold $THRESHOLD | tail -1)

echo "Modelo: $MODEL"

julia --project src/GREAC.jl --group-name $GROUPNAME fasta-regions \
    --model "$MODEL" \
    -i $TESTDIR
