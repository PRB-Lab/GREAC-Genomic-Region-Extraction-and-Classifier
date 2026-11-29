#!/bin/sh

PROJECTHOME=../GREAC

TUTORIAL_DATA=../study-cases/HBV/HBV_tutorial.tar.gz

rm -rf HBV_tutorial
mkdir HBV_tutorial
tar -xvf $TUTORIAL_DATA -C HBV_tutorial

# O tarball traz o layout antigo (train/kmers/<C>/<C>.fasta): um FASTA por classe
mkdir -p HBV_tutorial/train/data
for d in HBV_tutorial/train/kmers/*/; do
    c=$(basename "$d")
    cp "$d/$c.fasta" HBV_tutorial/train/data/
done

REF_HBV=../study-cases/HBV/refseq.fasta


GROUPNAME=hbv
WINDOW=0.002
KMERSIZE=7
THRESHOLD=0.7



TRAIN=../scripts/HBV_tutorial/train/data
TESTDIR=../scripts/HBV_tutorial/test
METRIC=manhattan

echo "📋 Parâmetros e caminhos configurados:"
echo "   - GROUPNAME: $GROUPNAME"
echo "   - WINDOW: $WINDOW"
echo "   - TRAIN: $TRAIN"
echo "   - TESTDIR: $TESTDIR"
echo "   - METRIC: $METRIC"
echo "   - K-MER SIZE: $KMERSIZE"


cd $PROJECTHOME && julia --project src/GREAC.jl --no-cache \
    --group-name $GROUPNAME \
    -w $WINDOW benchmark \
    --train-dir $TRAIN \
    --test-dir $TESTDIR \
    --metric $METRIC \
    --k-len $KMERSIZE \
    --threshold $THRESHOLD \
    -o ./output-$KMERSIZE


