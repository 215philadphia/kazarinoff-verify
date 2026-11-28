#!/bin/bash
TAG=$1; LO=$2; HI=$3; ARGS="$LO $HI 0 0.8660254038 0 1 -0.8660254038 0.8660254038 0 0.8660254038 1e-4 1000000"
seg=0
if [ -f ck_$TAG.bin ]; then cp ck_$TAG.bin ck_${TAG}_in.bin; KM_RESUME=ck_${TAG}_in.bin KM_CKPT=ck_$TAG.bin ./km3 $ARGS > seg_$TAG.out 2>> prog_$TAG.log
else KM_CKPT=ck_$TAG.bin ./km3 $ARGS > seg_$TAG.out 2>> prog_$TAG.log; fi
while grep -q "unfinished stack [1-9]" seg_$TAG.out; do
  cp ck_$TAG.bin ck_${TAG}_in.bin
  KM_RESUME=ck_${TAG}_in.bin KM_CKPT=ck_$TAG.bin ./km3 $ARGS > seg_$TAG.out 2>> prog_$TAG.log
done
cat seg_$TAG.out >> prog_$TAG.log; echo FINISHED >> prog_$TAG.log
