#!/bin/bash
# 032 shard: enumerate this shard's prefixes, then run the exact solver on this shard's open multisets.
# usage: shard032.sh BIN in.txt state/ SHARD NSH ENUM_S EXACT_S NODELIM out/
set -e
B=$1; IN=$2; ST=$3; S=$4; N=$(cat $ST/nsh.txt); TE=$6; TX=$7; LIM=$8; O=$9; mkdir -p $O
awk -v s=$S -v n=$N '(NR-1)%n==s' $ST/prefixes.txt > $O/pf.txt
awk -v s=$S -v n=$N '(NR-1)%n==s' $ST/open.txt > $O/op.txt
cut -d'|' -f1 $ST/pool.txt > $O/pool_in.txt
if [ -s $O/pf.txt ]; then $B enum $IN $O/pool_in.txt 0 1 $TE $O/e$S $O/pf.txt; fi
if [ -s $O/op.txt ]; then $B exact $IN $O/pool_in.txt $O/op.txt $TX $LIM $O/x$S; fi
true
