#!/bin/bash
set -euo pipefail
# Run in the validation directory. Only for the fixed benchmark files.
vcf="$1"
groups="$2"
check(){ test "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2"; }
check "$vcf" a54787d1fe11ef5123cbdd574d9f3b80d276168df323705f0d6bbe4e1ca85fd6
check "$groups" 44b65847635a4481227fa1e795d11b61ab46cc3d1e2fa00046217277daeb1edd
cc -O3 paired.c -o paired -lm
gzip -dc "$vcf" | ./paired "$groups" 0.005 300000 > distance_1kb.tsv
mkdir -p shared
gzip -dc "$vcf" | (cd shared && ../paired "$groups" 0.005 300000 shared > distance_1kb.tsv)
mkdir -p bilateral
awk '$2=="AMR" || $2=="EAS"' "$groups" > bilateral/labels.tmp
gzip -dc "$vcf" | (cd bilateral && ../paired labels.tmp 0.005 300000 shared > distance_1kb.tsv)
python3 audit.py
# Shared panels for the comparisons of AMR with EUR and SAS
for g in EUR SAS; do
 mkdir -p pairs/$g
 awk -v g=$g '$2=="AMR"||$2==g' "$2" > pairs/$g/labels.tmp
 gzip -dc "$1" | (cd pairs/$g && ../../paired labels.tmp 0.005 300000 shared > distance_1kb.tsv)
 rm pairs/$g/labels.tmp
done
python3 groups.py
