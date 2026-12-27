#!/usr/bin/env bash
set -euo pipefail
base=https://raw.githubusercontent.com/hewm2008/PopLDdecay2/ceb3c30233d871799f1f77adb3a3141881b75286
mkdir -p evidence
if [[ $# == 2 ]]; then
  # User-supplied Linux binary with separately verified digest.
  echo "$2  $1" | sha256sum -c -
  cp "$1" original
elif [[ $# == 0 ]]; then
curl -fsSL --retry 3 "$base/bin/PopLDdecay2" -o original
echo 'b0dc4ab865cb243d0bd22362d0c958641a061837c078f3912158e964851ad79d  original' | sha256sum -c -
else
  echo 'Usage: bash benchmark.sh [binary sha256]' >&2
  exit 2
fi
chmod u+x original
sha256sum original > evidence/identity.txt
file original >> evidence/identity.txt
./original -help >> evidence/identity.txt 2>&1 || true
python3 verify.py
for name in A_masked A_phased B_masked B_phased; do
 ./original -InVCF "$name.vcf" -OutStat "evidence/$name" -OutType 8 -MaxDist 300 -T 1 > "evidence/$name.log" 2>&1
 gzip -dc "evidence/$name.LD.gz"
done
curl -fsSL --retry 3 "$base/RunTest/00.GetData/base_chr22_50k.vcf.gz" -o base.gz
curl -fsSL --retry 3 "$base/RunTest/04.Fig3Run/sample.group" -o sample.group
bash replay.sh "$PWD/base.gz" "$PWD/sample.group" > evidence/independent.txt
python3 panels.py
for panel in separate bilateral shared EUR SAS; do
 for mode in phased ordered; do
  ./original -InVCF "$panel.$mode.vcf" -SubPop "$panel.group" -OutStat "$panel.$mode" -MaxDist 300 -T 2 > "evidence/$panel.$mode.log" 2>&1
 done
done
python3 compare.py | tee evidence/comparison.txt
python3 phase_probe.py ./original
python3 weights.py
cp weights.csv groups.csv evidence/
python3 check_evidence.py | tee evidence/verification.txt
