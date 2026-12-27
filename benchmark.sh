#!/usr/bin/env bash
set -euo pipefail
base=https://raw.githubusercontent.com/hewm2008/PopLDdecay2/ceb3c30233d871799f1f77adb3a3141881b75286
old=https://raw.githubusercontent.com/hewm2008/PopLDdecay2/2ad8124f8fa2477b58fb1f7be84377ac64c3e6e7
mkdir -p evidence
run_binary() {
mkdir -p "evidence/$1"
curl -fsSL --retry 3 "$2/bin/PopLDdecay2" -o original
echo "$3  original" | sha256sum -c -
chmod u+x original
sha256sum original > evidence/$1/identity.txt
file original >> evidence/$1/identity.txt
./original -help >> evidence/$1/identity.txt 2>&1 || true
python3 verify.py
for name in A_masked A_phased B_masked B_phased; do
 ./original -InVCF "$name.vcf" -OutStat "evidence/$1/$name" -OutType 8 -MaxDist 300 -T 1 > "evidence/$1/$name.log" 2>&1
 gzip -dc "evidence/$1/$name.LD.gz"
done
rm -f {separate,bilateral,shared,EUR,SAS}.{ordered,phased}.*.stat.gz
for panel in separate bilateral shared EUR SAS; do
 for mode in phased ordered; do
  ./original -InVCF "$panel.$mode.vcf" -SubPop "$panel.group" -OutStat "$panel.$mode" -MaxDist 300 -T 2 > "evidence/$1/$panel.$mode.log" 2>&1
 done
done
for f in {separate,bilateral,shared,EUR,SAS}.{ordered,phased}.*.stat.gz; do
  echo "$(gzip -dc "$f" | sha256sum | cut -d' ' -f1)  $f"
done > "evidence/$1/stats.sha256"
python3 compare.py "$1" | tee evidence/$1/comparison.txt
python3 phase_probe.py ./original "$1"
python3 weights.py
cp weights.csv groups.csv evidence/$1/
python3 check_evidence.py "$1" | tee evidence/$1/verification.txt

}
curl -fsSL --retry 3 "$base/RunTest/00.GetData/base_chr22_50k.vcf.gz" -o base.gz
curl -fsSL --retry 3 "$base/RunTest/04.Fig3Run/sample.group" -o sample.group
bash replay.sh "$PWD/base.gz" "$PWD/sample.group" > evidence/independent.txt
python3 panels.py

run_binary v076 "$old" d8ddfff59c86d21b9e2c0e7cb05212dc895d16219217cb9707b92c15f25f8c50
run_binary v081 "$base" b0dc4ab865cb243d0bd22362d0c958641a061837c078f3912158e964851ad79d
python3 compare_versions.py evidence/v076 evidence/v081 | tee evidence/versions.txt
