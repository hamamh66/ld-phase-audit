import sys
"""H. Hamam. Check phase selection in a fixed, public synthetic panel."""
from pathlib import Path
import csv, gzip, subprocess, sys, tempfile
out=Path('evidence',sys.argv[2])
out.mkdir(exist_ok=True)
ref=list(csv.DictReader(open('expected.csv')))[:3]
assert all(r['panel']=='A' for r in ref)
with tempfile.TemporaryDirectory() as tmp, open(out/'phase_probe.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['case','distance_kb','observed','supplied_phase','ordered','prediction','abs_error'])
 for case in ['phased','first_slash','second_slash','first_missing','masked']:
  lines=Path('A_'+('masked' if case=='masked' else 'phased')+'.vcf').read_text().splitlines()
  i=next(j for j,x in enumerate(lines) if not x.startswith('#'))
  x=lines[i].split('\t')
  if case=='first_slash':
   assert x[9]=='0|0'
   x[9]='0/0'
  if case=='second_slash':
   assert x[10]=='0|1'
   x[10]='0/1'
  if case=='first_missing':x[9]='./.'
  lines[i]='\t'.join(x)
  p=Path(tmp)/case
  p.with_suffix('.vcf').write_text('\n'.join(lines)+'\n')
  subprocess.run([sys.argv[1],'-InVCF',str(p)+'.vcf','-OutStat',str(p),'-OutType','8','-MaxDist','300','-T','1'],check=True)
  with gzip.open(str(p)+'.LD.gz','rt') as stream:
   raw=stream.read()
  (out/(case+'.probe.tsv')).write_text(raw)
  results={int(r['Dist'])//1000:float(r['r^2']) for r in csv.DictReader(raw.splitlines(),delimiter='\t')}
  assert sorted(results)==[50,100,150]
  for r in ref:
   d=int(r['distance_kb'])
   if d==50 and case=='first_missing':continue
   predicted=r['true_r2' if case in ('phased','second_slash') else 'ordered_r2']
   w.writerow([case,d,results[d],r['true_r2'],r['ordered_r2'],predicted,abs(results[d]-float(predicted))])
print((out/'phase_probe.csv').read_text())
