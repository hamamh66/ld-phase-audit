import sys
"""Check the stored Linux results against independent tables, no network needed."""
import csv,gzip,math
from pathlib import Path
e=Path('evidence',sys.argv[1])
def read(p,sep=','):
 with open(p) as f:return list(csv.DictReader(f,delimiter=sep))
errs=[]
for a in 'AB':
 for mode,col in [('masked','ordered_r2'),('phased','true_r2')]:
  with gzip.open(e/(a+'_'+mode+'.LD.gz'),'rt') as f:
   got={int(x['Dist'])//1000:float(x['r^2']) for x in csv.DictReader(f,delimiter='\t')}
  ref={int(x['distance_kb']):float(x[col]) for x in read('expected.csv') if x['panel']==a}
  assert got.keys()==ref.keys()
  errs.extend(abs(got[i]-ref[i]) for i in got)
  print(a,mode,'first below 0.1 (kb)',min(i for i in got if got[i]<.1))
assert len(errs)==12 and max(errs)<=.00005
print('synthetic',len(errs),max(errs))
allerr=[]
for panel in ['separate','bilateral','shared','EUR','SAS']:
 root=Path('.') if panel=='separate' else Path('pairs',panel) if panel in ('EUR','SAS') else Path(panel)
 r=read(root/'distance_1kb.tsv','\t')
 for mode in ['phased','ordered']:
  errors=[];means={};n=0
  for g in sorted(set(x['group'] for x in r)):
   rows=read(e/f'{panel}.{mode}.{g}.csv')
   ref={int(x['kb']):x for x in r if x['group']==g}
   assert sorted(int(x['kb']) for x in rows)==list(range(1,301))
   count=0;total=0.
   for x in rows:
    k=int(x['kb']);y=ref[k];p=int(x['pairs']);s=float(x['sum']);v=float(y[mode])
    assert p==int(y['pairs'])==int(x['ref_pairs'])
    assert abs(s-v)<=.00005*int(x['distances'])+.00005
    errors.append(abs(s-v)/p);n+=p
    if k>200:count+=p;total+=s
   means[g]=total/count
  other=panel if panel in ('EUR','SAS') else 'EAS'
  print(panel,mode,len(errors),n,max(errors),'AMR-'+other,means['AMR']-means[other])
  allerr.extend(errors)
assert len(allerr)==9600
print('Verified',len(allerr),'bin means. Maximum absolute difference',max(allerr))

probe=read(e/'phase_probe.csv')
assert len(probe)==14 and all(abs(float(x['observed'])-float(x['prediction']))<=.00005 for x in probe)
print('Verified 14 separator controls')
