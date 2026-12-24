import csv,math,statistics as st
from pathlib import Path
def rows(p):
 with open(p) as f: return list(csv.DictReader(f,delimiter='\t'))
for folder in [Path('.'),Path('shared'),Path('bilateral')]:
 if not (folder/'components.tsv').exists():continue
 parts=rows(folder/'components.tsv')
 data=rows(folder/'distance_1kb.tsv')
 groups=[r['group'] for r in parts]
 print(folder,sum(int(r['pairs']) for r in data),sum(int(r['n_down']) for r in data),max(float(r['maxabs']) for r in data))
 blocks=[(g,int(b),list(map(float,x))) for g,b,k,*x in (s.split() for s in open(folder/'blocks.tsv')) if int(k)>=20]
 def get(g,omit):
  v=[x for a,b,x in blocks if a==g and b not in omit]
  n,p,o,d=map(sum,zip(*v))
  return n,p/n,o/n,d/n
 for row in parts:
  g=row['group']
  n,p,o,d=get(g,[])
  assert n==int(row['pairs']) and abs(o-p-float(row['linear'])-float(row['square']))<1e-9
  print(g,n,*[round(x,7) for x in [p,o,d]])
 with open(folder/'deletions.csv','w') as f:
  w=csv.writer(f)
  w.writerow(['comparison','width_Mb','omitted_block','phase','order','dose','shift'])
  for g in groups:
   if g=='AMR': continue
   for width in (1,2,5):
    z=[]
    for j in [-1]+sorted({b//width for a,b,x in blocks}):
     skip=range(j*width,(j+1)*width)
     p,o,d=[a-b for a,b in zip(get('AMR',skip)[1:],get(g,skip)[1:])]
     z.append([p,o,d,o-p])
     w.writerow(['AMR-'+g,width,j,*z[-1]])
    if g=='EAS' or width==1:print(g,width,len(z)-1, [round(x,7) for x in z[0]],[(round(min(x),6),round(max(x),6)) for x in zip(*z[1:])],sum(x[0]>0>x[1] for x in z[1:]))
def totals(folder,g):
 rr=[a for a in rows(Path(folder)/'distance_1kb.tsv') if a['group']==g and int(a['kb'])>200]
 return [sum(float(r[k]) for r in rr) for k in ('pairs','phased','ordered','dosage')]
with open('partition.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['group','set','pairs','weight','phased','ordered','dosage','shift','weighted_shift'])
 for g in ['AMR','EAS']:
  full=totals('.',g)
  common=totals('bilateral',g)
  for label,(n,p,o,d) in [('all',full),('common',common),('exclusive',[a-b for a,b in zip(full,common)])]:
   w.writerow([g,label,int(n),n/full[0],p/n,o/n,d/n,(o-p)/n,(o-p)/full[0]])
