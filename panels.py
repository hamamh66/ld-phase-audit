"""Create matched VCF inputs from the fixed, fully called chromosome 22 file."""
import gzip
groups=dict(line.split() for line in open('sample.group'))
panels=['separate','bilateral','shared','EUR','SAS']
files={(p,m):open(p+'.'+m+'.vcf','w') for p in panels for m in ['phased','ordered']}
for p in panels:
 with open(p+'.group','w') as f:
  for a,b in groups.items():
   if p in ("separate","shared") or b in ("AMR","EAS" if p=="bilateral" else p):print(a,b,sep=chr(9),file=f)
with gzip.open('base.gz','rt') as source:
 for line in source:
  if line.startswith('#'):
   if line.startswith('#CHROM'):
    ids=line.strip().split('\t')[9:]
    idx={g:[i for i,x in enumerate(ids) if groups[x]==g] for g in set(groups.values())}
   for f in files.values():f.write(line)
   continue
  prefix=line.rstrip().split('\t',9)
  gt=prefix.pop()
  calls=gt.split('\t')
  ok=set()
  for g,I in idx.items():
   n=len(I)
   ac=sum(calls[i].count('1') for i in I)
   if min(ac,2*n-ac)>=0.01*n and sum(calls[i][0]!=calls[i][2] for i in I)<=0.88*n:ok.add(g)
  masked='\t'.join(prefix+[gt.replace('1|0','0/1').replace('|','/')])+'\n'
  for p in panels:
   if p in ('EUR','SAS') and not {'AMR',p}<=ok:continue
   if p=='bilateral' and not {'AMR','EAS'}<=ok:continue
   if p=='shared' and len(ok)!=5:continue
   files[p,'phased'].write(line)
   files[p,'ordered'].write(masked)
for f in files.values():f.close()
