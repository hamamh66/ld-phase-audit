"""Compare two completed benchmark evidence directories. Arguments are v0.76 then v0.81."""
import csv,gzip,sys
from pathlib import Path
left,right=map(Path,sys.argv[1:])
assert (left/'identity.txt').read_text().split()[0]!=(right/'identity.txt').read_text().split()[0]
def read(root):
 data={}
 for f in root.glob('*.*.*.csv'):
  for r in csv.DictReader(f.open()):
   key=(f.name,int(r['kb']))
   assert key not in data
   data[key]=(int(r['pairs']),float(r['sum'])/int(r['pairs']))
 assert len(data)==9600
 return data
def pairs(root):
 return {(p.name,r['Dist']):(1,float(r['r^2'])) for p in root.glob('*.LD.gz') for r in csv.DictReader(gzip.open(p,'rt'),delimiter='\t')}
def probe(root):
 return {(r['case'],r['distance_kb']):(1,float(r['observed'])) for r in csv.DictReader((root/'phase_probe.csv').open())}
for name,fun,n in [('bins',read,9600),('synthetic',pairs,12),('probe',probe,14)]:
 a,b=map(fun,[left,right])
 assert a.keys()==b.keys() and len(a)==n
 print(name,n,'count differences',sum(a[k][0]!=b[k][0] for k in a),'max absolute difference',max(abs(a[k][1]-b[k][1]) for k in a))

def hashes(root):
 return {line.split()[1]:line.split()[0] for line in (root/'stats.sha256').read_text().splitlines()}
a,b=map(hashes,[left,right])
assert len(a)==32 and a.keys()==b.keys()
print("Identical decompressed per-distance files",sum(a[k]==b[k] for k in a),"of",len(a))
