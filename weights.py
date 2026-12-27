"""Run beside blocks.tsv after extracting the version 1.0.0 validation archive."""
import csv
def load(name):
 with open(name) as f:
  return [(g,int(b),int(n),float(p),float(o)) for g,b,k,n,p,o,_ in csv.reader(f,delimiter='\t') if int(k)>=20 and g in ['AMR','EAS']]
allpairs=load('blocks.tsv')
shared=load('bilateral/blocks.tsv')
def evaluate(width,j):
 def total(rows,g):
  a=[r[2:] for r in rows if r[0]==g and r[1]//width!=j]
  return [sum(x) for x in zip(*a)]
 def group(g):
  n,p,o=total(allpairs,g)
  k,s,t=total(shared,g)
  return k/n,s/k,(p-s)/(n-k),t/k,(o-t)/(n-k),p/n,o/n
 a,b=map(group,('AMR','EAS'))
 x,y=a[0],b[0]
 d=[i-k for i,k in zip(a,b)]
 m=(x+y)/2
 w=(x-y)*sum((g[3]-g[1])-(g[4]-g[2]) for g in (a,b))/2
 u=m*(d[3]-d[1])+(1-m)*(d[4]-d[2])
 assert abs(w+u-(d[6]-d[5]))<1e-12
 return [width,j,x,y,*d[1:],w,u,(b[6]-a[4])/(a[3]-a[4])]
rows=[evaluate(1,-1)]+[evaluate(width,j) for width in [1,2,5] for j in sorted(set(b//width for g,b,*_ in allpairs))]
with open('weights.csv','w') as f:
 w=csv.writer(f)
 w.writerow('Mb omitted AMR_weight EAS_weight phased_shared phased_exclusive ordered_shared ordered_exclusive phased_all ordered_all composition within critical_AMR_weight'.split())
 w.writerows(rows)
print(rows[0])
print(len(rows)-1,[(round(min(z),7),round(max(z),7)) for z in list(zip(*rows[1:]))[4:]])
