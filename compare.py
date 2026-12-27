import sys
import gzip, csv, glob
for panel in ('separate','bilateral','shared','EUR','SAS'):
 ref=list(csv.DictReader(open(('' if panel=='separate' else ('pairs/' if panel in ('EUR','SAS') else '')+panel+'/')+'distance_1kb.tsv'),delimiter='\t'))
 for mode in ('phased','ordered'):
  for g in sorted(set(x['group'] for x in ref)):
   name=panel+'.'+mode+'.'+g
   table=[[0,0.,0] for _ in range(301)]
   with gzip.open(name+'.stat.gz','rt') as f:
    for line in f:
     if not line.strip() or line.startswith('#'):continue
     x=line.split()
     b=table[(int(x[0])+999)//1000]
     b[0]+=int(x[-1]);b[1]+=float(x[3]);b[2]+=1
   errors=[];mismatches=0
   with open('evidence/'+sys.argv[1]+'/'+name+'.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['kb','pairs','ref_pairs','distances','sum','ref_sum','mean_error'])
    for x in ref:
     if x['group']!=g:continue
     k=int(x['kb']);n,s,d=table[k];r=int(x['pairs']);v=float(x[mode])
     err=s/n-v/r if n else float('nan')
     errors.append(abs(err));mismatches+=n!=r
     w.writerow([k,n,r,d,s,v,err])
   N=sum(t[0] for t in table[201:])
   print(name,'count_mismatches',mismatches,'max_abs',max(errors),'long_pairs',N,'mean',sum(t[1] for t in table[201:])/N)
