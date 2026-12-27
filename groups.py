"""H. Hamam. Compare AMR with EAS, EUR and SAS at 200 to 300 kb within shared and remaining pairs."""
import csv
FOLDER={'EAS':'bilateral','EUR':'pairs/EUR','SAS':'pairs/SAS'}
def load(name):
    with open(name) as f:
        return [(g,int(b),float(n),float(p),float(o)) for g,b,k,n,p,o,*_ in csv.reader(f,delimiter='\t') if int(k)>=20]
everything=load('blocks.tsv')
blocks=sorted({r[1] for r in everything})
def evaluate(group,shared,width,omit):
    def total(rows,g):
        return [sum(r[i] for r in rows if r[0]==g and r[1]//width!=omit) for i in (2,3,4)]
    s={}
    for g in ('AMR',group):
        t,c=total(everything,g),total(shared,g)
        r=[x-y for x,y in zip(t,c)]
        s[g]=[c[0]/t[0]]+[z[i]/z[0] for z in (c,r,t) for i in (1,2)]
    a,b=s['AMR'],s[group]
    tie=(b[6]-a[4])/(a[2]-a[4])
    return [group,width,omit,a[0],b[0]]+[x-y for x,y in zip(a[1:],b[1:])]+[tie]
rows=[]
for group,folder in FOLDER.items():
    shared=load(folder+'/blocks.tsv')
    rows.append(evaluate(group,shared,1,-1))
    rows+=[evaluate(group,shared,w,j) for w in (1,2,5) for j in sorted({b//w for b in blocks})]
with open('groups.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow('group Mb omitted AMR_weight group_weight phased_shared ordered_shared phased_remaining ordered_remaining phased_all ordered_all critical_AMR_weight'.split())
    w.writerows(r[:3]+[f'{x:.9f}' for x in r[3:]] for r in rows)
for group in FOLDER:
    r=[x for x in rows if x[0]==group]
    assert all(min(x[5:10])>0 and x[10]<0 for x in r)
    print(group,'weights %.4f %.4f'%tuple(r[0][3:5]),'contrasts',' '.join('%+.6f'%x for x in r[0][5:11]),'tie %.4f'%r[0][11],'deletions',len(r)-1,'smallest ordered within-category %+.6f'%min(min(x[6],x[8]) for x in r[1:]))
