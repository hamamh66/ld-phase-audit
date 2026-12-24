/* Paired phase experiment. Independent implementation, no PopLDdecay2 code.
   stdin: phased biallelic VCF text. argv[1]: sample<TAB>group. argv[2]: MAF cut. argv[3]: max distance (bp).
   For each group and distance (1 kb classes) sums r2 from (i) phased haplotypes,
   (ii) major-allele-first ordering of the same genotypes, (iii) allele dosages. Also writes blocks.tsv: sums by 1 Mb block of the left site and 10 kb distance bin. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#define MG 8
#define MW 80
typedef struct{int pos;int c1,het,hom;uint64_t h1[MW],h2[MW];}S;
static char*line;static size_t cap;
int main(int ac,char**av){
 FILE*fd=fopen("components.tsv","w");
 fprintf(fd,"group\tpairs\tlinear\tsquare\tmeanV\n");
 FILE*fb=fopen("blocks.tsv","w");double maf=atof(av[2]);int md=atoi(av[3]);int K=md/1000+1;
 static char nm[5000][24],gr[5000][8];int nl=0;FILE*f=fopen(av[1],"r");
 while(fscanf(f,"%23s %7s",nm[nl],gr[nl])==2)nl++;fclose(f);
 char G[MG][8];int ng=0;static int gi[5000],ix[5000];int n[MG]={0};int ns=0;
 S*s[MG];int m[MG]={0};
 while(getline(&line,&cap,stdin)>0){
  if(line[0]=='#'&&line[1]=='#')continue;
  char*sv;char*t=strtok_r(line,"\t\n",&sv);
  if(line[0]=='#'){for(int i=0;i<8;i++)t=strtok_r(0,"\t\n",&sv);
   while((t=strtok_r(0,"\t\n",&sv))){int g=-1;for(int i=0;i<nl;i++)if(!strcmp(nm[i],t)){for(g=0;g<ng;g++)if(!strcmp(G[g],gr[i]))break;if(g==ng){strcpy(G[ng++],gr[i]);}break;}
    gi[ns]=g;if(g>=0)ix[ns]=n[g]++;ns++;}
   for(int g=0;g<ng;g++)s[g]=malloc(sizeof(S)*50001L);continue;}
  int pos=0;for(int i=1;i<9;i++){t=strtok_r(0,"\t\n",&sv);if(i==1)pos=atoi(t);}
  for(int g=0;g<ng;g++){S*x=&s[g][m[g]];memset(x,0,sizeof(S));x->pos=pos;}
  for(int i=0;i<ns;i++){t=strtok_r(0,"\t\n",&sv);int g=gi[i];if(g<0)continue;if(t[1]!='|'||(t[0]!='0'&&t[0]!='1')||(t[2]!='0'&&t[2]!='1')){fprintf(stderr,"bad GT\n");return 1;}
   S*x=&s[g][m[g]];uint64_t b=1ULL<<(ix[i]&63);int w=ix[i]>>6;if(t[0]=='1')x->h1[w]|=b;if(t[2]=='1')x->h2[w]|=b;}
  int keep=1;for(int g=0;g<ng;g++){S*x=&s[g][m[g]];int W=(n[g]+63)/64;int c=0;for(int w=0;w<W;w++)c+=__builtin_popcountll(x->h1[w])+__builtin_popcountll(x->h2[w]);
   if(c>n[g]){for(int w=0;w<W;w++){uint64_t k=~0ULL;if(w==W-1&&(n[g]&63))k=(1ULL<<(n[g]&63))-1;x->h1[w]=~x->h1[w]&k;x->h2[w]=~x->h2[w]&k;}c=2*n[g]-c;}
   int o=0;for(int w=0;w<W;w++)o+=__builtin_popcountll(x->h1[w]&x->h2[w]);
   x->c1=c;x->hom=o;x->het=c-2*o;
   if(c==0||(double)c/(2*n[g])<maf||(double)x->het/n[g]>0.88){keep=0;continue;}if(ac==4)m[g]++;} if(ac>4&&keep)for(int g=0;g<ng;g++)m[g]++;
 }
 printf("group\tn\tsites\tkb\tpairs\tphased\tordered\tdosage\tpos_pairs\tpos_ph\tpos_or\tneg_pairs\tneg_ph\tneg_or\tn_down\tmaxabs\n");
 for(int g=0;g<ng;g++){int W=(n[g]+63)/64;double N=2.0*n[g];
  double L=0,Q=0,U=0,T=0;static double bl[60][31][4];memset(bl,0,sizeof bl);double(*a)[13]=calloc(K,sizeof*a);
  for(int i=0;i<m[g];i++){S*x=&s[g][i];double p=x->c1/N;
   for(int j=i+1;j<m[g];j++){S*y=&s[g][j];int d=y->pos-x->pos;if(d>md)break;if(d==0)continue;
    int t11=0,oo=0,aa=0,oa=0,ao=0;
    for(int w=0;w<W;w++){uint64_t A=x->h1[w],B=x->h2[w],C=y->h1[w],D=y->h2[w],o1=A&B,o2=C&D,a1=A|B,a2=C|D;
     t11+=__builtin_popcountll(A&C)+__builtin_popcountll(B&D);oo+=__builtin_popcountll(o1&o2);aa+=__builtin_popcountll(a1&a2);oa+=__builtin_popcountll(o1&a2);ao+=__builtin_popcountll(a1&o2);}
    double q=y->c1/N,V=p*(1-p)*q*(1-q),Dt=t11/N-p*q,Do=(oo+aa)/N-p*q;
    if(d>200000){double delta=(oo+aa-t11)/N;L+=2*Dt*delta/V;Q+=delta*delta/V;U+=V;T++;}
    double rt=Dt*Dt/V,ro=Do*Do/V;
    double n1=n[g],mx=x->c1/n1,my=y->c1/n1,cv=(oo+aa+oa+ao)/n1-mx*my,vx=(x->het+4.0*x->hom)/n1-mx*mx,vy=(y->het+4.0*y->hom)/n1-my*my;
    double rd=(vx>0&&vy>0)?cv*cv/(vx*vy):0;
    {int B=x->pos/1000000,q1=(d-1)/10000;bl[B][q1][0]++;bl[B][q1][1]+=rt;bl[B][q1][2]+=ro;bl[B][q1][3]+=rd;}int k=(d-1)/1000;double*z=a[k];z[0]++;z[1]+=rt;z[2]+=ro;z[3]+=rd;
    if(t11*N>x->c1*y->c1){z[4]++;z[5]+=rt;z[6]+=ro;}else{z[7]++;z[8]+=rt;z[9]+=ro;}
    if(ro<rt-1e-12)z[10]++;if(fabs(ro-rt)>z[11])z[11]=fabs(ro-rt);
   }}
  for(int k=0;k<K;k++){double*z=a[k];if(!z[0])continue;printf("%s\t%d\t%d\t%d\t%.0f\t%.9g\t%.9g\t%.9g\t%.0f\t%.9g\t%.9g\t%.0f\t%.9g\t%.9g\t%.0f\t%.6f\n",G[g],n[g],m[g],k+1,z[0],z[1],z[2],z[3],z[4],z[5],z[6],z[7],z[8],z[9],z[10],z[11]);}
  fprintf(fd,"%s\t%.0f\t%.12g\t%.12g\t%.12g\n",G[g],T,L/T,Q/T,U/T);fprintf(stderr,"%s done sites=%d\n",G[g],m[g]);for(int B=0;B<60;B++)for(int q=0;q<30;q++)if(bl[B][q][0])fprintf(fb,"%s\t%d\t%d\t%.0f\t%.9g\t%.9g\t%.9g\n",G[g],B,q,bl[B][q][0],bl[B][q][1],bl[B][q][2],bl[B][q][3]);free(a);}fclose(fb);
}
