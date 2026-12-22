/* Exact checker for a candidate set A6 of allowed 6-vertex 4-HT types.
   Reads lines "lo hi" (hex; bit t = type t allowed). For each: tests
   (a) one-point amalgamation over every 5-vertex base whose type is in the shadow,
   (b) every allowed 6-type has a 7-vertex one-point extension with all 6-subsets allowed.
   Prints failures with a greedy hitting set R (sound learned clause: not t1 or not t2 or OR R), then END. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static int idx4[8][128], sub4[8][40], nsub[8];
static void init_subsets(void){ for(int k=4;k<=7;k++){int cnt=0;
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++)for(int d=c+1;d<k;d++){int m=(1<<a)|(1<<b)|(1<<c)|(1<<d); idx4[k][m]=cnt; sub4[k][cnt]=m; cnt++;} nsub[k]=cnt;}}
static inline int inv4(int a,int b,int c,int d){return (a>b)+(a>c)+(a>d)+(b>c)+(b>d)+(c>d);}
static inline int omega(uint64_t code,int k,int a,int b,int c,int d){int m=(1<<a)|(1<<b)|(1<<c)|(1<<d); return (int)((code>>idx4[k][m])&1)^(inv4(a,b,c,d)&1);}
static int perms6[720][6],np6=0,perms5[120][6],np5=0;
static void genperm(int *p,int n,int k,int (*out)[6],int *cnt){ if(k==n){memcpy(out[*cnt],p,sizeof(int)*6);(*cnt)++;return;}
  for(int i=k;i<n;i++){int t=p[k];p[k]=p[i];p[i]=t;genperm(p,n,k+1,out,cnt);t=p[k];p[k]=p[i];p[i]=t;}}
static int type6[32768], ntypes=0; static uint16_t trep[128];
static int type5_of(uint64_t c){int ones=0; for(int i=0;i<5;i++){int m=31&~(1<<i); ones+=((c>>idx4[5][m])&1)^(i&1);} return ones<5-ones?ones:5-ones;}
static uint64_t restrict_code(uint64_t code,int k,int keep,int newk){int map[8],j=0; for(int v=0;v<k;v++) map[v]=(keep>>v&1)?j++:-1;
  uint64_t out=0; for(int i=0;i<nsub[k];i++){int m=sub4[k][i]; if((m&keep)!=m) continue; int m2=0; for(int v=0;v<k;v++) if(m>>v&1) m2|=1<<map[v]; if(code>>i&1) out|=1ULL<<idx4[newk][m2];} return out;}
static int sub5t[128][6];
/* 5-base tables */
static uint16_t E1a[3][5][1024],E2a[3][5][1024],Ca[3][5][1024],PAa[3][5]; static int tB[3][1024], isrep[3][1024], Arep[3];
/* ext tables */
static uint16_t XL[128][6][1024],XH[128][6][1024],PB[128][6];
static void greedy(int nsets, uint8_t (*sets)[8], int *setsz, int *R, int *nR){
  static char alive[1<<20]; memset(alive,1,nsets); int left=nsets; *nR=0;
  while(left>0){ int cnt[128]={0}; for(int i=0;i<nsets;i++) if(alive[i]) for(int j=0;j<setsz[i];j++) cnt[sets[i][j]]++;
    int best=-1; for(int t=0;t<128;t++) if(best<0||cnt[t]>cnt[best]) best=t; R[(*nR)++]=best;
    for(int i=0;i<nsets;i++) if(alive[i]) for(int j=0;j<setsz[i];j++) if(sets[i][j]==best){alive[i]=0;left--;break;} } }
int main(void){
  init_subsets(); {int p[6]={0,1,2,3,4,5}; genperm(p,6,0,perms6,&np6);} {int p[6]={0,1,2,3,4,5}; genperm(p,5,0,perms5,&np5);} 
  static int ptgt[720][15],ppar[720][15];
  for(int s=0;s<np6;s++) for(int i=0;i<15;i++){int m=sub4[6][i],v[4],j=0; for(int x=0;x<6;x++) if(m>>x&1) v[j++]=x; int a=perms6[s][v[0]],b=perms6[s][v[1]],c=perms6[s][v[2]],d=perms6[s][v[3]]; ptgt[s][i]=idx4[6][(1<<a)|(1<<b)|(1<<c)|(1<<d)]; ppar[s][i]=inv4(a,b,c,d)&1;}
  static int canon[32768],seen[32768]; memset(seen,-1,sizeof seen);
  for(int code=0;code<32768;code++){int best=1<<20; for(int s=0;s<np6;s++){int nc=0; for(int i=0;i<15;i++) nc|=(((code>>ptgt[s][i])&1)^ppar[s][i])<<i; if(nc<best) best=nc;} canon[code]=best;}
  for(int code=0;code<32768;code++){int c=canon[code]; if(seen[c]<0){seen[c]=ntypes; trep[ntypes++]=c;}} for(int code=0;code<32768;code++) type6[code]=seen[canon[code]];
  for(int t=0;t<ntypes;t++) for(int j=0;j<6;j++) sub5t[t][j]=type5_of(restrict_code(trep[t],6,63&~(1<<j),5));
  int M35[10],P5[10]; {int j=0; for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=b+1;c<5;c++) M35[j++]=(1<<a)|(1<<b)|(1<<c); j=0; for(int a=0;a<5;a++)for(int b=a+1;b<5;b++) P5[j++]=(1<<a)|(1<<b);} 
  for(int d=0;d<3;d++){ int A=-1; for(int c=0;c<32;c++) if(type5_of(c)==d){A=c;break;} Arep[d]=A;
    uint64_t A7=0; for(int i=0;i<nsub[5];i++) if(A>>i&1) A7|=1ULL<<idx4[7][sub4[5][i]];
    for(int a=0;a<5;a++){int keep=127&~(1<<a); PAa[d][a]=restrict_code(A7,7,keep,6);
      for(int e=0;e<1024;e++){uint64_t x1=0,x2=0,xc=0; for(int j=0;j<10;j++) if(e>>j&1){x1|=1ULL<<idx4[7][M35[j]|32]; x2|=1ULL<<idx4[7][M35[j]|64]; xc|=1ULL<<idx4[7][P5[j]|96];}
        E1a[d][a][e]=restrict_code(x1,7,keep,6); E2a[d][a][e]=restrict_code(x2,7,keep,6); Ca[d][a][e]=restrict_code(xc,7,keep,6);} }
    uint64_t base6=0; for(int i=0;i<nsub[5];i++) if(A>>i&1) base6|=1ULL<<idx4[6][sub4[5][i]];
    int autos[120],na=0; for(int s=0;s<np5;s++){uint64_t nc=0; for(int i=0;i<nsub[5];i++){int m=sub4[5][i],v[4],j=0; for(int x=0;x<5;x++) if(m>>x&1) v[j++]=x; nc|=(uint64_t)omega(A,5,perms5[s][v[0]],perms5[s][v[1]],perms5[s][v[2]],perms5[s][v[3]])<<i;} if(nc==(uint64_t)A) autos[na++]=s;}
    for(int e=0;e<1024;e++){uint64_t c6=base6; for(int j=0;j<10;j++) if(e>>j&1) c6|=1ULL<<idx4[6][M35[j]|32]; tB[d][e]=type6[c6]; int rep=e;
      for(int q=0;q<na;q++){int pf[6]; for(int x=0;x<5;x++) pf[x]=perms5[autos[q]][x]; pf[5]=5; int ne=0; for(int j=0;j<10;j++){int m=M35[j]|32,v[4],jj=0; for(int x=0;x<6;x++) if(m>>x&1) v[jj++]=x; if(omega(c6,6,pf[v[0]],pf[v[1]],pf[v[2]],pf[v[3]])) ne|=1<<j;} if(ne<rep) rep=ne;}
      isrep[d][e]=(rep==e);} }
  {int M3[20],j=0; for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++) M3[j++]=(1<<a)|(1<<b)|(1<<c);
   for(int t=0;t<ntypes;t++){uint64_t B7=0; for(int i=0;i<15;i++) if(trep[t]>>i&1) B7|=1ULL<<idx4[7][sub4[6][i]];
     for(int a=0;a<6;a++){int keep=127&~(1<<a); PB[t][a]=restrict_code(B7,7,keep,6);
       for(int e=0;e<1024;e++){uint64_t xl=0,xh=0; for(int q=0;q<10;q++) if(e>>q&1){xl|=1ULL<<idx4[7][M3[q]|64]; xh|=1ULL<<idx4[7][M3[q+10]|64];}
         XL[t][a][e]=restrict_code(xl,7,keep,6); XH[t][a][e]=restrict_code(xh,7,keep,6);} } } }
  fprintf(stdout,"READY %d\n",ntypes); fflush(stdout);
  static uint8_t sets[1<<20][8]; static int setsz[1<<20]; int R[128],nR;
  char line[256]; unsigned long long lo,hi; int cap=150;
  while(fgets(line,sizeof line,stdin)){ if(sscanf(line,"%llx %llx",&lo,&hi)!=2) break; u128 Am=((u128)hi<<64)|lo; 
    int y[3]={0,0,0}; for(int t=0;t<ntypes;t++) if((Am>>t)&1) for(int j=0;j<6;j++) y[sub5t[t][j]]=1;
    int nfail=0;
    for(int d=0;d<3&&nfail<cap;d++){ if(!y[d]) continue;
      for(int e1=0;e1<1024&&nfail<cap;e1++){ if(!isrep[d][e1]||!((Am>>tB[d][e1])&1)) continue;
        for(int e2=0;e2<1024&&nfail<cap;e2++){ if(e2==e1||!((Am>>tB[d][e2])&1)) continue;
          int ok=0; for(int c=0;c<1024;c++){int good=1; for(int a=0;a<5;a++){int t=type6[PAa[d][a]|E1a[d][a][e1]|E2a[d][a][e2]|Ca[d][a][c]]; if(!((Am>>t)&1)){good=0;break;}} if(good){ok=1;break;}}
          if(ok) continue;
          for(int c=0;c<1024;c++){setsz[c]=0; for(int a=0;a<5;a++){int t=type6[PAa[d][a]|E1a[d][a][e1]|E2a[d][a][e2]|Ca[d][a][c]]; if(!((Am>>t)&1)){int dup=0; for(int q=0;q<setsz[c];q++) if(sets[c][q]==t) dup=1; if(!dup) sets[c][setsz[c]++]=t;}}}
          greedy(1024,sets,setsz,R,&nR); printf("F5 %d %d %d %d %d |",d,e1,e2,tB[d][e1],tB[d][e2]); for(int i=0;i<nR;i++) printf(" %d",R[i]); printf("\n"); nfail++; } } }
    for(int t=0;t<ntypes&&nfail==0;t++){ if(!((Am>>t)&1)) continue; int ok=0;
      for(int e=0;e<(1<<20);e++){int good=1; for(int a=0;a<6;a++){int s=type6[PB[t][a]|XL[t][a][e&1023]|XH[t][a][e>>10]]; if(!((Am>>s)&1)){good=0;break;}} if(good){ok=1;break;}}
      if(ok) continue;
      for(int e=0;e<(1<<20);e++){setsz[e]=0; for(int a=0;a<6;a++){int s=type6[PB[t][a]|XL[t][a][e&1023]|XH[t][a][e>>10]]; if(!((Am>>s)&1)){int dup=0; for(int q=0;q<setsz[e];q++) if(sets[e][q]==s) dup=1; if(!dup) sets[e][setsz[e]++]=s;}}}
      greedy(1<<20,sets,setsz,R,&nR); printf("FE %d |",t); for(int i=0;i<nR;i++) printf(" %d",R[i]); printf("\n"); nfail++; }
    printf("END %d\n",nfail); fflush(stdout); }
  return 0; }
