/* Exact enumeration for 4-hypertournaments: 6-vertex types, pair-cancelling flags,
   and one-point amalgamation constraints over bases of size 3,4,5 plus 7-vertex
   extension constraints. Output consumed by sat6.py.
   Encoding: k-vertex structure on {0..k-1}; bit i of code = omega(sorted i-th 4-subset, lex order). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int idx4[8][128], sub4[8][40], nsub[8];
static void init_subsets(void){
  for(int k=4;k<=7;k++){int cnt=0;
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++)for(int d=c+1;d<k;d++){
      int m=(1<<a)|(1<<b)|(1<<c)|(1<<d); idx4[k][m]=cnt; sub4[k][cnt]=m; cnt++;}
    nsub[k]=cnt;}
}
static inline int inv4(int a,int b,int c,int d){return (a>b)+(a>c)+(a>d)+(b>c)+(b>d)+(c>d);}
static inline int omega(uint64_t code,int k,int a,int b,int c,int d){
  int m=(1<<a)|(1<<b)|(1<<c)|(1<<d); return (int)((code>>idx4[k][m])&1)^(inv4(a,b,c,d)&1);}
static int perms6[720][6], np6=0, perms5[120][5], np5=0;
static void genperm(int *p,int n,int k,int (*out)[6],int *cnt,int width){
  if(k==n){memcpy(out[*cnt],p,sizeof(int)*width);(*cnt)++;return;}
  for(int i=k;i<n;i++){int t=p[k];p[k]=p[i];p[i]=t;genperm(p,n,k+1,out,cnt,width);t=p[k];p[k]=p[i];p[i]=t;}
}
static int ptgt6[720][15], ppar6[720][15];
static uint16_t canon6[32768]; static int type6[32768]; static int ntypes=0; static uint16_t trep[256]; static int torb[256];
static int type5_of(uint64_t code5){ /* d-invariant of a 5-vertex 4-HT */
  int ones=0; for(int i=0;i<5;i++){int m=31&~(1<<i); int s=(code5>>idx4[5][m])&1; ones+= s^(i&1);} return ones<5-ones?ones:5-ones;}
static uint64_t restrict_code(uint64_t code,int k,int keepmask,int newk){ /* order-preserving relabel of subset */
  int map[8],j=0; for(int v=0;v<k;v++) if(keepmask>>v&1) map[v]=j++; else map[v]=-1;
  uint64_t out=0; for(int i=0;i<nsub[k];i++){int m=sub4[k][i]; if((m&keepmask)!=m) continue; int m2=0; for(int v=0;v<k;v++) if(m>>v&1) m2|=1<<map[v];
    if(code>>i&1) out|=1ULL<<idx4[newk][m2];} return out;}
static int pair_cancelling6(uint64_t code){
  for(int u=0;u<6;u++)for(int v=u+1;v<6;v++){int w[4],j=0; for(int x=0;x<6;x++) if(x!=u&&x!=v) w[j++]=x;
    int f[4][4]; for(int a=0;a<4;a++)for(int b=a+1;b<4;b++) f[a][b]=omega(code,6,u,v,w[a],w[b]);
    int cyc=0; for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)for(int c=b+1;c<4;c++) if(f[a][b]==f[b][c]&&f[a][c]!=f[a][b]) cyc=1;
    if(!cyc) return 0;} return 1;}
/* ---------- masks ---------- */
typedef unsigned __int128 u128;
static int cmpu128(const void*a,const void*b){u128 x=*(const u128*)a,y=*(const u128*)b; return x<y?-1:x>y;}
static int popc(u128 m){return __builtin_popcountll((uint64_t)m)+__builtin_popcountll((uint64_t)(m>>64));}
static int minimize(u128 *ms,int u){ /* sort unique then remove supersets (bucket by popcount) */
  qsort(ms,u,sizeof(u128),cmpu128); int w=0; for(int i=0;i<u;i++) if(w==0||ms[w-1]!=ms[i]) ms[w++]=ms[i]; u=w;
  u128 *tmp=malloc(sizeof(u128)*u); int t=0; int pcs[130]={0}; for(int i=0;i<u;i++) pcs[popc(ms[i])]++;
  int start[131]; start[0]=0; for(int p=0;p<130;p++) start[p+1]=start[p]+pcs[p];
  for(int i=0;i<u;i++) tmp[start[popc(ms[i])]++]=ms[i]; (void)t;
  int r=0; for(int i=0;i<u;i++){int dom=0; for(int j=0;j<r;j++) if((ms[j]&tmp[i])==ms[j]){dom=1;break;} if(!dom) ms[r++]=tmp[i];}
  free(tmp); return r;}
/* dedupe table of 64-bit hashes */
static uint64_t *HT; static size_t HTN=1<<24;
static int ht_insert(uint64_t h){ if(!HT){HT=calloc(HTN,8);} if(h==0)h=1; size_t i=h&(HTN-1); while(HT[i]){ if(HT[i]==h) return 0; i=(i+1)&(HTN-1);} HT[i]=h; return 1; }
static uint64_t hmix(uint64_t h,uint64_t x){ h^=x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2); return h*0xff51afd7ed558ccdULL; }
static void printmask(FILE*f,u128 m){ for(int t=0;t<128;t++) if((m>>t)&1) fprintf(f,"%d,",t); }
int main(int argc,char**argv){
  init_subsets();
  {int p[6]={0,1,2,3,4,5}; genperm(p,6,0,perms6,&np6,6);} 
  {int p[6]={0,1,2,3,4,5}; int (*tmp)[6]=malloc(sizeof(int)*6*120); int c=0; genperm(p,5,0,tmp,&c,6); for(int i=0;i<c;i++) for(int j=0;j<5;j++) perms5[i][j]=tmp[i][j]; np5=c; free(tmp);} 
  for(int s=0;s<np6;s++) for(int i=0;i<15;i++){int m=sub4[6][i],v[4],j=0; for(int x=0;x<6;x++) if(m>>x&1) v[j++]=x;
      int a=perms6[s][v[0]],b=perms6[s][v[1]],c=perms6[s][v[2]],d=perms6[s][v[3]]; ptgt6[s][i]=idx4[6][(1<<a)|(1<<b)|(1<<c)|(1<<d)]; ppar6[s][i]=inv4(a,b,c,d)&1;}
  for(int code=0;code<32768;code++){int best=1<<20; for(int s=0;s<np6;s++){int nc=0; for(int i=0;i<15;i++) nc|=(((code>>ptgt6[s][i])&1)^ppar6[s][i])<<i; if(nc<best) best=nc;} canon6[code]=best;}
  static int seen[32768]; memset(seen,-1,sizeof seen);
  for(int code=0;code<32768;code++){int c=canon6[code]; if(seen[c]<0){seen[c]=ntypes; trep[ntypes]=c; torb[ntypes]=0; ntypes++;} }
  for(int code=0;code<32768;code++){type6[code]=seen[canon6[code]]; torb[type6[code]]++;}
  fprintf(stderr,"6-vertex 4-HT types: %d\n",ntypes);
  FILE*ft=fopen("types6.txt","w");
  for(int t=0;t<ntypes;t++){uint64_t c=trep[t]; int s5[6]; for(int j=0;j<6;j++) s5[j]=type5_of(restrict_code(c,6,63&~(1<<j),5));
    fprintf(ft,"%d %d %d %d ",t,(int)c,torb[t],pair_cancelling6(c)); for(int j=0;j<6;j++) fprintf(ft,"%d",s5[j]); fprintf(ft,"\n");}
  fprintf(ft,"LIN %d %d\n",type6[0],type6[32767]); fclose(ft);
  /* ---------- 5-base one-point amalgamation diagrams ---------- */
  int Msub3_5[10]; {int j=0; for(int i=0;i<nsub[5];i++){} for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=b+1;c<5;c++) Msub3_5[j++]=(1<<a)|(1<<b)|(1<<c);} 
  int Pair5[10]; {int j=0; for(int a=0;a<5;a++)for(int b=a+1;b<5;b++) Pair5[j++]=(1<<a)|(1<<b);} 
  FILE*f5=fopen("cons5.txt","w");
  static uint16_t E1a[5][1024],E2a[5][1024],Ca[5][1024]; uint16_t PAa[5];
  static int tB[1024];
  for(int d=0; d<=2; d++){
    /* representative 5-vertex code with invariant d */
    int Arep=-1; for(int c=0;c<32;c++) if(type5_of(c)==d){Arep=c;break;}
    uint64_t A7=0; for(int i=0;i<nsub[5];i++) if(Arep>>i&1) A7|=1ULL<<idx4[7][sub4[5][i]];
    for(int a=0;a<5;a++){ int keep=127&~(1<<a);
      PAa[a]=(uint16_t)restrict_code(A7,7,keep,6);
      for(int e=0;e<1024;e++){uint64_t x1=0,x2=0,xc=0; for(int j=0;j<10;j++) if(e>>j&1){x1|=1ULL<<idx4[7][Msub3_5[j]|(1<<5)]; x2|=1ULL<<idx4[7][Msub3_5[j]|(1<<6)]; xc|=1ULL<<idx4[7][Pair5[j]|(1<<5)|(1<<6)];}
        E1a[a][e]=(uint16_t)restrict_code(x1,7,keep,6); E2a[a][e]=(uint16_t)restrict_code(x2,7,keep,6); Ca[a][e]=(uint16_t)restrict_code(xc,7,keep,6);} }
    /* types of one-point extensions B = A+b on {0..5} */
    for(int e=0;e<1024;e++){uint64_t c6=0; for(int i=0;i<nsub[5];i++) if(Arep>>i&1) c6|=1ULL<<idx4[6][sub4[5][i]]; for(int j=0;j<10;j++) if(e>>j&1) c6|=1ULL<<idx4[6][Msub3_5[j]|(1<<5)]; tB[e]=type6[c6];}
    /* automorphisms of A acting on extensions */
    int autos[120],na=0; for(int s=0;s<np5;s++){uint64_t nc=0; for(int i=0;i<nsub[5];i++){int m=sub4[5][i],v[4],j=0; for(int x=0;x<5;x++) if(m>>x&1) v[j++]=x; nc|=(uint64_t)omega(Arep,5,perms5[s][v[0]],perms5[s][v[1]],perms5[s][v[2]],perms5[s][v[3]])<<i;} if(nc==(uint64_t)Arep) autos[na++]=s;}
    static int orbrep[1024]; for(int e=0;e<1024;e++) orbrep[e]=e;
    for(int e=0;e<1024;e++){ uint64_t c6=0; for(int i=0;i<nsub[5];i++) if(Arep>>i&1) c6|=1ULL<<idx4[6][sub4[5][i]]; for(int j=0;j<10;j++) if(e>>j&1) c6|=1ULL<<idx4[6][Msub3_5[j]|(1<<5)];
      for(int q=0;q<na;q++){int s=autos[q]; int pf[6]; for(int x=0;x<5;x++) pf[x]=perms5[s][x]; pf[5]=5; int ne=0; for(int j=0;j<10;j++){int m=Msub3_5[j]|(1<<5),v[4],jj=0; for(int x=0;x<6;x++) if(m>>x&1) v[jj++]=x; if(omega(c6,6,pf[v[0]],pf[v[1]],pf[v[2]],pf[v[3]])) ne|=1<<j;} if(ne<orbrep[e]) orbrep[e]=ne;} }
    int nreps=0; for(int e=0;e<1024;e++) if(orbrep[e]==e) nreps++;
    fprintf(stderr,"base d=%d rep=%d |Aut|=%d ext-orbit reps=%d\n",d,Arep,na,nreps);
    u128 *ms=malloc(sizeof(u128)*1024);
    long ndiag=0;
    for(int e1=0;e1<1024;e1++){ if(orbrep[e1]!=e1) continue;
      for(int e2=0;e2<1024;e2++){ if(e2==e1) continue;
        int u=0; for(int c=0;c<1024;c++){u128 m=0; for(int a=0;a<5;a++) m|=((u128)1)<<type6[PAa[a]|E1a[a][e1]|E2a[a][e2]|Ca[a][c]]; ms[u++]=m;}
        int r=minimize(ms,u); int a1=tB[e1]<tB[e2]?tB[e1]:tB[e2], a2=tB[e1]<tB[e2]?tB[e2]:tB[e1];
        uint64_t h=hmix(hmix(5,a1),a2); for(int i=0;i<r;i++){h=hmix(h,(uint64_t)ms[i]); h=hmix(h,(uint64_t)(ms[i]>>64));}
        if(ht_insert(h)){ fprintf(f5,"%d %d %d %d %d |",d,e1,e2,a1,a2); for(int i=0;i<r;i++){fprintf(f5," "); printmask(f5,ms[i]);} fprintf(f5,"\n"); ndiag++; } }
    }
    free(ms); fprintf(stderr,"  diagrams written %ld\n",ndiag);
  }
  fclose(f5);
  /* ---------- 4-base diagrams: A={0..3} (code 0), b1=4,b2=5 ---------- */
  FILE*f4=fopen("cons4.txt","w");
  {int M3[4],j=0; for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)for(int c=b+1;c<4;c++) M3[j++]=(1<<a)|(1<<b)|(1<<c);
   int P4[6]; j=0; for(int a=0;a<4;a++)for(int b=a+1;b<4;b++) P4[j++]=(1<<a)|(1<<b);
   for(int e1=0;e1<16;e1++)for(int e2=0;e2<16;e2++){ if(e1==e2) continue;
     uint64_t c5a=0,c5b=0; for(int i=0;i<4;i++){ if(e1>>i&1) c5a|=1ULL<<idx4[5][M3[i]|(1<<4)]; if(e2>>i&1) c5b|=1ULL<<idx4[5][M3[i]|(1<<4)]; }
     int u1=type5_of(c5a),u2=type5_of(c5b);
     fprintf(f4,"%d %d |",u1,u2); int seenT[256]={0};
     for(int c=0;c<64;c++){uint64_t c6=0; for(int i=0;i<4;i++){ if(e1>>i&1) c6|=1ULL<<idx4[6][M3[i]|(1<<4)]; if(e2>>i&1) c6|=1ULL<<idx4[6][M3[i]|(1<<5)]; } for(int i=0;i<6;i++) if(c>>i&1) c6|=1ULL<<idx4[6][P4[i]|(1<<4)|(1<<5)];
       int t=type6[c6]; if(!seenT[t]){seenT[t]=1; fprintf(f4," %d",t);} }
     fprintf(f4,"\n"); } }
  fclose(f4);
  /* ---------- 3-base diagrams: A={0,1,2}, b1=3,b2=4 ---------- */
  FILE*f3=fopen("cons3.txt","w");
  for(int e1=0;e1<2;e1++)for(int e2=0;e2<2;e2++){ if(e1==e2) continue; fprintf(f3,"x |"); int seenU[3]={0};
    for(int c=0;c<8;c++){uint64_t c5=0; if(e1) c5|=1ULL<<idx4[5][7|8]; if(e2) c5|=1ULL<<idx4[5][7|16]; int P[3]={3,5,6}; for(int i=0;i<3;i++) if(c>>i&1) c5|=1ULL<<idx4[5][P[i]|8|16]; int U=type5_of(c5); if(!seenU[U]){seenU[U]=1; fprintf(f3," %d",U);} }
    fprintf(f3,"\n"); }
  fclose(f3);
  /* ---------- extension constraints: every allowed 6-type has a one-point extension ---------- */
  FILE*fe=fopen("ext6.txt","w");
  {int M3[20],j=0; for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++) M3[j++]=(1<<a)|(1<<b)|(1<<c);
   static uint16_t XL[6][1024],XH[6][1024]; uint16_t PB[6];
   u128 *ms=malloc(sizeof(u128)*(1<<20));
   for(int t=0;t<ntypes;t++){ uint64_t B7=0; for(int i=0;i<15;i++) if(trep[t]>>i&1) B7|=1ULL<<idx4[7][sub4[6][i]];
     for(int a=0;a<6;a++){int keep=127&~(1<<a); PB[a]=(uint16_t)restrict_code(B7,7,keep,6);
       for(int e=0;e<1024;e++){uint64_t xl=0,xh=0; for(int q=0;q<10;q++){ if(e>>q&1){ xl|=1ULL<<idx4[7][M3[q]|(1<<6)]; xh|=1ULL<<idx4[7][M3[q+10]|(1<<6)]; } }
         XL[a][e]=(uint16_t)restrict_code(xl,7,keep,6); XH[a][e]=(uint16_t)restrict_code(xh,7,keep,6);} }
     int u=0; for(int e=0;e<(1<<20);e++){u128 m=0; for(int a=0;a<6;a++) m|=((u128)1)<<type6[PB[a]|XL[a][e&1023]|XH[a][e>>10]]; ms[u++]=m;}
     int r=minimize(ms,u); fprintf(fe,"%d |",t); for(int i=0;i<r;i++){fprintf(fe," "); printmask(fe,ms[i]);} fprintf(fe,"\n"); }
   free(ms);}
  fclose(fe);
  return 0;
}
