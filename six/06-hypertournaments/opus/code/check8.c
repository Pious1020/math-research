/* One-point amalgamation over 6-vertex bases (8-vertex amalgams), sampled diagrams, exact per diagram.
   Input lines "lo hi seed". For each allowed base type t0: list valid 7-vertex one-point extensions
   (all six new 6-subsets allowed); test pairs e1!=e2 (single-bit neighbours + random); a diagram fails
   if none of the 2^15 completions makes all 15 new 6-subsets allowed.
   Output "F8 t0 e1 e2 | S... | R..." with S = types of 6-subsets of B1,B2 (premises), R greedy hitting set. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int ITERS=400;
typedef unsigned __int128 u128;
static int idx4[9][256], sub4[9][80], nsub[9];
static void init_subsets(void){ for(int k=4;k<=8;k++){int cnt=0;
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++)for(int d=c+1;d<k;d++){int m=(1<<a)|(1<<b)|(1<<c)|(1<<d); idx4[k][m]=cnt; sub4[k][cnt]=m; cnt++;} nsub[k]=cnt;}}
static inline int inv4(int a,int b,int c,int d){return (a>b)+(a>c)+(a>d)+(b>c)+(b>d)+(c>d);}
static int perms6[720][6],np6=0;
static void genperm(int *p,int n,int k){ if(k==n){memcpy(perms6[np6++],p,sizeof(int)*6);return;} for(int i=k;i<n;i++){int t=p[k];p[k]=p[i];p[i]=t;genperm(p,n,k+1);t=p[k];p[k]=p[i];p[i]=t;}}
static int type6[32768], ntypes=0; static uint16_t trep[128];
static uint64_t rs(uint64_t code,int k,int keep,int newk){int map[9],j=0; for(int v=0;v<k;v++) map[v]=(keep>>v&1)?j++:-1;
  uint64_t out=0; for(int i=0;i<nsub[k];i++){int m=sub4[k][i]; if((m&keep)!=m) continue; int m2=0; for(int v=0;v<k;v++) if(m>>v&1) m2|=1<<map[v]; if(code>>i&1) out|=1ULL<<idx4[newk][m2];} return out;}
static uint64_t rng=88172645463325252ULL; static uint64_t xr(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
int main(void){
  init_subsets(); {int p[6]={0,1,2,3,4,5}; genperm(p,6,0);} 
  static int ptgt[720][15],ppar[720][15]; for(int s=0;s<np6;s++) for(int i=0;i<15;i++){int m=sub4[6][i],v[4],j=0; for(int x=0;x<6;x++) if(m>>x&1) v[j++]=x; int a=perms6[s][v[0]],b=perms6[s][v[1]],c=perms6[s][v[2]],d=perms6[s][v[3]]; ptgt[s][i]=idx4[6][(1<<a)|(1<<b)|(1<<c)|(1<<d)]; ppar[s][i]=inv4(a,b,c,d)&1;}
  static int canon[32768],seen[32768]; memset(seen,-1,sizeof seen);
  for(int code=0;code<32768;code++){int best=1<<20; for(int s=0;s<np6;s++){int nc=0; for(int i=0;i<15;i++) nc|=(((code>>ptgt[s][i])&1)^ppar[s][i])<<i; if(nc<best) best=nc;} canon[code]=best;}
  for(int code=0;code<32768;code++){int c=canon[code]; if(seen[c]<0){seen[c]=ntypes; trep[ntypes++]=c;}} for(int code=0;code<32768;code++) type6[code]=seen[canon[code]];
  /* 7-vertex ext tables (base {0..5}, new vertex 6): 6-subsets Y_a, a in base */
  int M3[20],j=0; for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++) M3[j++]=(1<<a)|(1<<b)|(1<<c);
  static uint16_t XL[6][1024],XH[6][1024];
  for(int a=0;a<6;a++){int keep=127&~(1<<a); for(int e=0;e<1024;e++){uint64_t xl=0,xh=0; for(int q=0;q<10;q++) if(e>>q&1){xl|=1ULL<<idx4[7][M3[q]|64]; xh|=1ULL<<idx4[7][M3[q+10]|64];} XL[a][e]=rs(xl,7,keep,6); XH[a][e]=rs(xh,7,keep,6);} }
  /* 8-vertex: base {0..5}, b1=6, b2=7. 6-subsets Q+{6,7}, Q 4-subset of base. */
  int Q[15]; for(int i=0;i<15;i++) Q[i]=sub4[6][i];
  int P2[15]; j=0; for(int a=0;a<6;a++)for(int b=a+1;b<6;b++) P2[j++]=(1<<a)|(1<<b);
  /* for each Q: base bit position, e1 bit positions (4), e2 (4), c (6) mapped into 6-set code */
  static uint16_t QB[15]; static int qe_src[15][4], qe_dst1[15][4], qe_dst2[15][4], qc_src[15][6], qc_dst[15][6];
  for(int qi=0;qi<15;qi++){int keep=Q[qi]|64|128; int map[8],jj=0; for(int v=0;v<8;v++) map[v]=(keep>>v&1)?jj++:-1;
    int n3=0,n2=0; for(int t=0;t<20;t++) if((M3[t]&Q[qi])==M3[t]){ int m1=0,m2=0; for(int v=0;v<6;v++) if(M3[t]>>v&1){m1|=1<<map[v];} m2=m1|(1<<map[7]); m1|=1<<map[6]; qe_src[qi][n3]=t; qe_dst1[qi][n3]=idx4[6][m1]; qe_dst2[qi][n3]=idx4[6][m2]; n3++; }
    for(int t=0;t<15;t++) if((P2[t]&Q[qi])==P2[t]){int m=0; for(int v=0;v<6;v++) if(P2[t]>>v&1) m|=1<<map[v]; m|=(1<<map[6])|(1<<map[7]); qc_src[qi][n2]=t; qc_dst[qi][n2]=idx4[6][m]; n2++;}
    { int m=0; for(int v=0;v<6;v++) if(Q[qi]>>v&1) m|=1<<map[v]; QB[qi]=idx4[6][m]; } }
  if(getenv("ITERS")) ITERS=atoi(getenv("ITERS")); printf("READY\n"); fflush(stdout);
  static int valid[1<<20]; char line[256]; unsigned long long lo,hi; unsigned long long seed;
  while(fgets(line,sizeof line,stdin)){ if(sscanf(line,"%llx %llx %llu",&lo,&hi,&seed)!=3) break; rng^=seed*2654435761ULL+1; u128 Am=((u128)hi<<64)|lo; int nfail=0;
    for(int t0=0;t0<ntypes&&nfail<20;t0++){ if(!((Am>>t0)&1)) continue; uint64_t base=trep[t0];
      uint16_t PB[6]; for(int a=0;a<6;a++) PB[a]=rs(rs(base,6,63,6)==base?({uint64_t B7=0; for(int i=0;i<15;i++) if(base>>i&1) B7|=1ULL<<idx4[7][sub4[6][i]]; B7;}):0,7,127&~(1<<a),6);
      int nv=0; for(int e=0;e<(1<<20);e++){int g=1; for(int a=0;a<6;a++){int s=type6[PB[a]|XL[a][e&1023]|XH[a][e>>10]]; if(!((Am>>s)&1)){g=0;break;}} if(g) valid[nv++]=e;}
      if(nv<2) continue;
      int tries=0;
      for(int it=0; it<ITERS && nfail<20; it++){ int e1=valid[xr()%nv], e2;
        if(it%2==0){ e2=e1^(1<<(xr()%20)); int ok=0; for(int a=0;a<6;a++){} /* validity check */ {int g=1; for(int a=0;a<6;a++){int s=type6[PB[a]|XL[a][e2&1023]|XH[a][e2>>10]]; if(!((Am>>s)&1)){g=0;break;}} ok=g;} if(!ok) continue; }
        else { e2=valid[xr()%nv]; if(e2==e1) continue; }
        tries++;
        /* precompute per-Q partial codes */
        uint16_t qpart[15]; for(int qi=0;qi<15;qi++){uint16_t c=0; if(base>>QB[qi]&1) c|=1<<QB[qi]; /* base bit of Q in 6-set: position QB */
            c=0; { /* base 4-set bit */ int bi=idx4[6][Q[qi]]; if(base>>bi&1) c|=1<<QB[qi]; }
            for(int k=0;k<4;k++){ int t=qe_src[qi][k]; if(e1>>t&1) c|=1<<qe_dst1[qi][k]; if(e2>>t&1) c|=1<<qe_dst2[qi][k]; }
            qpart[qi]=c; }
        int found=0; for(int c=0;c<32768&&!found;c++){int g=1; for(int qi=0;qi<15;qi++){uint16_t code=qpart[qi]; for(int k=0;k<6;k++) if(c>>qc_src[qi][k]&1) code|=1<<qc_dst[qi][k]; if(!((Am>>type6[code])&1)){g=0;break;}} if(g) found=1;}
        if(found) continue;
        /* failure: greedy hitting set over completions */
        static uint8_t bad[32768][16]; static int nb[32768]; static char alive[32768];
        for(int c=0;c<32768;c++){nb[c]=0; alive[c]=1; for(int qi=0;qi<15;qi++){uint16_t code=qpart[qi]; for(int k=0;k<6;k++) if(c>>qc_src[qi][k]&1) code|=1<<qc_dst[qi][k]; int s=type6[code]; if(!((Am>>s)&1)){int d=0; for(int q=0;q<nb[c];q++) if(bad[c][q]==s) d=1; if(!d) bad[c][nb[c]++]=s;}}}
        int R[128],nR=0,left=32768; while(left>0){int cnt[128]={0}; for(int c=0;c<32768;c++) if(alive[c]) for(int q=0;q<nb[c];q++) cnt[bad[c][q]]++; int best=0; for(int s=1;s<128;s++) if(cnt[s]>cnt[best]) best=s; R[nR++]=best; for(int c=0;c<32768;c++) if(alive[c]) for(int q=0;q<nb[c];q++) if(bad[c][q]==best){alive[c]=0;left--;break;}}
        int S[16],ns=0; S[ns++]=t0; for(int w=0;w<2;w++){int e=w?e2:e1; for(int a=0;a<6;a++){int s=type6[PB[a]|XL[a][e&1023]|XH[a][e>>10]]; int d=0; for(int q=0;q<ns;q++) if(S[q]==s) d=1; if(!d) S[ns++]=s;}}
        printf("F8 %d %d %d |",t0,e1,e2); for(int q=0;q<ns;q++) printf(" %d",S[q]); printf(" |"); for(int q=0;q<nR;q++) printf(" %d",R[q]); printf("\n"); nfail++; }
    }
    printf("END %d\n",nfail); fflush(stdout); }
  return 0; }
