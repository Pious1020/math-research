// brute.c -- independent exhaustive validation, no structural reductions.
// mode 0: all multisets of 12 elements of F_p, full CA (D=1), orbits under affine group x->ax+b. (any p)
// mode 1: trace-zero multisets, CA conditions k=D..11, restricted to first-nonzero-power-sum index j<=12-D; orbits under scaling. (p>=13)
#include "common.h"
static int mode,D; static int r[12];
static u64 total=0,orbits=0,orbsum=0;
static void emit(int osz,int stab){
  printf("SOL p=%d size=%d stab=%d R=",P,osz,stab); for(int i=0;i<12;i++)printf("%d%s",r[i],i<11?",":""); printf(" canon="); for(int i=0;i<12;i++)printf("%d%s",r[i],i<11?",":""); printf("\n"); }
static void test(void){
  if(mode==1){ int j=0; for(int i=2;i<=11;i++) if(psum(r,i)!=0){j=i;break;} if(j==0||j>12-D) return; }
  if(!ca_check(r,D)) return;
  total++;
  int canon[12]; memcpy(canon,r,sizeof canon); int stab=0;
  int amax=P-1, bmax=(mode==0)?P-1:0;
  for(int a=1;a<=amax;a++)for(int b=0;b<=bmax;b++){ int S[12]; for(int i=0;i<12;i++)S[i]=(a*r[i]+b)%P; sort12(S);
    int c=cmp12(S,r); if(c<0){ memcpy(canon,S,sizeof S); /*not rep*/ goto notrep; } }
  // r is minimal: count stabilizer
  for(int a=1;a<=amax;a++)for(int b=0;b<=bmax;b++){ int S[12]; for(int i=0;i<12;i++)S[i]=(a*r[i]+b)%P; sort12(S); if(cmp12(S,r)==0)stab++; }
  { int G=(P-1)*((mode==0)?P:1); int osz=G/stab; orbits++; orbsum+=osz; emit(osz,stab); }
  notrep:;
}
static void gen(int pos,int start,int sum){
  if(mode==0){ if(pos==12){ test(); return;} for(int x=start;x<P;x++){ r[pos]=x; gen(pos+1,x,0);} return; }
  if(pos==11){ int last=(P-sum%P)%P; if(last>=r[10]){ r[11]=last; test(); } return; }
  for(int x=start;x<P;x++){ r[pos]=x; gen(pos+1,x,sum+x); }
}
int main(int argc,char**argv){ mode=atoi(argv[1]); P=atoi(argv[2]); D=argc>3?atoi(argv[3]):1;
  if(mode==1){ // pos 0..10 free; handle pos==11 closure; pos starts 0
    gen(0,0,0);
  } else gen(0,0,0);
  printf("SUM mode=%d p=%d D=%d total_solutions=%llu orbits=%llu orbit_size_sum=%llu\n",mode,P,D,total,orbits,orbsum);
  return 0; }
