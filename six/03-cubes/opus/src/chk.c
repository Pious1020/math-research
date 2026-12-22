// chk.c: decide whether A = Z_m \ B contains a projective d-cube (multisets from Z_m, 0 allowed).
// DFS over nondecreasing generators, maintaining full subset-sum set Q (incl. empty sum); prune when a new sum leaves A.
// usage: chk m d b1 b2 ...   (prints CUBE + generators, or FREE)
#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
static int m,d; static u128 FULL, Amask; static int gen[64];
static inline u128 rot(u128 x,int a){ if(!a) return x; return ((x<<a)|(x>>(m-a)))&FULL; }
static int rec(int k,int start,u128 Q){
  if(k==d) return 1;
  for(int a=start;a<m;a++){
    u128 nw = rot(Q,a);            // sums of subsets containing the new generator
    if(nw & ~Amask) continue;      // some new subset sum outside A
    gen[k]=a;
    if(rec(k+1,a,Q|nw)) return 1;
  }
  return 0;
}
int main(int argc,char**argv){
  m=atoi(argv[1]); d=atoi(argv[2]); FULL=(m==128)?~(u128)0:((((u128)1)<<m)-1);
  Amask=FULL; for(int i=3;i<argc;i++) Amask &= ~(((u128)1)<<atoi(argv[i]));
  if(rec(0,0,(u128)1)){ printf("CUBE:"); for(int i=0;i<d;i++) printf(" %d",gen[i]); printf("\n"); }
  else printf("FREE\n");
  return 0;
}
