// cubes.c -- exact tests for Meng's Conjecture 2 (projective d-cube-free subsets of Z_N).
//
// Convention (a): cubes Sigma*(S) for multisets S of size d from Z_N (0 allowed), so 0 is never in a
// d-cube-free set.  B = complement of A must hit every projective d-cube.  0 in B always.
// We enumerate all zero-sum-free multisets S (others contain 0, already hit) and store cube masks.
//
// usage: cubes N d mode budget [maxsol]
//   mode 0: hypergraph = all projective d-cubes (Conjecture 2)
//   mode 1: hypergraph = diagonal sets {x,2x,...,(d-1)x}, x != 0, plus {0}  (Conjecture 3)
//   mode 3: cubes plus diagonal (d-1)-sets (Meng case split: any B with |B|<N/d must hit these too)
//   mode 2: hypergraph = all projective d-cubes, but only those with <= 2 distinct generators
// Searches for hitting sets B (containing 0) with |B| <= budget.  Prints them (up to maxsol).
// Conjecture 2 for (N,d) <=> no hitting set with |B| <= N/d - 1  (mode 0).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned __int128 u128;
static int N, d, mode;
static u128 FULL;
static u128 *cubes; static long ncubes = 0, capc = 0;
// hash set for dedupe
static u128 *htab; static char *hused; static long hcap;

static inline int popc(u128 m){ return __builtin_popcountll((uint64_t)m) + __builtin_popcountll((uint64_t)(m>>64)); }
static inline u128 rot(u128 m, int a){ if(a==0) return m; return ((m<<a) | (m>>(N-a))) & FULL; }
static inline u128 bit(int x){ return ((u128)1)<<x; }

static void hinsert(u128 m){
  uint64_t h = (uint64_t)(m ^ (m>>64)) * 0x9E3779B97F4A7C15ULL; long i = (long)(h % (uint64_t)hcap);
  while(hused[i]){ if(htab[i]==m) return; i++; if(i==hcap) i=0; }
  hused[i]=1; htab[i]=m; if(ncubes > hcap/10*7){ fprintf(stderr,"hash full\n"); exit(2);} 
  if(ncubes==capc){ capc = capc? 2*capc : 1<<16; cubes = realloc(cubes, capc*sizeof(u128)); }
  cubes[ncubes++] = m;
}

static int ngen;
static u128 Dmask[128]; static int Dok[128];
static int containsdiag(u128 P){
  for(int x=1;x<N;x++) if(((P>>x)&1) && Dok[x] && ((Dmask[x] & ~P)==0)) return 1;
  return 0;
}
// enumerate nondecreasing a_1<=...<=a_d in [1,N-1], Q = full subset-sum set incl. empty sum
static void enumc(int k, int start, u128 Q, int last, int distinct){
  if(k==d){ hinsert(Q & ~bit(0)); return; }
  for(int a=start; a<N; a++){
    int dist = distinct + (a!=last);
    if(mode==2 && dist>2) continue;
    // zero-sum-free check: -a must not be in Q
    int na = (N-a)%N;
    if((Q>>na)&1) continue;
    u128 Q2 = Q | rot(Q,a);
    if(mode==3 && containsdiag(Q2 & ~bit(0))) continue; // superset of a diagonal set: redundant
    enumc(k+1, a, Q2, a, dist);
  }
}

static int cmpc(const void*x, const void*y){ int a=popc(*(u128*)x), b=popc(*(u128*)y); return a-b; }

static int budget, maxsol; static long nsol=0, nodes=0;
static int Bset[200]; static int nb=0;

static void search(u128 B, u128 F){
  nodes++;
  // find unhit cube with minimal |C \ F|
  long best=-1; int bestsz = 1<<30;
  for(long i=0;i<ncubes;i++){
    u128 C = cubes[i];
    if(popc(C) >= bestsz) { if(best>=0) break; }
    if(C & B) continue;
    int s = popc(C & ~F);
    if(s < bestsz){ bestsz=s; best=i; if(s<=1) break; }
  }
  if(best<0){ // all hit
    nsol++;
    if(nsol<=maxsol){ printf("HIT |B|=%d :", popc(B)); for(int x=0;x<N;x++) if((B>>x)&1) printf(" %d",x); printf("\n"); }
    return;
  }
  if(popc(B) >= budget) return;
  if(bestsz==0) return;
  u128 C = cubes[best] & ~F; u128 F2 = F;
  for(int x=0;x<N;x++) if((C>>x)&1){
    search(B|bit(x), F2);
    F2 |= bit(x);
    if(nsol>=maxsol && maxsol>0) return;
  }
}

int main(int argc, char**argv){
  if(argc<5){ fprintf(stderr,"usage\n"); return 1; }
  N=atoi(argv[1]); d=atoi(argv[2]); mode=atoi(argv[3]); budget=atoi(argv[4]); maxsol = argc>5? atoi(argv[5]) : 1;
  if(N>128){ fprintf(stderr,"N<=128\n"); return 1; }
  FULL = (N==128)? ~(u128)0 : ((((u128)1)<<N)-1);
  hcap = 1<<24; htab = malloc(hcap*sizeof(u128)); hused = calloc(hcap,1);
  if(mode==3){ // cubes + diagonal sets {x,..,(d-1)x}: valid for Conj 2 by Meng's case split
    for(int x=1;x<N;x++){ u128 m=0; int ok=1; for(int j=1;j<=d-1;j++){ int y=(int)((long)j*x%N); if(y==0){ok=0;break;} m|=bit(y);} Dmask[x]=m; Dok[x]=ok; if(ok) hinsert(m); }
    enumc(0,1,bit(0),-1,0);
  } else if(mode==1){
    for(int x=1;x<N;x++){ u128 m=0; int ok=1; for(int j=1;j<=d-1;j++){ int y=(int)((long)j*x%N); if(y==0){ok=0;break;} m|=bit(y);} if(ok) hinsert(m); }
  } else {
    enumc(0,1,bit(0),-1,0);
  }
  qsort(cubes,ncubes,sizeof(u128),cmpc);
  fprintf(stderr,"N=%d d=%d mode=%d: %ld distinct sets, min size %d max size %d\n",N,d,mode,ncubes, ncubes?popc(cubes[0]):-1, ncubes?popc(cubes[ncubes-1]):-1);
  search(bit(0), 0);
  printf("N=%d d=%d mode=%d budget=%d: solutions found=%ld nodes=%ld\n",N,d,mode,budget,nsol,nodes);
  return 0;
}
