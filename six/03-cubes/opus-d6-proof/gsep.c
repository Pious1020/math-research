// gsep.c -- separation for the GRADED cube problem on Z_P (all grades 1).
// A cube is u_1..u_d in Z_P; its "elements" are the distinct pairs (u_I, |I|), I nonempty.
// weight = sum over distinct pairs of w[|I|*P + u_I].  Pair (0,0) is the empty sum (not counted).
// Finds up to K cubes with weight < thr.  u_1 ranges over 'first', u_2<=...<=u_d over 0..P-1.
#include <stdint.h>
#include <string.h>
#define MAXB 8192
static int P, D, NB;
static const double *WT; static double thr; static int K, nfound;
static int *OUTG; static double *OUTW; static long nodes, maxnodes; static int aborted;
static int gen[16];
typedef struct { uint64_t w[MAXB/64]; } bs;
static int NW;
static void record(double wt){
  int pos = nfound;
  if(nfound == K){ if(wt >= OUTW[K-1]) return; pos = K-1; } else nfound++;
  while(pos > 0 && OUTW[pos-1] > wt){ OUTW[pos] = OUTW[pos-1]; memcpy(OUTG+pos*D, OUTG+(pos-1)*D, D*sizeof(int)); pos--; }
  OUTW[pos] = wt; memcpy(OUTG+pos*D, gen, D*sizeof(int));
  if(nfound == K && OUTW[K-1] < thr) thr = OUTW[K-1];
}
static void dfs(int depth, const bs *S, double wt, int lo){
  if(aborted) return;
  if(depth == D){ record(wt); return; }
  for(int u = lo; u < P; u++){
    if(maxnodes > 0 && ++nodes > maxnodes){ aborted = 1; return; }
    bs T = *S; double nw = wt; int ok = 1;
    // shift: each pair (v,k) in S (k < depth+1) produces (v+u, k+1)
    for(int k = depth; k >= 0 && ok; k--){
      for(int v = 0; v < P; v++){
        int b = k*P + v; if(!((S->w[b>>6] >> (b&63)) & 1)) continue;
        int v2 = v + u; if(v2 >= P) v2 -= P; int b2 = (k+1)*P + v2;
        if((T.w[b2>>6] >> (b2&63)) & 1) continue;
        T.w[b2>>6] |= 1ULL << (b2&63); nw += WT[b2]; if(nw >= thr){ ok = 0; break; }
      }
    }
    if(!ok) continue;
    gen[depth] = u; dfs(depth+1, &T, nw, u);
  }
}
int gseparate(int p, int d, const double *w, const int *first, int nfirst, double threshold, int k,
              int *outg, double *outw, long maxn, int *status){
  P = p; D = d; NB = (d+1)*p; NW = (NB+63)/64; WT = w; thr = threshold; K = k; nfound = 0;
  OUTG = outg; OUTW = outw; nodes = 0; maxnodes = maxn; aborted = 0;
  if(NB > MAXB) return -1;
  for(int f = 0; f < nfirst && !aborted; f++){
    bs S; memset(&S, 0, sizeof S); S.w[0] = 1;   // pair (0,0)
    int u = first[f]; int b = P + u; S.w[b>>6] |= 1ULL << (b&63);
    double nw = w[b]; if(nw >= thr) continue;
    gen[0] = u; dfs(1, &S, nw, 0);
  }
  status[0] = aborted; status[1] = (int)(nodes > 2147483647L ? 2147483647L : nodes);
  return nfound;
}
