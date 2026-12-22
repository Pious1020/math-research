// sep.c -- weighted cube separation for projective d-cubes in Z_m (m <= 1024).
// Given element weights w[0..m-1] (w[0] is ignored: sum 0 is forbidden, i.e. treated as weight >= 1),
// find multisets {x1,...,xd} whose set of nonempty index-subset sums S has sum_{y in S} w[y] < thr.
// x1 ranges over 'first' (an explicit list, e.g. divisors of m when w is unit-invariant), x2<=...<=xd over 1..m-1.
// Keeps up to K cubes of smallest weight (threshold tightens once K found). Node limit maxnodes (<=0: none).
// Returns number found; status[0]=1 if aborted by node limit.
#include <stdint.h>
#include <string.h>
#define WMAX 16
typedef struct { uint64_t w[WMAX]; } bs;
static int M, D, NW;
static const double *WT;
static double thr;
static int K, nfound;
static int *OUTG; static double *OUTW;
static long nodes, maxnodes; static int aborted;
static int gen[16];

static inline int getb(const bs *a, int i){ return (a->w[i>>6] >> (i&63)) & 1; }
static inline void setb(bs *a, int i){ a->w[i>>6] |= 1ULL << (i&63); }
static void rot(const bs *a, int s, bs *r){ // r[(i+s)%M] = a[i]
  memset(r, 0, sizeof(bs));
  for(int wi = 0; wi < NW; wi++){ uint64_t v = a->w[wi]; while(v){ int b = __builtin_ctzll(v); v &= v-1;
      int i = wi*64 + b; int j = i + s; if(j >= M) j -= M; r->w[j>>6] |= 1ULL << (j&63);} }
}
static void record(double wt){
  // insert into list sorted by weight (ascending), keep K
  int pos = nfound;
  if(nfound == K){ if(wt >= OUTW[K-1]) return; pos = K-1; }
  else nfound++;
  while(pos > 0 && OUTW[pos-1] > wt){ OUTW[pos] = OUTW[pos-1]; memcpy(OUTG + pos*D, OUTG + (pos-1)*D, D*sizeof(int)); pos--; }
  OUTW[pos] = wt; memcpy(OUTG + pos*D, gen, D*sizeof(int));
  if(nfound == K && OUTW[K-1] < thr) thr = OUTW[K-1];
}
static void dfs(int depth, const bs *S, double wt, int lo){
  if(aborted) return;
  if(depth == D){ record(wt); return; }
  for(int x = lo; x < M; x++){
    if(maxnodes > 0 && ++nodes > maxnodes){ aborted = 1; return; }
    bs R; rot(S, x, &R);
    if(getb(&R, 0)) continue;                       // a nonempty sum equals 0
    double nw = wt; int ok = 1;
    for(int wi = 0; wi < NW && ok; wi++){ uint64_t v = R.w[wi] & ~S->w[wi]; while(v){ int b = __builtin_ctzll(v); v &= v-1;
        nw += WT[wi*64+b]; if(nw >= thr){ ok = 0; break; } } }
    if(!ok) continue;
    bs T; for(int wi = 0; wi < NW; wi++) T.w[wi] = S->w[wi] | R.w[wi];
    gen[depth] = x;
    dfs(depth+1, &T, nw, x);
  }
}
int separate(int m, int d, const double *w, const int *first, int nfirst, double threshold,
             int k, int *outg, double *outw, long maxn, int *status){
  M = m; D = d; NW = (m + 63) / 64; WT = w; thr = threshold; K = k; nfound = 0;
  OUTG = outg; OUTW = outw; nodes = 0; maxnodes = maxn; aborted = 0;
  bs S; memset(&S, 0, sizeof S); setb(&S, 0);
  for(int f = 0; f < nfirst && !aborted; f++){
    int x = first[f]; if(x == 0) continue;
    bs R; rot(&S, x, &R);
    double nw = w[x]; if(nw >= thr) continue;
    bs T; for(int wi = 0; wi < NW; wi++) T.w[wi] = S.w[wi] | R.w[wi];
    gen[0] = x;
    dfs(1, &T, nw, 1);
  }
  status[0] = aborted; status[1] = (int)(nodes > 2147483647L ? 2147483647L : nodes);
  return nfound;
}
