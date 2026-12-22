// wcube.c -- weighted 6-cube finder: find generator tuples x (nondecreasing, in Z_m \ {0}) whose nonempty-sum set S(x)
// has total weight sum_{y in S} beta[y] < thr  (beta[0] must be >= thr so 0-sums are pruned).
// Used as separation oracle for the LP relaxation of the hitting-set problem (beta = fractional point).
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define W 16
typedef struct { uint64_t w[W]; } bs;
static int M, NW;
static double *BETA;
static bs FULLB;
static double *BETAE;   // per-element weights
static int maxout, nout; static long nodes, maxnodes; static int aborted;
static int (*OUTG)[8]; static double *OUTC;
static int path[8];
static double thrv;
static inline void shl(const bs *a, int s, bs *r){
  int ws = s >> 6, bsft = s & 63;
  for(int i = NW - 1; i >= 0; i--){
    uint64_t v = 0; int j = i - ws;
    if(j >= 0){ v = a->w[j] << bsft; if(bsft && j - 1 >= 0) v |= a->w[j-1] >> (64 - bsft); }
    r->w[i] = v;
  }
  for(int i = NW; i < W; i++) r->w[i] = 0;
}
static inline void shr(const bs *a, int s, bs *r){
  int ws = s >> 6, bsft = s & 63;
  for(int i = 0; i < NW; i++){
    uint64_t v = 0; int j = i + ws;
    if(j < NW){ v = a->w[j] >> bsft; if(bsft && j + 1 < NW) v |= a->w[j+1] << (64 - bsft); }
    r->w[i] = v;
  }
  for(int i = NW; i < W; i++) r->w[i] = 0;
}
static inline void rotl(const bs *q, int a, bs *r){
  if(a == 0){ *r = *q; return; }
  bs t1, t2; shl(q, a, &t1); shr(q, M - a, &t2);
  for(int i = 0; i < NW; i++) r->w[i] = (t1.w[i] | t2.w[i]) & FULLB.w[i];
  for(int i = NW; i < W; i++) r->w[i] = 0;
}
static inline double wcost(const bs *x){   // weight of bitset
  double c = 0;
  for(int i = 0; i < NW; i++){
    uint64_t w = x->w[i];
    while(w){ int b = __builtin_ctzll(w); c += BETAE[(i << 6) + b]; w &= w - 1; }
  }
  return c;
}
static void dfs(int depth, const bs *Q, double cost, int lo){
  if(aborted || nout >= maxout) return;
  if(depth == 6){
    for(int k = 0; k < 6; k++) OUTG[nout][k] = path[k];
    OUTC[nout] = cost; nout++;
    return;
  }
  if(++nodes > maxnodes){ aborted = 1; return; }
  for(int x = lo; x < M; x++){
    bs r; rotl(Q, x, &r);
    bs nw_; for(int i = 0; i < W; i++) nw_.w[i] = r.w[i] & ~Q->w[i];   // new sums
    double c2 = cost + wcost(&nw_);
    if(c2 >= thrv) continue;
    bs g; for(int i = 0; i < W; i++) g.w[i] = Q->w[i] | r.w[i];
    path[depth] = x;
    dfs(depth + 1, &g, c2, x);
    if(aborted || nout >= maxout) return;
  }
}
// beta: m doubles (per element weight; beta[0] should be >= thr).  returns nout.
int find_wcubes(int m, const double *beta, double thr, int maxout_, int *gens, double *costs, long maxnodes_, int *status){
  M = m; NW = (m + 63) / 64; thrv = thr; maxout = maxout_; maxnodes = maxnodes_; nodes = 0; aborted = 0; nout = 0;
  memset(&FULLB, 0, sizeof FULLB);
  for(int i = 0; i < NW; i++) FULLB.w[i] = ~(uint64_t)0;
  if(m & 63) FULLB.w[NW-1] = (((uint64_t)1) << (m & 63)) - 1;
  BETAE = (double*)calloc((size_t)(NW * 64), sizeof(double));
  for(int y = 0; y < m; y++) BETAE[y] = beta[y];
  OUTG = (int(*)[8])malloc(sizeof(int) * 8 * (size_t)maxout); OUTC = (double*)malloc(sizeof(double) * (size_t)maxout);
  bs Q; memset(&Q, 0, sizeof Q); Q.w[0] = 1;
  dfs(0, &Q, 0.0, 1);
  for(int i = 0; i < nout; i++){ for(int j = 0; j < 8; j++) gens[i * 8 + j] = OUTG[i][j]; costs[i] = OUTC[i]; }
  *status = aborted ? 1 : 0;
  free(BETAE); free(OUTG); free(OUTC);
  return nout;
}
