// cubefind.c -- find projective d-cubes inside A = Z_m \ B, any m <= 64*W (W=8 -> m <= 512).
// Build: cc -O2 -shared -fPIC -o libcubefind.so cubefind.c
// A d-cube: multiset a_1<=...<=a_d in Z_m with every nonempty index-subset sum in A.  0 in B is assumed,
// so no generator is 0 and no nonempty sum is 0.
// find_cubes(): exact DFS over nondecreasing generator tuples. Candidates at each level are ordered by the
// size of the grown sum-set (small first, random ties) so the first cubes found have few distinct sums
// (= strong hitting-set constraints).  Returns up to maxout distinct masks of nonempty-sum sets.
// *status = 0 iff the search finished without hitting maxout / node limit; then nout==0 <=> B hits every d-cube.
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define W 16
typedef struct { uint64_t w[W]; } bs;
static int M, D, NW;
static bs FULLB, Bm;
static bs *OUT; static int (*OUTG)[8]; static int path[8]; static int nout, maxout;
static long nodes, maxnodes; static int aborted;
static uint64_t rng = 88172645463325252ULL;
static inline uint64_t xr(void){ rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

static inline void shl(const bs *a, int s, bs *r){          // r = a << s  (no wrap; truncated to NW words)
  int ws = s >> 6, bsft = s & 63;
  for(int i = NW - 1; i >= 0; i--){
    uint64_t v = 0;
    int j = i - ws;
    if(j >= 0){ v = a->w[j] << bsft; if(bsft && j - 1 >= 0) v |= a->w[j-1] >> (64 - bsft); }
    r->w[i] = v;
  }
  for(int i = NW; i < W; i++) r->w[i] = 0;
}
static inline void shr(const bs *a, int s, bs *r){          // r = a >> s
  int ws = s >> 6, bsft = s & 63;
  for(int i = 0; i < NW; i++){
    uint64_t v = 0;
    int j = i + ws;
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
static inline int popc(const bs *x){ int c = 0; for(int i = 0; i < NW; i++) c += __builtin_popcountll(x->w[i]); return c; }

static void dfs(int depth, const bs *Q, int lo){
  if(aborted) return;
  if(depth == D){
    bs c = *Q; c.w[0] &= ~(uint64_t)1;
    for(int i = 0; i < nout; i++) if(memcmp(&OUT[i], &c, sizeof(bs)) == 0) return;
    for(int k = 0; k < 6; k++) OUTG[nout][k] = path[k];
    OUT[nout++] = c;
    return;
  }
  if(++nodes > maxnodes){ aborted = 1; return; }
  int cand[1024]; uint32_t key[1024]; bs *q2 = (bs*)malloc(sizeof(bs) * (size_t)(M)); int nc = 0;
  for(int x = lo; x < M; x++){
    bs r; rotl(Q, x, &r);
    int bad = 0; for(int i = 0; i < NW; i++) if(r.w[i] & Bm.w[i]){ bad = 1; break; }
    if(bad) continue;
    bs g; for(int i = 0; i < W; i++) g.w[i] = Q->w[i] | r.w[i];
    uint32_t k = ((uint32_t)popc(&g) << 16) | (uint32_t)(xr() & 0xffff);
    int j = nc++;
    while(j > 0 && key[j-1] > k){ key[j] = key[j-1]; cand[j] = cand[j-1]; q2[j] = q2[j-1]; j--; }
    key[j] = k; cand[j] = x; q2[j] = g;
  }
  for(int i = 0; i < nc; i++){
    path[depth] = cand[i];
    dfs(depth + 1, &q2[i], cand[i]);
    if(nout >= maxout || aborted) break;
  }
  free(q2);
}

// bm: NW words of B.  out: maxout*W words.  returns nout.
int find_cubes(int m, int d, const uint64_t *bm, int maxout_, uint64_t *out, long maxnodes_, uint64_t seed, int *status, int *gens){
  M = m; D = d; NW = (m + 63) / 64;
  memset(&FULLB, 0, sizeof FULLB); memset(&Bm, 0, sizeof Bm);
  for(int i = 0; i < NW; i++){ FULLB.w[i] = ~(uint64_t)0; Bm.w[i] = bm[i]; }
  if(m & 63) FULLB.w[NW-1] = (((uint64_t)1) << (m & 63)) - 1;
  maxout = maxout_; maxnodes = maxnodes_; nodes = 0; aborted = 0; nout = 0;
  rng = seed ? seed : 88172645463325252ULL;
  OUT = (bs*)malloc(sizeof(bs) * (size_t)maxout); OUTG = (int(*)[8])malloc(sizeof(int) * 8 * (size_t)maxout);
  bs Q; memset(&Q, 0, sizeof Q); Q.w[0] = 1;
  dfs(0, &Q, 1);
  for(int i = 0; i < nout; i++) for(int j = 0; j < W; j++) out[(size_t)i * W + j] = OUT[i].w[j];
  for(int i = 0; i < nout; i++) for(int j = 0; j < 8; j++) gens[i * 8 + j] = OUTG[i][j];
  *status = (aborted || nout >= maxout) ? 1 : 0;
  free(OUT); free(OUTG);
  return nout;
}
