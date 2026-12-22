#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <stdbool.h>

#define MAXN 16
#define MAXE 120

typedef struct {
    int n, m;
    int eu[MAXE], ev[MAXE];
    int adj_edge[MAXN][MAXN]; // edge index or -1
    uint16_t adj_mask[MAXN];
} Graph;

static int decode_g6(const char *line, Graph *g) {
    char buf[512];
    int len = 0;
    while (line[len] && line[len] != '\n' && line[len] != '\r') {
        buf[len] = line[len];
        len++;
    }
    buf[len] = '\0';
    if (len == 0) return 0;

    int header = buf[0] - 63;
    if (header < 0 || header >= 63 || header > MAXN) return -1;
    int n = header;
    int needed_bits = n * (n - 1) / 2;
    int needed_bytes = (needed_bits + 5) / 6;
    if (len - 1 < needed_bytes) return -1;

    g->n = n;
    g->m = 0;
    memset(g->adj_mask, 0, sizeof(g->adj_mask));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            g->adj_edge[i][j] = -1;

    int bit_idx = 0;
    for (int j = 1; j < n; j++) {
        for (int i = 0; i < j; i++) {
            int byte_pos = 1 + (bit_idx / 6);
            int shift = 5 - (bit_idx % 6);
            int val = ((buf[byte_pos] - 63) >> shift) & 1;
            bit_idx++;
            if (val) {
                int e = g->m++;
                g->eu[e] = i;
                g->ev[e] = j;
                g->adj_mask[i] |= (uint16_t)(1u << j);
                g->adj_mask[j] |= (uint16_t)(1u << i);
                g->adj_edge[i][j] = e;
                g->adj_edge[j][i] = e;
            }
        }
    }
    return 1;
}

static bool is_connected_skip(const Graph *g, int skip_e) {
    int n = g->n;
    if (n <= 1) return true;
    uint16_t visited = 1u;
    uint16_t frontier = 1u;
    uint16_t all = (uint16_t)((1u << n) - 1u);
    int su = (skip_e >= 0) ? g->eu[skip_e] : -1;
    int sv = (skip_e >= 0) ? g->ev[skip_e] : -1;
    while (frontier) {
        uint16_t next = 0;
        uint16_t f = frontier;
        while (f) {
            int u = __builtin_ctz(f);
            f &= (uint16_t)(f - 1);
            uint16_t nb = g->adj_mask[u];
            if (u == su) nb &= (uint16_t)~(1u << sv);
            else if (u == sv) nb &= (uint16_t)~(1u << su);
            next |= nb;
        }
        frontier = (uint16_t)(next & ~visited);
        visited |= frontier;
        if (visited == all) return true;
    }
    return false;
}

static bool is_bridgeless(const Graph *g) {
    if (g->n <= 1) return true;
    for (int i = 0; i < g->n; i++) {
        if (__builtin_popcount(g->adj_mask[i]) < 2) return false;
    }
    if (!is_connected_skip(g, -1)) return false;
    for (int e = 0; e < g->m; e++) {
        if (!is_connected_skip(g, e)) return false;
    }
    return true;
}

// Bitmask BFS diameter check for directed graph given by out_mask[]
static int digraph_diam(int n, const uint16_t out_mask[MAXN], int limit) {
    uint16_t all = (uint16_t)((1u << n) - 1u);
    int maxd = 0;
    for (int s = 0; s < n; s++) {
        uint16_t visited = (uint16_t)(1u << s);
        uint16_t frontier = visited;
        int d = 0;
        while (visited != all) {
            if (d >= limit) return limit + 1;
            uint16_t next = 0;
            uint16_t f = frontier;
            while (f) {
                int u = __builtin_ctz(f);
                f &= (uint16_t)(f - 1);
                next |= out_mask[u];
            }
            frontier = (uint16_t)(next & ~visited);
            if (!frontier) return 999;
            visited |= frontier;
            d++;
        }
        if (d > maxd) maxd = d;
    }
    return maxd;
}

// Check if mixed graph (avail[u] = out-neighbors + unoriented neighbors) has diam <= target
// Also return a score or simply true/false.
static bool mixed_diam_ok(int n, const uint16_t avail[MAXN], const uint16_t in_avail[MAXN], int target) {
    uint16_t all = (uint16_t)((1u << n) - 1u);
    // Forward check
    for (int s = 0; s < n; s++) {
        uint16_t visited = (uint16_t)(1u << s);
        uint16_t frontier = visited;
        for (int step = 0; step < target; step++) {
            uint16_t next = 0;
            uint16_t f = frontier;
            while (f) {
                int u = __builtin_ctz(f);
                f &= (uint16_t)(f - 1);
                next |= avail[u];
            }
            frontier = (uint16_t)(next & ~visited);
            visited |= frontier;
            if (visited == all) break;
            if (!frontier) return false;
        }
        if (visited != all) return false;
    }
    // Note: forward diam <= target already implies reverse diam <= target!
    // Because v reaches u in <= target in reversed graph iff u reaches v in <= target in forward graph!
    (void)in_avail;
    return true;
}

// Fast penalty for local search: number of pairs (s,t) with dist > target (plus small bonus for excess dist)
static int digraph_penalty(int n, const uint16_t out_mask[MAXN], int target) {
    uint16_t all = (uint16_t)((1u << n) - 1u);
    int pen = 0;
    for (int s = 0; s < n; s++) {
        uint16_t visited = (uint16_t)(1u << s);
        uint16_t frontier = visited;
        for (int step = 0; step < target; step++) {
            uint16_t next = 0;
            uint16_t f = frontier;
            while (f) {
                int u = __builtin_ctz(f);
                f &= (uint16_t)(f - 1);
                next |= out_mask[u];
            }
            frontier = (uint16_t)(next & ~visited);
            visited |= frontier;
            if (visited == all) break;
            if (!frontier) break;
        }
        if (visited != all) {
            uint16_t missing = (uint16_t)(all & ~visited);
            int miss_cnt = __builtin_popcount(missing);
            pen += miss_cnt * 10;
            // Count unreachable even in n steps for stronger gradient
            for (int step = target; step < n - 1 && frontier; step++) {
                uint16_t next = 0;
                uint16_t f = frontier;
                while (f) {
                    int u = __builtin_ctz(f);
                    f &= (uint16_t)(f - 1);
                    next |= out_mask[u];
                }
                frontier = (uint16_t)(next & ~visited);
                visited |= frontier;
                if (visited == all) break;
            }
            if (visited != all) {
                pen += __builtin_popcount((uint16_t)(all & ~visited)) * 100;
            }
        }
    }
    return pen;
}

static uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return rng_state = x;
}

static bool local_search(const Graph *g, int target, uint8_t dir_out[MAXE], int restarts, int max_steps) {
    int n = g->n, m = g->m;
    uint16_t out_mask[MAXN];
    uint8_t cur[MAXE];

    for (int r = 0; r < restarts; r++) {
        memset(out_mask, 0, sizeof(out_mask));
        for (int e = 0; e < m; e++) {
            uint8_t d = (uint8_t)(xorshift64() & 1u);
            cur[e] = d;
            if (d == 0) out_mask[g->eu[e]] |= (uint16_t)(1u << g->ev[e]);
            else out_mask[g->ev[e]] |= (uint16_t)(1u << g->eu[e]);
        }
        int pen = digraph_penalty(n, out_mask, target);
        if (pen == 0) {
            memcpy(dir_out, cur, (size_t)m);
            return true;
        }
        int stale = 0;
        for (int st = 0; st < max_steps; st++) {
            int best_e = -1;
            int best_pen = pen;
            // Try all edge flips (or random order for tie-breaking)
            int start = (int)(xorshift64() % (uint64_t)m);
            int ties = 0;
            for (int k = 0; k < m; k++) {
                int e = (start + k) % m;
                int u = g->eu[e], v = g->ev[e];
                uint8_t d = cur[e];
                // flip
                if (d == 0) {
                    out_mask[u] &= (uint16_t)~(1u << v);
                    out_mask[v] |= (uint16_t)(1u << u);
                } else {
                    out_mask[v] &= (uint16_t)~(1u << u);
                    out_mask[u] |= (uint16_t)(1u << v);
                }
                int np = digraph_penalty(n, out_mask, target);
                // unflip
                if (d == 0) {
                    out_mask[v] &= (uint16_t)~(1u << u);
                    out_mask[u] |= (uint16_t)(1u << v);
                } else {
                    out_mask[u] &= (uint16_t)~(1u << v);
                    out_mask[v] |= (uint16_t)(1u << u);
                }
                if (np < best_pen) {
                    best_pen = np;
                    best_e = e;
                    ties = 1;
                } else if (np == best_pen && best_e != -1) {
                    ties++;
                    if ((int)(xorshift64() % (uint64_t)ties) == 0) best_e = e;
                }
            }
            if (best_e == -1) {
                // Random walk flip
                int e = (int)(xorshift64() % (uint64_t)m);
                int u = g->eu[e], v = g->ev[e];
                if (cur[e] == 0) {
                    out_mask[u] &= (uint16_t)~(1u << v);
                    out_mask[v] |= (uint16_t)(1u << u);
                    cur[e] = 1;
                } else {
                    out_mask[v] &= (uint16_t)~(1u << u);
                    out_mask[u] |= (uint16_t)(1u << v);
                    cur[e] = 0;
                }
                pen = digraph_penalty(n, out_mask, target);
                stale++;
            } else {
                int e = best_e;
                int u = g->eu[e], v = g->ev[e];
                if (cur[e] == 0) {
                    out_mask[u] &= (uint16_t)~(1u << v);
                    out_mask[v] |= (uint16_t)(1u << u);
                    cur[e] = 1;
                } else {
                    out_mask[v] &= (uint16_t)~(1u << u);
                    out_mask[u] |= (uint16_t)(1u << v);
                    cur[e] = 0;
                }
                if (best_pen < pen) stale = 0;
                else stale++;
                pen = best_pen;
            }
            if (pen == 0) {
                memcpy(dir_out, cur, (size_t)m);
                return true;
            }
            if (stale > 12) {
                // perturb 2 random edges
                for (int p = 0; p < 2; p++) {
                    int e = (int)(xorshift64() % (uint64_t)m);
                    int u = g->eu[e], v = g->ev[e];
                    if (cur[e] == 0) {
                        out_mask[u] &= (uint16_t)~(1u << v);
                        out_mask[v] |= (uint16_t)(1u << u);
                        cur[e] = 1;
                    } else {
                        out_mask[v] &= (uint16_t)~(1u << u);
                        out_mask[u] |= (uint16_t)(1u << v);
                        cur[e] = 0;
                    }
                }
                pen = digraph_penalty(n, out_mask, target);
                stale = 0;
            }
        }
    }
    return false;
}

// Exact branch-and-bound state
typedef struct {
    int8_t dir[MAXE]; // -1 = unoriented, 0 = u->v, 1 = v->u
    uint16_t avail[MAXN];
    uint16_t in_avail[MAXN];
    int unoriented;
} State;

static uint64_t g_nodes = 0;
static uint8_t g_solution[MAXE];
static bool g_found = false;
static uint64_t g_node_limit = 0; // 0 = unlimited
static bool g_aborted = false;

static inline bool assign_edge(const Graph *g, State *st, int e, int d) {
    if (st->dir[e] != -1) return st->dir[e] == d;
    st->dir[e] = (int8_t)d;
    st->unoriented--;
    int u = g->eu[e], v = g->ev[e];
    if (d == 0) {
        // u -> v, so remove v -> u
        st->avail[v] &= (uint16_t)~(1u << u);
        st->in_avail[u] &= (uint16_t)~(1u << v);
    } else {
        // v -> u, so remove u -> v
        st->avail[u] &= (uint16_t)~(1u << v);
        st->in_avail[v] &= (uint16_t)~(1u << u);
    }
    return true;
}

// Propagate forced degrees (out>=1, in>=1) and optionally 1-step probing via mixed_diam_ok
static bool propagate(const Graph *g, State *st, int target, bool do_probe) {
    int n = g->n;
    bool changed = true;
    while (changed) {
        changed = false;
        // Degree propagation
        for (int u = 0; u < n; u++) {
            int od = __builtin_popcount(st->avail[u]);
            if (od == 0) return false;
            if (od == 1) {
                int w = __builtin_ctz(st->avail[u]);
                int e = g->adj_edge[u][w];
                if (st->dir[e] == -1) {
                    int d = (g->eu[e] == u) ? 0 : 1;
                    if (!assign_edge(g, st, e, d)) return false;
                    changed = true;
                }
            }
            int id = __builtin_popcount(st->in_avail[u]);
            if (id == 0) return false;
            if (id == 1) {
                int w = __builtin_ctz(st->in_avail[u]);
                int e = g->adj_edge[u][w];
                if (st->dir[e] == -1) {
                    int d = (g->ev[e] == u) ? 0 : 1;
                    if (!assign_edge(g, st, e, d)) return false;
                    changed = true;
                }
            }
        }
        if (!changed) {
            if (!mixed_diam_ok(n, st->avail, st->in_avail, target)) return false;
            if (do_probe && st->unoriented > 0 && st->unoriented <= 24) {
                // 1-step probing: if setting e=0 fails mixed_diam_ok, force e=1 (and vice versa)
                for (int e = 0; e < g->m; e++) {
                    if (st->dir[e] != -1) continue;
                    int u = g->eu[e], v = g->ev[e];
                    // test d=0 (remove v->u)
                    st->avail[v] &= (uint16_t)~(1u << u);
                    bool ok0 = mixed_diam_ok(n, st->avail, st->in_avail, target);
                    st->avail[v] |= (uint16_t)(1u << u);

                    // test d=1 (remove u->v)
                    st->avail[u] &= (uint16_t)~(1u << v);
                    bool ok1 = mixed_diam_ok(n, st->avail, st->in_avail, target);
                    st->avail[u] |= (uint16_t)(1u << v);

                    if (!ok0 && !ok1) return false;
                    if (!ok0) {
                        if (!assign_edge(g, st, e, 1)) return false;
                        changed = true;
                        break;
                    }
                    if (!ok1) {
                        if (!assign_edge(g, st, e, 0)) return false;
                        changed = true;
                        break;
                    }
                }
            }
        }
    }
    return true;
}

static bool dfs(const Graph *g, const State *in_st, int target, int depth) {
    if (g_found || g_aborted) return g_found;
    g_nodes++;
    if (g_node_limit && g_nodes > g_node_limit) {
        g_aborted = true;
        return false;
    }

    State st = *in_st;
    bool do_probe = (depth <= 10 || st.unoriented <= 16);
    if (!propagate(g, &st, target, do_probe)) return false;

    if (st.unoriented == 0) {
        // Double-check exact digraph diameter
        if (digraph_diam(g->n, st.avail, target) <= target) {
            for (int e = 0; e < g->m; e++) g_solution[e] = (uint8_t)st.dir[e];
            g_found = true;
            return true;
        }
        return false;
    }

    // Choose branching edge: prefer edges incident to low-avail vertices (most constrained)
    int best_e = -1;
    int best_score = 1000000;
    for (int e = 0; e < g->m; e++) {
        if (st.dir[e] != -1) continue;
        int u = g->eu[e], v = g->ev[e];
        int du = __builtin_popcount(st.avail[u]);
        int iu = __builtin_popcount(st.in_avail[u]);
        int dv = __builtin_popcount(st.avail[v]);
        int iv = __builtin_popcount(st.in_avail[v]);
        int mmin = du;
        if (iu < mmin) mmin = iu;
        if (dv < mmin) mmin = dv;
        if (iv < mmin) mmin = iv;
        int score = mmin * 100 + (du + iu + dv + iv);
        if (score < best_score) {
            best_score = score;
            best_e = e;
        }
    }

    // Branch d=0 then d=1
    State nxt = st;
    assign_edge(g, &nxt, best_e, 0);
    if (dfs(g, &nxt, target, depth + 1)) return true;

    nxt = st;
    assign_edge(g, &nxt, best_e, 1);
    return dfs(g, &nxt, target, depth + 1);
}

static bool solve_graph(const Graph *g, int target, uint8_t sol_out[MAXE], bool skip_ls, bool no_sym_break) {
    // First check undirected diameter
    if (!mixed_diam_ok(g->n, g->adj_mask, g->adj_mask, target)) return false;

    if (!skip_ls && g->m >= g->n + 2) {
        int restarts = (g->n <= 7) ? 20 : 40;
        int steps = (g->n <= 7) ? 60 : 120;
        if (local_search(g, target, sol_out, restarts, steps)) {
            // Double check
            uint16_t out_mask[MAXN] = {0};
            for (int e = 0; e < g->m; e++) {
                if (sol_out[e] == 0) out_mask[g->eu[e]] |= (uint16_t)(1u << g->ev[e]);
                else out_mask[g->ev[e]] |= (uint16_t)(1u << g->eu[e]);
            }
            if (digraph_diam(g->n, out_mask, target) <= target) return true;
        }
    }

    State st;
    for (int e = 0; e < g->m; e++) st.dir[e] = -1;
    for (int i = 0; i < g->n; i++) {
        st.avail[i] = g->adj_mask[i];
        st.in_avail[i] = g->adj_mask[i];
    }
    st.unoriented = g->m;
    if (!no_sym_break && g->m > 0) {
        assign_edge(g, &st, 0, 0); // reverse symmetry
    }

    g_nodes = 0;
    g_found = false;
    g_aborted = false;
    dfs(g, &st, target, 0);
    if (g_found) {
        memcpy(sol_out, g_solution, (size_t)g->m);
        return true;
    }
    return false;
}

static void print_hex_mask(int m, const uint8_t dir[MAXE]) {
    // Print little-endian hex string for bitmask (bit e = dir[e])
    int nhex = (m + 3) / 4;
    const char *hx = "0123456789abcdef";
    for (int i = nhex - 1; i >= 0; i--) {
        int val = 0;
        for (int b = 0; b < 4; b++) {
            int e = i * 4 + b;
            if (e < m && dir[e]) val |= (1 << b);
        }
        putchar(hx[val]);
    }
}

int main(int argc, char **argv) {
    int target = -1;
    bool exact_mode = false;
    bool only_bridgeless = true;
    bool only_fail = false;
    int min_edges = 0;
    int max_edges = 999;
    bool skip_ls = false;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target = atoi(argv[++i]);
        else if (strcmp(argv[i], "--exact") == 0) exact_mode = true;
        else if (strcmp(argv[i], "--all") == 0) only_bridgeless = false;
        else if (strcmp(argv[i], "--only-fail") == 0) only_fail = true;
        else if (strcmp(argv[i], "--min-e") == 0 && i + 1 < argc) min_edges = atoi(argv[++i]);
        else if (strcmp(argv[i], "--max-e") == 0 && i + 1 < argc) max_edges = atoi(argv[++i]);
        else if (strcmp(argv[i], "--no-ls") == 0) skip_ls = true;
        else if (strcmp(argv[i], "--node-limit") == 0 && i + 1 < argc) g_node_limit = strtoull(argv[++i], NULL, 10);
        else {
            fprintf(stderr, "Unknown arg: %s\n", argv[i]);
            return 2;
        }
    }

    if (!exact_mode && target < 2) {
        fprintf(stderr, "Specify --target D or --exact\n");
        return 2;
    }

    char line[512];
    long total = 0, bl_cnt = 0, tested = 0, ok_cnt = 0, fail_cnt = 0, abort_cnt = 0;
    while (fgets(line, sizeof(line), stdin)) {
        Graph g;
        int rc = decode_g6(line, &g);
        if (rc == 0) continue;
        if (rc < 0) { fprintf(stderr, "Bad g6: %s\n", line); return 1; }
        total++;
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = '\0';

        if (g.m < min_edges || g.m > max_edges) continue;
        if (only_bridgeless && !is_bridgeless(&g)) continue;
        bl_cnt++;
        tested++;

        uint8_t sol[MAXE];
        if (exact_mode) {
            int found_d = -1;
            for (int d = 2; d <= g.n - 1; d++) {
                if (solve_graph(&g, d, sol, skip_ls, false)) {
                    found_d = d;
                    break;
                }
                if (g_aborted) { found_d = -2; break; }
            }
            printf("%d %d %d ", g.n, g.m, found_d);
            if (found_d >= 2) print_hex_mask(g.m, sol);
            else putchar('-');
            printf(" %s\n", line);
        } else {
            bool ok = solve_graph(&g, target, sol, skip_ls, false);
            if (ok) {
                ok_cnt++;
                if (!only_fail) {
                    printf("1 %d %d ", g.n, g.m);
                    print_hex_mask(g.m, sol);
                    printf(" %s\n", line);
                }
            } else if (g_aborted) {
                abort_cnt++;
                printf("? %d %d - %s\n", g.n, g.m, line);
            } else {
                fail_cnt++;
                printf("0 %d %d - %s\n", g.n, g.m, line);
            }
        }
    }
    fprintf(stderr, "SUMMARY total=%ld bl=%ld tested=%ld ok=%ld fail=%ld abort=%ld\n",
            total, bl_cnt, tested, ok_cnt, fail_cnt, abort_cnt);
    return 0;
}
