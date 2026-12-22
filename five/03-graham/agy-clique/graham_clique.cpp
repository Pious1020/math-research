#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Fraction {
    uint16_t p;
    uint16_t q;
};

static inline uint32_t gcd_u32(uint32_t a, uint32_t b) {
    while (b != 0) {
        uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b != 0) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline uint64_t lcm_u64(uint64_t a, uint64_t b) {
    return a / gcd_u64(a, b) * b;
}

static inline uint64_t low_mask_incl(uint32_t bit_in_word) {
    return (bit_in_word == 63) ? ~uint64_t(0) : ((uint64_t(1) << (bit_in_word + 1)) - 1);
}

struct GraphTables {
    int H;
    int stride;      // H + 1
    int num_words;   // (H + 64) >> 6 (bit b represents integer b, 0..H)
    int num_verts;
    std::vector<Fraction> verts;
    std::vector<int32_t> vid;        // vid[p * stride + q] -> vertex id or -1
    std::vector<uint64_t> cop_bits;  // cop_bits[a * num_words + w]: bit b=1 iff 1<=b<=H and gcd(a,b)==1
    std::vector<std::vector<uint16_t>> divs;

    explicit GraphTables(int H_) : H(H_), stride(H_ + 1), num_words((H_ + 64) >> 6) {
        // Compute small prime factors for fast cop_bits construction
        cop_bits.assign((size_t)stride * num_words, 0);
        std::vector<uint8_t> cop_row(stride);
        // Set up all-1s mask for a = 1
        for (int b = 1; b <= H; ++b) {
            cop_bits[(size_t)1 * num_words + (b >> 6)] |= (uint64_t(1) << (b & 63));
        }
        std::vector<int> spf(stride, 0);
        for (int i = 2; i <= H; ++i) {
            if (spf[i] == 0) {
                for (int j = i; j <= H; j += i) {
                    if (spf[j] == 0) spf[j] = i;
                }
            }
        }
        // cop_bits[a] = cop_bits[a/p] with multiples of p cleared
        for (int a = 2; a <= H; ++a) {
            int p = spf[a];
            int prev = a / p;
            uint64_t* dst = cop_bits.data() + (size_t)a * num_words;
            const uint64_t* src = cop_bits.data() + (size_t)prev * num_words;
            std::memcpy(dst, src, (size_t)num_words * sizeof(uint64_t));
            if (prev % p != 0) {
                for (int m = p; m <= H; m += p) {
                    dst[m >> 6] &= ~(uint64_t(1) << (m & 63));
                }
            }
        }
        divs.resize(stride);
        for (int d = 1; d <= H; ++d) {
            for (int m = d; m <= H; m += d) {
                divs[m].push_back((uint16_t)d);
            }
        }
        vid.assign((size_t)stride * stride, -1);
        verts.reserve((size_t)((double)H * H * 0.32) + 16);
        for (int p = 2; p <= H; ++p) {
            const uint64_t* cb = cop_bits.data() + (size_t)p * num_words;
            int last_w = (p - 1) >> 6;
            for (int w = 0; w <= last_w; ++w) {
                uint64_t m = cb[w];
                if (w == last_w) m &= low_mask_incl((uint32_t)((p - 1) & 63));
                while (m) {
                    uint32_t q = (uint32_t)((w << 6) + __builtin_ctzll(m));
                    m &= m - 1;
                    vid[(size_t)p * stride + q] = (int32_t)verts.size();
                    verts.push_back(Fraction{(uint16_t)p, (uint16_t)q});
                }
            }
        }
        num_verts = (int)verts.size();
    }

    // Ultra-fast exact degree of u = (p, q) using popcount on coprime bitsets!
    inline int32_t exact_degree(int u) const {
        const uint32_t p = verts[u].p;
        const uint32_t q = verts[u].q;
        const uint64_t* __restrict cbase = cop_bits.data();
        const int W = num_words;
        const uint32_t H_u = (uint32_t)H;
        const auto& dp = divs[p];
        const auto& dq = divs[q];
        int32_t deg = 0;

        for (uint16_t gp : dp) {
            const uint32_t pp = p / gp;
            const uint32_t rmax1 = H_u / gp;
            const uint32_t smax = H_u / pp;
            const uint64_t* __restrict c_gp = cbase + (size_t)gp * W;
            const uint64_t* __restrict c_pp = cbase + (size_t)pp * W;
            for (uint16_t gq : dq) {
                const uint32_t qp = q / gq;
                uint32_t rmax = H_u / qp;
                if (rmax1 < rmax) rmax = rmax1;
                const uint64_t* __restrict c_gq = cbase + (size_t)gq * W;
                const uint64_t* __restrict c_qp = cbase + (size_t)qp * W;
                const int rw_last = (int)(rmax >> 6);
                for (int rw = 0; rw <= rw_last; ++rw) {
                    uint64_t rm = c_pp[rw] & c_gq[rw];
                    if (rw == rw_last) rm &= low_mask_incl(rmax & 63);
                    while (rm) {
                        uint32_t rp = (uint32_t)((rw << 6) + __builtin_ctzll(rm));
                        rm &= rm - 1;
                        uint32_t slim = (gp * rp - 1) / gq;
                        if (smax < slim) slim = smax;
                        if (slim == 0) continue;
                        const uint64_t* __restrict c_rp = cbase + (size_t)rp * W;
                        if (slim < 64) {
                            uint64_t sm = c_qp[0] & c_gp[0] & c_rp[0] & low_mask_incl(slim);
                            deg += __builtin_popcountll(sm);
                        } else {
                            int sw_last = (int)(slim >> 6);
                            for (int sw = 0; sw < sw_last; ++sw) {
                                deg += __builtin_popcountll(c_qp[sw] & c_gp[sw] & c_rp[sw]);
                            }
                            uint64_t sm = c_qp[sw_last] & c_gp[sw_last] & c_rp[sw_last] & low_mask_incl(slim & 63);
                            deg += __builtin_popcountll(sm);
                        }
                    }
                }
            }
        }
        return deg - 1; // subtract u itself (counted once at gp=p, gq=q, rp=1, sp=1)
    }

    // Emit grid offset (r * stride + s) for every neighbor (r, s) != (p, q) of u = (p, q).
    // If upper_only is true, emits all neighbors with r >= p (so every undirected edge {u,v}
    // is covered at least once when iterated over all u in a vertex set).
    template <bool UpperOnly = false, typename Fn>
    inline void for_each_neighbor_grid(int u, Fn&& fn) const {
        const uint32_t p = verts[u].p;
        const uint32_t q = verts[u].q;
        const uint64_t* __restrict cbase = cop_bits.data();
        const int W = num_words;
        const int S = stride;
        const uint32_t H_u = (uint32_t)H;
        const size_t self_idx = (size_t)p * S + q;
        const auto& dp = divs[p];
        const auto& dq = divs[q];

        for (uint16_t gp : dp) {
            const uint32_t pp = p / gp;
            const uint32_t rmax1 = H_u / gp;
            const uint32_t smax = H_u / pp;
            const uint64_t* __restrict c_gp = cbase + (size_t)gp * W;
            const uint64_t* __restrict c_pp = cbase + (size_t)pp * W;
            const int rw_start = UpperOnly ? (int)(pp >> 6) : 0;
            for (uint16_t gq : dq) {
                const uint32_t qp = q / gq;
                uint32_t rmax = H_u / qp;
                if (rmax1 < rmax) rmax = rmax1;
                if (UpperOnly && rmax < pp) continue;
                const uint64_t* __restrict c_gq = cbase + (size_t)gq * W;
                const uint64_t* __restrict c_qp = cbase + (size_t)qp * W;
                const int rw_last = (int)(rmax >> 6);
                for (int rw = rw_start; rw <= rw_last; ++rw) {
                    uint64_t rm = c_pp[rw] & c_gq[rw];
                    if (UpperOnly && rw == rw_start) rm &= ~((uint64_t(1) << (pp & 63)) - 1);
                    if (rw == rw_last) rm &= low_mask_incl(rmax & 63);
                    while (rm) {
                        uint32_t rp = (uint32_t)((rw << 6) + __builtin_ctzll(rm));
                        rm &= rm - 1;
                        uint32_t r = gp * rp;
                        uint32_t slim = (gq == 1) ? (r - 1) : ((r - 1) / gq);
                        if (smax < slim) slim = smax;
                        if (slim == 0) continue;
                        const size_t r_off = (size_t)r * S;
                        const uint64_t* __restrict c_rp = cbase + (size_t)rp * W;
                        if (slim < 64) {
                            uint64_t sm = c_qp[0] & c_gp[0] & c_rp[0] & low_mask_incl(slim);
                            while (sm) {
                                uint32_t sp = (uint32_t)__builtin_ctzll(sm);
                                sm &= sm - 1;
                                size_t idx = r_off + (size_t)gq * sp;
                                if (idx != self_idx) fn(idx);
                            }
                        } else {
                            int sw_last = (int)(slim >> 6);
                            for (int sw = 0; sw <= sw_last; ++sw) {
                                uint64_t sm = c_qp[sw] & c_gp[sw] & c_rp[sw];
                                if (sw == sw_last) sm &= low_mask_incl(slim & 63);
                                uint32_t base_sp = (uint32_t)(sw << 6);
                                while (sm) {
                                    uint32_t sp = base_sp + (uint32_t)__builtin_ctzll(sm);
                                    sm &= sm - 1;
                                    size_t idx = r_off + (size_t)gq * sp;
                                    if (idx != self_idx) fn(idx);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    template <typename Fn>
    inline void for_each_neighbor(int u, Fn&& fn) const {
        const int32_t* __restrict vp = vid.data();
        for_each_neighbor_grid(u, [&](size_t idx) {
            fn(vp[idx]);
        });
    }

    inline bool adjacent_direct(int u, int v) const {
        if (u == v) return false;
        uint32_t p = verts[u].p, q = verts[u].q;
        uint32_t r = verts[v].p, s = verts[v].q;
        uint64_t lhs = std::max((uint64_t)p * s, (uint64_t)q * r);
        uint64_t rhs = (uint64_t)H * gcd_u32(p, r) * gcd_u32(q, s);
        return lhs <= rhs;
    }
};

struct SolveResult {
    int n = 0;
    int H = 0;
    int vertices = 0;
    uint64_t edges = 0;
    int core_vertices = 0;
    uint64_t core_edges = 0;
    int peel_rounds = 0;
    int best_colors = -1;
    std::string method;
    uint64_t nodes = 0;
    uint64_t prunes = 0;
    bool proved = false;
    bool found_counterexample = false;
    std::vector<uint64_t> counterexample;
    double seconds = 0.0;
    double peel_seconds = 0.0;
    double color_seconds = 0.0;
    double verify_seconds = 0.0;
    int recolors = 0;
    int kempe = 0;
    bool cert_ok = false;
};

static bool verify_certificate(
    const GraphTables& G,
    const std::vector<int>& peel_order,
    const std::vector<int>& color, // -1 for peeled, 0..H-2 for core
    bool brute_force
) {
    const int n = G.num_verts;
    const int H = G.H;
    const int S = G.stride;
    if (brute_force) {
        std::vector<uint8_t> alive(n, 1);
        for (int u : peel_order) {
            if (u < 0 || u >= n || !alive[u]) return false;
            int deg = 0;
            for (int v = 0; v < n; ++v) {
                if (alive[v] && G.adjacent_direct(u, v)) ++deg;
            }
            if (deg >= H - 1) return false;
            alive[u] = 0;
        }
        std::vector<int> core;
        for (int i = 0; i < n; ++i) {
            if (alive[i]) {
                if (color[i] < 0 || color[i] >= H - 1) return false;
                core.push_back(i);
            }
        }
        for (size_t i = 0; i < core.size(); ++i) {
            int u = core[i], cu = color[u];
            for (size_t j = i + 1; j < core.size(); ++j) {
                int v = core[j];
                if (color[v] == cu && G.adjacent_direct(u, v)) return false;
            }
        }
        return true;
    }

    // Fast exact certificate check using grid
    std::vector<uint8_t> alive_grid((size_t)S * S, 0);
    std::vector<uint8_t> alive(n, 1);
    for (int u = 0; u < n; ++u) {
        alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 1;
    }
    for (int u : peel_order) {
        if (u < 0 || u >= n || !alive[u]) return false;
        int deg = 0;
        G.for_each_neighbor_grid(u, [&](size_t idx) {
            deg += alive_grid[idx];
        });
        if (deg >= H - 1) return false;
        alive[u] = 0;
        alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 0;
    }
    std::vector<int32_t> col_grid((size_t)S * S, -1);
    std::vector<int> core;
    for (int u = 0; u < n; ++u) {
        if (alive[u]) {
            if (color[u] < 0 || color[u] >= H - 1) return false;
            col_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = color[u];
            core.push_back(u);
        }
    }
    for (int u : core) {
        int cu = color[u];
        bool bad = false;
        G.for_each_neighbor_grid<true>(u, [&](size_t idx) {
            if (col_grid[idx] == cu) bad = true;
        });
        if (bad) return false;
    }
    return true;
}

// Fast O(|V| + H^2*2B) RAM greedy coloring using color_grid.
// If allow_recolor is true and early_stop > 0, attempts 1-step recolor and Kempe-chain swap
// whenever a vertex would need color >= early_stop.
static int greedy_color_grid(
    const GraphTables& G,
    const std::vector<int>& order,
    std::vector<int>& out_color,
    std::vector<int16_t>& col_grid,
    int early_stop = 0,
    bool allow_recolor = false,
    int* out_recolors = nullptr,
    int* out_kempe = nullptr
) {
    const int n = G.num_verts;
    const int S = G.stride;
    const int K = early_stop;
    out_color.assign(n, -1);
    std::fill(col_grid.begin(), col_grid.end(), int16_t(-1));
    const int max_words = (G.H + 64) >> 6;
    const size_t used_words = (size_t)max_words + 1;
    std::vector<uint64_t> used(used_words, 0);
    std::vector<uint64_t> used_w(used_words, 0);
    std::vector<int> touched, touched_w;
    touched.reserve(G.H + 16);
    touched_w.reserve(G.H + 16);
    std::vector<int> cnt, single_nb;
    std::vector<int> vis;
    int vis_stamp = 0;
    std::vector<int> bfs;
    const int32_t* __restrict vp = G.vid.data();
    int max_c = 0;
    int recolor_budget = 2000;
    int n_recolor = 0, n_kempe = 0;

    auto try_recolor = [&](int u) -> bool {
        if (recolor_budget <= 0 || K <= 1) return false;
        --recolor_budget;
        if (cnt.empty()) {
            cnt.assign(K, 0);
            single_nb.assign(K, -1);
            vis.assign(n, 0);
        } else {
            std::fill(cnt.begin(), cnt.end(), 0);
            std::fill(single_nb.begin(), single_nb.end(), -1);
        }
        const int16_t* __restrict cg = col_grid.data();
        G.for_each_neighbor_grid(u, [&](size_t idx) {
            int cv = cg[idx];
            if (cv >= 0 && cv < K) {
                cnt[cv]++;
                if (cnt[cv] == 1) single_nb[cv] = vp[idx];
            }
        });
        // Check if any color is actually free
        for (int c = 0; c < K; ++c) {
            if (cnt[c] == 0) {
                out_color[u] = c;
                col_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = (int16_t)c;
                if (c + 1 > max_c) max_c = c + 1;
                return true;
            }
        }
        // 1-step augmentation: move a unique-color neighbor w from c1 to a free color c2
        std::vector<int> unique_colors;
        unique_colors.reserve(K);
        for (int c1 = 0; c1 < K; ++c1) {
            if (cnt[c1] == 1) unique_colors.push_back(c1);
        }
        for (int c1 : unique_colors) {
            int w = single_nb[c1];
            for (int wd : touched_w) used_w[wd] = 0;
            touched_w.clear();
            G.for_each_neighbor_grid(w, [&](size_t idx) {
                int cv = cg[idx];
                if (cv >= 0 && cv < K) {
                    int wd = cv >> 6;
                    if (used_w[wd] == 0) touched_w.push_back(wd);
                    used_w[wd] |= (uint64_t(1) << (cv & 63));
                }
            });
            for (int c2 = 0; c2 < K; ++c2) {
                if (c2 == c1) continue;
                if (((used_w[c2 >> 6] >> (c2 & 63)) & 1) == 0) {
                    out_color[w] = c2;
                    col_grid[(size_t)G.verts[w].p * S + G.verts[w].q] = (int16_t)c2;
                    out_color[u] = c1;
                    col_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = (int16_t)c1;
                    ++n_recolor;
                    return true;
                }
            }
        }
        // Kempe-chain swap on (c1, c2) with cnt[c1] == 1 (try smallest cnt[c2] first!)
        std::vector<int> c2_list(K);
        std::iota(c2_list.begin(), c2_list.end(), 0);
        std::sort(c2_list.begin(), c2_list.end(), [&](int a, int b) { return cnt[a] < cnt[b]; });
        int kempe_tries = 0;
        for (int c1 : unique_colors) {
            int w = single_nb[c1];
            for (int c2 : c2_list) {
                if (c2 == c1) continue;
                if (++kempe_tries > 120) return false;
                // Mark u's neighbors? Easier: check during BFS if any visited vertex is adjacent to u with color c2.
                // Pre-mark u's c2-neighbors using vis_stamp+1? Even cleaner: collect u's c2-neighbors into a small flag check via vis!
                vis_stamp += 2;
                int block_stamp = vis_stamp;
                int seen_stamp = vis_stamp + 1;
                G.for_each_neighbor_grid(u, [&](size_t idx) {
                    if (cg[idx] == c2) vis[vp[idx]] = block_stamp;
                });
                bfs.clear();
                bfs.push_back(w);
                vis[w] = seen_stamp;
                bool blocked = false;
                for (size_t qh = 0; qh < bfs.size() && !blocked; ++qh) {
                    int x = bfs[qh];
                    int other = (out_color[x] == c1) ? c2 : c1;
                    G.for_each_neighbor_grid(x, [&](size_t idx) {
                        if (cg[idx] == other) {
                            int y = vp[idx];
                            if (vis[y] == block_stamp) {
                                blocked = true;
                            } else if (vis[y] != seen_stamp) {
                                vis[y] = seen_stamp;
                                bfs.push_back(y);
                            }
                        }
                    });
                }
                if (!blocked) {
                    for (int x : bfs) {
                        int nc = (out_color[x] == c1) ? c2 : c1;
                        out_color[x] = nc;
                        col_grid[(size_t)G.verts[x].p * S + G.verts[x].q] = (int16_t)nc;
                    }
                    out_color[u] = c1;
                    col_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = (int16_t)c1;
                    ++n_kempe;
                    return true;
                }
            }
        }
        return false;
    };

    for (int u : order) {
        for (int wd : touched) used[wd] = 0;
        touched.clear();
        int max_seen = -1;
        const int16_t* __restrict cg = col_grid.data();
        G.for_each_neighbor_grid(u, [&](size_t idx) {
            int cv = cg[idx];
            if (cv >= 0) {
                int wd = cv >> 6;
                if (used[wd] == 0) touched.push_back(wd);
                used[wd] |= (uint64_t(1) << (cv & 63));
                if (cv > max_seen) max_seen = cv;
            }
        });
        int c = -1;
        int lim = (max_seen < 0) ? 0 : ((max_seen >> 6) + 1);
        for (int w = 0; w <= lim; ++w) {
            uint64_t inv = ~used[w];
            if (inv) {
                c = (w << 6) + __builtin_ctzll(inv);
                break;
            }
        }
        if (early_stop > 0 && c >= early_stop) {
            if (allow_recolor && try_recolor(u)) {
                continue;
            }
            if (out_recolors) *out_recolors += n_recolor;
            if (out_kempe) *out_kempe += n_kempe;
            return c + 1;
        }
        out_color[u] = c;
        col_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = (int16_t)c;
        if (c + 1 > max_c) max_c = c + 1;
    }
    if (out_recolors) *out_recolors += n_recolor;
    if (out_kempe) *out_kempe += n_kempe;
    return max_c;
}

// Fast O(|V| + H^2*1B) RAM smallest-last (degeneracy) ordering on the core (NO CSR needed!).
static std::vector<int> smallest_last_otf(
    const GraphTables& G,
    const std::vector<int>& core,
    const std::vector<int32_t>& core_deg
) {
    const int n = G.num_verts;
    const int S = G.stride;
    int maxd = 0;
    for (int u : core) if (core_deg[u] > maxd) maxd = core_deg[u];
    std::vector<int> head(maxd + 1, -1);
    std::vector<int> prev(n, -1), next(n, -1);
    std::vector<int32_t> deg = core_deg;
    std::vector<uint8_t> rem_grid((size_t)S * S, 0);
    for (int u : core) rem_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 1;
    const int32_t* __restrict vp = G.vid.data();

    auto push_b = [&](int u, int d) {
        prev[u] = -1;
        next[u] = head[d];
        if (head[d] != -1) prev[head[d]] = u;
        head[d] = u;
    };
    auto pop_b = [&](int u, int d) {
        if (prev[u] != -1) next[prev[u]] = next[u];
        else head[d] = next[u];
        if (next[u] != -1) prev[next[u]] = prev[u];
    };
    for (int u : core) push_b(u, deg[u]);

    std::vector<int> order;
    order.reserve(core.size());
    int cur = 0;
    for (size_t step = 0; step < core.size(); ++step) {
        while (head[cur] == -1) ++cur;
        int u = head[cur];
        pop_b(u, cur);
        rem_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 0;
        order.push_back(u);
        G.for_each_neighbor_grid(u, [&](size_t idx) {
            if (rem_grid[idx]) {
                int v = vp[idx];
                int dv = deg[v];
                pop_b(v, dv);
                --dv;
                deg[v] = dv;
                push_b(v, dv);
                if (dv < cur) cur = dv;
            }
        });
    }
    std::reverse(order.begin(), order.end());
    return order;
}

// Sequential independent-set classes using grid (no CSR needed).
static int greedy_color_classes_grid(
    const GraphTables& G,
    const std::vector<int>& order,
    std::vector<int>& out_color,
    int early_stop = 0
) {
    const int n = G.num_verts;
    const int S = G.stride;
    out_color.assign(n, -1);
    std::vector<int> uncolored = order;
    std::vector<int> next_uncolored;
    next_uncolored.reserve(order.size());
    std::vector<int16_t> forbid_grid((size_t)S * S, -1);
    std::vector<uint8_t> alive_grid((size_t)S * S, 0);
    for (int u : order) alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 1;

    int c = 0;
    while (!uncolored.empty()) {
        if (early_stop > 0 && c >= early_stop) return c + 1;
        next_uncolored.clear();
        for (int u : uncolored) {
            size_t uidx = (size_t)G.verts[u].p * S + G.verts[u].q;
            if (forbid_grid[uidx] == c) {
                next_uncolored.push_back(u);
            } else {
                out_color[u] = c;
                alive_grid[uidx] = 0;
                G.for_each_neighbor_grid(u, [&](size_t idx) {
                    if (alive_grid[idx]) forbid_grid[idx] = (int16_t)c;
                });
            }
        }
        uncolored.swap(next_uncolored);
        ++c;
    }
    return c;
}

struct CSR {
    int m = 0;
    std::vector<int> core_to_orig;
    std::vector<int> orig_to_core;
    std::vector<uint64_t> off;
    std::vector<int32_t> adj;
};

static CSR build_core_csr(
    const GraphTables& G,
    const std::vector<uint8_t>& alive_grid,
    const std::vector<int>& core,
    uint64_t core_edges_twice
) {
    CSR csr;
    csr.m = (int)core.size();
    csr.core_to_orig = core;
    csr.orig_to_core.assign(G.num_verts, -1);
    for (int i = 0; i < csr.m; ++i) csr.orig_to_core[core[i]] = i;
    csr.off.assign(csr.m + 1, 0);
    csr.adj.reserve(core_edges_twice);
    const int32_t* __restrict vp = G.vid.data();
    for (int i = 0; i < csr.m; ++i) {
        int u = core[i];
        csr.off[i] = csr.adj.size();
        G.for_each_neighbor_grid(u, [&](size_t idx) {
            if (alive_grid[idx]) csr.adj.push_back(csr.orig_to_core[vp[idx]]);
        });
    }
    csr.off[csr.m] = csr.adj.size();
    return csr;
}

static std::vector<int> smallest_last_csr(const CSR& csr) {
    const int m = csr.m;
    std::vector<int> deg(m);
    int maxd = 0;
    for (int i = 0; i < m; ++i) {
        deg[i] = (int)(csr.off[i + 1] - csr.off[i]);
        if (deg[i] > maxd) maxd = deg[i];
    }
    std::vector<int> head(maxd + 1, -1), prev(m, -1), next(m, -1);
    auto push_b = [&](int u, int d) {
        prev[u] = -1; next[u] = head[d];
        if (head[d] != -1) prev[head[d]] = u;
        head[d] = u;
    };
    auto pop_b = [&](int u, int d) {
        if (prev[u] != -1) next[prev[u]] = next[u];
        else head[d] = next[u];
        if (next[u] != -1) prev[next[u]] = prev[u];
    };
    for (int i = 0; i < m; ++i) push_b(i, deg[i]);
    std::vector<uint8_t> removed(m, 0);
    std::vector<int> order;
    order.reserve(m);
    int cur = 0;
    for (int step = 0; step < m; ++step) {
        while (head[cur] == -1) ++cur;
        int u = head[cur];
        pop_b(u, cur);
        removed[u] = 1;
        order.push_back(u);
        for (uint64_t e = csr.off[u]; e < csr.off[u + 1]; ++e) {
            int v = csr.adj[e];
            if (!removed[v]) {
                int dv = deg[v];
                pop_b(v, dv); --dv; deg[v] = dv; push_b(v, dv);
                if (dv < cur) cur = dv;
            }
        }
    }
    std::reverse(order.begin(), order.end());
    return order;
}

static int dsatur_csr(const CSR& csr, std::vector<int>& col, int limit_colors) {
    const int m = csr.m;
    col.assign(m, -1);
    const int words = ((std::max(limit_colors, 1) + 63) >> 6) + 1;
    std::vector<uint64_t> adj_col((size_t)m * words, 0);
    std::vector<int> sat(m, 0), rem_deg(m, 0);
    for (int i = 0; i < m; ++i) rem_deg[i] = (int)(csr.off[i + 1] - csr.off[i]);

    struct Node {
        int sat, deg, u;
        bool operator<(const Node& o) const {
            if (sat != o.sat) return sat < o.sat;
            if (deg != o.deg) return deg < o.deg;
            return u > o.u;
        }
    };
    std::priority_queue<Node> pq;
    for (int i = 0; i < m; ++i) pq.push({0, rem_deg[i], i});

    int max_c = 0;
    for (int step = 0; step < m; ++step) {
        int u = -1;
        while (!pq.empty()) {
            Node top = pq.top(); pq.pop();
            if (col[top.u] == -1 && top.sat == sat[top.u] && top.deg == rem_deg[top.u]) {
                u = top.u; break;
            }
        }
        assert(u != -1);
        const uint64_t* bits = adj_col.data() + (size_t)u * words;
        int c = -1;
        for (int w = 0; w < words; ++w) {
            uint64_t inv = ~bits[w];
            if (inv) { c = (w << 6) + __builtin_ctzll(inv); break; }
        }
        if (c < 0) c = words * 64;
        if (c + 1 > max_c) max_c = c + 1;
        col[u] = c;
        if (limit_colors > 0 && c >= limit_colors) return c + 1;
        int cw = c >> 6;
        uint64_t cm = uint64_t(1) << (c & 63);
        for (uint64_t e = csr.off[u]; e < csr.off[u + 1]; ++e) {
            int v = csr.adj[e];
            if (col[v] == -1) {
                rem_deg[v]--;
                uint64_t& word = adj_col[(size_t)v * words + cw];
                if ((word & cm) == 0) { word |= cm; sat[v]++; }
                pq.push({sat[v], rem_deg[v], v});
            }
        }
    }
    return max_c;
}

static bool try_kcolor_tabu(const CSR& csr, int K, std::vector<int>& col, int max_iters = 500000, uint64_t seed = 42) {
    const int m = csr.m;
    if (K <= 0) return m == 0;
    // Guard memory: adj_cnt + tabu = m * K * 6 bytes (uint16_t + int32_t)
    if ((uint64_t)m * K * 6 > 1200000000ULL) return false;
    std::mt19937_64 rng(seed);
    if ((int)col.size() != m) col.assign(m, 0);
    for (int u = 0; u < m; ++u) {
        if (col[u] < 0 || col[u] >= K) col[u] = (int)(rng() % K);
    }
    std::vector<uint16_t> adj_cnt((size_t)m * K, 0);
    for (int u = 0; u < m; ++u) {
        int cu = col[u];
        for (uint64_t e = csr.off[u]; e < csr.off[u + 1]; ++e) {
            adj_cnt[(size_t)csr.adj[e] * K + cu]++;
        }
    }
    int conflicts = 0;
    std::vector<int> conf_list;
    std::vector<int> conf_pos(m, -1);
    auto add_conf = [&](int u) {
        if (conf_pos[u] == -1) { conf_pos[u] = (int)conf_list.size(); conf_list.push_back(u); }
    };
    auto rem_conf = [&](int u) {
        int p = conf_pos[u];
        if (p != -1) {
            int last = conf_list.back();
            conf_list[p] = last; conf_pos[last] = p;
            conf_list.pop_back(); conf_pos[u] = -1;
        }
    };
    for (int u = 0; u < m; ++u) {
        int c = adj_cnt[(size_t)u * K + col[u]];
        if (c > 0) { conflicts += c; add_conf(u); }
    }
    conflicts /= 2;
    if (conflicts == 0) return true;

    std::vector<int32_t> tabu((size_t)m * K, 0);
    for (int iter = 1; iter <= max_iters; ++iter) {
        if (conflicts == 0) return true;
        int best_u = -1, best_c = -1, best_delta = 1e9;
        int ties = 0;
        for (int u : conf_list) {
            int cu = col[u];
            int cur_c = adj_cnt[(size_t)u * K + cu];
            const uint16_t* row = adj_cnt.data() + (size_t)u * K;
            const int32_t* trow = tabu.data() + (size_t)u * K;
            for (int c = 0; c < K; ++c) {
                if (c == cu) continue;
                int delta = (int)row[c] - cur_c;
                if (trow[c] >= iter && conflicts + delta > 0) continue;
                if (delta < best_delta) {
                    best_delta = delta; best_u = u; best_c = c; ties = 1;
                } else if (delta == best_delta && (rng() % (++ties)) == 0) {
                    best_u = u; best_c = c;
                }
            }
        }
        if (best_u == -1) continue;
        int old_c = col[best_u];
        col[best_u] = best_c;
        conflicts += best_delta;
        tabu[(size_t)best_u * K + old_c] = iter + (int)(conflicts * 0.6) + (int)(rng() % 10) + 1;
        for (uint64_t e = csr.off[best_u]; e < csr.off[best_u + 1]; ++e) {
            int v = csr.adj[e];
            size_t base = (size_t)v * K;
            adj_cnt[base + old_c]--;
            adj_cnt[base + best_c]++;
            if (col[v] == old_c && adj_cnt[base + old_c] == 0) rem_conf(v);
            else if (col[v] == best_c && adj_cnt[base + best_c] > 0) add_conf(v);
        }
        if (adj_cnt[(size_t)best_u * K + best_c] == 0) rem_conf(best_u);
        else add_conf(best_u);
    }
    return conflicts == 0;
}

struct ExactSubSolver {
    int m, words;
    std::vector<uint64_t> adj;
    uint64_t nodes = 0, prunes = 0;
    std::vector<int> sol;

    explicit ExactSubSolver(int m_) : m(m_), words((m_ + 63) >> 6), adj((size_t)m_ * ((m_ + 63) >> 6), 0) {}

    inline void add_edge(int u, int v) {
        adj[(size_t)u * words + (v >> 6)] |= (uint64_t(1) << (v & 63));
        adj[(size_t)v * words + (u >> 6)] |= (uint64_t(1) << (u & 63));
    }

    bool search(const std::vector<uint64_t>& P_in, int r, std::vector<int>& cur_clique) {
        nodes++;
        if (r == 0) { sol = cur_clique; return true; }
        int pop = 0;
        for (int w = 0; w < words; ++w) pop += __builtin_popcountll(P_in[w]);
        if (pop < r) { prunes++; return false; }

        std::vector<uint64_t> P = P_in;
        std::vector<uint64_t> Q(words);
        std::vector<int> order, bound;
        order.reserve(pop); bound.reserve(pop);
        int c = 0;
        while (true) {
            bool any = false;
            for (int w = 0; w < words; ++w) { Q[w] = P[w]; if (Q[w]) any = true; }
            if (!any) break;
            ++c;
            for (int w = 0; w < words; ++w) {
                while (Q[w]) {
                    uint64_t b = Q[w] & (~Q[w] + 1);
                    int i = (w << 6) + __builtin_ctzll(b);
                    P[w] ^= b; Q[w] ^= b;
                    const uint64_t* ai = adj.data() + (size_t)i * words;
                    for (int k = w; k < words; ++k) Q[k] &= ~ai[k];
                    order.push_back(i); bound.push_back(c);
                }
            }
        }
        if (c < r) { prunes++; return false; }
        P = P_in;
        std::vector<uint64_t> nextP(words);
        for (int idx = (int)order.size() - 1; idx >= 0; --idx) {
            if (bound[idx] < r) { prunes++; return false; }
            int u = order[idx];
            const uint64_t* au = adj.data() + (size_t)u * words;
            for (int w = 0; w < words; ++w) nextP[w] = P[w] & au[w];
            cur_clique.push_back(u);
            if (search(nextP, r - 1, cur_clique)) return true;
            cur_clique.pop_back();
            P[u >> 6] &= ~(uint64_t(1) << (u & 63));
        }
        return false;
    }
};

static std::vector<uint64_t> build_and_verify_counterexample(const GraphTables& G, const std::vector<int>& clique_orig) {
    assert((int)clique_orig.size() == G.H);
    uint64_t L = 1;
    for (int u : clique_orig) L = lcm_u64(L, G.verts[u].q);
    std::vector<uint64_t> a;
    a.reserve(G.H + 1);
    a.push_back(L);
    for (int u : clique_orig) a.push_back((L / G.verts[u].q) * G.verts[u].p);
    std::sort(a.begin(), a.end());
    for (size_t i = 0; i < a.size(); ++i) {
        assert(a[i] > 0);
        if (i > 0) assert(a[i] > a[i - 1]);
        for (size_t j = i + 1; j < a.size(); ++j) {
            assert(a[j] / gcd_u64(a[i], a[j]) <= (uint64_t)G.H);
        }
    }
    return a;
}

static bool exact_bb_core(
    const GraphTables& G,
    const CSR& csr,
    uint64_t& out_nodes,
    uint64_t& out_prunes,
    std::vector<uint64_t>& out_ce
) {
    const int H = G.H;
    const int m = csr.m;
    std::vector<int> order = smallest_last_csr(csr);
    std::reverse(order.begin(), order.end());
    std::vector<uint8_t> removed(m, 0);
    std::vector<int> mark(m, -1), local_id(m, -1);
    std::vector<int> cand;
    out_nodes = 1; out_prunes = 0;

    for (int u : order) {
        cand.clear();
        for (uint64_t e = csr.off[u]; e < csr.off[u + 1]; ++e) {
            int v = csr.adj[e];
            if (!removed[v]) { cand.push_back(v); mark[v] = u; }
        }
        if ((int)cand.size() < H - 1) { out_prunes++; removed[u] = 1; continue; }

        std::vector<int> cdeg(cand.size(), 0);
        std::vector<uint8_t> calive(cand.size(), 1);
        for (size_t i = 0; i < cand.size(); ++i) local_id[cand[i]] = (int)i;
        for (size_t i = 0; i < cand.size(); ++i) {
            int x = cand[i], d = 0;
            for (uint64_t e = csr.off[x]; e < csr.off[x + 1]; ++e) if (mark[csr.adj[e]] == u) ++d;
            cdeg[i] = d;
        }
        std::vector<int> q;
        for (size_t i = 0; i < cand.size(); ++i) if (cdeg[i] < H - 2) { calive[i] = 0; q.push_back((int)i); }
        for (size_t qh = 0; qh < q.size(); ++qh) {
            int x = cand[q[qh]];
            for (uint64_t e = csr.off[x]; e < csr.off[x + 1]; ++e) {
                int y = csr.adj[e];
                if (mark[y] == u) {
                    int ly = local_id[y];
                    if (calive[ly] && --cdeg[ly] < H - 2) { calive[ly] = 0; q.push_back(ly); }
                }
            }
        }
        std::vector<int> sub_verts;
        for (size_t i = 0; i < cand.size(); ++i) if (calive[i]) sub_verts.push_back(cand[i]);
        for (int v : cand) { mark[v] = -1; local_id[v] = -1; }
        if ((int)sub_verts.size() < H - 1) { out_prunes++; removed[u] = 1; continue; }

        for (size_t i = 0; i < sub_verts.size(); ++i) { mark[sub_verts[i]] = u; local_id[sub_verts[i]] = (int)i; }
        std::vector<int> sub_deg(sub_verts.size(), 0);
        for (size_t i = 0; i < sub_verts.size(); ++i) {
            int x = sub_verts[i], d = 0;
            for (uint64_t e = csr.off[x]; e < csr.off[x + 1]; ++e) if (mark[csr.adj[e]] == u) ++d;
            sub_deg[i] = d;
        }
        std::vector<int> sidx(sub_verts.size());
        std::iota(sidx.begin(), sidx.end(), 0);
        std::sort(sidx.begin(), sidx.end(), [&](int a, int b) {
            return sub_deg[a] != sub_deg[b] ? sub_deg[a] > sub_deg[b] : sub_verts[a] < sub_verts[b];
        });
        std::vector<int> sorted_sub(sub_verts.size());
        for (size_t i = 0; i < sidx.size(); ++i) { sorted_sub[i] = sub_verts[sidx[i]]; local_id[sorted_sub[i]] = (int)i; }
        ExactSubSolver sub((int)sorted_sub.size());
        for (size_t i = 0; i < sorted_sub.size(); ++i) {
            int x = sorted_sub[i];
            for (uint64_t e = csr.off[x]; e < csr.off[x + 1]; ++e) {
                int y = csr.adj[e];
                if (mark[y] == u) {
                    int ly = local_id[y];
                    if (ly > (int)i) sub.add_edge((int)i, ly);
                }
            }
        }
        for (int v : sub_verts) { mark[v] = -1; local_id[v] = -1; }
        std::vector<uint64_t> P(sub.words, ~uint64_t(0));
        if (sub.m & 63) P[sub.words - 1] = (uint64_t(1) << (sub.m & 63)) - 1;
        std::vector<int> cur_clique;
        bool found = sub.search(P, H - 1, cur_clique);
        out_nodes += sub.nodes; out_prunes += sub.prunes;
        if (found) {
            std::vector<int> orig_clique;
            orig_clique.push_back(csr.core_to_orig[u]);
            for (int li : sub.sol) orig_clique.push_back(csr.core_to_orig[sorted_sub[li]]);
            out_ce = build_and_verify_counterexample(G, orig_clique);
            return true;
        }
        removed[u] = 1;
    }
    return false;
}

static void save_certificate(
    const std::string& path,
    const GraphTables& G,
    const std::vector<int>& peel_order,
    const std::vector<int>& color
) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "Warning: failed to write cert to " << path << "\n";
        return;
    }
    // Format:
    // H num_verts peel_len core_len
    // peel_len lines: p q
    // core_len lines: p q color
    int core_len = 0;
    std::vector<uint8_t> peeled(G.num_verts, 0);
    for (int u : peel_order) peeled[u] = 1;
    for (int u = 0; u < G.num_verts; ++u) if (!peeled[u]) ++core_len;
    out << G.H << " " << G.num_verts << " " << peel_order.size() << " " << core_len << "\n";
    for (int u : peel_order) {
        out << G.verts[u].p << " " << G.verts[u].q << "\n";
    }
    for (int u = 0; u < G.num_verts; ++u) {
        if (!peeled[u]) {
            out << G.verts[u].p << " " << G.verts[u].q << " " << color[u] << "\n";
        }
    }
}

static SolveResult solve_one(
    int H,
    bool verify_brute,
    bool verify_fast,
    int csr_edge_limit_millions,
    const std::string& strategy_mode,
    const std::string& cert_path
) {
    auto t0 = std::chrono::steady_clock::now();
    SolveResult res;
    res.H = H;
    res.n = H + 1;
    GraphTables G(H);
    const int n = G.num_verts;
    const int S = G.stride;
    res.vertices = n;

    if (H <= 1) {
        res.proved = true;
        res.best_colors = 0;
        res.method = "trivial";
        res.nodes = 1;
        res.cert_ok = true;
        res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return res;
    }

    // Step 1: exact degrees (popcount bitset!) + (H-1)-core peeling using O(|V| + H^2) RAM
    auto tp0 = std::chrono::steady_clock::now();
    std::vector<int32_t> deg(n, 0);
    std::vector<uint8_t> alive_grid((size_t)S * S, 0);
    uint64_t sum_deg = 0;
    for (int u = 0; u < n; ++u) {
        int32_t d = G.exact_degree(u);
        deg[u] = d;
        sum_deg += (uint64_t)d;
        alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 1;
    }
    res.edges = sum_deg / 2;

    std::vector<int> peel_order;
    peel_order.reserve(n);
    std::vector<int> cur_layer, next_layer;
    for (int u = 0; u < n; ++u) {
        if (deg[u] < H - 1) {
            alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q] = 0;
            cur_layer.push_back(u);
        }
    }
    const int32_t* __restrict vp = G.vid.data();
    int rounds = 0;
    while (!cur_layer.empty()) {
        ++rounds;
        next_layer.clear();
        for (int u : cur_layer) {
            peel_order.push_back(u);
            G.for_each_neighbor_grid(u, [&](size_t idx) {
                if (alive_grid[idx]) {
                    int v = vp[idx];
                    if (--deg[v] < H - 1) {
                        alive_grid[idx] = 0;
                        next_layer.push_back(v);
                    }
                }
            });
        }
        cur_layer.swap(next_layer);
    }
    res.peel_rounds = rounds;
    std::vector<int> core;
    core.reserve(n - (int)peel_order.size());
    uint64_t core_deg_sum = 0;
    for (int u = 0; u < n; ++u) {
        if (alive_grid[(size_t)G.verts[u].p * S + G.verts[u].q]) {
            core.push_back(u);
            core_deg_sum += (uint64_t)deg[u];
        }
    }
    res.core_vertices = (int)core.size();
    res.core_edges = core_deg_sum / 2;
    res.peel_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();

    if (core.empty()) {
        res.proved = true;
        res.best_colors = 0;
        res.method = "core_empty";
        res.nodes = 1;
        res.prunes = 1;
        if (verify_brute || verify_fast) {
            auto tv0 = std::chrono::steady_clock::now();
            std::vector<int> dummy(n, -1);
            res.cert_ok = verify_certificate(G, peel_order, dummy, verify_brute);
            res.verify_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tv0).count();
            assert(res.cert_ok);
        }
        if (!cert_path.empty()) {
            std::vector<int> dummy(n, -1);
            save_certificate(cert_path, G, peel_order, dummy);
        }
        res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return res;
    }

    // Step 2: fast O(|V| + H^2) RAM coloring strategies
    auto tc0 = std::chrono::steady_clock::now();
    std::vector<int> color, best_color;
    std::vector<int16_t> col_grid((size_t)S * S, -1);
    int best_c = 1e9;
    std::string best_method;

    auto try_grid_order = [&](const std::vector<int>& ord, const std::string& name, int early_stop, bool allow_recolor) -> bool {
        int nr = 0, nk = 0;
        int c = greedy_color_grid(G, ord, color, col_grid, early_stop, allow_recolor, &nr, &nk);
        if (c < best_c) {
            best_c = c;
            best_color = color;
            best_method = (nr > 0 || nk > 0) ? (name + "+recolor") : name;
            res.recolors = nr;
            res.kempe = nk;
        }
        return c <= H - 1;
    };

    bool ok = false;
    std::vector<int> ord_deg = core;
    std::sort(ord_deg.begin(), ord_deg.end(), [&](int a, int b) {
        return deg[a] != deg[b] ? deg[a] > deg[b] : a < b;
    });

    if (strategy_mode == "core-deg") {
        ok = try_grid_order(ord_deg, "otf_core_deg", H - 1, true);
    } else if (strategy_mode == "sl") {
        std::vector<int> ord_sl = smallest_last_otf(G, core, deg);
        ok = try_grid_order(ord_sl, "otf_smallest_last", H - 1, true);
    } else if (strategy_mode == "bench-sl") {
        std::vector<int> ord_sl = smallest_last_otf(G, core, deg);
        ok = try_grid_order(ord_sl, "otf_smallest_last", 0, false);
    } else if (strategy_mode == "bench-deg") {
        ok = try_grid_order(ord_deg, "otf_core_deg", 0, false);
    } else {
        // Default auto: core-deg desc with online 1-step recolor + Kempe swap (O(|V|+H^2) RAM, blazingly fast!)
        ok = try_grid_order(ord_deg, "otf_core_deg", H - 1, true);
        if (!ok) {
            std::vector<int> ord_sl = smallest_last_otf(G, core, deg);
            ok = try_grid_order(ord_sl, "otf_smallest_last", H - 1, true);
        }
        if (!ok) {
            int c = greedy_color_classes_grid(G, ord_deg, color, H - 1);
            if (c < best_c) { best_c = c; best_color = color; best_method = "otf_classes_deg"; }
            ok = (c <= H - 1);
        }
        if (!ok) {
            std::vector<int> ord_q = core;
            std::sort(ord_q.begin(), ord_q.end(), [&](int a, int b) {
                return G.verts[a].q != G.verts[b].q ? G.verts[a].q < G.verts[b].q : G.verts[a].p < G.verts[b].p;
            });
            ok = try_grid_order(ord_q, "otf_q_asc", H - 1, true);
        }
        if (!ok) {
            std::vector<int> ord_p = core;
            ok = try_grid_order(ord_p, "otf_p_asc", H - 1, true);
        }
        // Step 2b: random-tie degree orders with online recoloring (still O(|V|+H^2) RAM, zero CSR!)
        if (!ok) {
            std::mt19937_64 rng(20261219ULL + H);
            for (int trial = 0; trial < 3 && !ok; ++trial) {
                std::vector<int> ord_r = core;
                std::vector<int> jitter(n, 0);
                for (int u : core) jitter[u] = deg[u] + (int)(rng() % (std::max(H / 8, 4)));
                std::sort(ord_r.begin(), ord_r.end(), [&](int a, int b) {
                    return jitter[a] != jitter[b] ? jitter[a] > jitter[b] : a < b;
                });
                ok = try_grid_order(ord_r, "otf_jitter_deg", H - 1, true);
            }
        }
    }

    // Step 3: CSR fallback (DSATUR, TabuCol, exact branch-and-bound)
    if (!ok && core_deg_sum <= (uint64_t)csr_edge_limit_millions * 1000000ULL) {
        CSR csr = build_core_csr(G, alive_grid, core, core_deg_sum);
        std::vector<int> ccol;

        // 3a. DSATUR
        int c_ds = dsatur_csr(csr, ccol, H - 1);
        if (c_ds < best_c) {
            best_c = c_ds;
            best_method = "csr_dsatur";
            best_color.assign(n, -1);
            for (int i = 0; i < csr.m; ++i) best_color[csr.core_to_orig[i]] = ccol[i];
        }
        if (c_ds <= H - 1) ok = true;

        // 3b. TabuCol targeting K = H - 1
        if (!ok) {
            std::vector<int> init_col(csr.m, -1);
            for (int i = 0; i < csr.m; ++i) init_col[i] = best_color[csr.core_to_orig[i]];
            for (int seed = 0; seed < 3 && !ok; ++seed) {
                std::vector<int> cur = init_col;
                if (try_kcolor_tabu(csr, H - 1, cur, 1000000, 12345ULL + H * 31 + seed)) {
                    best_c = H - 1;
                    best_method = "csr_tabucol";
                    best_color.assign(n, -1);
                    for (int i = 0; i < csr.m; ++i) best_color[csr.core_to_orig[i]] = cur[i];
                    ok = true;
                }
            }
        }

        if (ok) {
            res.proved = true;
            res.nodes = 1;
            res.prunes = 1;
        } else {
            // 3c. Exact branch-and-bound clique decision!
            uint64_t bn = 0, bp = 0;
            std::vector<uint64_t> ce;
            bool found = exact_bb_core(G, csr, bn, bp, ce);
            res.nodes = bn;
            res.prunes = bp;
            res.method = "csr_exact_bb";
            res.proved = true;
            if (found) {
                res.found_counterexample = true;
                res.counterexample = std::move(ce);
            }
        }
    } else if (ok) {
        res.proved = true;
        res.nodes = 1;
        res.prunes = 1;
    } else {
        res.proved = false;
        res.method = "unresolved_ram_limit";
    }

    res.best_colors = best_c;
    if (res.method.empty()) res.method = best_method;
    res.color_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();

    if (res.proved && !res.found_counterexample && res.best_colors <= H - 1 && (verify_brute || verify_fast)) {
        auto tv0 = std::chrono::steady_clock::now();
        res.cert_ok = verify_certificate(G, peel_order, best_color, verify_brute);
        res.verify_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tv0).count();
        assert(res.cert_ok);
    }
    if (res.proved && !res.found_counterexample && res.best_colors <= H - 1 && !cert_path.empty()) {
        save_certificate(cert_path, G, peel_order, best_color);
    }

    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return res;
}

static void print_json(const SolveResult& r, std::ostream& os) {
    os << "{\"n\":" << r.n
       << ",\"H\":" << r.H
       << ",\"vertices\":" << r.vertices
       << ",\"edges\":" << r.edges
       << ",\"core_vertices\":" << r.core_vertices
       << ",\"core_edges\":" << r.core_edges
       << ",\"peel_rounds\":" << r.peel_rounds
       << ",\"colors\":" << r.best_colors
       << ",\"margin\":" << (r.proved && !r.found_counterexample && r.best_colors <= r.H - 1 ? (r.H - 1 - r.best_colors) : -999)
       << ",\"method\":\"" << r.method << "\""
       << ",\"recolors\":" << r.recolors
       << ",\"kempe\":" << r.kempe
       << ",\"nodes\":" << r.nodes
       << ",\"prunes\":" << r.prunes
       << ",\"proved\":" << (r.proved ? "true" : "false")
       << ",\"cert_ok\":" << (r.cert_ok ? "true" : "false")
       << ",\"counterexample\":[";
    for (size_t i = 0; i < r.counterexample.size(); ++i) {
        if (i) os << ",";
        os << r.counterexample[i];
    }
    os << "],\"peel_s\":" << std::fixed << std::setprecision(5) << r.peel_seconds
       << ",\"color_s\":" << std::fixed << std::setprecision(5) << r.color_seconds
       << ",\"verify_s\":" << std::fixed << std::setprecision(5) << r.verify_seconds
       << ",\"seconds\":" << std::fixed << std::setprecision(5) << r.seconds
       << "}\n";
}

static void run_selftest(int max_H) {
    std::cout << "Running exact bitset-generator & popcount-degree self-test vs brute force for H=1.." << max_H << "...\n";
    uint64_t total_edges = 0;
    for (int H = 1; H <= max_H; ++H) {
        GraphTables G(H);
        const int n = G.num_verts;
        std::vector<int> seen(n, 0);
        int stamp = 0;
        uint64_t e_fast = 0, e_brute = 0;
        for (int u = 0; u < n; ++u) {
            ++stamp;
            int32_t d_pop = G.exact_degree(u);
            int32_t d_gen = 0;
            G.for_each_neighbor(u, [&](int v) {
                assert(v >= 0 && v < n && v != u);
                assert(seen[v] != stamp);
                seen[v] = stamp;
                assert(G.adjacent_direct(u, v));
                ++d_gen;
            });
            assert(d_pop == d_gen);
            int32_t d_brute = 0;
            for (int v = 0; v < n; ++v) {
                if (G.adjacent_direct(u, v)) {
                    assert(seen[v] == stamp);
                    ++d_brute;
                }
            }
            assert(d_gen == d_brute);
            e_fast += d_gen;
            e_brute += d_brute;
        }
        assert(e_fast == e_brute);
        total_edges += e_fast / 2;
    }
    std::cout << "PASS: exact bijection and popcount degree verified for all H=1.." << max_H
              << " (total undirected edges checked: " << total_edges << ").\n";
}

int main(int argc, char** argv) {
    int lo = 2, hi = 100, threads = 1;
    int verify_brute_max = 100;
    bool verify_fast_all = false;
    bool selftest = false;
    int selftest_max = 90;
    int csr_edge_limit_m = 200; // 200M directed edges = 800MB RAM
    int max_seconds = 0;        // 0 = no deadline
    std::string out_path;
    std::string cert_dir;
    std::string cert_for_csv;
    std::string strategy = "auto";
    bool append_mode = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--lo" && i + 1 < argc) lo = std::stoi(argv[++i]);
        else if (arg == "--hi" && i + 1 < argc) hi = std::stoi(argv[++i]);
        else if (arg == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (arg == "--verify-brute-max" && i + 1 < argc) verify_brute_max = std::stoi(argv[++i]);
        else if (arg == "--verify-fast-all") verify_fast_all = true;
        else if (arg == "--selftest") selftest = true;
        else if (arg == "--selftest-max" && i + 1 < argc) selftest_max = std::stoi(argv[++i]);
        else if (arg == "--csr-limit-m" && i + 1 < argc) csr_edge_limit_m = std::stoi(argv[++i]);
        else if (arg == "--max-seconds" && i + 1 < argc) max_seconds = std::stoi(argv[++i]);
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (arg == "--cert-dir" && i + 1 < argc) cert_dir = argv[++i];
        else if (arg == "--cert-for" && i + 1 < argc) cert_for_csv = argv[++i];
        else if (arg == "--strategy" && i + 1 < argc) strategy = argv[++i];
        else if (arg == "--append") append_mode = true;
        else {
            std::cerr << "Unknown arg: " << arg << "\n";
            return 1;
        }
    }
    if (threads < 1) threads = 1;
    if (threads > 2) threads = 2; // enforce <= 2 cores constraint

    std::vector<uint8_t> save_cert_flag(hi + 1, 0);
    if (!cert_dir.empty() && !cert_for_csv.empty()) {
        std::stringstream ss(cert_for_csv);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) {
                int v = std::stoi(tok);
                if (v >= 0 && v <= hi) save_cert_flag[v] = 1;
            }
        }
    }

    if (selftest) {
        run_selftest(selftest_max);
        return 0;
    }

    std::ofstream fout;
    std::ostream* out = &std::cout;
    if (!out_path.empty()) {
        auto mode = std::ios::out | (append_mode ? std::ios::app : std::ios::trunc);
        fout.open(out_path, mode);
        if (!fout) {
            std::cerr << "Failed to open " << out_path << "\n";
            return 1;
        }
        out = &fout;
    }

    auto t_start = std::chrono::steady_clock::now();
    std::atomic<int> next_n(lo);
    std::atomic<bool> stop_flag(false);
    std::mutex io_mtx;
    std::vector<SolveResult> buf(hi - lo + 1);
    std::vector<uint8_t> done(hi - lo + 1, 0);
    int write_idx = 0;

    auto worker_fn = [&]() {
        while (!stop_flag.load(std::memory_order_relaxed)) {
            if (max_seconds > 0) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (elapsed >= max_seconds) {
                    stop_flag.store(true, std::memory_order_relaxed);
                    break;
                }
            }
            int n = next_n.fetch_add(1, std::memory_order_relaxed);
            if (n > hi) break;
            int H = n - 1;
            bool vb = (H <= verify_brute_max);
            bool vf = verify_fast_all;
            std::string cpath;
            if (!cert_dir.empty() && n <= hi && save_cert_flag[n]) {
                cpath = cert_dir + "/cert_n" + std::to_string(n) + ".txt";
            }
            SolveResult r = solve_one(H, vb, vf, csr_edge_limit_m, strategy, cpath);
            if (r.found_counterexample || !r.proved) {
                stop_flag.store(true, std::memory_order_relaxed);
            }
            {
                std::lock_guard<std::mutex> lk(io_mtx);
                buf[n - lo] = std::move(r);
                done[n - lo] = 1;
                while (write_idx < (int)done.size() && done[write_idx]) {
                    print_json(buf[write_idx], *out);
                    out->flush();
                    ++write_idx;
                }
            }
        }
    };

    std::vector<std::thread> workers;
    for (int t = 0; t < threads; ++t) workers.emplace_back(worker_fn);
    for (auto& th : workers) th.join();

    // Flush any remaining contiguous results in case of early stop
    while (write_idx < (int)done.size() && done[write_idx]) {
        print_json(buf[write_idx], *out);
        out->flush();
        ++write_idx;
    }

    return 0;
}
