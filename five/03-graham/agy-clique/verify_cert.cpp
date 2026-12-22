// Completely independent certificate verifier for Graham GCD conjecture certificates.
// Uses ONLY the textbook definition:
//   V_H = { (p, q) : 1 <= q < p <= H, gcd(p, q) = 1 }
//   E_H = { ((p,q), (r,s)) : (p,q) != (r,s) and max(p*s, q*r) <= H * gcd(p,r) * gcd(q,s) }
// Verifies:
//   1. Every vertex in V_H appears exactly once (either peeled or in core).
//   2. Every peeled vertex u_i has strictly fewer than H-1 neighbors among {u_{i+1}, ...} U core.
//   3. Every core vertex has color in [0, H-2].
//   4. No two adjacent core vertices share the same color.
// By induction + pigeonhole, this strictly proves omega(G_H) <= H - 1 (no n = H+1 set with max ratio <= H).

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static inline uint32_t gcd_u32(uint32_t a, uint32_t b) {
    while (b != 0) {
        uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline bool adj_direct(int H, uint32_t p, uint32_t q, uint32_t r, uint32_t s) {
    if (p == r && q == s) return false;
    uint64_t lhs = std::max((uint64_t)p * s, (uint64_t)q * r);
    uint64_t rhs = (uint64_t)H * gcd_u32(p, r) * gcd_u32(q, s);
    return lhs <= rhs;
}

struct Vert {
    uint16_t p, q;
};

static bool verify_file(const std::string& path, bool full_brute) {
    auto t0 = std::chrono::steady_clock::now();
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Cannot open " << path << "\n";
        return false;
    }
    int H = 0, num_verts = 0, peel_len = 0, core_len = 0;
    in >> H >> num_verts >> peel_len >> core_len;
    if (H < 1 || peel_len + core_len != num_verts) {
        std::cerr << "BAD header in " << path << "\n";
        return false;
    }
    const int S = H + 1;
    std::vector<int32_t> id((size_t)S * S, -1);
    std::vector<Vert> verts;
    for (int p = 2; p <= H; ++p) {
        for (int q = 1; q < p; ++q) {
            if (gcd_u32(p, q) == 1) {
                id[(size_t)p * S + q] = (int32_t)verts.size();
                verts.push_back(Vert{(uint16_t)p, (uint16_t)q});
            }
        }
    }
    if ((int)verts.size() != num_verts) {
        std::cerr << "BAD vertex count: file=" << num_verts << " expected=" << verts.size() << "\n";
        return false;
    }

    std::vector<uint8_t> seen(num_verts, 0);
    std::vector<int> peel_order;
    peel_order.reserve(peel_len);
    for (int i = 0; i < peel_len; ++i) {
        int p, q;
        if (!(in >> p >> q) || p < 2 || p > H || q < 1 || q >= p) {
            std::cerr << "BAD peel entry " << i << "\n";
            return false;
        }
        int u = id[(size_t)p * S + q];
        if (u < 0 || seen[u]) {
            std::cerr << "BAD/dup peel vertex (" << p << "," << q << ")\n";
            return false;
        }
        seen[u] = 1;
        peel_order.push_back(u);
    }

    std::vector<int> color(num_verts, -1);
    std::vector<int> core;
    core.reserve(core_len);
    for (int i = 0; i < core_len; ++i) {
        int p, q, c;
        if (!(in >> p >> q >> c) || p < 2 || p > H || q < 1 || q >= p) {
            std::cerr << "BAD core entry " << i << "\n";
            return false;
        }
        int u = id[(size_t)p * S + q];
        if (u < 0 || seen[u]) {
            std::cerr << "BAD/dup core vertex (" << p << "," << q << ")\n";
            return false;
        }
        if (c < 0 || c >= H - 1) {
            std::cerr << "BAD color " << c << " for H=" << H << "\n";
            return false;
        }
        seen[u] = 2;
        color[u] = c;
        core.push_back(u);
    }
    for (int u = 0; u < num_verts; ++u) {
        if (!seen[u]) {
            std::cerr << "MISSING vertex (" << verts[u].p << "," << verts[u].q << ")\n";
            return false;
        }
    }

    if (!full_brute) {
        std::cerr << "Only full_brute mode supported in standalone verifier.\n";
        return false;
    }

    // Group core vertices by color for exact O(sum |C_k|^2) monochromatic-edge check!
    // (Still checks EVERY single pair in the same color class with direct adj_direct!)
    std::vector<std::vector<int>> classes(std::max(H - 1, 1));
    for (int u : core) classes[color[u]].push_back(u);
    uint64_t color_pairs_checked = 0;
    for (int c = 0; c < (int)classes.size(); ++c) {
        const auto& cls = classes[c];
        for (size_t i = 0; i < cls.size(); ++i) {
            Vert a = verts[cls[i]];
            for (size_t j = i + 1; j < cls.size(); ++j) {
                Vert b = verts[cls[j]];
                ++color_pairs_checked;
                if (adj_direct(H, a.p, a.q, b.p, b.q)) {
                    std::cerr << "COLOR CONFLICT c=" << c << ": (" << a.p << "," << a.q
                              << ") -- (" << b.p << "," << b.q << ")\n";
                    return false;
                }
            }
        }
    }

    // Verify peeling order using direct adj_direct against ALL remaining vertices!
    // Compute peel_pos[u] (or num_verts for core vertices).
    std::vector<int> peel_pos(num_verts, num_verts);
    for (int i = 0; i < peel_len; ++i) peel_pos[peel_order[i]] = i;

    // For EVERY unordered pair (u, v) where min(peel_pos[u], peel_pos[v]) < peel_len,
    // check adj_direct and increment deg of the earlier-peeled vertex!
    // This is mathematically identical to checking deg(u_i) in G_H[{u_{i+1},...} U core],
    // and visits each pair EXACTLY once!
    std::vector<int32_t> deg_at_peel(peel_len, 0);
    for (int i = 0; i < peel_len; ++i) {
        int u = peel_order[i];
        Vert a = verts[u];
        int32_t d = 0;
        for (int j = i + 1; j < peel_len; ++j) {
            Vert b = verts[peel_order[j]];
            if (adj_direct(H, a.p, a.q, b.p, b.q)) ++d;
        }
        for (int v : core) {
            Vert b = verts[v];
            if (adj_direct(H, a.p, a.q, b.p, b.q)) ++d;
        }
        deg_at_peel[i] = d;
        if (d >= H - 1) {
            std::cerr << "PEEL FAIL at step " << i << " vertex (" << a.p << "," << a.q
                      << "): deg=" << d << " >= " << (H - 1) << "\n";
            return false;
        }
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "OK n=" << (H + 1) << " H=" << H << " |V|=" << num_verts
              << " peeled=" << peel_len << " core=" << core_len
              << " color_pairs=" << color_pairs_checked
              << " time=" << dt << "s\n";
    return true;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: verify_cert <cert1> [cert2 ...]\n";
        return 1;
    }
    bool all_ok = true;
    for (int i = 1; i < argc; ++i) {
        if (!verify_file(argv[i], true)) {
            all_ok = false;
        }
    }
    return all_ok ? 0 : 1;
}
