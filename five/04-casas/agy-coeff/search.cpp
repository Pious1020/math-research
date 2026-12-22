#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Poly {
    int c[13];
    int deg;
};

static int mod_pow(int a, int e, int p) {
    int r = 1;
    a %= p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return r;
}

static int gcd_int(int a, int b) {
    while (b != 0) {
        int t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static int primitive_root(int p) {
    for (int g = 2; g < p; ++g) {
        bool ok = true;
        for (int d = 1; d < p - 1; ++d) {
            if ((p - 1) % d == 0 && mod_pow(g, d, p) == 1) {
                ok = false;
                break;
            }
        }
        if (ok) return g;
    }
    return 1;
}

struct SearchContext {
    int p;
    int g;
    std::array<int, 64> inv;
    int binom[13][13];

    explicit SearchContext(int prime) : p(prime), g(primitive_root(prime)) {
        inv.fill(0);
        for (int a = 1; a < p; ++a) {
            inv[a] = mod_pow(a, p - 2, p);
        }
        for (int i = 0; i <= 12; ++i) {
            for (int j = 0; j <= 12; ++j) {
                binom[i][j] = 0;
            }
            binom[i][0] = 1 % p;
            for (int j = 1; j <= i; ++j) {
                binom[i][j] = (binom[i - 1][j - 1] + binom[i - 1][j]) % p;
            }
        }
    }

    // Returns true iff deg(gcd(a, b)) > 0 over F_p.
    // Note: a is always nonzero (monic deg 12). If b == 0, gcd(a, 0) = a has deg 12 > 0.
    inline bool gcd_positive(Poly a, Poly b) const {
        if (b.deg < 0) return true;
        while (b.deg > 0) {
            int inv_lead = inv[b.c[b.deg]];
            while (a.deg >= b.deg) {
                int lead = (a.c[a.deg] * inv_lead) % p;
                int shift = a.deg - b.deg;
                for (int i = 0; i <= b.deg; ++i) {
                    int v = a.c[i + shift] - lead * b.c[i];
                    v %= p;
                    if (v < 0) v += p;
                    a.c[i + shift] = v;
                }
                while (a.deg >= 0 && a.c[a.deg] == 0) --a.deg;
            }
            Poly tmp = a;
            a = b;
            b = tmp;
        }
        return b.deg < 0;
    }

    // Compute exact gcd(a, b) monic over F_p.
    Poly poly_gcd(Poly a, Poly b) const {
        if (b.deg < 0) {
            if (a.deg >= 0) {
                int inv_lead = inv[a.c[a.deg]];
                for (int i = 0; i <= a.deg; ++i) a.c[i] = (a.c[i] * inv_lead) % p;
            }
            return a;
        }
        while (b.deg >= 0) {
            int inv_lead = inv[b.c[b.deg]];
            while (a.deg >= b.deg) {
                int lead = (a.c[a.deg] * inv_lead) % p;
                int shift = a.deg - b.deg;
                for (int i = 0; i <= b.deg; ++i) {
                    int v = a.c[i + shift] - lead * b.c[i];
                    v %= p;
                    if (v < 0) v += p;
                    a.c[i + shift] = v;
                }
                while (a.deg >= 0 && a.c[a.deg] == 0) --a.deg;
            }
            Poly tmp = a;
            a = b;
            b = tmp;
        }
        if (a.deg >= 0) {
            int inv_lead = inv[a.c[a.deg]];
            for (int i = 0; i <= a.deg; ++i) a.c[i] = (a.c[i] * inv_lead) % p;
        }
        return a;
    }

    inline int eval_poly(const Poly& f, int x) const {
        int val = 0;
        for (int i = f.deg; i >= 0; --i) {
            val = (val * x + f.c[i]) % p;
        }
        return val;
    }

    // Check if f has any root in F_p, and also check if f splits completely into linear factors over F_p.
    void analyze_roots(const Poly& f, bool& has_base_root, bool& splits_over_fp) const {
        has_base_root = false;
        int total_mult = 0;
        Poly cur = f;
        for (int r = 0; r < p; ++r) {
            if (eval_poly(f, r) == 0) {
                has_base_root = true;
                // Divide out (x - r) repeatedly to get multiplicity
                while (cur.deg >= 1) {
                    // Synthetic division by (x - r)
                    Poly q;
                    for (int i = 0; i < 13; ++i) q.c[i] = 0;
                    int rem = 0;
                    for (int i = cur.deg; i >= 1; --i) {
                        int coeff = (cur.c[i] + rem) % p;
                        q.c[i - 1] = coeff;
                        rem = (coeff * r) % p;
                    }
                    rem = (cur.c[0] + rem) % p;
                    if (rem != 0) break;
                    q.deg = cur.deg - 1;
                    while (q.deg >= 0 && q.c[q.deg] == 0) --q.deg;
                    cur = q;
                    ++total_mult;
                }
            }
        }
        splits_over_fp = (total_mult == f.deg);
    }
};

struct PassingOrbit {
    std::array<int, 13> c; // c[0..12]
    uint64_t orbit_size;
    bool splits_over_fp;
    bool all_k_have_base_root;
    std::array<int, 12> gcd_deg;        // index 1..11
    std::array<bool, 12> gcd_has_base;  // index 1..11
    std::array<bool, 12> gcd_splits;    // index 1..11
};

struct WorkItem {
    int j_star;     // 1..10
    int c_j_star;   // coset rep
    int next_idx;   // j_star - 1 (or 0 if j_star == 1)
    int next_val;   // value at next_idx (0 if j_star == 1)
    int d0;
    std::vector<int> H;
};

struct WorkerStats {
    uint64_t orbits_tested = 0;
    uint64_t poly_weight_checked = 0;
    std::array<uint64_t, 12> survived_orbits{}; // index 1..11
    std::array<uint64_t, 12> survived_polys{};  // index 1..11
    uint64_t passing_orbits = 0;
    uint64_t passing_polys = 0;
    uint64_t split_passing_orbits = 0;
    uint64_t split_passing_polys = 0;
    uint64_t nonsplit_passing_orbits = 0;
    uint64_t nonsplit_passing_polys = 0;
    uint64_t all_base_orbits = 0;
    uint64_t all_base_polys = 0;
    uint64_t some_ext_only_orbits = 0;
    uint64_t some_ext_only_polys = 0;
    uint64_t nonsplit_all_base_orbits = 0;
    uint64_t nonsplit_all_base_polys = 0;
    uint64_t nonsplit_some_ext_only_orbits = 0;
    uint64_t nonsplit_some_ext_only_polys = 0;
    std::vector<PassingOrbit> examples;
};

static void record_pass(const SearchContext& ctx, const Poly& f, uint64_t orb_sz, WorkerStats& st) {
    st.passing_orbits += 1;
    st.passing_polys += orb_sz;

    bool f_base = false, f_splits = false;
    ctx.analyze_roots(f, f_base, f_splits);
    if (f_splits) {
        st.split_passing_orbits += 1;
        st.split_passing_polys += orb_sz;
    } else {
        st.nonsplit_passing_orbits += 1;
        st.nonsplit_passing_polys += orb_sz;
    }

    PassingOrbit po;
    for (int i = 0; i <= 12; ++i) po.c[i] = f.c[i];
    po.orbit_size = orb_sz;
    po.splits_over_fp = f_splits;
    po.gcd_deg.fill(0);
    po.gcd_has_base.fill(false);
    po.gcd_splits.fill(false);

    bool all_base = true;
    for (int k = 1; k <= 11; ++k) {
        Poly fk;
        fk.deg = -1;
        for (int j = k; j <= 12; ++j) {
            int val = (ctx.binom[j][k] * f.c[j]) % ctx.p;
            fk.c[j - k] = val;
            if (val != 0) fk.deg = j - k;
        }
        Poly gk = ctx.poly_gcd(f, fk);
        bool g_base = false, g_splits = false;
        ctx.analyze_roots(gk, g_base, g_splits);
        po.gcd_deg[k] = gk.deg;
        po.gcd_has_base[k] = g_base;
        po.gcd_splits[k] = g_splits;
        if (!g_base) all_base = false;
    }
    po.all_k_have_base_root = all_base;

    if (all_base) {
        st.all_base_orbits += 1;
        st.all_base_polys += orb_sz;
        if (!f_splits) {
            st.nonsplit_all_base_orbits += 1;
            st.nonsplit_all_base_polys += orb_sz;
        }
    } else {
        st.some_ext_only_orbits += 1;
        st.some_ext_only_polys += orb_sz;
        if (!f_splits) {
            st.nonsplit_some_ext_only_orbits += 1;
            st.nonsplit_some_ext_only_polys += orb_sz;
        }
    }

    st.examples.push_back(po);
}

static void check_canonical_and_test(
    const SearchContext& ctx,
    const WorkItem& item,
    Poly& f,
    WorkerStats& st
) {
    const int p = ctx.p;
    int stab = 1;
    if (item.d0 > 1) {
        for (int z : item.H) {
            if (z == 1) continue;
            // Compare z . c with c lexicographically from j_star - 1 down to 1
            int cmp = 0;
            int zp = z; // will compute z^(12-j)
            // Compute powers of z as j goes from j_star-1 down to 1:
            // Actually 12 - j increases by 1 as j decreases by 1!
            int pow_z = mod_pow(z, 12 - (item.j_star - 1), p);
            for (int j = item.j_star - 1; j >= 1; --j) {
                int zc = (pow_z * f.c[j]) % p;
                if (zc < f.c[j]) {
                    cmp = -1;
                    break;
                } else if (zc > f.c[j]) {
                    cmp = 1;
                    break;
                }
                pow_z = (pow_z * z) % p;
            }
            if (cmp < 0) return; // Not lexicographically minimal in H-orbit
            if (cmp == 0) ++stab;
        }
    }

    uint64_t orb_sz = static_cast<uint64_t>((p - 1) / stab);
    st.orbits_tested += 1;
    st.poly_weight_checked += orb_sz;

    // Screen Hasse derivatives in descending order k = 11 down to 1
    for (int k = 11; k >= 1; --k) {
        Poly fk;
        fk.deg = -1;
        for (int j = k; j <= 12; ++j) {
            int val = (ctx.binom[j][k] * f.c[j]) % p;
            fk.c[j - k] = val;
            if (val != 0) fk.deg = j - k;
        }
        if (!ctx.gcd_positive(f, fk)) {
            return;
        }
        st.survived_orbits[k] += 1;
        st.survived_polys[k] += orb_sz;
    }

    record_pass(ctx, f, orb_sz, st);
}

static void recurse_fill(
    const SearchContext& ctx,
    const WorkItem& item,
    int idx,
    Poly& f,
    WorkerStats& st
) {
    if (idx == 0) {
        check_canonical_and_test(ctx, item, f, st);
        return;
    }
    for (int v = 0; v < ctx.p; ++v) {
        f.c[idx] = v;
        recurse_fill(ctx, item, idx - 1, f, st);
    }
}

static void run_work_item(const SearchContext& ctx, const WorkItem& item, WorkerStats& st) {
    Poly f;
    for (int i = 0; i < 13; ++i) f.c[i] = 0;
    f.c[12] = 1;
    f.deg = 12;
    f.c[item.j_star] = item.c_j_star;
    if (item.j_star == 1) {
        check_canonical_and_test(ctx, item, f, st);
    } else {
        f.c[item.next_idx] = item.next_val;
        recurse_fill(ctx, item, item.next_idx - 1, f, st);
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <prime p> <output_json_path> [threads<=2]\n";
        return 1;
    }
    int p = std::stoi(argv[1]);
    std::string out_path = argv[2];
    int nthreads = (argc >= 4) ? std::stoi(argv[3]) : 2;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 2) nthreads = 2; // Hard cap at 2 CPU cores

    auto t0 = std::chrono::steady_clock::now();
    SearchContext ctx(p);

    // Build work items for j_star = 10 down to 1
    std::vector<WorkItem> items;
    for (int j_star = 10; j_star >= 1; --j_star) {
        int w = 12 - j_star;
        int d0 = gcd_int(w, p - 1);
        std::vector<int> H;
        for (int z = 1; z < p; ++z) {
            if (mod_pow(z, d0, p) == 1) H.push_back(z);
        }
        for (int m = 0; m < d0; ++m) {
            int c_j_star = mod_pow(ctx.g, m, p);
            if (j_star == 1) {
                items.push_back(WorkItem{j_star, c_j_star, 0, 0, d0, H});
            } else {
                for (int nv = 0; nv < p; ++nv) {
                    items.push_back(WorkItem{j_star, c_j_star, j_star - 1, nv, d0, H});
                }
            }
        }
    }

    std::atomic<size_t> next_item{0};
    std::vector<WorkerStats> thread_stats(nthreads);
    std::vector<std::thread> threads;
    for (int tid = 0; tid < nthreads; ++tid) {
        threads.emplace_back([&, tid]() {
            WorkerStats& st = thread_stats[tid];
            while (true) {
                size_t idx = next_item.fetch_add(1, std::memory_order_relaxed);
                if (idx >= items.size()) break;
                run_work_item(ctx, items[idx], st);
            }
        });
    }
    for (auto& th : threads) th.join();

    WorkerStats total;
    for (const auto& st : thread_stats) {
        total.orbits_tested += st.orbits_tested;
        total.poly_weight_checked += st.poly_weight_checked;
        for (int k = 1; k <= 11; ++k) {
            total.survived_orbits[k] += st.survived_orbits[k];
            total.survived_polys[k] += st.survived_polys[k];
        }
        total.passing_orbits += st.passing_orbits;
        total.passing_polys += st.passing_polys;
        total.split_passing_orbits += st.split_passing_orbits;
        total.split_passing_polys += st.split_passing_polys;
        total.nonsplit_passing_orbits += st.nonsplit_passing_orbits;
        total.nonsplit_passing_polys += st.nonsplit_passing_polys;
        total.all_base_orbits += st.all_base_orbits;
        total.all_base_polys += st.all_base_polys;
        total.some_ext_only_orbits += st.some_ext_only_orbits;
        total.some_ext_only_polys += st.some_ext_only_polys;
        total.nonsplit_all_base_orbits += st.nonsplit_all_base_orbits;
        total.nonsplit_all_base_polys += st.nonsplit_all_base_polys;
        total.nonsplit_some_ext_only_orbits += st.nonsplit_some_ext_only_orbits;
        total.nonsplit_some_ext_only_polys += st.nonsplit_some_ext_only_polys;
        total.examples.insert(total.examples.end(), st.examples.begin(), st.examples.end());
    }

    // Handle the zero-coefficient polynomial f(x) = x^12 (orbit size 1)
    uint64_t pure_passing = 0;
    {
        Poly f_zero;
        for (int i = 0; i < 13; ++i) f_zero.c[i] = 0;
        f_zero.c[12] = 1;
        f_zero.deg = 12;
        total.orbits_tested += 1;
        total.poly_weight_checked += 1;
        bool ok = true;
        for (int k = 11; k >= 1; --k) {
            Poly fk;
            for (int i = 0; i < 13; ++i) fk.c[i] = 0;
            fk.deg = -1;
            int val = ctx.binom[12][k] % p;
            fk.c[12 - k] = val;
            if (val != 0) fk.deg = 12 - k;
            if (!ctx.gcd_positive(f_zero, fk)) {
                ok = false;
                break;
            }
            total.survived_orbits[k] += 1;
            total.survived_polys[k] += 1;
        }
        if (ok) {
            pure_passing = 1;
            record_pass(ctx, f_zero, 1, total);
        }
    }

    uint64_t expected_total = 1;
    for (int i = 0; i < 10; ++i) expected_total *= static_cast<uint64_t>(p);
    if (total.poly_weight_checked != expected_total) {
        std::cerr << "ERROR: poly_weight_checked=" << total.poly_weight_checked
                  << " != p^10=" << expected_total << "\n";
        return 2;
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed_sec = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream ofs(out_path);
    ofs << "{\n";
    ofs << "  \"p\": " << p << ",\n";
    ofs << "  \"threads\": " << nthreads << ",\n";
    ofs << "  \"elapsed_sec\": " << elapsed_sec << ",\n";
    ofs << "  \"total_polynomials\": " << total.poly_weight_checked << ",\n";
    ofs << "  \"total_orbits\": " << total.orbits_tested << ",\n";
    ofs << "  \"passing_orbits\": " << total.passing_orbits << ",\n";
    ofs << "  \"passing_polynomials\": " << total.passing_polys << ",\n";
    ofs << "  \"pure_passing_polynomials\": " << pure_passing << ",\n";
    ofs << "  \"nonpure_passing_orbits\": " << (total.passing_orbits - pure_passing) << ",\n";
    ofs << "  \"nonpure_passing_polynomials\": " << (total.passing_polys - pure_passing) << ",\n";
    ofs << "  \"split_passing_orbits\": " << total.split_passing_orbits << ",\n";
    ofs << "  \"split_passing_polynomials\": " << total.split_passing_polys << ",\n";
    ofs << "  \"nonsplit_passing_orbits\": " << total.nonsplit_passing_orbits << ",\n";
    ofs << "  \"nonsplit_passing_polynomials\": " << total.nonsplit_passing_polys << ",\n";
    ofs << "  \"all_k_base_root_orbits\": " << total.all_base_orbits << ",\n";
    ofs << "  \"all_k_base_root_polynomials\": " << total.all_base_polys << ",\n";
    ofs << "  \"some_k_extension_only_orbits\": " << total.some_ext_only_orbits << ",\n";
    ofs << "  \"some_k_extension_only_polynomials\": " << total.some_ext_only_polys << ",\n";
    ofs << "  \"nonsplit_all_k_base_root_orbits\": " << total.nonsplit_all_base_orbits << ",\n";
    ofs << "  \"nonsplit_all_k_base_root_polynomials\": " << total.nonsplit_all_base_polys << ",\n";
    ofs << "  \"nonsplit_some_k_extension_only_orbits\": " << total.nonsplit_some_ext_only_orbits << ",\n";
    ofs << "  \"nonsplit_some_k_extension_only_polynomials\": " << total.nonsplit_some_ext_only_polys << ",\n";

    ofs << "  \"survived_descending_orbits\": {";
    for (int k = 11; k >= 1; --k) {
        ofs << "\"" << k << "\": " << total.survived_orbits[k] << (k > 1 ? ", " : "");
    }
    ofs << "},\n";

    ofs << "  \"survived_descending_polynomials\": {";
    for (int k = 11; k >= 1; --k) {
        ofs << "\"" << k << "\": " << total.survived_polys[k] << (k > 1 ? ", " : "");
    }
    ofs << "},\n";

    ofs << "  \"examples_count_saved\": " << total.examples.size() << ",\n";
    ofs << "  \"examples\": [\n";
    for (size_t i = 0; i < total.examples.size(); ++i) {
        const auto& ex = total.examples[i];
        ofs << "    {\n";
        ofs << "      \"coeffs_0_to_12\": [";
        for (int j = 0; j <= 12; ++j) ofs << ex.c[j] << (j < 12 ? ", " : "");
        ofs << "],\n";
        ofs << "      \"orbit_size\": " << ex.orbit_size << ",\n";
        ofs << "      \"splits_over_fp\": " << (ex.splits_over_fp ? "true" : "false") << ",\n";
        ofs << "      \"all_k_have_base_root\": " << (ex.all_k_have_base_root ? "true" : "false") << ",\n";
        ofs << "      \"gcd_deg_1_to_11\": [";
        for (int k = 1; k <= 11; ++k) ofs << ex.gcd_deg[k] << (k < 11 ? ", " : "");
        ofs << "],\n";
        ofs << "      \"gcd_has_base_root_1_to_11\": [";
        for (int k = 1; k <= 11; ++k) ofs << (ex.gcd_has_base[k] ? "true" : "false") << (k < 11 ? ", " : "");
        ofs << "],\n";
        ofs << "      \"gcd_splits_over_fp_1_to_11\": [";
        for (int k = 1; k <= 11; ++k) ofs << (ex.gcd_splits[k] ? "true" : "false") << (k < 11 ? ", " : "");
        ofs << "]\n";
        ofs << "    }" << (i + 1 < total.examples.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n";
    ofs << "}\n";

    std::cout << "p=" << p << " elapsed=" << elapsed_sec << "s"
              << " total_polys=" << total.poly_weight_checked
              << " total_orbits=" << total.orbits_tested
              << " passing_orbits=" << total.passing_orbits
              << " passing_polys=" << total.passing_polys
              << " nonsplit_orbits=" << total.nonsplit_passing_orbits
              << " some_ext_only_orbits=" << total.some_ext_only_orbits
              << std::endl;
    return 0;
}
