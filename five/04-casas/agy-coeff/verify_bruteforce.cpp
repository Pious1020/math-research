#include <atomic>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <thread>
#include <vector>

// Completely independent unscaled brute-force verifier over all p^10 centered polynomials.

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

static bool has_positive_gcd(const int* f_in, int deg_f, const int* g_in, int deg_g, int p, const int* inv) {
    if (deg_g < 0) return true; // gcd(f, 0) = f, deg 12 > 0
    if (deg_g == 0) return false;
    int a[13], b[13];
    for (int i = 0; i <= deg_f; ++i) a[i] = f_in[i];
    for (int i = 0; i <= deg_g; ++i) b[i] = g_in[i];
    int da = deg_f, db = deg_g;
    while (db > 0) {
        int inv_lead = inv[b[db]];
        while (da >= db) {
            int q = (a[da] * inv_lead) % p;
            int sh = da - db;
            for (int i = 0; i <= db; ++i) {
                int v = a[i + sh] - q * b[i];
                v %= p;
                if (v < 0) v += p;
                a[i + sh] = v;
            }
            while (da >= 0 && a[da] == 0) --da;
        }
        // swap a and b
        int tmp[13];
        for (int i = 0; i <= db; ++i) tmp[i] = b[i];
        for (int i = 0; i <= da; ++i) b[i] = a[i];
        for (int i = 0; i <= db; ++i) a[i] = tmp[i];
        int dt = da; da = db; db = dt;
    }
    return db < 0;
}

int main(int argc, char** argv) {
    int p = (argc >= 2) ? std::stoi(argv[1]) : 5;
    int nthreads = 2;

    int inv[64] = {0};
    for (int a = 1; a < p; ++a) inv[a] = mod_pow(a, p - 2, p);

    int binom[13][13] = {{0}};
    for (int i = 0; i <= 12; ++i) {
        binom[i][0] = 1 % p;
        for (int j = 1; j <= i; ++j) {
            binom[i][j] = (binom[i - 1][j - 1] + binom[i - 1][j]) % p;
        }
    }

    auto t0 = std::chrono::steady_clock::now();

    std::vector<std::pair<int, int>> tasks;
    for (int c10 = 0; c10 < p; ++c10) {
        for (int c9 = 0; c9 < p; ++c9) {
            tasks.push_back({c10, c9});
        }
    }

    std::atomic<size_t> next_task{0};
    std::atomic<uint64_t> total_checked{0};
    std::atomic<uint64_t> total_pass{0};

    std::vector<std::thread> threads;
    for (int tid = 0; tid < nthreads; ++tid) {
        threads.emplace_back([&]() {
            uint64_t local_checked = 0;
            uint64_t local_pass = 0;
            int f[13] = {0};
            f[12] = 1;
            f[11] = 0;
            f[0] = 0;
            while (true) {
                size_t idx = next_task.fetch_add(1, std::memory_order_relaxed);
                if (idx >= tasks.size()) break;
                f[10] = tasks[idx].first;
                f[9] = tasks[idx].second;
                for (int c8 = 0; c8 < p; ++c8) { f[8] = c8;
                for (int c7 = 0; c7 < p; ++c7) { f[7] = c7;
                for (int c6 = 0; c6 < p; ++c6) { f[6] = c6;
                for (int c5 = 0; c5 < p; ++c5) { f[5] = c5;
                for (int c4 = 0; c4 < p; ++c4) { f[4] = c4;
                for (int c3 = 0; c3 < p; ++c3) { f[3] = c3;
                for (int c2 = 0; c2 < p; ++c2) { f[2] = c2;
                for (int c1 = 0; c1 < p; ++c1) { f[1] = c1;
                    ++local_checked;
                    bool ok = true;
                    for (int k = 10; k >= 1; --k) {
                        int fk[13];
                        int df = -1;
                        for (int j = k; j <= 12; ++j) {
                            int v = (binom[j][k] * f[j]) % p;
                            fk[j - k] = v;
                            if (v != 0) df = j - k;
                        }
                        if (!has_positive_gcd(f, 12, fk, df, p, inv)) {
                            ok = false;
                            break;
                        }
                    }
                    if (ok) {
                        // Also check k=11 explicitly
                        int fk11[13] = {0};
                        fk11[1] = binom[12][11] % p;
                        if (has_positive_gcd(f, 12, fk11, (fk11[1] != 0 ? 1 : -1), p, inv)) {
                            ++local_pass;
                        }
                    }
                }}}}}}}}
            }
            total_checked.fetch_add(local_checked);
            total_pass.fetch_add(local_pass);
        });
    }
    for (auto& th : threads) th.join();

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "BRUTEFORCE p=" << p << " elapsed=" << elapsed << "s"
              << " checked=" << total_checked.load()
              << " passing=" << total_pass.load() << std::endl;
    return 0;
}
