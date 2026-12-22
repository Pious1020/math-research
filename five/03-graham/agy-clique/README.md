# Graham GCD Phase 1 (`agy-clique`)

Exact C++20 solver verifying that no set of `n` distinct positive integers satisfies
`max_{i<j} a_j / gcd(a_i, a_j) <= H = n - 1` for every consecutive **`n = 2..1020`** (`H = 1..1019`).

## Formulation

Normalizing a valid `n`-set by its minimum `a_1` gives `{1}` plus `H = n - 1` reduced fractions
in

- `V_H = { (p, q) : 1 <= q < p <= H, gcd(p, q) = 1 }`
- `E_H = { ((p, q), (r, s)) : (p, q) != (r, s) and max(p*s, q*r) <= H * gcd(p, r) * gcd(q, s) }`.

A valid `n`-set exists iff `omega(G_H) >= H`.
To prove `omega(G_H) <= H - 1` without materializing the `~4.7e8`-edge graph in memory,
[graham_clique.cpp](graham_clique.cpp) uses:

1. **Exact implicit neighbor bijection** (`for_each_neighbor_grid`): writes `g_p = gcd(p, r) | p`,
   `g_q = gcd(q, s) | q`, `p' = p/g_p`, `q' = q/g_q`, `r' = r/g_p`, `s' = s/g_q` and iterates
   valid `(r', s')` via precomputed coprime `uint64_t` bitsets. Exact degrees use `popcount`.
2. **Exact `(H-1)`-core peeling**: iteratively removes vertices with degree `< H - 1`
   (cannot belong to any `H`-clique). For `n = 3..21`, the core is empty (`core_empty`).
3. **Exact upper-bound certificate coloring** (`O(|V| + H^2)` RAM):
   - Core-degree descending greedy coloring with online 1-step neighbor recoloring and Kempe-chain swaps.
   - Fallback to on-the-fly smallest-last (degeneracy) ordering + online recoloring.
   - Additional fallbacks (if ever needed and within `--csr-limit-m`): independent-set classes,
     alternative orderings, CSR DSATUR, TabuCol targeting `K = H - 1`, and exact MCS/BBMC
     bitset branch-and-bound (`exact_bb_core`) with counterexample reconstruction and assertion.
4. **Built-in certificate checking**: every solved `n` records `peel_order` + proper coloring
   in `[0, H-2]`. Verified with direct textbook formula for `H <= 120` (`--verify-brute-max 120`)
   and exact `UpperOnly` grid check for all `n = 2..1020` (`--verify-fast-all`).

## Verified Bound & Run Summary

- **Consecutive verified range:** **`n = 2..1020`** (`H = 1..1019`, 1,019 consecutive values, 0 gaps, 0 failures, 0 counterexamples, 100% `cert_ok: true`).
- **Results file:** [results.jsonl](results.jsonl)
- **Method breakdown (`n = 2..1020`):**
  - `trivial`: 1 (`n = 2`)
  - `core_empty`: 20 (`n = 3..21`)
  - `otf_core_deg`: 488
  - `otf_core_deg+recolor`: 505
  - `otf_smallest_last+recolor`: 5 (`n = 996, 1004, 1008, 1018, 1020`)
  - Total 1-step recolors: 12,332; Kempe swaps: 0; CSR/TabuCol/BB calls: 0 (`nodes = 1` for every `n`).
- **Resources (Apple M3 Pro, macOS arm64):**
  - Wall time: `691.61 s` (~11.5 min; hard cap `--max-seconds 680`)
  - CPU time: `1321.44 s` user + `14.04 s` sys (`1.91` average cores, capped at `--threads 2`)
  - Peak RSS: `219,594,752` bytes (~209 MB; peak footprint ~299 MB, well under 2 GB)

## Independent Checks Performed

1. **Bijection & popcount-degree self-test:** `./graham_clique --selftest --selftest-max 90`
   passed exact edge-set equality against brute-force `max(ps, qr) <= H*gcd(p,r)*gcd(q,s)`
   for all `H = 1..90` (5,202,735 undirected edges).
2. **Baseline cross-check:** exact match on `vertices` and `edges` against
   `../python-clique.jsonl` for all `n = 2..80`.
3. **Standalone C++ textbook verifier** ([verify_cert.cpp](verify_cert.cpp)):
   uses only direct `gcd` and `max(ps, qr) <= H*gcd(p,r)*gcd(q,s)` with zero shared code.
   Passed full peeling + coloring verification for saved checkpoints
   `n = 10, 39, 66, 100, 123, 200, 300, 400, 500` in `certs/`.
4. **Standalone Python verifier** ([verify_py.py](verify_py.py)):
   validated all 1,019 rows of `results.jsonl`, full direct verification of
   `cert_n10.txt`, `cert_n39.txt`, `cert_n66.txt`, `cert_n100.txt`, and direct
   same-color-pair check of `cert_n1000.txt` (30,757,145 pairs, 0 conflicts, 998 colors).

## Reproduce

```bash
clang++ -O3 -std=c++20 -march=native -pthread graham_clique.cpp -o graham_clique
clang++ -O3 -std=c++20 -march=native verify_cert.cpp -o verify_cert

./graham_clique --selftest --selftest-max 90

mkdir -p certs
/usr/bin/time -l ./graham_clique \
  --lo 2 --hi 1200 --threads 2 \
  --verify-brute-max 120 --verify-fast-all \
  --csr-limit-m 200 --max-seconds 680 \
  --cert-dir certs \
  --cert-for 10,39,66,100,123,200,300,400,500,600,700,800,900,950,1000,1025,1050,1075,1100 \
  --out results.jsonl

./verify_cert certs/cert_n10.txt certs/cert_n39.txt certs/cert_n66.txt \
  certs/cert_n100.txt certs/cert_n123.txt certs/cert_n200.txt \
  certs/cert_n300.txt certs/cert_n400.txt certs/cert_n500.txt
python3 verify_py.py
```
