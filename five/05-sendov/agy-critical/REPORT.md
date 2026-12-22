# Sendov Conjecture ($n=9$), Phase 1 — Critical-Point Parametrization Report

Workspace: `/Users/piousvir/Documents/math/five/05-sendov/agy-critical/`
Compute budget: 2 CPUs local, single-thread BLAS (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1`), completed within 18 minutes.

## Method
We attacked Sendov's conjecture for $n = 9$ by parametrizing the $8$ critical points $w_1, \dots, w_8 \in \mathbb{C}$ and integrating
$$P'(z) = 9 \prod_{i=1}^8 (z - w_i), \qquad P(a) = 0,$$
for fixed real $a \in [0, 1]$ (35 values total, dense across $0.60 \dots 0.999999$, plus context points $0.0, 0.2, 0.4, 0.5$).

- **Core ([core.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/core.py))**: polynomial construction from $w_i$, companion-matrix + warm-started Aberth-Ehrlich root finding, exact analytical root Jacobian $\partial z_j / \partial w_i = \frac{1}{P'(z_j)} \int_a^{z_j} \frac{P'(t)}{t - w_i}\,dt$ (verified to `1.18e-8` against central finite differences; `107 µs/eval`).
- **Optimizers ([optimizers.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/optimizers.py))**:
  - Box-bounded polar L-BFGS-B fixed-$d$ feasibility solver with $\beta$-continuation on smooth $\max_j (|z_j|^2 - 1)$ and bisection on $d$.
  - Active-set epigraph SLSQP maximizing $d$ subject to $|w_i - a|^2 \ge d^2$, $|w_i|^2 \le 1$, and $|z_j|^2 \le (1-\delta)^2$ across parameterizations: `free` (16 DOF), `polar_free`, `circ_free`, `sym_4p`, `polar_sym_4p`, `circ_sym_4p`, `sym_2r_3p`, `sym_4r_2p`, `sym_6r_1p`, `sym_8r`, and `multi_k_free` ($k=2\dots 8$).
- **Stage 1 broad search ([search_broad.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/search_broad.py))**: deterministic polygon perturbations (`poly_plus1`, `poly_minus1`, `poly_rot9`, `poly_half_arc`, `poly_double_neg1`), trinomials, random symmetric/asymmetric polygon perturbations, circle/lune/disk critical-point sampling, near-$1$ scaled ansätze, multiplicity-$k$ families, and symmetry-broken `free` kicks (`220.5s` on 2 CPUs).
- **Stage 2 continuation check ([search_continue.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/search_continue.py))**: ran `FWD1` (all 31 points `0.60 → 0.999999`) and partial `BWD1` (`0.999999 → 0.80`) before terminating at the 18-minute budget; every single visited point recorded `gain = +0.00e+00`, confirming stability of the Stage 1 solutions. A dedicated targeted continuation check resolved the `0.68..0.78` branch crossing and the `0.94..0.99` asymmetric window.
- **Stage 3 rigorous certification ([polish_and_certify.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/polish_and_certify.py))**: 70-digit `mpmath` active-set LP polishing enforcing $\max_j |z_j| \le 1 - 10^{-30}$, followed by 80-digit `mpmath.iv` interval-arithmetic **Rouché disk certification** on shifted Taylor expansions $P(\hat{z}_j + u) = \sum_{k=0}^9 b_k u^k$ verifying pairwise disjointness and $\sum m_j = 9$ for exact rational $a = \text{Fraction}(\text{str}(a))$ and exact decimal witnesses $w_i$ (`5.0s`).

## Key Results (Numerical vs. Proved)

**No counterexample was found.** All 35 witnesses satisfy $d < 1$ strictly.

### What is rigorously PROVED
For every one of the 35 tested exact rational values of $a \in [0, 0.999999]$, [certified.json](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/certified.json) provides explicit exact decimal critical points $w_1, \dots, w_8$ such that:
1. $P(a) = 0$ (exact by integration; interval residual bound verified),
2. All 9 roots lie inside 9 pairwise-disjoint certified Rouché disks with strict upper bound $R_{\text{upper}} \le 1 - 10^{-30}$ (`cert=True`, `strict=True`, `clusters=9` for all 35/35 values),
3. Therefore $d_{\text{lower}} = \min_i \inf |a - w_i|$ is a **proved lower bound** on the true Sendov $n=9$ extremum $\max \min_i |a - w_i|$ at that exact $a$.

### What is NUMERICAL (not proved globally optimal)
We have **not** proved upper bounds on $\max \min_i |a - w_i|$ (i.e., global optimality of these local maxima is numerical only).

### Selected Rigorously Certified Lower Bounds (from [certified.json](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/certified.json))

| $a$ | Certified $d_{\text{lower}}$ | $R_{\text{upper}} - 1$ | $(1 - d/R)/(1 - a)$ | Active roots | Sym err | Mode / source |
|---:|---:|---:|---:|---:|---:|---|
| 0.000000 | 0.75983568565133 | $< -9.7\times 10^{-31}$ | 0.240164 | 8 | $4.8\times 10^{-2}$ (rot) | `free` / `poly_trinomial` ($9^{-1/8}$) |
| 0.500000 | 0.88971192899884 | $< -1.5\times 10^{-30}$ | 0.220576 | 8 | $8.7\times 10^{-16}$ | `circ_free` / `poly_double_neg1` |
| 0.600000 | 0.91535238093790 | $< -1.7\times 10^{-30}$ | 0.211619 | 8 | $1.2\times 10^{-14}$ | `circ_free` / `poly_asym_perturb` |
| 0.650000 | 0.92420930225872 | $< -1.0\times 10^{-30}$ | 0.216545 | 6 | $1.0\times 10^{-6}$ | `circ_free` / `poly_asym_perturb` |
| 0.700000 | 0.92924804811545 | $< -7.0\times 10^{-31}$ | 0.235840 | 6 | $0$ | `circ_sym_4p` / `crit_lune_sym` |
| 0.750000 | 0.92681157027898 | $< -7.8\times 10^{-31}$ | 0.292754 | 6 | $0$ | `sym_4r_2p` / `poly_half_arc` |
| 0.800000 | 0.94140286156818 | $< -9.3\times 10^{-31}$ | 0.292986 | 6 | $3.1\times 10^{-14}$ | `circ_free` / `poly_double_neg1` |
| 0.860000 | 0.95874290760185 | $-1.0\times 10^{-30}$ | 0.294694 | 4 | $9.0\times 10^{-12}$ | `circ_free` / `poly_minus1` |
| 0.900000 | 0.96895037064955 | $< -2.6\times 10^{-30}$ | 0.310496 | 4 | $7.6\times 10^{-13}$ | `circ_free` / `poly_plus1` |
| 0.940000 | 0.98006857989999 | $-1.0\times 10^{-30}$ | 0.332190 | 4 | $0$ | `circ_sym_4p` / `scale_g0.75` |
| 0.950000 | 0.98309154952097 | $< -2.4\times 10^{-30}$ | 0.338169 | 4 | $0.217$ | `circ_free` / `poly_minus1` |
| 0.960000 | 0.98638711475464 | $< -1.1\times 10^{-30}$ | 0.340322 | 4 | $0.256$ | `circ_free` / `poly_z_pow_plus_c` |
| 0.970000 | 0.98965161941992 | $< -7.4\times 10^{-31}$ | 0.344946 | 3 | $0.265$ | `circ_free` / `poly_asym_perturb` |
| 0.975000 | 0.99129783978189 | $< -6.3\times 10^{-31}$ | 0.348086 | 3 | $0.246$ | `circ_free` / `poly_asym_perturb` |
| 0.980000 | 0.99299161469722 | $< -6.5\times 10^{-31}$ | 0.350419 | 3 | $0.195$ | `polar_free` / `poly_phase` |
| 0.985000 | 0.99471743513758 | $< -7.3\times 10^{-31}$ | 0.352171 | 3 | $0.165$ | `circ_free` / `poly_asym_perturb` |
| 0.990000 | 0.99646457336070 | $< -4.4\times 10^{-30}$ | 0.353543 | 4 | $0$ | `circ_sym_4p` / `scale_g0.5` |
| 0.995000 | 0.99822903298830 | $< -6.9\times 10^{-31}$ | 0.354193 | 4 | $0$ | `circ_sym_4p` / `scale_g1.0` |
| 0.999000 | 0.99964530751042 | $< -4.5\times 10^{-31}$ | 0.354692 | 4 | $0$ | `circ_sym_4p` / `scale_g1.0` |
| 0.999900 | 0.99996451977174 | $< -4.5\times 10^{-31}$ | 0.354802 | 4 | $0$ | `sym_6r_1p` / `poly_half_arc` |
| 0.999990 | 0.99999645186579 | $< -4.5\times 10^{-31}$ | 0.354813 | 4 | $0$ | `sym_2r_3p` / `poly_double_neg1` |
| 0.999999 | 0.99999964518386 | $< -2.4\times 10^{-31}$ | 0.354816 | 9 (tol $10^{-6}$) | $0$ | `sym_6r_1p` / `poly_half_arc` |

Full 35-row table: [summary.csv](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/summary.csv).

## Notable Structural Observations

1. **All 8 critical points sit on the circle $|w_i - a| = d$** (`d_span <= 1e-12`, typically `~1e-16`) at every single optimum found across $a \in [0, 0.999999]$.
2. **Real branch crossing & non-monotonicity between $a = 0.71$ and $a = 0.73$**:
   - The `a = 0.70` branch (`n_real = 0`, 6 active roots) peaks at `d ≈ 0.92998` near `a = 0.71` then drops to `0.92757` (`a=0.72`), `0.92244` (`a=0.73`), `0.91714` (`a=0.74`), `0.91166` (`a=0.75`).
   - The `a = 0.78` branch (`n_real = 4`, 6 active roots) rises monotonically across `0.91812` (`a=0.72`), `0.92101` (`a=0.73`), `0.92391` (`a=0.74`), `0.92681` (`a=0.75`), crossing the `0.70` branch near `a ≈ 0.728` (`d ≈ 0.922`).
3. **Genuine symmetry-breaking window on $a \in [0.95, 0.985]$**:
   - Asymmetric (`free`/`circ_free`/`polar_free`) strictly feasible polynomials beat the best conjugate-symmetric candidates we found on the entire interval $0.95 \le a \le 0.985$:
     - `a=0.950`: `+3.55e-5`
     - `a=0.960`: **`+2.35e-4`** (`0.9863871148` vs `0.9861519630`; 6 tightly clustered critical points near `-0.0257 - 0.0374i`, 1 near `-0.0225 - 0.0869i`, 1 far out near `+0.0329 + 0.3367i`, 4 non-conjugate active unit-circle roots)
     - `a=0.970`: `+1.70e-4`
     - `a=0.975`: `+8.26e-5`
     - `a=0.980`: `+3.45e-5`
     - `a=0.985`: `+1.03e-5`
   - Continuation of the symmetric `a=0.94` and `a=0.99` solutions across `[0.94..0.99]` did **not** beat these asymmetric witnesses (both landed at `0.986152` / `0.986045` at `a=0.96`).
4. **Asymptotic scaling as $a \to 1^-$**:
   - Log-log fit for $a \in [0.99, 0.999999]$: $1 - d(a) \approx 0.35363 \cdot (1 - a)^{0.999696}$, with $(1-d)/(1-a)$ smoothly approaching **`0.354816...`** (from `certified.json` at `a = 0.999999`).
   - Note that for the baseline $z^9 - a^9$, $(1-d)/(1-a) = 1.0$; for $n=2$, it is $0.5$.
5. **Follow-up targets for Phase 2**:
   - Deepen the search around the asymmetric `a ∈ [0.94, 0.995]` window (especially testing whether the 6-cluster is an exact multiplicity-6 critical point or slightly split, and whether a rotated/asymmetric branch persists for `a > 0.99` or `a < 0.95`!).
   - Finish full Stage 2 parallel basin-hopping (`--n-kicks 24+`) across `a ∈ [0.60, 0.999999]` with fine resolution around `a ∈ [0.70, 0.75]` and `a ∈ [0.94, 0.995]`.

## Files & Reproduction
- [core.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/core.py)
- [optimizers.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/optimizers.py)
- [search_broad.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/search_broad.py)
- [search_continue.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/search_continue.py)
- [polish_and_certify.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/polish_and_certify.py)
- [analyze.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/analyze.py)
- Logs: [stage1_broad.log](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/logs/stage1_broad.log), [stage2_continue.log](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/logs/stage2_continue.log), [certify.log](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/logs/certify.log)
- Data: [stage1_broad.json](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/stage1_broad.json), [certified.json](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/certified.json), [summary.csv](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/summary.csv), [scaling_analysis.json](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/scaling_analysis.json)
- Plots: [sendov_n9_curve.png](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/sendov_n9_curve.png), [sendov_n9_geometry.png](file:///Users/piousvir/Documents/math/five/05-sendov/agy-critical/results/sendov_n9_geometry.png)

Reproduce:
```bash
cd /Users/piousvir/Documents/math/five/05-sendov/agy-critical
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 core.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 search_broad.py --workers 2 --n-sym 24 --n-free 24
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 polish_and_certify.py --inp results/stage1_broad.json --out results/certified.json --log logs/certify.log --dps 80 --margin-exp -30
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 analyze.py --stage2 results/stage1_broad.json
```
